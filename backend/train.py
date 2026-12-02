from pathlib import Path
import json
import numpy as np
import pandas as pd
import joblib
from scipy.stats import pearsonr, spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import Ridge
from sklearn.preprocessing import OneHotEncoder
from sklearn.pipeline import Pipeline
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.metrics import mean_squared_error, r2_score, roc_auc_score, average_precision_score, precision_score, recall_score, f1_score
from sklearn.model_selection import train_test_split
from app.config import DATA_DIR, MODEL_DIR
from app.features import canonical_pair, load_trimodal_tables, chemical_vector, has_expression

MODEL_DIR.mkdir(exist_ok=True)

def corr(fn, y, pred):
    try:
        return float(fn(y, pred).statistic)
    except Exception:
        return None

def train_synergy():
    path = DATA_DIR / "drugcomb_synergy_scores.csv"
    df = pd.read_csv(path, encoding="utf-8-sig", low_memory=False)
    required = {"Drug1", "Drug2", "Cell line", "Synergy Score"}
    if not required.issubset(df.columns):
        raise ValueError(f"Synergy dataset must contain columns: {sorted(required)}")
    df = df.dropna(subset=list(required)).copy()
    low = []
    high = []
    for a, b in zip(df["Drug1"].astype(str), df["Drug2"].astype(str)):
        p = canonical_pair(a, b)
        low.append(p[0])
        high.append(p[1])
    df["drug_low"] = low
    df["drug_high"] = high
    df["cell_line"] = df["Cell line"].astype(str)
    df["target"] = pd.to_numeric(df["Synergy Score"], errors="coerce")
    df = df.dropna(subset=["target"])
    X = df[["drug_low", "drug_high", "cell_line"]].astype(str)
    y = df["target"].astype(float)
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    model = Pipeline([
        ("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=True, dtype=np.float32)),
        ("regressor", Ridge(alpha=1.0, solver="sparse_cg")),
    ])
    model.fit(X_train, y_train)
    pred = model.predict(X_test)
    metrics = {
        "rows": int(len(df)), "train_rows": int(len(X_train)), "test_rows": int(len(X_test)),
        "mse": float(mean_squared_error(y_test, pred)),
        "rmse": float(np.sqrt(mean_squared_error(y_test, pred))),
        "r2": float(r2_score(y_test, pred)),
        "pearson": corr(pearsonr, y_test.to_numpy(), pred),
        "spearman": corr(spearmanr, y_test.to_numpy(), pred),
        "target_column": "Synergy Score",
        "feature_mode": "drug-pair + cell-line categorical baseline",
        "model": "Ridge",
        "split": "random 80/20; research validation should also use grouped splits"
    }
    joblib.dump(model, MODEL_DIR / "synergy_baseline.joblib")
    return metrics

def _trimodal_matrix(df, tables):
    smiles, _expr, cell = tables
    fps = {}
    for drug, smi in zip(smiles["drug"].astype(str), smiles["smiles"].astype(str)):
        vec = chemical_vector(smi)
        if vec is not None:
            fps[drug] = vec
    if len(fps) < 2:
        return None, None
    cdf = cell.copy()
    cdf["cell_line"] = cdf["cell_line"].astype(str)
    cell_cols = [c for c in cdf.columns if c != "cell_line"]
    cell_mat = cdf[cell_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(dtype=np.float32)
    cell_index = {name: i for i, name in enumerate(cdf["cell_line"])}
    wanted = df["Drug1"].astype(str).isin(fps) & df["Drug2"].astype(str).isin(fps) & df["Cell line"].astype(str).isin(cell_index)
    sub = df.loc[wanted, ["Drug1", "Drug2", "Cell line", "Synergy Score"]]
    if sub.empty:
        return np.empty((0, 0), dtype=np.float32), np.empty((0,), dtype=np.float32)
    width = 256 * 4 + cell_mat.shape[1]
    X = np.empty((len(sub), width), dtype=np.float32)
    y = sub["Synergy Score"].to_numpy(dtype=np.float32)
    for i, (a, b, c) in enumerate(zip(sub["Drug1"].astype(str), sub["Drug2"].astype(str), sub["Cell line"].astype(str))):
        c1 = fps[a]
        c2 = fps[b]
        X[i, :256] = c1
        X[i, 256:512] = c2
        X[i, 512:768] = np.abs(c1 - c2)
        X[i, 768:1024] = c1 * c2
        X[i, 1024:] = cell_mat[cell_index[c]]
    return X, y

def train_trimodal():
    tables = load_trimodal_tables(DATA_DIR)
    if tables is None:
        return {"status": "not_trained", "reason": "Need drug_smiles.csv and cell_line_features.csv (drug_gene_expression.csv is optional)."}
    try:
        from rdkit import Chem  # noqa
    except ImportError:
        return {"status": "not_trained", "reason": "RDKit is not installed; install RDKit to generate Morgan fingerprints."}
    if has_expression(tables):
        return {"status": "not_trained", "reason": "Expression signatures are present, but this trainer builds Morgan fingerprints and cell-line features only. Remove drug_gene_expression.csv or extend the matrix builder before training."}

    df = pd.read_csv(DATA_DIR / "drugcomb_synergy_scores.csv", encoding="utf-8-sig", low_memory=False)
    df["Synergy Score"] = pd.to_numeric(df["Synergy Score"], errors="coerce")
    df = df.dropna(subset=["Drug1", "Drug2", "Cell line", "Synergy Score"])
    X, y = _trimodal_matrix(df, tables)
    if X is None or len(y) < 30:
        n = 0 if y is None else len(y)
        return {"status": "not_trained", "reason": f"Only {n} rows had all required modalities; at least 30 are required for this starter pipeline."}
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=.2, random_state=42)
    model = RandomForestRegressor(
        n_estimators=40,
        max_depth=14,
        min_samples_leaf=5,
        max_features="sqrt",
        n_jobs=-1,
        random_state=42,
    )
    model.fit(X_train, y_train)
    pred = model.predict(X_test)
    joblib.dump(model, MODEL_DIR / "synergy_trimodal.joblib")
    modalities = ["Morgan fingerprints", "cell-line numeric features"]
    return {"status":"trained","modalities":modalities,"rows":int(len(y)),"rmse":float(np.sqrt(mean_squared_error(y_test,pred))),"r2":float(r2_score(y_test,pred)),"feature_mode":" + ".join(modalities)}

def train_safety():
    path = DATA_DIR / "side_effect_pairs.csv"
    if not path.exists():
        return {"status":"not_trained","reason":"No labelled pair-level safety dataset supplied."}
    df = pd.read_csv(path)
    required = {"drug1","drug2","cell_line","risk_label"}
    if not required.issubset(df.columns):
        return {"status":"not_trained","reason":f"Safety data requires columns {sorted(required)}."}
    df = df.dropna(subset=list(required)).copy()
    df["risk_label"] = pd.to_numeric(df["risk_label"], errors="coerce")
    df = df.dropna(subset=["risk_label"])
    if df["risk_label"].nunique() < 2 or len(df) < 30:
        return {"status":"not_trained","reason":"Need at least 30 labelled rows and both risk classes; unreported events must not be labelled safe."}
    pair = df.apply(lambda r: canonical_pair(r.drug1,r.drug2), axis=1)
    df["drug_low"]=[p[0] for p in pair]; df["drug_high"]=[p[1] for p in pair]
    X=df[["drug_low","drug_high","cell_line"]].astype(str); y=df["risk_label"].astype(int)
    Xtr,Xte,ytr,yte=train_test_split(X,y,test_size=.2,random_state=42,stratify=y)
    model=Pipeline([("prep",ColumnTransformer([("cat",OneHotEncoder(handle_unknown="ignore"),list(X.columns))])),("clf",RandomForestClassifier(n_estimators=300,class_weight="balanced",random_state=42,n_jobs=-1))])
    model.fit(Xtr,ytr); prob=model.predict_proba(Xte)[:,1]; pred=(prob>=.5).astype(int)
    metrics={"status":"trained","rows":len(df),"auroc":float(roc_auc_score(yte,prob)),"auprc":float(average_precision_score(yte,prob)),"precision":float(precision_score(yte,pred,zero_division=0)),"recall":float(recall_score(yte,pred,zero_division=0)),"f1":float(f1_score(yte,pred,zero_division=0))}
    joblib.dump(model,MODEL_DIR/"safety_pair_classifier.joblib")
    return metrics

def main():
    metrics={"synergy_baseline":train_synergy(),"synergy_trimodal":train_trimodal(),"safety_model":train_safety()}
    (MODEL_DIR/"model_metadata.json").write_text(json.dumps(metrics,indent=2))
    print(json.dumps(metrics,indent=2))

if __name__ == "__main__":
    main()