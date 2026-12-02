from pathlib import Path
import json
import joblib
import pandas as pd
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from .config import DATA_DIR, MODEL_DIR, FRONTEND_DIST
from .features import canonical_pair, load_trimodal_tables, build_trimodal_feature

app = FastAPI(title="Drug Synergy & Safety API", version="1.0.0",
              description="Research decision-support API. Not for clinical use.")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_credentials=True,
                   allow_methods=["*"], allow_headers=["*"])

def load_model(name):
    p=MODEL_DIR/name
    return joblib.load(p) if p.exists() else None

def read_csv(name):
    p=DATA_DIR/name
    return pd.read_csv(p, encoding="utf-8-sig", low_memory=False) if p.exists() else pd.DataFrame()

class PredictionRequest(BaseModel):
    drug1: str = Field(min_length=1)
    drug2: str = Field(min_length=1)
    cell_line: str = Field(min_length=1)

@app.get("/api/health")
def health():
    metadata={}
    p=MODEL_DIR/"model_metadata.json"
    if p.exists():
        metadata=json.loads(p.read_text())
    return {"status":"ok","synergy_baseline_ready":(MODEL_DIR/"synergy_baseline.joblib").exists(),
            "trimodal_ready":(MODEL_DIR/"synergy_trimodal.joblib").exists(),
            "safety_model_ready":(MODEL_DIR/"safety_pair_classifier.joblib").exists(),
            "metadata":metadata}

@app.get("/api/data-status")
def data_status():
    """Which integrated datasets are present and usable."""
    def n(name):
        p = DATA_DIR / name
        return len(pd.read_csv(p, usecols=[0])) if p.exists() else None
    side = read_csv("drug_side_effects.csv")
    return {
        "gene_vocabulary_genes": n("gene_vocabulary.csv"),
        "meddra_by_cid_rows": n("side_effects_by_cid.csv.gz"),
        "drug_side_effects_rows": n("drug_side_effects.csv"),
        "drugs_with_side_effect_profiles": int(side["drug"].nunique()) if not side.empty else 0,
        "side_effects_note": None if not side.empty else
            "MedDRA data is loaded keyed by PubChem CID. Run backend/scripts/build_side_effects.py with a drug-name map to activate per-drug profiles.",
    }

@app.get("/api/drugs")
def drugs():
    df=read_csv("drugcomb_synergy_scores.csv")
    if df.empty: return {"drugs":[]}
    vals=set(df["Drug1"].dropna().astype(str))|set(df["Drug2"].dropna().astype(str))
    return {"drugs":sorted(vals,key=str.casefold)}

@app.get("/api/cell-lines")
def cell_lines():
    df=read_csv("drugcomb_synergy_scores.csv")
    vals=sorted(df["Cell line"].dropna().astype(str).unique()) if not df.empty else []
    return {"cell_lines":vals}

@app.post("/api/predict")
def predict(req: PredictionRequest):
    a,b=req.drug1.strip(),req.drug2.strip()
    if a.casefold()==b.casefold():
        raise HTTPException(400,"Select two different drugs.")
    pair=canonical_pair(a,b)
    baseline=load_model("synergy_baseline.joblib")
    if baseline is None:
        raise HTTPException(503,"Synergy model is not trained. Run `python train.py` in backend.")
    x=pd.DataFrame([{"drug_low":pair[0],"drug_high":pair[1],"cell_line":req.cell_line.strip()}])
    synergy=float(baseline.predict(x)[0])
    model_used="Random Forest baseline (drug-pair identity + cell-line features)"
    trimodal=load_model("synergy_trimodal.joblib")
    _mp=MODEL_DIR/"model_metadata.json"
    meta_mods=json.loads(_mp.read_text()).get("synergy_trimodal",{}).get("modalities",[]) if _mp.exists() else []
    if trimodal is not None:
        tables=load_trimodal_tables(DATA_DIR)
        if tables:
            vec=build_trimodal_feature(a,b,req.cell_line.strip(),tables,use_expression=("drug expression signatures" in meta_mods))
            if vec is not None:
                synergy=float(trimodal.predict(vec)[0])
                meta=json.loads((MODEL_DIR/"model_metadata.json").read_text()) if (MODEL_DIR/"model_metadata.json").exists() else {}
                mods=meta.get("synergy_trimodal",{}).get("modalities",[])
                model_used="Random Forest fusion ("+" + ".join(mods)+")" if mods else "Random Forest fusion (chemical + cell-line features)"

    side=read_csv("drug_side_effects.csv")
    effects_a=[]; effects_b=[]
    if not side.empty and {"drug","side_effect"}.issubset(side.columns):
        effects_a=sorted(side[side.drug.astype(str).str.casefold()==a.casefold()]["side_effect"].dropna().astype(str).unique())
        effects_b=sorted(side[side.drug.astype(str).str.casefold()==b.casefold()]["side_effect"].dropna().astype(str).unique())
    overlap=sorted(set(effects_a)&set(effects_b))
    safety=load_model("safety_pair_classifier.joblib")
    safety_result={"status":"not_trained","risk_probability":None,
                   "message":"No validated pair-level adverse-event model is available. Add labelled side_effect_pairs.csv and train it."}
    if safety is not None:
        sx=pd.DataFrame([{"drug_low":pair[0],"drug_high":pair[1],"cell_line":req.cell_line.strip()}])
        proba=float(safety.predict_proba(sx)[0][1])
        safety_result={"status":"model_prediction","risk_probability":proba,
                       "message":"Model estimate for the supplied labelled endpoint; not a clinical toxicity probability."}
    return {
        "drug1":a,"drug2":b,"cell_line":req.cell_line,"synergy_score":synergy,
        "synergy_model":model_used,
        "safety":safety_result,
        "side_effects":{"drug1":effects_a,"drug2":effects_b,"overlap":overlap,
                        "profiles_available":bool(len(effects_a)+len(effects_b)),
                        "interpretation":"Listed effects are source-reported profiles, not predicted probabilities."},
        "notice":"Research-only estimate. Synergy score scale follows the supplied training dataset; lower predicted adverse-event risk does not establish safety."
    }

# Serve built React assets in the single-service deployment.
if FRONTEND_DIST.exists():
    app.mount("/", StaticFiles(directory=str(FRONTEND_DIST), html=True), name="frontend")
