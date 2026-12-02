import numpy as np
import pandas as pd
from .config import DATA_DIR

def canonical_pair(a: str, b: str):
    return tuple(sorted([str(a).strip(), str(b).strip()], key=str.casefold))

def load_trimodal_tables(data_dir):
    smiles_path = data_dir / "drug_smiles.csv"
    expr_path = data_dir / "drug_gene_expression.csv"
    cell_path = data_dir / "cell_line_features.csv"
    if not all(p.exists() for p in [smiles_path, cell_path]):   # expression is optional
        return None
    smiles = pd.read_csv(smiles_path)
    expr = pd.read_csv(expr_path) if expr_path.exists() else pd.DataFrame(columns=["drug", "gene", "expression"])
    cell = pd.read_csv(cell_path)
    if not {"drug", "smiles"}.issubset(smiles.columns):
        return None
    if not {"drug", "gene", "expression"}.issubset(expr.columns):
        return None
    if "cell_line" not in cell.columns:
        return None
    return smiles, expr, cell

def chemical_vector(smiles):
    try:
        from rdkit import Chem
        from rdkit.Chem import rdFingerprintGenerator
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None:
            return None
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=256)
        fp = gen.GetFingerprintAsNumPy(mol)
        return fp.astype(float)
    except ImportError:
        return None

def load_gene_vocabulary(data_dir):
    p = data_dir / "gene_vocabulary.csv"
    if not p.exists():
        return None
    v = pd.read_csv(p, dtype=str)
    if "lincs_landmark" in v.columns and (v["lincs_landmark"] == "1").any():
        v = v[v["lincs_landmark"] == "1"]   # L1000 landmark genes: the ones actually measured
    return v["GeneSym"].tolist()

def has_expression(tables):
    return len(tables[1]) > 0

def build_trimodal_feature(drug1, drug2, cell_line, tables, use_expression=None):
    if use_expression is None:
        use_expression = has_expression(tables)
    smiles, expr, cell = tables
    smi = dict(zip(smiles["drug"].astype(str), smiles["smiles"].astype(str)))
    if drug1 not in smi or drug2 not in smi:
        return None
    c1, c2 = chemical_vector(smi[drug1]), chemical_vector(smi[drug2])
    if c1 is None or c2 is None:
        return None

    parts = [c1, c2, np.abs(c1-c2), c1*c2]
    if use_expression:
        pivot = expr.pivot_table(index="drug", columns="gene", values="expression", aggfunc="mean")
        vocab = load_gene_vocabulary(DATA_DIR)
        if vocab is not None:  # fixed gene space; genes outside the vocabulary are dropped, absent ones are 0
            pivot = pivot.reindex(columns=vocab)
        pivot = pivot.fillna(0)
        if drug1 not in pivot.index or drug2 not in pivot.index:
            return None
        e1 = pivot.loc[drug1].to_numpy(dtype=float)
        e2 = pivot.loc[drug2].to_numpy(dtype=float)
        # Pair representation preserves each modality's shared and differential signal.
        expr_pair = np.concatenate([(e1 + e2) / 2, np.abs(e1 - e2), e1 * e2])
        parts.append(expr_pair)

    cdf = cell.copy()
    cdf["cell_line"] = cdf["cell_line"].astype(str)
    row = cdf[cdf["cell_line"] == str(cell_line)]
    if row.empty:
        return None
    cell_cols = [c for c in cdf.columns if c != "cell_line"]
    cell_vec = pd.to_numeric(row.iloc[0][cell_cols], errors="coerce").fillna(0).to_numpy(dtype=float)
    parts.append(cell_vec)
    return np.concatenate(parts).reshape(1, -1)
