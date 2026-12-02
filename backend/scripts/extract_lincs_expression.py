"""Create data/drug_gene_expression.csv (drug, gene, expression) from the LINCS GSE92742 Level 5 matrix.
  gunzip GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx.gz
  pip install h5py
  python scripts/extract_lincs_expression.py --gctx <path>.gctx [--max-sigs-per-drug 50]
Averages the MODZ z-scores of each drug's signatures (all cells/doses/times) per landmark gene."""
import argparse, h5py, numpy as np, pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"
ap = argparse.ArgumentParser(); ap.add_argument("--gctx", required=True); ap.add_argument("--max-sigs-per-drug", type=int, default=50)
a = ap.parse_args()
idx = pd.read_csv(D/"lincs_drug_signature_index.csv.gz", dtype=str)
idx = idx.groupby("drug", group_keys=False).head(a.max_sigs_per_drug)
vocab = pd.read_csv(D/"gene_vocabulary.csv", dtype=str)
lm = pd.read_csv(D/"raw"/"lincs_gene_info.txt.gz", sep="\t", dtype=str)
lm = lm[lm.pr_is_lm == "1"].set_index("pr_gene_id").pr_gene_symbol
with h5py.File(a.gctx, "r") as f:
    cols = np.array([x.decode() if isinstance(x, bytes) else x for x in f["/0/META/COL/id"][:]])
    rows = np.array([x.decode() if isinstance(x, bytes) else x for x in f["/0/META/ROW/id"][:]])
    keep_rows = np.where(np.isin(rows, lm.index))[0]
    pos = {s: i for i, s in enumerate(cols)}
    out = []
    for drug, g in idx.groupby("drug"):
        ci = sorted(pos[s] for s in g.sig_id if s in pos)
        if not ci: continue
        m = np.stack([f["/0/DATA/0/matrix"][c, :] for c in ci])[:, keep_rows].mean(0)   # matrix is (sig x gene)
        out.append(pd.DataFrame({"drug": drug, "gene": lm.loc[rows[keep_rows]].values, "expression": m}))
res = pd.concat(out); res.to_csv(D/"drug_gene_expression.csv", index=False)
print(f"wrote {res.drug.nunique()} drugs x {res.gene.nunique()} genes")
