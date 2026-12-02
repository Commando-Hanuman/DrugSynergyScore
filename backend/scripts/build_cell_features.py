"""Create data/cell_line_features.csv from DepMap files, for synergy cell lines mapped in cell_line_map.csv.
  python scripts/build_cell_features.py --expression part-*.csv [--mutations OmicsSomaticMutations.csv]
Columns: EGFR_expression, TP53_expression (log2(TPM+1)); plus TP53_mutation (1 = any non-silent variant) ONLY if --mutations is given.
--expression accepts one or several files (DepMap parts with identical headers). Cell lines missing from the expression data are omitted."""
import argparse, pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"
ap = argparse.ArgumentParser(); ap.add_argument("--expression", nargs="+", required=True); ap.add_argument("--mutations")
a = ap.parse_args()
cm = pd.read_csv(D/"cell_line_map.csv", dtype=str).fillna(""); cm = cm[cm.depmap_model_id != ""]
hdr = pd.read_csv(a.expression[0], nrows=0).columns
genes = {g: next(c for c in hdr if c.startswith(g + " (")) for g in ("EGFR", "TP53")}
idc = "ModelID" if "ModelID" in hdr else hdr[0]
use = [idc] + list(genes.values()) + (["IsDefaultEntryForModel"] if "IsDefaultEntryForModel" in hdr else [])
ex = pd.concat([pd.read_csv(f, usecols=use) for f in a.expression])
if "IsDefaultEntryForModel" in ex.columns: ex = ex[ex.IsDefaultEntryForModel == "Yes"]
ex = ex.drop_duplicates(idc).set_index(idc)
out = pd.DataFrame({"cell_line": cm.cell_line.values}, index=cm.depmap_model_id.values)
if a.mutations:
    mut = pd.read_csv(a.mutations, low_memory=False); mut = mut[mut.HugoSymbol == "TP53"]
    for col in ("VariantInfo", "MolecularConsequence"):
        if col in mut.columns:
            mut = mut[~mut[col].astype(str).str.contains("silent|synonymous", case=False)]; break
    out["TP53_mutation"] = out.index.isin(set(mut.ModelID)).astype(int)
for g, c in genes.items(): out[f"{g}_expression"] = ex[c].reindex(out.index).values
out = out.dropna(subset=["EGFR_expression", "TP53_expression"])
cols = ["cell_line"] + (["TP53_mutation"] if a.mutations else []) + ["EGFR_expression", "TP53_expression"]
out[cols].to_csv(D/"cell_line_features.csv", index=False); print(f"wrote {len(out)} of {len(cm)} mapped cell lines")
