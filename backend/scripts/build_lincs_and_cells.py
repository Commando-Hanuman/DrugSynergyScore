"""(1) data/lincs_drug_signature_index.csv.gz : LINCS L1000 compound signatures whose drug name matches a synergy-dataset drug.
(2) data/cell_line_map.csv : synergy cell-line name -> DepMap ModelID (+ lineage), and lincs_cell_id where one exists.
No expression/mutation values are produced here; see extract_lincs_expression.py / build_cell_features.py."""
import re, pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"
syn = pd.read_csv(D/"drugcomb_synergy_scores.csv", encoding="utf-8-sig", low_memory=False)
names = {str(x).casefold(): str(x) for x in pd.concat([syn.Drug1, syn.Drug2]).dropna().unique()}
sig = pd.read_csv(D/"raw"/"lincs_sig_info_trt_cp.csv.gz", dtype=str)
sig["drug"] = sig.pert_iname.str.casefold().map(names)
idx = sig.dropna(subset=["drug"])
idx.to_csv(D/"lincs_drug_signature_index.csv.gz", index=False)
print(f"LINCS: {idx.drug.nunique()} synergy drugs have {len(idx)} signatures")

norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
m = pd.read_csv(D/"raw"/"depmap_Model.csv", low_memory=False)
lookup = {}
for _, r in m.iterrows():
    for c in ("StrippedCellLineName", "CellLineName"):
        lookup.setdefault(norm(r[c]), r)
lincs_cells = {norm(c): c for c in sig.cell_id.unique()}
rows = []
for c in sorted(syn["Cell line"].dropna().astype(str).unique()):
    r = lookup.get(norm(c))
    rows.append({"cell_line": c, "depmap_model_id": r.ModelID if r is not None else "",
                 "depmap_name": r.CellLineName if r is not None else "",
                 "lineage": r.OncotreeLineage if r is not None else "",
                 "lincs_cell_id": lincs_cells.get(norm(c), "")})
cm = pd.DataFrame(rows); cm.to_csv(D/"cell_line_map.csv", index=False)
print(f"cell lines: {(cm.depmap_model_id!='').sum()}/{len(cm)} matched to DepMap; {(cm.lincs_cell_id!='').sum()} in LINCS")
