"""Clean data/drugcomb_synergy_scores.csv (original kept in raw/drugcomb_synergy_scores_original.csv.gz).
Steps: strip BOM; drop rows with missing drug / non-numeric score; clean drug-name text (whitespace, <U+200B>, escaped slashes,
mojibake); merge drug names that differ only by case/whitespace (most frequent spelling wins); merge cell-line aliases that
differ only by punctuation (A-375 -> A375); drop self-pairs, exact duplicate rows and |score| > --max-abs (default 100).
Also writes drugcomb_synergy_pair_means.csv (mean/std/n per canonical pair x cell line) and refinement_report.json."""
import argparse, json, re, gzip, shutil
import pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"
ap = argparse.ArgumentParser(); ap.add_argument("--max-abs", type=float, default=100.0); a = ap.parse_args()
src = D/"drugcomb_synergy_scores.csv"; orig = D/"raw"/"drugcomb_synergy_scores_original.csv.gz"
if not orig.exists():
    with open(src, "rb") as f, gzip.open(orig, "wb") as g: shutil.copyfileobj(f, g)
d = pd.read_csv(orig, encoding="utf-8-sig", low_memory=False)
rep = {"rows_in": len(d)}

d["y"] = pd.to_numeric(d["Synergy Score"], errors="coerce")
n0 = len(d); d = d.dropna(subset=["Drug1", "Drug2", "Cell line", "y"]); rep["dropped_missing_or_nonnumeric"] = n0 - len(d)

def clean(s):
    s = str(s).replace("<U+200B>", "").replace("\\/", "/").replace("Â±", "±")
    return re.sub(r"\s+", " ", s).strip()
for c in ("Drug1", "Drug2"): d[c] = d[c].map(clean)
d["Cell line"] = d["Cell line"].map(clean)

def merge_variants(series_list, key):
    s = pd.concat(series_list); canon = s.groupby(s.map(key)).agg(lambda x: x.value_counts().index[0])
    return lambda x: canon[key(x)]
f = merge_variants([d.Drug1, d.Drug2], lambda x: x.casefold())
rep["drug_names_before"] = int(pd.concat([d.Drug1, d.Drug2]).nunique())
d["Drug1"], d["Drug2"] = d.Drug1.map(f), d.Drug2.map(f)
rep["drug_names_after"] = int(pd.concat([d.Drug1, d.Drug2]).nunique())
alnum = lambda x: re.sub(r"[^A-Z0-9]", "", x.upper())
rep["cell_lines_before"] = int(d["Cell line"].nunique())
g = merge_variants([d["Cell line"]], alnum); d["Cell line"] = d["Cell line"].map(g)
rep["cell_lines_after"] = int(d["Cell line"].nunique())

n0 = len(d); d = d[d.Drug1.str.casefold() != d.Drug2.str.casefold()]; rep["dropped_self_pairs"] = n0 - len(d)
# canonical order so A+B and B+A are the same pair
sw = d.Drug1.str.casefold() > d.Drug2.str.casefold()
d.loc[sw, ["Drug1", "Drug2"]] = d.loc[sw, ["Drug2", "Drug1"]].values
n0 = len(d); d = d.drop_duplicates(["Drug1", "Drug2", "Cell line", "y"]); rep["dropped_exact_duplicates"] = n0 - len(d)
n0 = len(d); d = d[d.y.abs() <= a.max_abs]; rep["dropped_abs_gt_%g" % a.max_abs] = n0 - len(d)
rep["rows_out"] = len(d)

out = d[["Drug1", "Drug2", "Cell line"]].assign(**{"Synergy Score": d.y.round(4)})
out.to_csv(src, index=False)   # plain UTF-8, no BOM
pm = (d.groupby(["Drug1", "Drug2", "Cell line"]).y.agg(synergy_mean="mean", synergy_std="std", n_measurements="size").reset_index())
pm.round(4).to_csv(D/"drugcomb_synergy_pair_means.csv", index=False)
rep.update(unique_pairs_x_cell=len(pm), score_summary=out["Synergy Score"].describe().round(3).to_dict())
(D/"refinement_report.json").write_text(json.dumps(rep, indent=2)); print(json.dumps(rep, indent=2))
