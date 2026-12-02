"""Build data/gene_vocabulary.csv from raw/gene_list_terms.txt.gz and (optional) raw/lincs_gene_info.txt.gz.
Columns: GeneSym, GeneID, lincs_landmark (1 = one of the 978 directly measured L1000 genes), lincs_inferred.
Vocabulary only - no expression values. features.py uses landmark genes when flagged."""
import pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"
g = pd.read_csv(D/"raw"/"gene_list_terms.txt.gz", sep="\t", dtype=str)[["GeneSym", "GeneID"]].dropna().drop_duplicates("GeneSym")
li = D/"raw"/"lincs_gene_info.txt.gz"
if li.exists():
    l = pd.read_csv(li, sep="\t", dtype=str)
    g["lincs_landmark"] = g.GeneSym.isin(l[l.pr_is_lm == "1"].pr_gene_symbol).astype(int)
    g["lincs_inferred"] = g.GeneSym.isin(l.pr_gene_symbol).astype(int)
g = g.sort_values("GeneSym", key=lambda s: s.str.casefold())
g.to_csv(D/"gene_vocabulary.csv", index=False)
print(f"wrote {len(g)} genes; landmark={int(g.get('lincs_landmark', pd.Series(dtype=int)).sum())}")
