"""Integrate MedDRA/SIDER side effects (meddra_all_se.tsv.gz).

Step 1 (always): normalise to PubChem CID + MedDRA Preferred Terms
         -> data/side_effects_by_cid.csv.gz   (cid, side_effect, meddra_id)
Step 2 (needs a name map): join to the drug names used in the synergy file
         -> data/drug_side_effects.csv        (drug, side_effect, source, frequency)

The raw file is keyed by STITCH CIDs, NOT drug names, so a name->CID map is
required. Provide either:
  --map data/drug_cid_map.csv      columns: drug,pubchem_cid
  --sider-names drug_names.tsv     SIDER's file (STITCH_id <tab> name)
Unmapped drugs are reported and left out; nothing is guessed."""
import argparse, re
import pandas as pd
from pathlib import Path
D = Path(__file__).resolve().parents[1] / "data"

def pubchem_cid(stitch):
    # CID1xxxxxxxx = flat compound, CID0xxxxxxxx = stereo-specific; both -> PubChem CID
    m = re.fullmatch(r"CID[01](\d{8})", str(stitch))
    return int(m.group(1)) if m else None

def step1():
    cols = ["stitch_flat", "stitch_stereo", "umls_label", "meddra_type", "umls_meddra", "side_effect"]
    df = pd.read_csv(D/"raw"/"meddra_all_se.tsv.gz", sep="\t", header=None, names=cols, dtype=str)
    df = df[df.meddra_type == "PT"].copy()          # preferred terms only (drops LLT synonyms)
    df["cid"] = df.stitch_flat.map(pubchem_cid)
    out = (df.dropna(subset=["cid"]).astype({"cid": int})
             .rename(columns={"umls_meddra": "meddra_id"})
             [["cid", "side_effect", "meddra_id"]].drop_duplicates())
    out.to_csv(D/"side_effects_by_cid.csv.gz", index=False)
    print(f"step1: {out.cid.nunique()} compounds, {out.side_effect.nunique()} PT terms, {len(out)} rows")
    return out

def step2(out, map_path, sider_names, ambiguous="skip"):
    if sider_names:
        n = pd.read_csv(sider_names, sep="\t", header=None, names=["stitch", "drug"], dtype=str)
        m = pd.DataFrame({"drug": n.drug, "pubchem_cid": n.stitch.map(pubchem_cid)}).dropna()
        # SIDER names are one-word and not unique (salts/esters share a name). 'skip' drops those names.
        k = m.drug.str.casefold(); multi = m.groupby(k).pubchem_cid.transform("nunique") > 1
        if ambiguous == "skip":
            m[multi].drop_duplicates("drug").drug.to_csv(D/"sider_ambiguous_names.csv", index=False)
            m = m[~multi]
    elif map_path:
        m = pd.read_csv(map_path, dtype={"pubchem_cid": "Int64"}).dropna()
    else:
        print("step2 skipped: no --map / --sider-names given (see docstring)."); return
    m["pubchem_cid"] = m.pubchem_cid.astype(int)
    j = m.merge(out, left_on="pubchem_cid", right_on="cid")
    res = pd.DataFrame({"drug": j.drug, "side_effect": j.side_effect,
                        "source": "SIDER/MedDRA PT", "frequency": ""}).drop_duplicates()
    res.to_csv(D/"drug_side_effects.csv", index=False)
    syn = pd.read_csv(D/"drugcomb_synergy_scores.csv", encoding="utf-8-sig", low_memory=False)
    names = set(syn.Drug1.dropna().astype(str)) | set(syn.Drug2.dropna().astype(str))
    cov = {x.casefold() for x in names} & {x.casefold() for x in res.drug}
    print(f"step2: {res.drug.nunique()} drugs with profiles; {len(cov)} match synergy-dataset drug names")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--map"); ap.add_argument("--sider-names"); ap.add_argument("--ambiguous", choices=["skip","union"], default="skip")
    a = ap.parse_args()
    step2(step1(), a.map, a.sider_names, a.ambiguous)
