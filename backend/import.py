import re
import unicodedata
import pandas as pd
from pathlib import Path

# Automatically finds backend/data whether run from backend/ or backend/scripts/
BASE_DIR = Path(__file__).resolve().parent
D = BASE_DIR / "data" if (BASE_DIR / "data").exists() else BASE_DIR.parent / "data"

def normalize_name(name: str) -> str:
    if not isinstance(name, str):
        return ""
    s = unicodedata.normalize("NFKC", name).replace("\u2212", "-").replace("\u2013", "-").strip()
    s = re.sub(r"^\([+\-RS/\u00b1]+\)-?\s*", "", s, flags=re.IGNORECASE)
    return s.strip()

def is_unwanted_entry(name: str) -> bool:
    if not name or len(name) < 2:
        return True
    if re.fullmatch(r"[\d\-]+", name):
        return True
    if re.fullmatch(r"([A-Z][a-z]?\d*){2,}", name) and any(c.isdigit() for c in name):
        return True
    return False

def pubchem_cid(stitch):
    m = re.fullmatch(r"CID[01](\d{8})", str(stitch))
    return int(m.group(1)) if m else None

def main():
    syn = pd.read_csv(D / "drugcomb_synergy_scores.csv", encoding="utf-8-sig", low_memory=False)
    valid_drugs = set(syn["Drug1"].dropna().astype(str)) | set(syn["Drug2"].dropna().astype(str))

    clean_valid_drugs = {d for d in valid_drugs if not is_unwanted_entry(d)}
    norm_to_exact = {}
    for d in clean_valid_drugs:
        norm_to_exact.setdefault(normalize_name(d).casefold(), set()).add(d)

    se_path = D / "drug_side_effects.csv"
    frames = []
    if se_path.exists():
        existing = pd.read_csv(se_path, dtype=str).fillna("")
        frames.append(existing)

    sider_names_path = D / "raw" / "sider_drug_names.tsv"
    by_cid_path = D / "side_effects_by_cid.csv.gz"
    if sider_names_path.exists() and by_cid_path.exists():
        n = pd.read_csv(sider_names_path, sep="\t", header=None, names=["stitch", "sider_name"], dtype=str)
        n["cid"] = n["stitch"].map(pubchem_cid)
        n = n.dropna(subset=["cid"]).copy()
        n["cid"] = n["cid"].astype(int)
        n["norm"] = n["sider_name"].map(lambda x: normalize_name(x).casefold())

        matched_rows = []
        for _, row in n.iterrows():
            if row["norm"] in norm_to_exact:
                for exact_drug in norm_to_exact[row["norm"]]:
                    matched_rows.append({"drug": exact_drug, "cid": row["cid"]})

        if matched_rows:
            map_df = pd.DataFrame(matched_rows).drop_duplicates()
            cid_se = pd.read_csv(by_cid_path)
            joined = map_df.merge(cid_se, on="cid")
            recovered = pd.DataFrame({
                "drug": joined["drug"],
                "side_effect": joined["side_effect"],
                "source": "SIDER/MedDRA PT",
                "frequency": ""
            })
            frames.append(recovered)

    if not frames:
        print("No side effect data found to process.")
        return

    df = pd.concat(frames, ignore_index=True).fillna("")
    df["drug"] = df["drug"].str.strip()
    df["side_effect"] = df["side_effect"].str.strip()

    df = df[~df["drug"].map(is_unwanted_entry)]
    df = df[df["drug"].isin(clean_valid_drugs)]
    df = df[df["side_effect"] != ""]

    df["_dedup_key"] = df["drug"].str.casefold() + "||" + df["side_effect"].str.casefold()
    df = df.drop_duplicates(subset=["_dedup_key"]).drop(columns=["_dedup_key"])
    df = df.sort_values(["drug", "side_effect"]).reset_index(drop=True)

    df.to_csv(se_path, index=False)
    print(f"Done! Saved {len(df)} clean, deduplicated rows covering {df['drug'].nunique()} drugs.")

if __name__ == "__main__":
    main()
