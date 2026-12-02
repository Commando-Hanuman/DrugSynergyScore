import re
import numpy as np
import pandas as pd


def is_unwanted_drug(val):
    if pd.isna(val):
        return True
    s = str(val).strip()
    if not s or s.lower() in {"nan", "none", "null", "na", "n/a", "#value!", "#ref!", "#n/a"}:
        return True
    # Molecular formula like C10H10O4
    if re.fullmatch(r"(?:C\d+)(?:H\d+)?(?:[A-Z][a-z]?\d*)*", s):
        return True
    if re.search(r"\bC\d{1,3}H\d{1,4}(?:[NOFPSClBrI]\d*)*\b", s):
        return True
    # Systematic / IUPAC chemical names with numbered locants or stereochemistry prefixes
    if re.match(r"^(?:\(\d+[RSrsalpha-zA-Z,+-]*\)[\s-]*|\d+(?:,\d+)*-[A-Za-z0-9\(\)\[\]-]+)", s):
        return True
    # Structure / SMILES / notation artifacts
    if re.search(r"~\{|\\\\|\s+/\s+|/[A-Za-z0-9]+/", s):
        return True
    # Overly long chemical names
    if len(s) > 35:
        return True
    return False


def clean_text(val):
    if pd.isna(val):
        return np.nan
    s = str(val).replace("\\/", "/")
    s = re.sub(r"<U\+[0-9A-Fa-f]+>|\u200b", "", s).strip()
    return s if s else np.nan


def main(input_path="drug_pairs.csv", output_path="drug_pairs_clean.csv"):
    df = pd.read_csv(input_path, low_memory=False)

    df["Drug1_clean"] = df["Drug1"].apply(clean_text)
    df["Drug2_clean"] = df["Drug2"].apply(clean_text)
    df["Cell_clean"] = df["Cell line"].apply(clean_text)
    df["Score_clean"] = pd.to_numeric(df["Synergy Score"], errors="coerce")

    valid = (
        df["Drug1_clean"].notna()
        & df["Drug2_clean"].notna()
        & df["Cell_clean"].notna()
        & df["Score_clean"].notna()
        & np.isfinite(df["Score_clean"])
        & (~df["Drug1_clean"].apply(is_unwanted_drug))
        & (~df["Drug2_clean"].apply(is_unwanted_drug))
    )

    clean_df = pd.DataFrame({
        "Drug1": df.loc[valid, "Drug1_clean"],
        "Drug2": df.loc[valid, "Drug2_clean"],
        "Cell line": df.loc[valid, "Cell_clean"],
        "Synergy Score": df.loc[valid, "Score_clean"].round(6),
    }).drop_duplicates().reset_index(drop=True)

    clean_df.to_csv(output_path, index=False)
    print(f"Saved {output_path} with {len(clean_df):,} rows.")


if __name__ == "__main__":
    main()