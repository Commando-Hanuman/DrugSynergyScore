# Data folder

Primary: `drugcomb_synergy_scores.csv` - **refined** by `scripts/refine_drugcomb.py` (original: `raw/drugcomb_synergy_scores_original.csv.gz`; report: `refinement_report.json`).
Refinement: 498,865 -> 497,905 rows; dropped 11 missing/`#VALUE!`, 382 self-pairs, 222 exact duplicates, 345 with |score| > 100 (artefacts up to +/-865,000); drug names 6,244 -> 5,350 after fixing whitespace/escapes/case variants; A-375 merged into A375; pairs stored in canonical order, no BOM. Replicate rows are kept; `drugcomb_synergy_pair_means.csv` has mean/std/n per pair x cell line.
The score equals the mean of ZIP, Bliss, Loewe and HSA in `drugcomb_scored_metrics.csv` (unrefined reference file; row order matches the ORIGINAL file only).

## Status of the template files
| Template target | Status | How |
|---|---|---|
| `drug_side_effects.csv` | **DONE** - 1,277 SIDER drugs, 568 match synergy-dataset names | `scripts/build_side_effects.py --sider-names data/raw/sider_drug_names.tsv` (25 ambiguous names skipped, see `sider_ambiguous_names.csv`; `--ambiguous union` merges them). Frequency column empty (needs `meddra_freq.tsv`). |
| `drug_gene_expression.csv` | **SKIPPED (optional now)** - needs the LINCS Level 5 `.gctx` (not supplied) | `lincs_drug_signature_index.csv.gz` already lists 44,603 signatures for 1,049 synergy drugs. Run `scripts/extract_lincs_expression.py --gctx ...` (untested against the real file). |
| `cell_line_features.csv` | **DONE (partial)** - EGFR + TP53 *expression* (DepMap, 2,000-sample extract) for 69 of 122 cell lines | 26 names have no DepMap match (fix in `cell_line_map.csv`); 27 matched lines are absent from the supplied expression parts. **No TP53_mutation yet**: needs `OmicsSomaticMutations.csv`; re-run `scripts/build_cell_features.py --expression <parts> --mutations <file>`. |
| `drug_smiles.csv` | **DONE (partial)** - 830 drugs from LINCS `pert_info`; 59,929 of 497,905 synergy rows have SMILES for both drugs | 217 drugs whose LINCS entries disagree on SMILES are left out and listed in `drug_smiles_conflicts.csv` for review. |
| `side_effect_pairs.csv` | skipped (optional) | |

Fusion model: trains on Morgan fingerprints + cell-line features (+ expression only if `drug_gene_expression.csv` exists); needs `drug_smiles.csv` and `cell_line_features.csv`. The modalities used are recorded in `models/model_metadata.json`.

## Other files
`gene_vocabulary.csv` (11,704 genes; `lincs_landmark`=1 for 949 L1000 landmark genes, used as the expression feature space), `side_effects_by_cid.csv.gz`, `raw/*` (source copies; `lincs_sig_info_trt_cp.csv.gz` is sig_info filtered to compound signatures).
Unreported side effects must never be labelled "safe".
