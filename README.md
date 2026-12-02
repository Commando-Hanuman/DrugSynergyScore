# Drug Synergy & Safety Research Platform

A lightweight React + FastAPI research application for two-drug combination analysis.

## What is included

- Drug A + Drug B + cancer cell-line selection.
- Continuous synergy-score regression trained from the supplied `drug comb synergy score.csv`.
- Optional trimodal feature fusion:
  1. Chemical: Morgan/ECFP4 fingerprints generated from SMILES using RDKit.
  2. Gene expression: drug perturbation signatures.
  3. Cell-line context: numeric molecular features.
- Separate safety workflow:
  - Individual adverse-effect profiles from a curated drug-level file.
  - Shared/overlapping effects between the selected drugs.
  - Optional pair-level safety classifier, **only when a labelled pair-safety dataset is provided**.
- Explicit model/data readiness indicators. Missing modalities are never silently replaced with invented values.

## Important scientific limitation

The supplied primary dataset contains four columns: `Drug1`, `Drug2`, `Cell line`, and `Synergy Score`. It supports a baseline synergy regressor. It does **not** contain SMILES, gene-expression signatures, cell-line molecular features, or adverse-event labels. Therefore the supplied dataset alone cannot train a validated trimodal model or a combined-adverse-event model.

The application supports these additional inputs using the schemas below. Until supplied and trained, the UI marks those components as unavailable/not trained. It does not fabricate a side-effect risk percentage. Research output is not medical advice and does not establish that a drug combination is safe.

## Integrated data (MedDRA + gene list)
See `backend/data/README_DATA.md`. `GET /api/data-status` reports what is loaded. Side-effect profiles activate once a drug-name→PubChem-CID map is supplied.

## 1. Requirements

- Python 3.10+
- Node.js 18+
- (Optional, for fingerprints) RDKit. On some platforms, install with conda:
  `conda install -c conda-forge rdkit`
- XGBoost is optional; the trainer falls back to RandomForest.

## 2. Install and run locally

### Backend

```bash
cd backend
python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS/Linux:
source .venv/bin/activate
pip install -r requirements.txt
python train.py
uvicorn app.main:app --reload --host 0.0.0.0 --port 8000
```

Open http://localhost:8000/docs for the API.

### Frontend

In a second terminal:

```bash
cd frontend
npm install
npm run dev
```

Open the Vite URL (normally http://localhost:5173).

The frontend proxies `/api` to the FastAPI server.

## 3. Dataset files and schemas

### Supplied synergy dataset

`backend/data/drugcomb_synergy_scores.csv`

Expected columns:

| Column | Meaning |
|---|---|
| Drug1 | First drug name |
| Drug2 | Second drug name |
| Cell line | Cell-line identifier |
| Synergy Score | Continuous target value |

The trainer uses this as the target. It canonicalises pair ordering to reduce duplicate directionality. It creates a reproducible random train/test split and saves metrics. For rigorous research, additionally evaluate grouped splits by drug pair and by cell line to test generalisation.

### Chemical registry: `backend/data/drug_smiles.csv`

```csv
drug,smiles
Drug A,CCO
Drug B,CCN
```

Replace examples with validated canonical SMILES from a traceable chemical source. Example rows are deliberately not provided as biological facts.

### Drug perturbation expression: `backend/data/drug_gene_expression.csv`

Long format:

```csv
drug,gene,expression
Drug A,TP53,0.42
Drug A,EGFR,-0.15
Drug B,TP53,-0.10
```

Expression values must use a consistent preprocessing/normalisation pipeline and comparable signatures. The training script pivots the table by drug and combines the two drug vectors using mean, absolute difference and product.

### Cell-line molecular features: `backend/data/cell_line_features.csv`

```csv
cell_line,TP53_mutation,EGFR_expression,KRAS_mutation
A549,1,2.31,0
```

Use numeric columns only (binary mutation flags, scaled expression, or other numeric molecular features). Ensure all features are generated without target leakage.

### Individual adverse effects: `backend/data/drug_side_effects.csv`

```csv
drug,side_effect,source,frequency
Drug A,nausea,source-name,unknown
```

This supports profile display and overlap only. `frequency` is descriptive text; it is not interpreted as an individual probability.

### Pair-level safety labels: `backend/data/side_effect_pairs.csv`

```csv
drug1,drug2,cell_line,risk_label
Drug A,Drug B,A549,1
Drug C,Drug D,A549,0
```

`risk_label` must be a defensible binary endpoint defined by your study (for example, a curated combination adverse-event label). Do not label an unreported event as safe. The safety classifier is trained only when this file contains sufficient labelled examples from both classes.

## 4. Train models

```bash
cd backend
python train.py
```

- Always trains a baseline synergy model using drug-pair identities and cell-line labels.
- If all three modality files are populated and RDKit is installed, trains an optional trimodal fusion model.
- If `side_effect_pairs.csv` contains adequate labelled examples, trains a separate safety classifier.
- Writes metrics and readiness information to `backend/models/model_metadata.json`.

The current dataset does not include a validated safety endpoint or the three modality sources, so the initial training run will report those models as not trained.

## 5. Deployment

### Render (single web service)

This repository includes `render.yaml`. Create a Render Blueprint from the repository. The service builds the React frontend and serves its static assets through FastAPI.

Manual alternative:
1. Push this folder to GitHub.
2. Create a Render Web Service using the root directory.
3. Build command: `bash build.sh`
4. Start command: `cd backend && uvicorn app.main:app --host 0.0.0.0 --port $PORT`
5. Set `PYTHON_VERSION` to `3.11.9` if required.

### Docker

```bash
docker build -t drug-synergy-platform .
docker run -p 8000:8000 drug-synergy-platform
```

Open http://localhost:8000.

## 6. Evaluation and responsible use

The trainer reports MSE, RMSE, R², Pearson and Spearman correlation. Use grouped cross-validation and an external holdout for a research-grade report. For safety classification, report AUROC, AUPRC, precision, recall, F1 and calibration; inspect class imbalance and label provenance.

A synergy score is dataset/assay-specific; it is not a universal clinical efficacy score. A low predicted risk is not evidence of safety. Do not use this platform to choose treatment or make patient-care decisions.
