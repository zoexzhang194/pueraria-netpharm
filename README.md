# Pueraria_NetPharm

> **Open-source ML pipeline for *Pueraria lobata* isoflavone bioactivity prediction**
> Solo PhD application portfolio · 2027 Fall · Zhang Xin (Zoex)

[![Python](https://img.shields.io/badge/Python-3.13-blue.svg)](https://www.python.org)
[![RDKit](https://img.shields.io/badge/RDKit-2026.03-green.svg)](https://www.rdkit.org)
[![scikit-learn](https://img.shields.io/badge/scikit--learn-1.x-orange.svg)](https://scikit-learn.org)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## TL;DR

A single-author, end-to-end machine-learning pipeline that predicts the bioactivity of *Pueraria lobata* (kudzu) isoflavones from molecular structure, motivated by ten years of cervical-spondylosis self-observation that wild-collected and market-grade kudzu powders differ ~10× in clinical effect despite similar total-isoflavone HPLC content.

| Stage | Dataset | Best Model | Performance |
|---|---|---|---|
| **v0.5** Single-target SAR | 91 isoflavones (ChEMBL) | RF + Morgan FP | CV AUC **0.941** · Test AUC **0.833** |
| **v0.6.1** Multi-target SAR | 1,700–2,900 compounds × 5 targets | RF + Morgan FP | CV AUC **0.91–0.95** across all targets |

---

## Why this project

I am a 38-year-old product-management lead at Tencent (16 years), an IFA-certified aromatherapist, and a TCM acupuncture trainee at Guangzhou University of Chinese Medicine. After ten years of personal experimentation with wild-collected vs. market-grade *Pueraria lobata* powders for severe cervical spondylosis, I observed an order-of-magnitude difference in symptomatic relief that current quality standards (total-isoflavone content) cannot explain.

**Core hypothesis:** The clinically relevant difference lives in *chemotype composition* — particularly Equol-type metabolites — rather than total content. This project tests that hypothesis computationally as a foundation for wet-lab validation during my PhD.

---

## Pipeline overview

```
ChEMBL similarity (60% threshold)
       ↓ 6 isoflavone seeds → 131 candidate compounds
RDKit feature engineering
       ↓ Morgan FP (1024-bit, r=2) | MACCS keys (166-bit) | 10D physchem descriptors
4-classifier benchmark
       ↓ RandomForest | GradientBoosting | SVM | LogisticRegression
80/20 split + 5-fold stratified CV
       ↓
Best: Morgan FP + RF → CV AUC 0.941, Test AUC 0.833
```

For v0.6.1, the pipeline is run independently per target (ERα · ERβ · PI3K · AKT1 · MMP-9 — chosen for relevance to cervical-disc degeneration and isoflavone classical pathways), yielding five publication-ready single-target SAR models.

---

## Key findings

1. **Equol derivatives dominate top activity.** The five highest-pIC50 compounds (8.5–8.8) in the v0.5 dataset are all Equol-type metabolites — consistent with recent gut-microbiome literature showing that Equol-producer status drives isoflavone clinical efficacy.
2. **Non-linear models meaningfully beat linear baselines.** RandomForest Test AUC (0.833) exceeds LogisticRegression baseline (0.718) by 0.115 — confirming non-linear structure-activity patterns.
3. **Mixed-target IC50 is a confounder.** v0.6 revealed that v0.5's "mixed bioactivity" cannot be re-attributed to specific targets without separate per-target curation — a methodological lesson incorporated into v0.6.1.
4. **All five target-native models reach publication-grade performance.** ERα CV AUC = 0.948 is the strongest, comparable to recent *J. Chem. Inf. Model.* publications on the same target.

---

## Repository structure

```
nps_phd_portfolio/
├── code/                                     # Python source (3 versioned pipelines)
│   ├── pueraria_v0_3_demo.py                 # Initial PubChem baseline (6 compounds)
│   ├── pueraria_v0_4_chembl.py               # ChEMBL N=10 + 3-model benchmark
│   ├── pueraria_v0_5_paperdataset.py         # ★ Paper-grade N=91 + 12 combinations
│   ├── pueraria_v0_6_fast.py                 # v0.5 pool × 5-target reverse-query
│   └── pueraria_v0_6_1_target_native.py      # ★ Per-target independent SAR (best)
├── data/                                     # Curated datasets (CSV)
│   ├── v0_5_active_compounds.csv             # 91 compounds with median pIC50
│   └── v0_6_1_{ER-α/ER-β/PI3K/AKT1/MMP9}_dataset.csv  # 5 target-native datasets
├── figures/                                  # Publication-ready figures
│   ├── fig5–8 v0.5: heatmap, hist, PCA, feature importance
│   └── fig9–12 v0.6.1: target heatmap, per-target AUC, dataset summary
├── results/                                  # Evaluation JSON + CSV
├── docs/                                     # Markdown result tables
├── notebooks/                                # (reserved for Jupyter exploration)
└── PUSH_TO_GITHUB.sh                         # One-click deploy script
```

---

## How to reproduce

### Setup

```bash
# Clone
git clone https://github.com/zoexzhang194/pueraria-netpharm.git
cd pueraria-netpharm

# Python 3.10+ recommended
pip install rdkit scikit-learn pandas numpy matplotlib seaborn requests
```

### Run the pipelines (each is self-contained)

```bash
# v0.5 — single-target paper-grade SAR (~5 min, 1300 ChEMBL API calls)
python code/pueraria_v0_5_paperdataset.py

# v0.6.1 — multi-target target-native SAR (~3 min, 5 target reverse-queries)
python code/pueraria_v0_6_1_target_native.py
```

Outputs land in `data/`, `figures/`, `results/`, and `docs/`.

---

## Methodology details (for reviewers)

| Aspect | Choice | Rationale |
|---|---|---|
| Similarity threshold | 60% (lowered from 70%) | 70% gave N=10 → CV AUC=1.0 (overfit). 60% restores honesty. |
| MW filter | 220–500 Da | Lipinski-style druglike range |
| pIC50 high-activity threshold | ≥ 6.0 | Standard ChEMBL bioactivity cutoff |
| CV strategy | 5-fold StratifiedKFold + 80/20 holdout | Both CV and held-out test reported |
| Feature comparison | Morgan FP / MACCS keys / 10D descriptors | Three orthogonal representations |
| Model comparison | RF / GB / SVM / LogReg | Tree-based, ensemble, kernel, linear baseline |
| Random seed | 42 | Reproducibility |

---

## Honest limitations

- **No wet-lab validation yet.** Computational predictions only; HEK293 / HepG2 confirmation deferred to PhD-stage with mentor lab resources.
- **No GNN baseline yet.** Planned for v0.7 (PyTorch Geometric).
- **No scaffold-aware split yet.** Planned for v0.7 (Murcko scaffold split per Sheridan 2013).
- **No PBPK integration yet.** Planned for PhD-stage using GastroPlus or open-source equivalent.
- **F1 scores are modest** (best 0.444) because of class imbalance (33% high-activity); AUC is the more reliable metric here.

---

## Roadmap

- **v0.5** ✅ Single-target paper-grade SAR (May 2026)
- **v0.6.1** ✅ Multi-target target-native SAR (May 2026)
- **v0.7** GNN baseline + scaffold split + SHAP local explanations
- **v0.8** Network pharmacology overlay (KEGG / STRING / STITCH)
- **v0.9** Wet-lab cross-validation (PhD year 1, with mentor lab)
- **v1.0** PBPK + clinical pharmacokinetic integration (PhD year 2–3)
- **v2.0** FDA NDI standardization framework + Indonesian BPOM cross-mapping (post-PhD)

---

## About the author

Zhang Xin (Zoex) — 张馨

- BSc Computer Science, University of Central Lancashire (UCL), UK
- MSc Project Management, University of Manchester, UK
- Director of Product Operations & Post-Investment, Tencent IEG (2017–present), portfolio of 150+ companies
- IFA-certified Aromatherapist (2022–2025)
- TCM Acupuncture trainee, Guangzhou University of Chinese Medicine (2024–present)
- Field essential-oil collection across four continents (Madagascar, Indonesia/Malaysia/Thailand, Hawaii, China — 5 provinces; 50+ GC-MS reports)
- Living/working knowledge of Indonesian Jamu botanical traditions (4–5 years residence)

📧 Zoexzhang194@gmail.com  ·  📍 Shenzhen, China

---

## Citation

If you find this useful, please cite as:

```bibtex
@misc{zhang2026pueraria,
  author = {Zhang, Xin},
  title  = {Pueraria_NetPharm: Open-Source ML Pipeline for Pueraria Isoflavone Bioactivity Prediction},
  year   = {2026},
  url    = {https://github.com/zoexzhang194/pueraria-netpharm},
  note   = {PhD application portfolio v0.6.1}
}
```

---

## License

MIT — see [LICENSE](LICENSE).
