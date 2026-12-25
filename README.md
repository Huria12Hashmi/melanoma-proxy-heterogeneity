# Discordance Between Sun-Damage Proxies and Cellular Heterogeneity of Immune Genes in Melanoma

Independent undergraduate project. Quantifies limited agreement between genomic and anatomic proxies for chronic sun damage in TCGA melanoma (κ=0.197). Shows that apparent immune-gene × subtype interactions are sensitive to expression scale and do not survive correction. Single-cell pilot (Tirosh) illustrates inter-patient variation in MHC-I genes. No biomarker claimed. Fully reproducible.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![Status](https://img.shields.io/badge/status-complete-success.svg)]()

---

## Abstract

Two commonly used proxies for “chronic sun damage” in TCGA cutaneous melanoma (genomic subtype vs anatomic site) agree only slightly (Cohen’s κ = 0.197). Apparent immune-gene × subtype survival interactions are fragile to expression scale and do not survive multiple-testing correction. A single-cell RNA-seq pilot (Tirosh et al., GSE72056) shows that MHC-I genes vary strongly between patients while three ligand–receptor pairs pass specificity controls. No biomarker is claimed. The work is framed as a methodological and heterogeneity study.

---

## Key Results at a Glance

| Finding | Result | Strength |
|---------|--------|----------|
| Proxy agreement | 58.8 % raw · κ = 0.197 (95 % CI 0.087–0.304) | **Robust** |
| Gene × subtype interactions (9 genes) | Nominal B2M p=.043, JAK2 p=.028 → both q=.188 | Fragile |
| Scale sensitivity | Signals disappear on log₂(x+1) | Demonstrated |
| Extra covariates (purity, stage, sex…) | No change | Confirmed |
| Genomic proxy vs TMB | Tracks mutation burden (p=.00012) | Exploratory |
| Site proxy vs TMB | Does **not** track (p=.53) | Exploratory |
| External check (DFCI 2019) | Underpowered · inconclusive | — |
| Single-cell MHC-I variation | η² ≈ 0.61–0.75 between tumours | Pilot |
| Ligand–receptor candidates | MIF→CD74, CD58→CD2, ICAM1→ITGAL pass controls | Pilot |

---

## Repository Structure

```
melanoma-proxy-heterogeneity/
├── README.md
├── LICENSE
├── requirements.txt
├── CITATION.cff
├── data/
│   ├── processed/merged_all.csv          ← analysis-ready table
│   └── raw/                              ← place original cBioPortal downloads
├── scripts/
│   ├── 01_build_dataset.py
│   ├── 02_proxy_concordance.py
│   ├── 03_cox_interactions.py
│   └── 03_figures.py                     ← figure generation
├── notebooks/
│   ├── tirosh_heterogeneity_analysis.ipynb
│   └── tirosh_heterogeneity_analysis_executed.ipynb
├── results/
│   ├── figures/                          ← all publication figures
│   └── tables/results.json
├── paper/
│   └── melanoma_bulk_to_singlecell_paper.docx
└── docs/
    └── jamovi_workflow.md                ← evidence of jamovi skills
```

---

## Figures

| Figure | Description |
|--------|-------------|
| ![Proxy agreement](results/figures/proxy_agreement.png) | Concordance between genomic and site proxies |
| ![Scale sensitivity](results/figures/scale_sensitivity.png) | Raw vs log₂ interaction p-values |
| ![TMB by proxy](results/figures/tmb_by_proxy.png) | Mutation burden stratified by each proxy |
| ![KM curves](results/figures/km_exploratory.png) | Exploratory Kaplan–Meier curves |
| ![scRNA dotplot](results/figures/sc_dotplot.png) | Nine immune genes by cell type |
| ![Composition](results/figures/sc_composition.png) | Cell-type composition per tumour |
| ![B2M by tumour](results/figures/sc_B2M_by_tumour.png) | Malignant-cell B2M variation across tumours |
| ![MITF–AXL](results/figures/sc_MITF_AXL.png) | Intra-tumour MITF vs AXL states |

---

## How to Reproduce

```bash
git clone https://github.com/<your-username>/melanoma-proxy-heterogeneity.git
cd melanoma-proxy-heterogeneity

python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# Bulk pipeline (data already processed)
python scripts/02_proxy_concordance.py
python scripts/03_cox_interactions.py
python scripts/03_figures.py

# Single-cell
# Open notebooks/tirosh_heterogeneity_analysis.ipynb in Colab or Jupyter
```

---

## Methods Summary

**Bulk (TCGA SKCM PanCancer Atlas, n=448)**  
- Proxies: BRAF-mutant vs NRAS/NF1-mutant; anatomic site (extremities/head-neck vs trunk)  
- Nine pre-specified immune genes  
- Age-adjusted Cox models with gene × group interaction  
- Primary scale: log₂(x+1); Benjamini–Hochberg correction  
- Covariates: purity (ABSOLUTE), stage, sample type, sex, radiation  

**Single-cell pilot (Tirosh GSE72056, 4 645 cells)**  
- Cell-type expression of the same nine genes  
- Between-tumour variance (η²) in malignant cells  
- Within-tumour MITF–AXL states  
- Ligand–receptor specificity controls (permutation)

**Interactive analysis**  
All Cox models and variable construction were first performed in **jamovi** (see `docs/jamovi_workflow.md`).

---

## Jamovi Skills Evidence

The project includes a documented jamovi workflow demonstrating:

- Custom filters and nested `IF` computed variables  
- Multivariable Cox regression with interaction terms  
- Survival module installation and configuration  
- Model diagnostics and decimal-precision control  

This serves as tangible evidence of practical bioinformatics software competence for scholarship or supervisor review.

---

## Citation

```
Horiya. (2025). Discordance between sun-damage proxies and cellular 
heterogeneity of immune genes in melanoma (Version 1.0) 
[Computational research project]. https://github.com/<Huria12Hashmi/melanoma-proxy-heterogeneity
```

---

## License

MIT License – see [LICENSE](LICENSE).

---

## Contact

- **Student:** Huriya  
- **Institution:** [Your University, Interior Sindh, Pakistan]  
- **Supervisor:** [Name]  
- **Date:** December 2025
