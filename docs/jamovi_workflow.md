# Jamovi Workflow – Evidence of Practical Skills

This document records the interactive analysis performed in **jamovi** (cloud.jamovi.org). It demonstrates competence with the software beyond pure Python scripting and can be attached to scholarship applications or supervisor reports.

## Skills demonstrated

### 1. Data import & cleaning
- Uploaded the merged CSV (`merged_all.csv`)
- Created filters to retain only classifiable samples (`GroupNum >= 0`)
- Handled missing values and zero survival times

### 2. Computed variables (nested IF)
- `GroupNum` – LOW_CSD = 0, HIGH_CSD = 1, excluded = –1  
- `Event` – convert OS_Status text into binary 0/1  
- `B2M_scaled` – expression / 10 000 for readable hazard ratios  
- `TMB_High`, `Hot`, `ColdHighTMB` for subgroup analyses

### 3. Survival analysis (Survival / ClinicoPath module)
- Installed the Survival module from the jamovi library  
- Multivariable Cox regression  
- Time = OS_Months, Event = Event (level 1)  
- Predictors: gene expression (continuous), Group (categorical), Age  
- Interaction term: Group ✻ gene  
- Output options: decimal places, natural-language summary, model metrics

### 4. Diagnostics & reporting
- Checked proportional-hazards assumption  
- Interpreted hazard ratios, confidence intervals and p-values  
- Compared raw-scale vs log-scale results  
- Applied Benjamini–Hochberg correction after exporting results

## Recommended evidence for portfolio

Place screenshots of the following in `docs/screenshots/`:

1. Filters panel with the working formula  
2. Compute-variable dialogs  
3. Cox Regression settings panel showing the interaction term  
4. Final results table (HR, 95 % CI, p, q)

## Note

The final published numbers were also reproduced in pure Python (`scripts/03_cox_interactions.py`) for full reproducibility. The jamovi session served as the interactive exploration and learning pathway.
