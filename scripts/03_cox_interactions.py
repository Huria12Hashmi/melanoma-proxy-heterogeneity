#!/usr/bin/env python3
"""
03_cox_interactions.py
Age-adjusted Cox models with gene × genomic-subtype interaction.
Primary scale = log2(x+1). Also reports raw-scale results for sensitivity.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from lifelines import CoxPHFitter
from statsmodels.stats.multitest import multipletests

PROC = Path("data/processed")
RESULTS = Path("results/tables")
RESULTS.mkdir(parents=True, exist_ok=True)

GENES = ["CD274", "B2M", "HLA-A", "HLA-B", "TAP1", "PDCD1", "CD8A", "JAK1", "JAK2"]

def run_cox(df, gene_col, group_col="GroupNum", age_col="Age"):
    cols = ["OS_Months", "Event", gene_col, group_col, age_col]
    model_df = df[cols].dropna().copy()
    model_df = model_df[model_df["OS_Months"] > 0]
    model_df["interaction"] = model_df[gene_col] * model_df[group_col]

    cph = CoxPHFitter()
    cph.fit(model_df, duration_col="OS_Months", event_col="Event")
    return cph

def main():
    df = pd.read_csv(PROC / "merged_all.csv", index_col=0)
    df = df[df["GroupNum"].isin([0, 1])].copy()
    print(f"Analysis n = {len(df)}")

    rows = []
    for gene in GENES:
        raw_col = f"{gene}_expression"
        if raw_col not in df.columns:
            # try alternative naming
            raw_col = gene
            if raw_col not in df.columns:
                print(f"Skipping {gene} – not found")
                continue

        log_col = f"{gene}_log2"
        df[log_col] = np.log2(df[raw_col].clip(lower=0) + 1)

        try:
            cph_log = run_cox(df, log_col)
            inter_p = cph_log.summary.loc["interaction", "p"]
            inter_hr = np.exp(cph_log.summary.loc["interaction", "coef"])
            hr_low = np.exp(cph_log.summary.loc["interaction", "coef lower 95%"])
            hr_high = np.exp(cph_log.summary.loc["interaction", "coef upper 95%"])
        except Exception as e:
            print(f"Error for {gene} (log2): {e}")
            inter_p = inter_hr = hr_low = hr_high = np.nan

        rows.append({
            "gene": gene, "scale": "log2",
            "interaction_HR": inter_hr, "HR_low": hr_low, "HR_high": hr_high, "p": inter_p
        })

        try:
            cph_raw = run_cox(df, raw_col)
            inter_p_r = cph_raw.summary.loc["interaction", "p"]
            inter_hr_r = np.exp(cph_raw.summary.loc["interaction", "coef"])
        except Exception:
            inter_p_r = inter_hr_r = np.nan

        rows.append({
            "gene": gene, "scale": "raw",
            "interaction_HR": inter_hr_r, "HR_low": np.nan, "HR_high": np.nan, "p": inter_p_r
        })

    res = pd.DataFrame(rows)
    log_mask = res["scale"] == "log2"
    pvals = res.loc[log_mask, "p"].values
    _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
    res.loc[log_mask, "q"] = qvals

    res.to_csv(RESULTS / "cox_interactions.csv", index=False)
    print(res[res["scale"] == "log2"][["gene", "interaction_HR", "p", "q"]].to_string(index=False))
    print("\nSaved → results/tables/cox_interactions.csv")

if __name__ == "__main__":
    main()
