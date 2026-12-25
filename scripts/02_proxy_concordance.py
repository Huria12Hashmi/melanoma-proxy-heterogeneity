#!/usr/bin/env python3
"""
02_proxy_concordance.py
Compute agreement between genomic subtype proxy and anatomic-site proxy.
Reproduces the headline kappa = 0.197 result.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from sklearn.metrics import cohen_kappa_score

PROC = Path("data/processed")
RESULTS = Path("results/tables")
RESULTS.mkdir(parents=True, exist_ok=True)

def main():
    df = pd.read_csv(PROC / "merged_all.csv", index_col=0)

    # Keep samples that have both proxies defined
    both = df[
        df["Group"].isin(["LOW_CSD", "HIGH_CSD"]) &
        df["SiteGroup"].isin(["LOW_SITE", "HIGH_SITE"])
    ].copy()

    print(f"Samples with both proxies: {len(both)}")

    ct = pd.crosstab(both["Group"], both["SiteGroup"])
    print("\nCross-tabulation:")
    print(ct)

    g = both["Group"].map({"LOW_CSD": 0, "HIGH_CSD": 1})
    s = both["SiteGroup"].map({"LOW_SITE": 0, "HIGH_SITE": 1})

    agreement = (g == s).mean()
    kappa = cohen_kappa_score(g, s)

    print(f"\nRaw agreement : {agreement:.1%}")
    print(f"Cohen's kappa : {kappa:.3f}")

    # Bootstrap 95 % CI
    rng = np.random.default_rng(42)
    kappas = []
    for _ in range(2000):
        idx = rng.choice(len(g), size=len(g), replace=True)
        kappas.append(cohen_kappa_score(g.iloc[idx], s.iloc[idx]))
    ci_low, ci_high = np.percentile(kappas, [2.5, 97.5])
    print(f"95 % CI       : [{ci_low:.3f}, {ci_high:.3f}]")

    summary = pd.DataFrame({
        "metric": ["n", "raw_agreement", "kappa", "ci_low", "ci_high"],
        "value": [len(both), agreement, kappa, ci_low, ci_high]
    })
    summary.to_csv(RESULTS / "proxy_concordance.csv", index=False)
    ct.to_csv(RESULTS / "proxy_crosstab.csv")
    print("\nSaved → results/tables/proxy_concordance.csv")

if __name__ == "__main__":
    main()
