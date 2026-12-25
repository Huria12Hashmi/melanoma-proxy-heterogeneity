"""Figures from results/results.json and results/merged_all.csv -> figures/."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
Path("figures").mkdir(exist_ok=True); R = json.load(open("results/results.json")); m = pd.read_csv("results/merged_all.csv")
# Fig: proxy agreement
C = R["conc"]; t = np.array(C["table"]); fig, ax = plt.subplots(figsize=(4.6,3.9)); ax.imshow(t, cmap="Blues")
for i in range(2):
    for j in range(2): ax.text(j, i, t[i,j], ha="center", va="center", fontsize=14, color="white" if t[i,j]>60 else "black")
ax.set_xticks([0,1]); ax.set_xticklabels(["Extremities / head-neck","Trunk"]); ax.set_yticks([0,1]); ax.set_yticklabels(["NRAS/NF1-mutant","BRAF-mutant"])
ax.set_xlabel("Anatomic-site proxy"); ax.set_ylabel("Genomic-subtype proxy")
ax.set_title(f"Agreement {C['agree']*100:.1f}% (chance {C['chance']*100:.1f}%)\nkappa {C['kappa']:.2f} (95% CI {C['lo']:.2f}-{C['hi']:.2f}), n={C['n']}", fontsize=9)
plt.tight_layout(); plt.savefig("figures/proxy_agreement.png", dpi=200); plt.close()
# Fig: scale sensitivity
fig, ax = plt.subplots(figsize=(8,4)); genes = [r["gene"] for r in R["cox"]["geno_raw"]]; x = np.arange(len(genes))
for key, lab, mk, off in [("geno_raw","raw RSEM","o",-.2),("geno_log","log2(x+1)","s",0),("geno_cov","log2 + covariates","^",.2)]:
    ax.scatter(x+off, [-np.log10(r["p"]) for r in R["cox"][key]], marker=mk, s=40, label=lab)
ax.axhline(-np.log10(.05), ls="--", c="gray", lw=.8); ax.set_xticks(x); ax.set_xticklabels(genes); ax.set_ylabel("-log10 interaction p (nominal)"); ax.legend(frameon=False, fontsize=8)
ax.set_title("Gene x genomic-subtype interaction depends on scale (no gene has BH q < 0.05)", fontsize=9); plt.tight_layout(); plt.savefig("figures/scale_sensitivity.png", dpi=200); plt.close()
# Fig: TMB by proxy
fig, axs = plt.subplots(1,2,figsize=(7.5,3.8),sharey=True)
for ax,(col,lab,k,names) in zip(axs,[("mut2","Genomic subtype","genomic",["BRAF-mutant","NRAS/NF1"]),("site2","Anatomic site","site",["Trunk","Extremities/\nhead-neck"])]):
    a, b = m[m[col]=="LOW"].TMB.dropna(), m[m[col]=="HIGH"].TMB.dropna(); ax.boxplot([a,b], showfliers=False)
    ax.set_xticklabels([f"{names[0]}\n(n={len(a)})", f"{names[1]}\n(n={len(b)})"]); ax.set_title(f"{lab}\nMann-Whitney p={R['tmb'][k]['p']:.2g}, AUC {R['tmb'][k]['auc']:.2f}", fontsize=9)
axs[0].set_ylabel("Nonsynonymous TMB (mutations/Mb)"); plt.tight_layout(); plt.savefig("figures/tmb_by_proxy.png", dpi=200); plt.close()
# Fig: exploratory Kaplan-Meier
fig, axes = plt.subplots(2,2,figsize=(9,7))
for i, g in enumerate(["B2M","JAK2"]):
    for j, grp in enumerate(["HIGH","LOW"]):
        d = m[m.mut2==grp].dropna(subset=["time","event",g+"_expression"]); d = d[d.time>0]; hi = d[g+"_expression"] >= d[g+"_expression"].median(); ax = axes[i][j]; k = KaplanMeierFitter()
        k.fit(d[hi].time, d[hi].event, label=f"{g} high (n={hi.sum()})").plot_survival_function(ax=ax, ci_show=False)
        k.fit(d[~hi].time, d[~hi].event, label=f"{g} low (n={(~hi).sum()})").plot_survival_function(ax=ax, ci_show=False)
        lr = logrank_test(d[hi].time, d[~hi].time, d[hi].event, d[~hi].event)
        ax.set_title(f"{g}, {'NRAS/NF1-mutant' if grp=='HIGH' else 'BRAF-mutant'}; log-rank p={lr.p_value:.3f}", fontsize=9); ax.set_xlabel("Months"); ax.set_ylabel("Overall survival")
plt.tight_layout(); plt.savefig("figures/km_exploratory.png", dpi=200); plt.close(); print("figures written")
