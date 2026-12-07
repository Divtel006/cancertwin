"""
CancerTwin: does low immune activity really mean worse survival?

For each subtype, compares survival of High vs Low immune patients with
Kaplan-Meier curves and a log-rank test, limited to 10 years.
Then a Cox model checks the immune effect after adjusting for age and stage.

Run:  py immune_survival.py   (from the prototype folder, after cohort_table.py)
Output: immune_survival.png, logrank_results.csv
"""
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

path = "cohorts/cohort_patients.csv" if os.path.exists("cohorts/cohort_patients.csv") else "cohort_patients.csv"
df = pd.read_csv(path).dropna(subset=["os_months", "immune_2", "subtype"])
df = df[df["os_months"] > 0].copy()

# Same cohort rules as the cohort definition: Normal-like merged into LumA
df["group"] = df["subtype"].replace({"Normal": "LumA"})
df["years"] = df["os_months"] / 12

# Limit to 10 years: anyone followed longer counts as alive at 10 years
LIMIT = 10
df["event"] = np.where(df["years"] > LIMIT, 0, df["dead"])
df["years"] = df["years"].clip(upper=LIMIT)

panels = [("All patients", df)] + [(g, df[df["group"] == g]) for g in ["LumA", "LumB", "Basal", "Her2"]]
colors = {"High": "#0b4f8a", "Low": "#c1121f"}
rows = []

fig, axes = plt.subplots(1, 5, figsize=(22, 4.6), sharey=True)
for ax, (name, d) in zip(axes, panels):
    hi, lo = d[d["immune_2"] == "High"], d[d["immune_2"] == "Low"]
    surv5 = {}
    for lab, g in [("High", hi), ("Low", lo)]:
        k = KaplanMeierFitter().fit(g["years"], g["event"], label=f"{lab} immune (n={len(g)}, deaths={int(g['event'].sum())})")
        k.plot_survival_function(ax=ax, ci_show=False, color=colors[lab])
        surv5[lab] = float(k.predict(5))
    p = logrank_test(hi["years"], lo["years"], hi["event"], lo["event"]).p_value
    ax.set_title(f"{name}\nlog-rank p = {p:.3f}")
    ax.set_xlabel("Years since diagnosis")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8, loc="lower left")
    rows.append({
        "group": name,
        "n_high": len(hi), "n_low": len(lo),
        "deaths_high": int(hi["event"].sum()), "deaths_low": int(lo["event"].sum()),
        "5yr_survival_high_%": round(surv5["High"] * 100, 1),
        "5yr_survival_low_%": round(surv5["Low"] * 100, 1),
        "logrank_p": round(p, 4),
        "significant_p<0.05": "Yes" if p < 0.05 else "No",
    })
axes[0].set_ylabel("Survival probability")
plt.suptitle("TCGA-BRCA: survival by immune activity within each subtype (first 10 years)", y=1.03)
plt.tight_layout()
plt.savefig("immune_survival.png", dpi=150, bbox_inches="tight")

res = pd.DataFrame(rows)
res.to_csv("logrank_results.csv", index=False)
print("\nLog-rank test: High vs Low immune (first 10 years)\n")
print(res.to_string(index=False))

# ---------------- Cox model: immune effect adjusted for age and stage
c = df.copy()
stage = c["stage"].astype(str)
c["advanced_stage"] = stage.str.contains("III|IV").astype(int)
c["low_immune"] = (c["immune_2"] == "Low").astype(int)
c["age_per_10yr"] = c["age"] / 10
c = c.dropna(subset=["age_per_10yr"])
c = c[["years", "event", "low_immune", "age_per_10yr", "advanced_stage", "group"]]

cph = CoxPHFitter()
cph.fit(c, duration_col="years", event_col="event", strata=["group"])
s = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].round(3)
s.columns = ["hazard_ratio", "HR_low_95", "HR_high_95", "p"]
print("\nCox model (stratified by subtype), adjusted for age and stage:\n")
print(s.to_string())
s.to_csv("cox_results.csv")
print("\nHazard ratio > 1 means higher risk of death. Example: low_immune 1.5 = 50% higher risk.")
print("\nSaved immune_survival.png, logrank_results.csv, cox_results.csv")
