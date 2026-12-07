"""
CancerTwin: define cohorts (subtype x immune activity) for ALL TCGA-BRCA patients

Uses the public cBioPortal API (TCGA BRCA PanCancer Atlas study), which already has:
  - PAM50 molecular subtype per patient
  - overall survival (status + months)
  - gene expression, so the immune score can be computed for every patient
    without downloading ~4 GB of GDC files

Setup:  python -m pip install requests pandas numpy matplotlib lifelines
Run:    python cohort_table.py
Output: cohort_patients.csv   one row per patient with subtype, immune score, group, survival
        cohort_counts.csv     patients / deaths / usable? per subtype x immune cohort
        km_by_subtype.png     survival curve per subtype
"""

import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

CBIO = "https://www.cbioportal.org/api"
STUDY = "brca_tcga_pan_can_atlas_2018"
PROFILE = f"{STUDY}_rna_seq_v2_mrna"
SAMPLE_LIST = f"{STUDY}_all"
IMMUNE_GENES = {925: "CD8A", 926: "CD8B", 3002: "GZMB", 5551: "PRF1"}   # Entrez IDs
MIN_PATIENTS, MIN_DEATHS = 30, 10


def get_clinical(level):
    r = requests.get(f"{CBIO}/studies/{STUDY}/clinical-data",
                     params={"clinicalDataType": level, "projection": "SUMMARY",
                             "pageSize": 100000}, timeout=120)
    r.raise_for_status()
    d = pd.DataFrame(r.json())
    return d.pivot_table(index="patientId", columns="clinicalAttributeId",
                         values="value", aggfunc="first")


# ------------------------------------------------ 1. Clinical: subtype + survival
clin = get_clinical("PATIENT").join(get_clinical("SAMPLE"), how="outer", rsuffix="_s")
subtype_col = "SUBTYPE" if "SUBTYPE" in clin.columns else "SUBTYPE_s"
pts = pd.DataFrame({
    "patient": clin.index,
    "subtype": clin[subtype_col].str.replace("BRCA_", "", regex=False).values,
    "os_status": clin.get("OS_STATUS").values,
    "os_months": pd.to_numeric(clin.get("OS_MONTHS"), errors="coerce").values,
    "stage": clin.get("AJCC_PATHOLOGIC_TUMOR_STAGE").values if "AJCC_PATHOLOGIC_TUMOR_STAGE" in clin else None,
    "age": pd.to_numeric(clin.get("AGE"), errors="coerce").values,
})
pts["dead"] = pts["os_status"].astype(str).str.startswith("1").astype(int)

# ------------------------------------------------ 2. Immune genes for every sample
r = requests.post(f"{CBIO}/molecular-profiles/{PROFILE}/molecular-data/fetch",
                  params={"projection": "SUMMARY"},
                  json={"entrezGeneIds": list(IMMUNE_GENES), "sampleListId": SAMPLE_LIST},
                  timeout=300)
r.raise_for_status()
expr = pd.DataFrame(r.json())
expr["gene"] = expr["entrezGeneId"].map(IMMUNE_GENES)
expr["log_val"] = np.log2(pd.to_numeric(expr["value"], errors="coerce") + 1)
immune = (expr.groupby("patientId")["log_val"].mean()
          .rename("immune_score").reset_index().rename(columns={"patientId": "patient"}))

df = pts.merge(immune, on="patient", how="inner").dropna(subset=["subtype", "immune_score"])
df["immune_2"] = np.where(df["immune_score"] >= df["immune_score"].median(), "High", "Low")
df["immune_3"] = pd.qcut(df["immune_score"], 3, labels=["Low", "Medium", "High"])
df.to_csv("cohort_patients.csv", index=False)

print(f"\n{len(df)} patients with subtype + immune score")
print("\nPatients per subtype:")
print(df["subtype"].value_counts().to_string())


# ------------------------------------------------ 3. Cohort count tables
def count_table(group_col):
    t = (df.groupby(["subtype", group_col], observed=True)
         .agg(patients=("patient", "count"), deaths=("dead", "sum"))
         .reset_index())
    t["usable"] = np.where((t["patients"] >= MIN_PATIENTS) & (t["deaths"] >= MIN_DEATHS),
                           "Yes", "No")
    return t


t2 = count_table("immune_2").rename(columns={"immune_2": "immune"})
t3 = count_table("immune_3").rename(columns={"immune_3": "immune"})
t2.insert(0, "split", "High/Low")
t3.insert(0, "split", "Low/Med/High")
counts = pd.concat([t2, t3])
counts.to_csv("cohort_counts.csv", index=False)

print(f"\nRule: usable = at least {MIN_PATIENTS} patients AND {MIN_DEATHS} deaths\n")
print("Subtype x Immune (High/Low):")
print(t2.drop(columns="split").to_string(index=False))
print(f"  -> usable cohorts: {(t2['usable'] == 'Yes').sum()} of {len(t2)}")
print("\nSubtype x Immune (Low/Medium/High):")
print(t3.drop(columns="split").to_string(index=False))
print(f"  -> usable cohorts: {(t3['usable'] == 'Yes').sum()} of {len(t3)}")

# ------------------------------------------------ 4. Survival by subtype
try:
    from lifelines import KaplanMeierFitter
    s = df.dropna(subset=["os_months"])
    s = s[s["os_months"] > 0]
    ax = plt.subplot(111)
    for sub in s["subtype"].value_counts().index:
        g = s[s["subtype"] == sub]
        KaplanMeierFitter().fit(g["os_months"] / 12, g["dead"],
                                label=f"{sub} (n={len(g)})").plot_survival_function(ax=ax, ci_show=False)
    ax.set_xlabel("Years since diagnosis")
    ax.set_ylabel("Survival probability")
    ax.set_title("TCGA-BRCA: overall survival by PAM50 subtype")
    plt.tight_layout()
    plt.savefig("km_by_subtype.png", dpi=150)
    print("\nSaved km_by_subtype.png")
except ImportError:
    print("\nInstall lifelines for the survival plot: python -m pip install lifelines")

print("Saved cohort_patients.csv and cohort_counts.csv")
