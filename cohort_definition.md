# Cohort Definition for CancerTwin (TCGA-BRCA)

**Prepared by:** Dhruvi Chaudhari | **Date:** December 6, 2026

## Purpose

Our proposed scope is a cohort-level tool. This document turns that idea into specific patient groups and checks each group against real data, so the team can confirm the cohorts before writing the SRS.

## Data used

| Source | What we took | Patients |
|---|---|---|
| GDC, TCGA-BRCA (open access) | Clinical data: stage, age, vital status, follow-up, treatment | 1,098 |
| cBioPortal, TCGA BRCA PanCancer Atlas | PAM50 subtype, overall survival, gene expression | 981 with subtype and immune score |

Code: `cohort_analysis/` (see its README for run order)

## Key data facts

| Check | Result | What it means |
|---|---|---|
| Vital status filled | 99.9% | Reliable |
| Follow-up time filled | 1,097 of 1,098 | Survival analysis is possible |
| Deaths | 152 of 1,098 (13.8%) | Few deaths, so cohorts cannot be split finely |
| Stage filled | 90.7% | Reliable filter |
| Drug recorded | 697 of 1,098 (63.5%) | Drug what-ifs possible for about two thirds of patients |
| Stage IV patients | 18 (14 deaths) | Too small for its own group |

## How cohorts are defined

- **Subtype (PAM50):** LumA, LumB, Basal, Her2, Normal-like. This is the standard grouping for breast cancer.
- **Immune activity:** average log2 expression of four cytotoxic T cell genes (CD8A, CD8B, GZMB, PRF1), split at the median into High and Low.
- **Stage and age:** filters inside each cohort, not separate splits. Stage groups: Early (I and II, 750 patients) and Advanced (III and IV, 235 patients). Stages I and II have almost identical survival curves.
- **Usable cohort rule:** at least 30 patients and 10 deaths.

## Results

A 3 level immune split (Low, Medium, High) gave only 5 of 15 usable cohorts, so we use High and Low.

| # | Cohort | Patients | Deaths | Death rate | Status |
|---|---|---|---|---|---|
| 1 | LumA (+ Normal-like), High immune | 244 | 21 | 8.6% | Usable |
| 2 | LumA (+ Normal-like), Low immune | 291 | 43 | 14.8% | Usable |
| 3 | LumB, High immune | 77 | 9 | 11.7% | Borderline |
| 4 | LumB, Low immune | 120 | 22 | 18.3% | Usable |
| 5 | Basal, High immune | 122 | 14 | 11.5% | Usable |
| 6 | Basal, Low immune | 49 | 8 | 16.3% | Borderline |
| 7 | Her2 (not split) | 78 | 15 | 19.2% | Usable |

**Main finding:** within every subtype, the Low immune group had a higher death rate than the High immune group (LumA 14.1% vs 7.9%, LumB 18.3% vs 11.7%, Basal 16.3% vs 11.5%, Her2 26.7% vs 14.6%). These are crude rates; the tests below check them properly.

**Tested result (first 10 years):**

| Group | Alive at 5 years, High immune | Alive at 5 years, Low immune | Log-rank p |
|---|---|---|---|
| All patients | 85.8% | 79.0% | 0.006 |
| LumA (+ Normal-like) | 88.0% | 82.6% | 0.172 |
| LumB | 83.4% | 72.0% | 0.145 |
| Basal | 84.0% | 80.8% | 0.253 |
| Her2 | 82.6% | 63.7% | 0.033 |

Cox model stratified by subtype and adjusted for age and stage: low immune activity has a hazard ratio of **1.72** (95% CI 1.17 to 2.51, p = 0.006). Each 10 years of age: 1.37 (p < 0.001). Advanced stage: 3.16 (p < 0.001).

So low immune activity predicts worse survival on its own, beyond age and stage. Every subtype points the same way, but only Her2 reaches p < 0.05 alone (75 patients, 4 tests, so treat it with caution); the others have too few deaths to prove it within the subtype.

**The data matches known biology:** Basal tumors are mostly High immune (71%). HER2 and Basal show early deaths, and LumB separates from LumA after about 5 years.

Charts: `cohort_analysis/results/km_by_subtype.png`, `cohort_analysis/results/immune_survival.png`

## Recommendation

1. Use **7 cohorts**: subtype by immune High/Low, with Normal-like merged into LumA (only 36 patients) and Her2 kept whole (78 patients).
2. Keep the 2 borderline cohorts, but show a "survival estimate less reliable" note for them in the tool. The simulation can still use their immune and growth values.
3. Limit survival analysis to 10 years. After that, very few patients remain and the curves are unstable.
4. Backup if every cohort must meet the rule: merge LumA and LumB into one Luminal group (5 cohorts).

## Filter check (stage and age inside cohorts)

- **Stage:** most patients in every cohort are Early stage. Advanced patients per cohort range from 8 (Basal Low) to 62 (LumA Low), so stage works as a filter but not as a split. Missing stage is rare (6 or fewer per cohort).
- **Age:** Basal patients are younger (32% under 50 in Basal High), which matches known biology.
- **Possible confounder:** LumA Low immune patients are older (40% aged 65+ vs 28% in LumA High). Part of their higher death rate could come from age. Stage does not explain it (22% vs 25% Advanced). The Cox model above adjusts for both, and the immune effect remains (hazard ratio 1.72, p = 0.006).
- **Tool rule:** if a filter leaves fewer than 30 patients in a cohort, the tool should show a warning.

## Link to the simulation

| Cohort feature | PhysiCell input |
|---|---|
| Immune activity (High or Low) | Starting number of immune cells, immune kill rate |
| Subtype (for example, Basal faster than LumA) | Tumor cell growth rate |
| Stage (Early or Advanced) | Starting tumor size |

Example question the tool could answer: "For Basal, Low immune tumors, how does the remaining tumor change if the immune kill rate doubles?" The result can then be compared with that cohort's real survival curve.

**Example patient (TCGA-A8-A09C):** high ESR1 (286.6 TPM) and very low killer T cell genes (CD8A 1.9, GZMB 0.7), so this patient falls into a Luminal, Low immune cohort. It can serve as the single patient shown in detail.

## Limitations

- Each patient has one tumor sample, so simulations are set per cohort, not fitted to one person.
- Only 13.8% of patients died, which limits survival model strength.
- The immune cutoff is the median; the Cox model's proportional hazards assumption has not been checked yet.
- MRI or mammogram scans exist on TCIA for 139 TCGA-BRCA patients; 134 of our 981 cohort patients (13.7%) have them. Per cohort: LumA (+ Normal-like) High 46, LumA (+ Normal-like) Low 42, Basal High 15, LumB Low 9, Her2 9, LumB High 8, Basal Low 5. Only the two LumA cohorts reach 30 patients with scans.
- Subtype comes from the PanCancer Atlas on cBioPortal; the GDC clinical fields we pulled do not include it.

## Questions for the client

1. Do you agree with subtype by immune activity as the cohort basis?
2. Should MRI scans be a core feature or an optional add-on? Only 13.7% of cohort patients have scans, and 5 of 7 cohorts have fewer than 20 scanned patients.
3. Is "30 patients and 10 deaths" an acceptable reliability rule, or do you prefer another threshold?
