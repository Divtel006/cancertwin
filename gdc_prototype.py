#!/usr/bin/env python3
"""
CancerTwin prototype: pull TCGA-BRCA open-access data from the GDC API,
check what data exists, chart the cohort, and drill into one patient.

Setup (once):
    pip install requests pandas matplotlib

Run (from the repo root):
    python src/gdc_prototype.py                       # picks a patient automatically
    python src/gdc_prototype.py --case TCGA-A7-A0CE   # use a specific patient
    python src/gdc_prototype.py --with-slide          # also download the slide image (large)

Everything is written to the repo's output/ folder, wherever you run it from:
    data_availability.csv     how many patients have each open data type
    cohort_clinical.csv       one row per patient: age, stage, vital status, survival days
    cohort_overview.png       age, stage and survival charts for the cohort
    patient_<id>.png          one patient's gene expression and mutations
    patient_<id>_summary.md   plain-text summary to paste into the SRS or a GitHub issue
    raw/                      the downloaded GDC files
"""

import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")  # save charts to files, no window needed
import matplotlib.pyplot as plt
import pandas as pd
import requests

API = "https://api.gdc.cancer.gov"
PROJECT = "TCGA-BRCA"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repo root (this file is in src/)
OUT = os.path.join(ROOT, "output")
RAW = os.path.join(OUT, "raw")


def rel(path):
    """Path relative to the repo root, for short log messages."""
    return os.path.relpath(path, ROOT)

# Data types we care about (names exactly as the GDC uses them)
DATA_TYPES = {
    "Clinical": "Clinical Supplement",
    "Gene expression": "Gene Expression Quantification",
    "Somatic mutations (masked MAF)": "Masked Somatic Mutation",
    "Copy number": "Copy Number Segment",
    "Slide image": "Slide Image",
}

# Genes worth showing for breast cancer and for a cancer-immune simulation
RECEPTOR_GENES = ["ESR1", "PGR", "ERBB2", "MKI67"]           # subtype + proliferation
IMMUNE_GENES = ["CD8A", "CD4", "FOXP3", "PDCD1", "CD274"]    # T cells, Tregs, PD-1, PD-L1
DRIVER_GENES = ["TP53", "PIK3CA", "GATA3", "CDH1", "MAP3K1", "PTEN", "AKT1", "KMT2C"]


# ---------------------------------------------------------------- API helpers
def where(*clauses):
    """Combine filter clauses with AND."""
    return {"op": "and", "content": list(clauses)}


def is_in(field, values):
    """A single GDC filter clause: field is one of values."""
    if not isinstance(values, list):
        values = [values]
    return {"op": "in", "content": {"field": field, "value": values}}


def query(endpoint, filters, fields, size=2000):
    """POST a search to /cases or /files and return the 'data' block."""
    payload = {
        "filters": filters,
        "fields": ",".join(fields),
        "format": "JSON",
        "size": size,
    }
    try:
        r = requests.post(f"{API}/{endpoint}", json=payload, timeout=120)
        r.raise_for_status()
    except requests.RequestException as e:
        sys.exit(f"GDC API request to /{endpoint} failed: {e}")
    return r.json()["data"]


def download(file_id, file_name, size_bytes=None):
    """Download one open-access file to output/raw/ (skips if already there)."""
    os.makedirs(RAW, exist_ok=True)
    path = os.path.join(RAW, file_name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        print(f"  already downloaded: {file_name}")
        return path
    mb = f" ({size_bytes / 1e6:.1f} MB)" if size_bytes else ""
    print(f"  downloading {file_name}{mb} ...")
    try:
        with requests.get(f"{API}/data/{file_id}", stream=True, timeout=300) as r:
            r.raise_for_status()
            with open(path, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 20):
                    f.write(chunk)
    except requests.RequestException as e:
        if os.path.exists(path):
            os.remove(path)
        sys.exit(f"Download failed for {file_name}: {e}")
    return path


# ---------------------------------------------------- 1. data availability
def data_availability():
    """For each data type, which TCGA-BRCA patients have it as open access."""
    print("\n[1/4] Checking open-access data availability ...")
    case_sets, rows = {}, []
    for label, data_type in DATA_TYPES.items():
        data = query(
            "cases",
            where(
                is_in("project.project_id", PROJECT),
                is_in("files.data_type", data_type),
                is_in("files.access", "open"),
            ),
            ["submitter_id"],
            size=5000,
        )
        ids = {hit["submitter_id"] for hit in data["hits"]}
        case_sets[label] = ids
        rows.append({"data_type": label, "gdc_name": data_type, "patients_with_open_data": len(ids)})
        print(f"  {label:<32} {len(ids):>5} patients")

    core = case_sets["Clinical"] & case_sets["Gene expression"] & case_sets["Somatic mutations (masked MAF)"]
    with_slide = core & case_sets["Slide image"]
    rows.append({"data_type": "Clinical + expression + mutations", "gdc_name": "(intersection)",
                 "patients_with_open_data": len(core)})
    rows.append({"data_type": "... and a slide image", "gdc_name": "(intersection)",
                 "patients_with_open_data": len(with_slide)})
    print(f"  {'Clinical + expression + mutations':<32} {len(core):>5} patients")
    print(f"  {'... and a slide image':<32} {len(with_slide):>5} patients")

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "data_availability.csv"), index=False)
    return with_slide or core


# ------------------------------------------------------- 2. cohort clinical
def first_diagnosis(diagnoses):
    """Pick the primary diagnosis record (or the first one)."""
    if not diagnoses:
        return {}
    for d in diagnoses:
        if d.get("diagnosis_is_primary_disease") is True:
            return d
    return diagnoses[0]


def simplify_stage(stage):
    """'Stage IIA' -> 'Stage II'; missing -> 'Unknown'."""
    if not isinstance(stage, str) or not stage.startswith("Stage"):
        return "Unknown"
    roman = stage.replace("Stage ", "").rstrip("ABC")
    return f"Stage {roman}" if roman in {"I", "II", "III", "IV", "X"} else "Unknown"


def cohort_clinical():
    print("\n[2/4] Downloading cohort clinical data ...")
    fields = [
        "submitter_id",
        "demographic.gender",
        "demographic.sex_at_birth",
        "demographic.vital_status",
        "demographic.days_to_death",
        "diagnoses.age_at_diagnosis",
        "diagnoses.ajcc_pathologic_stage",
        "diagnoses.days_to_last_follow_up",
        "diagnoses.primary_diagnosis",
        "diagnoses.diagnosis_is_primary_disease",
        "follow_ups.days_to_follow_up",
    ]
    data = query("cases", is_in("project.project_id", PROJECT), fields, size=5000)

    rows = []
    for hit in data["hits"]:
        demo = hit.get("demographic") or {}
        diag = first_diagnosis(hit.get("diagnoses"))
        age_days = diag.get("age_at_diagnosis")
        dead = demo.get("vital_status") == "Dead"
        # alive patients: last known follow-up (GDC keeps it in diagnoses or follow_ups)
        follow = [f.get("days_to_follow_up") for f in (hit.get("follow_ups") or [])]
        follow = [d for d in follow + [diag.get("days_to_last_follow_up")] if d is not None]
        time = demo.get("days_to_death") if dead else (max(follow) if follow else None)
        rows.append({
            "case": hit["submitter_id"],
            "gender": demo.get("sex_at_birth") or demo.get("gender"),
            "age_at_diagnosis_years": round(age_days / 365.25, 1) if age_days else None,
            "stage": diag.get("ajcc_pathologic_stage"),
            "stage_group": simplify_stage(diag.get("ajcc_pathologic_stage")),
            "vital_status": demo.get("vital_status"),
            "survival_days": time,
            "event_death": 1 if dead else 0,
            "primary_diagnosis": diag.get("primary_diagnosis"),
        })
    df = pd.DataFrame(rows).sort_values("case")
    df.to_csv(os.path.join(OUT, "cohort_clinical.csv"), index=False)
    print(f"  {len(df)} patients saved to output/cohort_clinical.csv")
    return df


def kaplan_meier(times, events):
    """Simple Kaplan-Meier estimate. Returns (time points, survival probabilities)."""
    d = pd.DataFrame({"t": times, "e": events}).dropna()
    d = d[d["t"] >= 0].sort_values("t")
    at_risk, surv = len(d), 1.0
    xs, ys = [0.0], [1.0]
    for t, grp in d.groupby("t"):
        deaths = int(grp["e"].sum())
        if deaths:
            surv *= 1 - deaths / at_risk
            xs.append(t)
            ys.append(surv)
        at_risk -= len(grp)
    if len(d):
        xs.append(d["t"].max())
        ys.append(surv)
    return xs, ys


def plot_cohort(df):
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))

    ax[0].hist(df["age_at_diagnosis_years"].dropna(), bins=20, color="#4C78A8", edgecolor="white")
    ax[0].set(title="Age at diagnosis", xlabel="Age (years)", ylabel="Patients")

    order = ["Stage I", "Stage II", "Stage III", "Stage IV", "Stage X", "Unknown"]
    counts = df["stage_group"].value_counts().reindex(order).dropna()
    ax[1].bar(counts.index, counts.values, color="#4C78A8")
    ax[1].set(title="Pathologic stage", ylabel="Patients")

    for group, color in [("Stage I", "#59A14F"), ("Stage II", "#4C78A8"),
                         ("Stage III", "#F28E2B"), ("Stage IV", "#E15759")]:
        sub = df[df["stage_group"] == group]
        if len(sub) >= 5:
            xs, ys = kaplan_meier(sub["survival_days"] / 365.25, sub["event_death"])
            ax[2].step(xs, ys, where="post", color=color, label=f"{group} (n={len(sub)})")
    ax[2].set(title="Overall survival by stage (Kaplan-Meier)", xlabel="Years", ylabel="Survival probability",
              ylim=(0, 1.02))
    ax[2].legend(frameon=False)

    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"{PROJECT} cohort: {len(df)} patients (GDC open access)", fontweight="bold")
    fig.tight_layout()
    path = os.path.join(OUT, "cohort_overview.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"  chart saved to {rel(path)}")


# ------------------------------------------------------- 3. one patient
def patient_files(case):
    data = query(
        "files",
        where(
            is_in("cases.submitter_id", case),
            is_in("access", "open"),
            is_in("data_type", list(DATA_TYPES.values())),
        ),
        ["file_id", "file_name", "data_type", "file_size", "analysis.workflow_type", "experimental_strategy"],
        size=200,
    )
    rows = []
    for h in data["hits"]:
        rows.append({
            "file_id": h["file_id"],
            "file_name": h["file_name"],
            "data_type": h["data_type"],
            "size_mb": round(h.get("file_size", 0) / 1e6, 2),
            "workflow": (h.get("analysis") or {}).get("workflow_type"),
            "strategy": h.get("experimental_strategy"),
        })
    return pd.DataFrame(rows)


def load_expression(path):
    """STAR - Counts TSV -> one row per gene with TPM."""
    df = pd.read_csv(path, sep="\t", comment="#")
    df = df[df["gene_id"].str.startswith("ENSG")]  # drop the N_unmapped etc. summary rows
    return df[["gene_id", "gene_name", "gene_type", "tpm_unstranded"]].rename(columns={"tpm_unstranded": "tpm"})


def load_mutations(path):
    """Masked somatic MAF (.maf.gz) -> one row per mutation."""
    df = pd.read_csv(path, sep="\t", comment="#", low_memory=False)
    keep = [c for c in ["Hugo_Symbol", "Variant_Classification", "HGVSp_Short", "IMPACT"] if c in df.columns]
    return df[keep]


def analyze_patient(case, clinical, with_slide):
    print(f"\n[3/4] Downloading open data for patient {case} ...")
    files = patient_files(case)
    if files.empty:
        sys.exit(f"No open-access files found for {case}. Check the case ID.")
    print(files[["data_type", "size_mb", "workflow"]].to_string(index=False))

    expr_files = files[(files["data_type"] == "Gene Expression Quantification") & (files["workflow"] == "STAR - Counts")]
    maf_files = files[files["data_type"] == "Masked Somatic Mutation"]
    slide_files = files[files["data_type"] == "Slide Image"].sort_values("size_mb")

    expr = muts = None
    if not expr_files.empty:
        f = expr_files.iloc[0]
        expr = load_expression(download(f.file_id, f.file_name, f.size_mb * 1e6))
    if not maf_files.empty:
        f = maf_files.iloc[0]
        muts = load_mutations(download(f.file_id, f.file_name, f.size_mb * 1e6))
    if not slide_files.empty:
        f = slide_files.iloc[0]
        if with_slide:
            download(f.file_id, f.file_name, f.size_mb * 1e6)
        else:
            print(f"  slide image available ({f.size_mb:.0f} MB): rerun with --with-slide to download it")

    print("\n[4/4] Charting the patient ...")
    plot_patient(case, expr, muts)
    write_summary(case, clinical, files, expr, muts)


def plot_patient(case, expr, muts):
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))

    if expr is not None:
        coding = expr[(expr["gene_type"] == "protein_coding") & ~expr["gene_name"].str.startswith("MT-")]
        top = coding.nlargest(15, "tpm")[::-1]
        ax[0].barh(top["gene_name"], top["tpm"], color="#4C78A8")
        ax[0].set(title="Top 15 expressed genes (protein-coding, non-mito)", xlabel="TPM")

        genes = RECEPTOR_GENES + IMMUNE_GENES
        sel = expr.groupby("gene_name")["tpm"].max().reindex(genes).fillna(0)
        colors = ["#F28E2B"] * len(RECEPTOR_GENES) + ["#59A14F"] * len(IMMUNE_GENES)
        ax[1].bar(sel.index, sel.values, color=colors)
        ax[1].set(title="Subtype (orange) and immune (green) genes", ylabel="TPM")
        ax[1].tick_params(axis="x", rotation=45)
    else:
        ax[0].text(0.5, 0.5, "No expression file", ha="center")
        ax[1].text(0.5, 0.5, "No expression file", ha="center")

    if muts is not None and len(muts):
        vc = muts["Variant_Classification"].value_counts()[::-1]
        ax[2].barh(vc.index, vc.values, color="#E15759")
        drivers = sorted(set(muts["Hugo_Symbol"]) & set(DRIVER_GENES))
        ax[2].set(title=f"{len(muts)} somatic mutations\nDrivers hit: {', '.join(drivers) or 'none of the list'}",
                  xlabel="Mutations")
    else:
        ax[2].text(0.5, 0.5, "No mutations in the open MAF", ha="center")

    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"Patient {case}: open GDC data", fontweight="bold")
    fig.tight_layout()
    path = os.path.join(OUT, f"patient_{case}.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"  chart saved to {rel(path)}")


def write_summary(case, clinical, files, expr, muts):
    row = clinical.set_index("case").reindex([case]).iloc[0]
    lines = [f"# Patient {case} (TCGA-BRCA, open access)", ""]
    lines += [
        f"- Gender: {row.get('gender')}",
        f"- Age at diagnosis: {row.get('age_at_diagnosis_years')} years",
        f"- Stage: {row.get('stage')}",
        f"- Vital status: {row.get('vital_status')}, survival/follow-up: {row.get('survival_days')} days",
        "",
        "## Open files for this patient",
        "",
        "| Data type | Size (MB) | Workflow |",
        "| --- | --- | --- |",
    ]
    for _, f in files.sort_values("data_type").iterrows():
        lines.append(f"| {f.data_type} | {f.size_mb} | {f.workflow if isinstance(f.workflow, str) else ''} |")
    if expr is not None:
        tpm = expr.groupby("gene_name")["tpm"].max()
        lines += ["", "## Key gene expression (TPM)", ""]
        for g in RECEPTOR_GENES + IMMUNE_GENES:
            if g in tpm.index:
                lines.append(f"- {g}: {tpm[g]:.1f}")
    if muts is not None:
        drivers = sorted(set(muts["Hugo_Symbol"]) & set(DRIVER_GENES))
        lines += ["", "## Mutations", "",
                  f"- {len(muts)} somatic mutations in the open (masked) MAF",
                  f"- Known breast cancer drivers hit: {', '.join(drivers) or 'none from the list'}"]
    lines += ["", "Note: this is research data for a prototype, not a clinical interpretation."]
    path = os.path.join(OUT, f"patient_{case}_summary.md")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"  summary saved to {rel(path)}")


# ------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description="CancerTwin GDC prototype (TCGA-BRCA, open access)")
    p.add_argument("--case", help="TCGA patient barcode, e.g. TCGA-A7-A0CE (default: pick one automatically)")
    p.add_argument("--with-slide", action="store_true", help="also download the patient's slide image (large)")
    args = p.parse_args()

    os.makedirs(OUT, exist_ok=True)
    complete_cases = data_availability()
    clinical = cohort_clinical()
    plot_cohort(clinical)

    case = args.case
    if not case:
        # first patient (alphabetically) with clinical + expression + mutations (+ slide when possible)
        candidates = sorted(complete_cases & set(clinical["case"]))
        if not candidates:
            sys.exit("No patient has all the core data types. Check data_availability.csv.")
        case = candidates[0]
        print(f"\n  auto-picked patient {case} (has all core open data types)")
    analyze_patient(case, clinical, args.with_slide)
    print("\nDone. Open the output/ folder.")


if __name__ == "__main__":
    main()
