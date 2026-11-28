"""
00_prepare_data.py
Builds the analysis dataset used by every figure script.

Input : data/MS_GBM_literature_cases_raw.xlsx   (25 published cases; Sheet A = patients, Sheet B = MS drugs)
Output: data/analysis_dataset.csv               (one row per patient, with all derived variables)

Every derived variable is defined here, in one place, so the rules can be checked.
"""
import re
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "MS_GBM_literature_cases_raw.xlsx"
OUT = ROOT / "data" / "analysis_dataset.csv"

pts = pd.read_excel(RAW, sheet_name="Sheet A Patients")
drugs = pd.read_excel(RAW, sheet_name="Sheet B MS_Drugs")
pts = pts[pts["CaseID"].notna()].copy()

# ---------------------------------------------------------------------------
# 1. Surgery and RT+TMZ (classified by hand from the free-text "Treatment of GB"
#    field of each source report; unchanged from the original analysis)
# ---------------------------------------------------------------------------
SURGERY = {
    "A001": "Biopsy", "A002": "Biopsy", "A003": "Unknown", "A004": "Biopsy", "A005": "No surgery",
    "A006": "No surgery", "A007": "No surgery", "A008": "Resection", "A009": "Resection", "A010": "Unknown",
    "A011": "Unknown", "A012": "Resection", "A013": "No surgery", "A014": "Resection", "A015": "Resection",
    "A016": "Biopsy", "A017": "No surgery", "A018": "Unknown", "A019": "Resection", "A020": "Resection",
    "A021": "Resection", "A022": "Resection", "A023": "Resection", "A024": "No surgery", "A025": "Resection",
}  # Resection = gross total, near-total or subtotal; "No surgery" includes diagnosis at autopsy
RT_TMZ = {
    "A001": "No", "A002": "No", "A003": "Unknown", "A004": "No", "A005": "No", "A006": "No",
    "A007": "No", "A008": "Unknown", "A009": "Yes", "A010": "Unknown", "A011": "Unknown",
    "A012": "Yes", "A013": "No", "A014": "No", "A015": "Yes", "A016": "Yes", "A017": "No",
    "A018": "Yes", "A019": "Yes", "A020": "Yes", "A021": "Yes", "A022": "Yes", "A023": "No",
    "A024": "Yes", "A025": "Unknown",
}
pts["Surgery"] = pts["CaseID"].map(SURGERY)
pts["RT_TMZ"] = pts["CaseID"].map(RT_TMZ)

# ---------------------------------------------------------------------------
# 2. DMT class received before or at glioblastoma diagnosis (highest class wins)
#    High-efficacy : natalizumab, S1P modulators, anti-CD20, anti-CD52, cladribine, mitoxantrone
#    Platform      : interferon-beta, glatiramer acetate, teriflunomide, fumarates
#    None/unknown  : steroids/ACTH/azathioprine/physiotherapy only, none, or not documented
# ---------------------------------------------------------------------------
HIGH = re.compile(r"natalizumab|fingolimod|siponimod|ozanimod|ponesimod|ocrelizumab|rituximab|"
                  r"ofatumumab|alemtuzumab|cladribine|mitoxantrone", re.I)
PLATFORM = re.compile(r"interferon|ifn|glatiramer|teriflunomide|fumarate", re.I)

def dmt_class(names):
    text = " ".join(str(n) for n in names)
    if HIGH.search(text):
        return "High-efficacy"
    if PLATFORM.search(text):
        return "Platform"
    return "None/unknown"

# Classification is made from the full drug names (DrugName), not the single DrugClass label.
# The original sheet stored some multi-drug histories in one row under the first drug's class
# (A020, A021, A022 from Berkman 2022; A011 mitoxantrone was labelled "Other/Unclear").
# Re-reading the source reports confirmed these drugs were received before glioblastoma diagnosis.
dmt = drugs.groupby("CaseID")["DrugName"].apply(dmt_class)
pts["DMT_group"] = pts["CaseID"].map(dmt).fillna("None/unknown")
pts["DMT_group_original_sheet"] = pts["CaseID"].map(
    drugs.groupby("CaseID")["DrugClass"].apply(
        lambda c: "High-efficacy" if set(c) & {"Natalizumab", "S1P modulator"}
        else ("Platform" if set(c) & {"Interferon", "Glatiramer", "Teriflunomide", "Fumarate"} else "None/unknown")
    )
).fillna("None/unknown")

# ---------------------------------------------------------------------------
# 3. MS lesion regions (keyword classification of the free-text lesion description;
#    identical rules to the original analysis)
# ---------------------------------------------------------------------------
PATTERNS = {
    "Periventricular": r"periventric|subependymal|near.*ventric|around.*ventric",
    "CorpusCallosum": r"corpus callosum|splenium|callos",
    "Juxtacortical": r"juxtacortical|subcortical",
    "DeepWhiteMatter": r"deep white matter|white matter of (both )?(cerebral )?hemispher|"
                       r"cerebral hemisphere.*plaque|white matter plaque|frontoparietal|supratentorial",
    "Brainstem": r"brainstem|pons|pontine|medulla|medullary|olivary|pontomedullary",
    "Cerebellum": r"cerebell",
    "SpinalCord": r"spinal cord|cervical.*cord|thoracic.*cord|cervical and thoracic",
    "OpticPathway": r"optic nerve|optic pathway",
}

def parse_lesions(text):
    if pd.isna(text):
        return {k: np.nan for k in PATTERNS}
    t = str(text).lower()
    if "unknown" in t and "typical" not in t:
        return {k: np.nan for k in PATTERNS}
    if "not imaged" in t or "no plaque" in t or t.strip() == "none":
        return {k: 0 for k in PATTERNS}  # negative or no imaging coded as absent (one patient not imaged: A002)
    return {k: int(bool(re.search(p, t))) for k, p in PATTERNS.items()}

lesions = pts["Location of the MS Lesion"].apply(parse_lesions).apply(pd.Series)
pts = pd.concat([pts, lesions], axis=1)
pts["Infratentorial"] = ((pts["Brainstem"] == 1) | (pts["Cerebellum"] == 1)).astype(int)

# ---------------------------------------------------------------------------
# 4. Survival and other variables
# ---------------------------------------------------------------------------
pts["OS_evaluable"] = pts["OS_time_months"].notna() & pts["OS_event"].notna()
keep = ["CaseID", "ArticleRef", "Age_years", "Sex_cat", "MS_type_cat", "MS_duration_years",
        "EDSS_MS", "EDSS_GBM", "OS_time_months", "OS_event", "OS_evaluable", "PFS_time_months",
        "Surgery", "RT_TMZ", "DMT_group", "DMT_group_original_sheet",
        *PATTERNS.keys(), "Infratentorial",
        "GBM_Frontal", "GBM_Temporal", "GBM_Parietal", "GBM_Occipital", "GBM_Midline",
        "GBM_BrainstemCerebellum", "GBM_Deep", "GBM_Multifocal"]
out = pts[keep].copy()
out.to_csv(OUT, index=False)

ev = out[out["OS_evaluable"]]
print(f"Wrote {OUT.name}: {len(out)} patients, {len(ev)} OS-evaluable "
      f"({int(ev.OS_event.sum())} deaths, {int((ev.OS_event == 0).sum())} censored)")
print("DMT groups (evaluable):", ev["DMT_group"].value_counts().to_dict())
changed = ev[ev["DMT_group"] != ev["DMT_group_original_sheet"]]
print("Reclassified vs original sheet:",
      changed[["CaseID", "DMT_group_original_sheet", "DMT_group"]].to_dict("records"))
