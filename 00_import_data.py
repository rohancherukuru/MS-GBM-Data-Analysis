"""
00_import_data.py
MS + Glioblastoma Study — Data Import and Preprocessing
--------------------------------------------------------
Loads Sheet A Patients and Sheet B MS_Drugs from the Excel workbook,
derives all analysis-ready variables, and exports a clean cohort for
downstream scripts.

Dependencies: pandas, numpy, openpyxl
"""

import pandas as pd
import numpy as np

# ── File path (update if needed) ──
DATA_FILE = 'MS_and_Glioblastoma_-_Data_File.xlsx'

# ── Load sheets ──
df    = pd.read_excel(DATA_FILE, sheet_name='Sheet A Patients')
drugs = pd.read_excel(DATA_FILE, sheet_name='Sheet B MS_Drugs')

# ── OS-evaluable cohort (n=21) ──
os_df = df.dropna(subset=['OS_time_months', 'OS_event']).copy()
os_df['OS_event'] = os_df['OS_event'].astype(int)

print(f"Total patients identified:   {len(df)}")
print(f"OS-evaluable cohort (n):      {len(os_df)}")
print(f"  Deaths (events):            {os_df['OS_event'].sum()}")
print(f"  Censored:                   {(os_df['OS_event']==0).sum()}")

# ── Surgery flag ──
def surgery_flag(txt):
    if pd.isna(txt): return 0
    t = txt.lower()
    return int(any(w in t for w in
        ['resection', 'craniotomy', 'excision', 'removal', 'subtotal', 'gross']))

# ── RT+TMZ flag ──
def rttmz_flag(txt):
    if pd.isna(txt): return 0
    t = txt.lower()
    radiation = any(w in t for w in
        ['radioth', 'radiation', 'chemoradiation', '60 gy'])
    chemo = any(w in t for w in ['temozolomide', 'tmz', 'chemoradiation'])
    return int(radiation and chemo)

os_df['surgery']     = os_df['Treatment of GB'].apply(surgery_flag)
os_df['no_surgery']  = 1 - os_df['surgery']
os_df['rttmz']       = os_df['Treatment of GB'].apply(rttmz_flag)
os_df['no_rttmz']    = 1 - os_df['rttmz']
os_df['pfs_gt3']     = (os_df['PFS_time_months'] > 3).astype(float)
os_df.loc[os_df['PFS_time_months'].isna(), 'pfs_gt3'] = np.nan

# ── DMT classification ──
# Hierarchical: High-efficacy > Platform/Oral > None/Unknown
# High-efficacy: natalizumab, anti-CD20 (ocrelizumab, rituximab),
#                alemtuzumab, cladribine, mitoxantrone
# Platform/Oral: interferons, glatiramer, teriflunomide, fumarates,
#                S1P modulators (fingolimod, siponimod, ozanimod)
# None/Unknown:  steroids only, ACTH, azathioprine, physiotherapy, none

HIGH_EFF_TOKENS = ['natalizumab', 'ocrelizumab', 'rituximab',
                   'alemtuzumab', 'cladribine', 'mitoxantrone']
PLATFORM_TOKENS = ['interferon', 'glatiramer', 'teriflunomide',
                   'fumarate', 'fingolimod', 'siponimod', 'ozanimod',
                   's1p', 'copaxone', 'aubagio', 'tecfidera']

def classify_dmt(pid):
    pt = drugs[drugs['CaseID'] == pid]
    if len(pt) == 0:
        return 'None/Unknown'
    drug_str = ' '.join(
        pt['DrugName'].fillna('').str.lower().tolist() +
        pt['DrugClass'].fillna('').str.lower().tolist()
    )
    if any(d in drug_str for d in HIGH_EFF_TOKENS):
        return 'High-efficacy'
    if any(d in drug_str for d in PLATFORM_TOKENS):
        return 'Platform/Oral'
    return 'None/Unknown'

os_df['dmt_group'] = os_df['CaseID'].apply(classify_dmt)

# ── MS lesion location (binary flags) ──
MS_REGION_KEYWORDS = {
    'periventricular': ['periventricular', 'subependymal', 'ventricular'],
    'corpus_callosum': ['corpus callosum', 'splenium', 'callosal'],
    'juxtacortical':   ['juxtacortical', 'subcortical'],
    'deep_wm':         ['deep white matter', 'deep wm'],
    'brainstem':       ['brainstem', 'brain stem', 'pons', 'pontine',
                        'medulla', 'pontomedullary'],
    'cerebellum':      ['cerebellum', 'cerebellar', 'middle cerebellar'],
    'spinal_cord':     ['spinal cord', 'cervical', 'thoracic cord'],
    'optic':           ['optic'],
}

def parse_ms_location(txt, keywords):
    if pd.isna(txt):
        return np.nan
    if str(txt).lower().strip() in ['unknown', 'not imaged', 'no plaques', 'none']:
        return np.nan
    return int(any(kw in str(txt).lower() for kw in keywords))

for region, kws in MS_REGION_KEYWORDS.items():
    os_df[f'ms_{region}'] = os_df['Location of the MS Lesion'].apply(
        lambda x: parse_ms_location(x, kws))

print("\nDMT group counts (OS cohort):")
print(os_df['dmt_group'].value_counts().to_string())

print("\nMS lesion region counts (OS cohort, excludes missing):")
for r in MS_REGION_KEYWORDS:
    col = os_df[f'ms_{r}']
    print(f"  {r}: present={int(col.sum())}, missing={col.isna().sum()}")

print("\nSetup complete. os_df ready for analysis scripts.")
