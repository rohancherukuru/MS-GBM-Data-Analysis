"""
05_EDSS_confounding.py
MS + Glioblastoma Study — Figure 5
------------------------------------
EDSS confounding analysis: tests whether brainstem-MS lesion HR
reflects disability severity rather than lesion location per se.

Target results (paper):
  EDSS does not differ across MS lesion regions (all p>0.14)
  EDSS does not differ across GBM tumor locations (all p>0.16)
  Brainstem-MS patients cluster at low OS across full EDSS range

Dependencies: pandas, numpy, scipy, matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
import warnings
warnings.filterwarnings('ignore')

from 00_import_data import os_df, MS_REGION_KEYWORDS   # noqa

GBM_COLS = {
    'GBM_Frontal':             'Frontal',
    'GBM_Temporal':            'Temporal',
    'GBM_Parietal':            'Parietal',
    'GBM_Occipital':           'Occipital',
    'GBM_Midline':             'Midline',
    'GBM_BrainstemCerebellum': 'Brainstem/Cereb',
}
MS_LABELS = {
    'periventricular': 'Periventricular',
    'corpus_callosum': 'Corpus callosum',
    'juxtacortical':   'Juxtacortical',
    'deep_wm':         'Deep WM',
    'brainstem':       'Brainstem/pons',
    'cerebellum':      'Cerebellum',
    'spinal_cord':     'Spinal cord',
    'optic':           'Optic pathway',
}

print("=" * 60)
print("EDSS CONFOUNDING ANALYSIS")

# ── EDSS vs MS lesion regions ──
print("\nEDSS by MS lesion region (Mann-Whitney U)")
for region, label in MS_LABELS.items():
    col = f'ms_{region}'
    sub = os_df.dropna(subset=[col, 'EDSS_MS'])
    g1 = sub[sub[col] == 1]['EDSS_MS']
    g0 = sub[sub[col] == 0]['EDSS_MS']
    if len(g1) < 2 or len(g0) < 2:
        continue
    stat, p = mannwhitneyu(g1, g0, alternative='two-sided')
    print(f"  {label}: median(present)={g1.median()}, "
          f"median(absent)={g0.median()}, p={p:.3f}")

# ── EDSS vs GBM locations ──
print("\nEDSS by GBM tumor location (Mann-Whitney U)")
for col, label in GBM_COLS.items():
    sub = os_df.dropna(subset=[col, 'EDSS_MS']).copy()
    sub[col] = pd.to_numeric(sub[col], errors='coerce').fillna(0).astype(int)
    g1 = sub[sub[col] == 1]['EDSS_MS']
    g0 = sub[sub[col] == 0]['EDSS_MS']
    if len(g1) < 2 or len(g0) < 2:
        continue
    stat, p = mannwhitneyu(g1, g0, alternative='two-sided')
    print(f"  {label}: median(present)={g1.median()}, "
          f"median(absent)={g0.median()}, p={p:.3f}")

# ── Figure 5c: EDSS vs OS scatter stratified by brainstem involvement ──
sub_bs = os_df.dropna(subset=['ms_brainstem', 'EDSS_MS']).copy()
bs_yes = sub_bs[sub_bs['ms_brainstem'] == 1]
bs_no  = sub_bs[sub_bs['ms_brainstem'] == 0]

fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(bs_yes['EDSS_MS'], bs_yes['OS_time_months'],
           color='firebrick', label='Brainstem MS (present)', s=70, zorder=5)
ax.scatter(bs_no['EDSS_MS'],  bs_no['OS_time_months'],
           color='steelblue', label='Brainstem MS (absent)',  s=70, zorder=5)
ax.set_xlabel('EDSS at MS diagnosis', fontsize=12)
ax.set_ylabel('Overall Survival (months)', fontsize=12)
ax.set_title('EDSS vs OS stratified by brainstem MS lesion involvement', fontsize=11)
ax.legend(fontsize=10)
plt.tight_layout()
plt.savefig('figure5c_EDSS_OS_scatter.pdf', dpi=300)
plt.savefig('figure5c_EDSS_OS_scatter.tiff', dpi=400)
print("\nFigure 5c saved.")
