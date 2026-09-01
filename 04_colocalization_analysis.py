"""
04_colocalization_analysis.py
MS + Glioblastoma Study — Figure 4
------------------------------------
GBM tumor location vs OS + MS-GBM anatomical co-localization analysis.

Target results (paper):
  GBM location vs OS: all p>0.20
  Cerebellar MS × Occipital GBM: Fisher p=0.026 (*)
  Optic pathway MS × Parietal GBM: Fisher p=0.048 (*)
  Proximity score Cox: HR 0.4 (95%CI 0.1–1.3), p=0.133

Dependencies: pandas, numpy, lifelines, scipy, matplotlib, seaborn
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from lifelines import KaplanMeierFitter, CoxPHFitter
from scipy.stats import fisher_exact
import warnings
warnings.filterwarnings('ignore')

from 00_import_data import os_df, MS_REGION_KEYWORDS   # noqa

GBM_COLS = {
    'GBM_Frontal':            'Frontal',
    'GBM_Temporal':           'Temporal',
    'GBM_Parietal':           'Parietal',
    'GBM_Occipital':          'Occipital',
    'GBM_Midline':            'Midline',
    'GBM_BrainstemCerebellum':'Brainstem/Cereb',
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

# ── GBM location Cox ──
print("=" * 60)
print("GBM TUMOR LOCATION vs OS (Cox)")
for col, label in GBM_COLS.items():
    sub = os_df.dropna(subset=[col]).copy()
    sub[col] = pd.to_numeric(sub[col], errors='coerce').fillna(0).astype(int)
    n_p = sub[col].sum()
    n_a = (sub[col] == 0).sum()
    if n_p < 2 or n_a < 2:
        print(f"  {label}: skipped (present={n_p})")
        continue
    cph = CoxPHFitter()
    cph.fit(sub[[col, 'OS_time_months', 'OS_event']],
            duration_col='OS_time_months', event_col='OS_event')
    s = cph.summary
    print(f"  {label}: HR={s['exp(coef)'][col]:.2f}, p={s['p'][col]:.3f}")

# ── Fisher exact co-localization ──
print("\nFISHER EXACT TESTS (MS lesion region × GBM location)")
fisher_matrix = pd.DataFrame(index=list(MS_LABELS.values()),
                              columns=list(GBM_COLS.values()), dtype=float)
for ms_r, ms_label in MS_LABELS.items():
    ms_col = f'ms_{ms_r}'
    for gbm_col, gbm_label in GBM_COLS.items():
        sub = os_df.dropna(subset=[ms_col]).copy()
        sub[gbm_col] = pd.to_numeric(sub[gbm_col], errors='coerce').fillna(0).astype(int)
        ct = pd.crosstab(sub[ms_col].astype(int), sub[gbm_col])
        if ct.shape == (2, 2):
            _, p = fisher_exact(ct.values)
            fisher_matrix.loc[ms_label, gbm_label] = round(p, 3)
            if p < 0.10:
                sig = '**' if p < 0.05 else '†'
                print(f"  {ms_label} × {gbm_label}: p={p:.3f} {sig}")

# ── Co-occurrence heatmap ──
count_matrix = pd.DataFrame(index=list(MS_LABELS.values()),
                             columns=list(GBM_COLS.values()), dtype=float)
for ms_r, ms_label in MS_LABELS.items():
    ms_col = f'ms_{ms_r}'
    for gbm_col, gbm_label in GBM_COLS.items():
        sub = os_df.dropna(subset=[ms_col]).copy()
        sub[gbm_col] = pd.to_numeric(sub[gbm_col], errors='coerce').fillna(0).astype(int)
        count_matrix.loc[ms_label, gbm_label] = int(
            ((sub[ms_col] == 1) & (sub[gbm_col] == 1)).sum())

fig, ax = plt.subplots(figsize=(9, 6))
sig_mask = fisher_matrix.astype(float) < 0.05
sns.heatmap(count_matrix.astype(float), annot=True, fmt='.0f',
            cmap='Blues', ax=ax, linewidths=0.5,
            annot_kws={'size': 10})
# Highlight significant cells with border
for i in range(count_matrix.shape[0]):
    for j in range(count_matrix.shape[1]):
        if sig_mask.iloc[i, j]:
            ax.add_patch(plt.Rectangle((j, i), 1, 1, fill=False,
                                       edgecolor='red', lw=2))
ax.set_title('MS Lesion Region × GBM Tumor Location Co-occurrence\n'
             '(* = Fisher p<0.05)', fontsize=11)
ax.set_xlabel('GBM Tumor Location')
ax.set_ylabel('MS Lesion Region')
plt.tight_layout()
plt.savefig('figure4b_colocalization_heatmap.pdf', dpi=300)
plt.savefig('figure4b_colocalization_heatmap.tiff', dpi=400)
print("\nFigure 4b heatmap saved.")

# ── Proximity score Cox ──
print("\nPROXIMITY SCORE COX")
GBM_REGION_MAP = {
    'GBM_Frontal':             'frontal',
    'GBM_Temporal':            'temporal',
    'GBM_Parietal':            'parietal',
    'GBM_Occipital':           'occipital',
    'GBM_Midline':             'midline',
    'GBM_BrainstemCerebellum': 'brainstem_cerebellum',
}
MS_ADJ = {   # MS region → adjacent GBM regions (1 pt)
    'periventricular': ['frontal', 'temporal', 'parietal', 'occipital', 'midline'],
    'corpus_callosum': ['frontal', 'temporal', 'parietal', 'midline'],
    'juxtacortical':   ['frontal', 'temporal', 'parietal', 'occipital'],
    'deep_wm':         ['frontal', 'temporal', 'parietal', 'occipital', 'midline'],
    'brainstem':       ['brainstem_cerebellum'],
    'cerebellum':      ['brainstem_cerebellum'],
    'spinal_cord':     [],
    'optic':           ['occipital'],
}
MS_EXACT = {  # MS region → exact overlap GBM regions (2 pts)
    'brainstem': ['brainstem_cerebellum'],
    'cerebellum': ['brainstem_cerebellum'],
    'optic': ['occipital'],
}

def compute_proximity(row):
    score = 0
    for ms_r in MS_REGION_MAP if False else MS_ADJ:
        ms_val = row.get(f'ms_{ms_r}', np.nan)
        if pd.isna(ms_val) or ms_val == 0:
            continue
        for gbm_col, gbm_name in GBM_REGION_MAP.items():
            gbm_val = row.get(gbm_col, 0)
            if pd.isna(gbm_val) or gbm_val == 0:
                continue
            if gbm_name in MS_EXACT.get(ms_r, []):
                score += 2
            elif gbm_name in MS_ADJ.get(ms_r, []):
                score += 1
    return score

prox_df = os_df.dropna(
    subset=[f'ms_{r}' for r in MS_LABELS], how='all').copy()
for gbm_col in GBM_REGION_MAP:
    prox_df[gbm_col] = pd.to_numeric(prox_df[gbm_col], errors='coerce').fillna(0)

prox_df['proximity'] = prox_df.apply(compute_proximity, axis=1)
print(f"Proximity score distribution (n={len(prox_df)}):")
print(prox_df['proximity'].value_counts().sort_index().to_string())

cph = CoxPHFitter()
cph.fit(prox_df[['proximity', 'OS_time_months', 'OS_event']],
        duration_col='OS_time_months', event_col='OS_event')
s = cph.summary
print(f"\nProximity Cox: HR={s['exp(coef)']['proximity']:.1f} "
      f"(95%CI {s['exp(coef) lower 95%']['proximity']:.1f}–"
      f"{s['exp(coef) upper 95%']['proximity']:.1f}), "
      f"p={s['p']['proximity']:.3f}")
