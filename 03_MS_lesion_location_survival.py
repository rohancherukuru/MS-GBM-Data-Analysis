"""
03_MS_lesion_location_survival.py
MS + Glioblastoma Study — Figure 3
------------------------------------
MS lesion anatomical location vs overall survival (Cox + KM).

Target results (paper):
  Brainstem/pons:    HR 4.5 (95%CI 1.4–15.0), p=0.015; log-rank p=0.009
  Cerebellum:        HR 2.6 (95%CI 0.9–7.6),  p=0.079; log-rank p=0.070
  Periventricular:   HR 0.2 (95%CI 0.1–0.7),  p=0.011
  All others:        p>0.14

Dependencies: pandas, numpy, lifelines, matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import warnings
warnings.filterwarnings('ignore')

from 00_import_data import os_df, MS_REGION_KEYWORDS   # noqa

REGION_LABELS = {
    'periventricular': 'Periventricular',
    'corpus_callosum': 'Corpus callosum',
    'juxtacortical':   'Juxtacortical',
    'deep_wm':         'Deep white matter',
    'brainstem':       'Brainstem/pons',
    'cerebellum':      'Cerebellum',
    'spinal_cord':     'Spinal cord',
    'optic':           'Optic pathway',
}

print("=" * 60)
print("MS LESION LOCATION vs OVERALL SURVIVAL")
print(f"Analysis subset: n = {os_df.dropna(subset=['ms_brainstem']).shape[0]} "
      f"(patients with known MS lesion location)")

# ── Univariate Cox for each region ──
print("\nCOX REGRESSION RESULTS")
cox_results = {}
for region, label in REGION_LABELS.items():
    col = f'ms_{region}'
    sub = os_df.dropna(subset=[col]).copy()
    n_present = int(sub[col].sum())
    n_absent  = int((sub[col] == 0).sum())
    if n_present < 2 or n_absent < 2:
        print(f"  {label}: skipped (present={n_present}, absent={n_absent})")
        continue
    cph = CoxPHFitter()
    cph.fit(sub[[col, 'OS_time_months', 'OS_event']],
            duration_col='OS_time_months', event_col='OS_event')
    s   = cph.summary
    hr  = s['exp(coef)'][col]
    lo  = s['exp(coef) lower 95%'][col]
    hi  = s['exp(coef) upper 95%'][col]
    pv  = s['p'][col]
    cox_results[region] = (hr, lo, hi, pv, n_present)
    sig = '**' if pv < 0.05 else ('†' if pv < 0.10 else '')
    print(f"  {label} (n_present={n_present}): "
          f"HR={hr:.1f} (95%CI {lo:.1f}–{hi:.1f}), p={pv:.3f} {sig}")

# ── Log-rank for brainstem and cerebellum ──
print("\nLOG-RANK TESTS")
for region, label in [('brainstem', 'Brainstem/pons'), ('cerebellum', 'Cerebellum')]:
    col = f'ms_{region}'
    sub = os_df.dropna(subset=[col])
    g1  = sub[sub[col] == 1]
    g0  = sub[sub[col] == 0]
    lr  = logrank_test(g1['OS_time_months'], g0['OS_time_months'],
                       event_observed_A=g1['OS_event'],
                       event_observed_B=g0['OS_event'])
    km1 = KaplanMeierFitter().fit(g1['OS_time_months'], g1['OS_event'])
    km0 = KaplanMeierFitter().fit(g0['OS_time_months'], g0['OS_event'])
    print(f"  {label}: log-rank p={lr.p_value:.3f} | "
          f"median OS present={km1.median_survival_time_}mo, "
          f"absent={km0.median_survival_time_}mo")

# ── Figure 3c: Brainstem KM ──
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
for ax, region, label in zip(axes,
                              ['brainstem', 'cerebellum'],
                              ['Brainstem/pons', 'Cerebellum']):
    col = f'ms_{region}'
    sub = os_df.dropna(subset=[col])
    for val, grp_label, col_c in [(1, f'{label} present', 'firebrick'),
                                   (0, f'{label} absent',  'steelblue')]:
        g = sub[sub[col] == val]
        kmf = KaplanMeierFitter()
        kmf.fit(g['OS_time_months'], g['OS_event'],
                label=f'{grp_label} (n={len(g)})')
        kmf.plot_survival_function(ax=ax, ci_show=True, color=col_c)
    lr = logrank_test(sub[sub[col]==1]['OS_time_months'],
                      sub[sub[col]==0]['OS_time_months'],
                      event_observed_A=sub[sub[col]==1]['OS_event'],
                      event_observed_B=sub[sub[col]==0]['OS_event'])
    ax.set_title(f'{label} MS Lesion\nlog-rank p={lr.p_value:.3f}', fontsize=11)
    ax.set_xlabel('Time (months)')
    ax.set_ylabel('Overall Survival Probability')
    ax.set_ylim(0, 1.05)
    ax.axhline(0.5, color='gray', linestyle='--', linewidth=0.8)

plt.tight_layout()
plt.savefig('figure3cd_brainstem_cerebellum_KM.pdf', dpi=300)
plt.savefig('figure3cd_brainstem_cerebellum_KM.tiff', dpi=400)
print("\nFigure 3c/d saved.")
