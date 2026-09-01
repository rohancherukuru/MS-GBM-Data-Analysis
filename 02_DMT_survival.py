"""
02_DMT_survival.py
MS + Glioblastoma Study — Figure 2
------------------------------------
MS disease-modifying therapy (DMT) class vs overall survival.

Target results (paper):
  Global log-rank p=0.005
  None/Unknown vs High-efficacy: HR 10.4 (95% CI 1.3–86.4), p=0.030
  Platform/Oral vs High-efficacy: HR 1.4 (95% CI 0.4–5.4), p=0.651
  KM medians: High-efficacy=5.0mo, Platform/Oral=8.0mo, None/Unknown=2.0mo

DMT classification:
  High-efficacy:  natalizumab, ocrelizumab, rituximab, alemtuzumab,
                  cladribine, mitoxantrone
  Platform/Oral:  interferons, glatiramer, teriflunomide, fumarates,
                  S1P modulators (fingolimod, siponimod, ozanimod)
  None/Unknown:   steroids, ACTH, azathioprine, physiotherapy, none

Dependencies: pandas, numpy, lifelines, matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
import warnings
warnings.filterwarnings('ignore')

from 00_import_data import os_df   # noqa

T = os_df['OS_time_months']
E = os_df['OS_event']
G = os_df['dmt_group']

# ── Group counts ──
print("=" * 60)
print("DMT GROUP COUNTS (OS cohort, n=21)")
print(G.value_counts().to_string())

# ── Global log-rank ──
result = multivariate_logrank_test(T, G, E)
print(f"\nGlobal log-rank p = {result.p_value:.4f}")

# ── KM medians ──
print("\nKM MEDIAN OS BY DMT GROUP")
colours = {'High-efficacy': 'steelblue', 'Platform/Oral': 'darkorange', 'None/Unknown': 'firebrick'}
fig, ax = plt.subplots(figsize=(7, 5))
for grp, col in colours.items():
    sub = os_df[G == grp]
    kmf = KaplanMeierFitter()
    kmf.fit(sub['OS_time_months'], sub['OS_event'], label=f'{grp} (n={len(sub)})')
    kmf.plot_survival_function(ax=ax, ci_show=True, color=col)
    print(f"  {grp} (n={len(sub)}): median OS = {kmf.median_survival_time_} months")

ax.axhline(0.5, color='gray', linestyle='--', linewidth=0.8)
ax.set_xlabel('Time (months)', fontsize=12)
ax.set_ylabel('Overall Survival Probability', fontsize=12)
ax.set_title(f'OS by MS DMT Group (global log-rank p={result.p_value:.3f})', fontsize=12)
ax.set_ylim(0, 1.05)
plt.tight_layout()
plt.savefig('figure2b_DMT_KM.pdf', dpi=300)
plt.savefig('figure2b_DMT_KM.tiff', dpi=400)
print("\nFigure 2b saved.")

# ── Pairwise Cox (high-efficacy as reference) ──
print("\nCOX REGRESSION (reference = High-efficacy DMT)")

for grp_label, grp_name in [('None/Unknown', 'none_vs_high'),
                              ('Platform/Oral', 'platform_vs_high')]:
    sub = os_df[G.isin([grp_label, 'High-efficacy'])].copy()
    sub['is_comparison'] = (sub['dmt_group'] == grp_label).astype(int)
    cph = CoxPHFitter()
    cph.fit(sub[['is_comparison', 'OS_time_months', 'OS_event']],
            duration_col='OS_time_months', event_col='OS_event')
    s  = cph.summary
    hr = s['exp(coef)']['is_comparison']
    lo = s['exp(coef) lower 95%']['is_comparison']
    hi = s['exp(coef) upper 95%']['is_comparison']
    pv = s['p']['is_comparison']
    print(f"  {grp_label} vs High-efficacy: HR={hr:.1f} (95%CI {lo:.1f}–{hi:.1f}), p={pv:.3f}")
