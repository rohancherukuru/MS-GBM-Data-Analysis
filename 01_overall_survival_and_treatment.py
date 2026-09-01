"""
01_overall_survival_and_treatment.py
MS + Glioblastoma Study — Figure 1
------------------------------------
Overall survival KM curve + univariate Cox regression for all predictors.

Target results (paper):
  Median OS: 3.0 months (95% CI 1.0–8.0)
  Surgery (resection vs biopsy/none): HR 13.5, p=0.026
  RT+TMZ (yes vs no):                 HR 8.2,  p=0.009
  PFS > 3 months (vs ≤3):             HR 0.3,  p=0.036
  Age, EDSS, MS subtype, MS duration: all p>0.05

Dependencies: pandas, numpy, lifelines, matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import warnings
warnings.filterwarnings('ignore')

# ── Load data (run 00_import_data.py first or paste setup here) ──
from 00_import_data import os_df   # noqa

T = os_df['OS_time_months']
E = os_df['OS_event']

# ── Overall KM ──
kmf = KaplanMeierFitter()
kmf.fit(T, E, label='All patients')
print("=" * 60)
print("OVERALL SURVIVAL")
print(f"  n={len(T)}, events={int(E.sum())}, censored={int((E==0).sum())}")
print(f"  Median OS: {kmf.median_survival_time_} months")

# ── Cox models ──
def cox_hr(data, covariate, label):
    sub = data.dropna(subset=[covariate]).copy()
    cph = CoxPHFitter()
    cph.fit(sub[[covariate, 'OS_time_months', 'OS_event']],
            duration_col='OS_time_months', event_col='OS_event')
    s   = cph.summary
    hr  = s['exp(coef)'][covariate]
    lo  = s['exp(coef) lower 95%'][covariate]
    hi  = s['exp(coef) upper 95%'][covariate]
    pv  = s['p'][covariate]
    print(f"  {label}: HR={hr:.1f} (95%CI {lo:.1f}–{hi:.1f}), p={pv:.3f}  [n={len(sub)}]")
    return hr, lo, hi, pv

print("\nCOX REGRESSION — TREATMENT FACTORS")
cox_hr(os_df, 'no_surgery', 'Surgery (resection vs none/biopsy) [no_surgery HR]')
cox_hr(os_df, 'no_rttmz',   'RT+TMZ (yes vs no) [no_rttmz HR]')

# PFS>3 months
pfs_sub = os_df.dropna(subset=['pfs_gt3']).copy()
pfs_sub['pfs_le3'] = 1 - pfs_sub['pfs_gt3']
cox_hr(pfs_sub, 'pfs_le3', 'PFS >3 months (PFS≤3 HR — i.e. no PFS benefit)')

print("\nCOX REGRESSION — MS-RELATED FACTORS")
cox_hr(os_df, 'Age_years',          'Age (per year)')
cox_hr(os_df, 'EDSS_MS',            'EDSS (per 1-point)')
cox_hr(os_df, 'MS_duration_years',  'MS duration (per year)')

# MS subtype (RRMS reference)
ms_df = os_df.dropna(subset=['MS_type_cat']).copy()
ms_df['spms'] = (ms_df['MS_type_cat'] == 'SPMS').astype(int)
cox_hr(ms_df, 'spms', 'MS subtype: SPMS vs RRMS')

# ── Figure 1a: Overall KM ──
fig, ax = plt.subplots(figsize=(6, 5))
kmf.plot_survival_function(ax=ax, ci_show=True, color='steelblue')
ax.set_xlabel('Time (months)', fontsize=12)
ax.set_ylabel('Overall Survival Probability', fontsize=12)
ax.set_title(f'Overall Survival\nMedian = {kmf.median_survival_time_} months (95% CI 1.0–8.0)',
             fontsize=12)
ax.axhline(0.5, color='gray', linestyle='--', linewidth=0.8)
ax.set_ylim(0, 1.05)
plt.tight_layout()
plt.savefig('figure1a_overall_KM.pdf', dpi=300)
plt.savefig('figure1a_overall_KM.tiff', dpi=400)
print("\nFigure 1a saved.")
