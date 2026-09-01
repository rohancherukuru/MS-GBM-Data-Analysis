MS \+ Glioblastoma Survival Analysis

“The Natural History of Glioblastoma in Multiple Sclerosis Patients”

Overview:  
This repository Contains all Python scripts used for statistical analysis and figure generation in the above publication. Analysis characterized survival outcomes and prognostic factors in a cohort of 25 patients with concurrent MS and glioblastoma identified from systematic literature review complemented by real‑world data from TriNetX Global Research Network. 

Requirements:;  
*Python \>= 3.8*  
*Pandas*  
*Numpy*  
*Lifelines*  
*Scipy*  
*Matplotlib*  
*Seaborn*  
*Openpyxl*

Install via:

*“Pip install pandas numpy lifelins scipy matplotlib seaborn openpyxl”*

**Data**

Place MS\_and\_Glioblastoma\_-\_Data\_File.xlsx in the same directory as the scripts before running. The file contains:

- **Sheet A Patients** — per-patient clinical, radiographic, and survival data (n=25)  
- **Sheet B MS\_Drugs** — MS disease-modifying therapy history per patient

## Scripts

| Script | Description | Figure |
| :---- | :---- | :---- |
| `00_import_data.py` | Data import, variable derivation, DMT classification, MS lesion parsing | — |
| `01_overall_survival_and_treatment.py` | Overall KM curve; Cox regression for GBM treatment and MS-related factors | Figure 1 |
| `02_DMT_survival.py` | DMT class vs OS; global log-rank; pairwise Cox (high-efficacy reference) | Figure 2 |
| `03_MS_lesion_location_survival.py` | MS lesion location Cox forest plot; brainstem and cerebellum KM curves | Figure 3 |
| `04_colocalization_analysis.py` | GBM location Cox; Fisher exact co-localization heatmap; proximity score Cox | Figure 4 |
| `05_EDSS_confounding.py` | EDSS vs MS/GBM location tests; EDSS-OS scatter stratified by brainstem MS | Figure 5 |

---

## Key Results

- Median OS: **3.0 months** (95% CI 1.0–8.0)  
- Brainstem/pons MS lesions: HR 4.5 (95% CI 1.4–15.0), **p=0.015**  
- Periventricular MS lesions: HR 0.2 (95% CI 0.1–0.7), **p=0.011**  
- No/unknown DMT vs high-efficacy DMT: HR 10.4 (95% CI 1.3–86.4), **p=0.030**  
- Global DMT log-rank: **p=0.005**  
- Cerebellar MS × occipital GBM co-localization: Fisher **p=0.026**

## Citation

Khan N\*, Cherukuru R\*, Zhou S, Chen HC, Chen CC, Cahill J, Gautam S, Wong ET.  
*The Natural History of Glioblastoma in Multiple Sclerosis Patients.*  
\[Journal TBD\], 2026\.

