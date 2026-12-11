# Code: dentition and all-cause mortality (KFACS), JPIS

Run all scripts from this folder, in the order below. Python 3.13 (pandas, numpy, scipy, scikit-learn, matplotlib); R 4.5 (readxl, dplyr, survival, ggplot2).
Participant-level data are not included.

| Step | Script | Output |
|---|---|---|
| 1 | 01_Data_and_imputation.py | Analytic dataset and 20 imputed datasets (mi_long_v2.pkl). Set `DATA_DIR` to the raw KFACS files. |
| 2 | 02_Export_MI_for_R.py | KFACS_MI_newFD.xlsx (input for the R scripts) |
| 3 | 03a_Cox_estimates.py, then 03b_Cox_estimates_final_nutrition.py | allres.json: pooled Cox estimates for Table 2, Figure 4 and Supplementary Tables 5–7, 9, 10 |

| Item | Script |
|---|---|
| Table 1 | Table1.py |
| Table 2 | 03a / 03b (keys `T2\|...`) |
| Figure 1 | Figure1_Flowchart.py |
| Figure 2 | Figure2_KaplanMeier.py |
| Figure 3 | Figure3_DoseResponse.R |
| Figure 4 | Figure4_SequentialAdjustment.py |
| Supplementary Table 1 | SuppTable1_LaboratoryReserve.py |
| Supplementary Table 2 | Variable definitions; no code |
| Supplementary Table 3 | SuppTable3_Availability.py |
| Supplementary Table 4 | SuppTable4_Distributions.py |
| Supplementary Table 5 | SuppTable5_Landmark.py |
| Supplementary Tables 6, 7, 9 | 03a / 03b (keys `S6`, `S7`, `S9B`, `S9C`) |
| Supplementary Table 8 | SuppTable8_UnoC_Bootstrap.R (B = 200; long run) |
| Supplementary Table 10 | 03a / 03b (keys `T3\|...`) |
| Supplementary Figure 1 | SuppFigure1_Distributions.py |

coxph.py and pooling.py are shared functions (Cox model, Rubin's rules).
Figures are saved as TIFF at 900 dpi (Supplementary Figure 1 at 600 dpi).
