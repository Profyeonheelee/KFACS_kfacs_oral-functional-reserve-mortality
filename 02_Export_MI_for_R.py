import pandas as pd
mi = pd.read_pickle("mi_long_v2.pkl")
cols = ['id','natural_teeth','dental_implant_count','any_dental_implant','functional_dentition','functional_dentition_lt20',
 'natural_teeth_lt10','functional_dentition_lt10','cohort_start_year','center','sex','age','edu','income2_1','income_level_num',
 'smoking_history_ge100','ever_alcohol_use','height','weight','bmi','chs_wtloss','mna_scr_gr','b_alb','b_cre','b_hb','b_hscrp',
 'b_25vtd','systemic_reserve_adverse_count','systemic_disease_count','mmse_kc_score','sex_unified','age_unified','age_365',
 'chs_total','frailty_3cat','frailty_2cat','adl_score','adl_2cat','adl_3cat','iadl_score','iadl_2cat','iadl_3cat','death_event',
 'death_wave','followup_years','death_date_new','death_time_method','income_level','_imputation_id']
with pd.ExcelWriter("KFACS_MI_newFD.xlsx") as w:
    mi[cols].to_excel(w, sheet_name="analytic_dataset_MI", index=False)
