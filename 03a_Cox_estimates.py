"""Pooled Cox estimates for Table 2, Figure 4, and Supplementary Tables 5-7, 9, 10 -> allres.json"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, ".")
from coxph import fit_coxph
from pooling import rubin_pool_vector, pooled_summary
mi = pd.read_pickle("mi_long_v2.pkl"); pre = pd.read_pickle("final_preMI.pkl")
M = int(mi["_imputation_id"].max())
def prep(d):
    d = d.copy()
    d["female"]=(d.sex==2).astype(float); d["cohort2017"]=(d.cohort_start_year==2017).astype(float)
    d["income_middle"]=(d.income_level=="Middle").astype(float); d["income_low"]=(d.income_level=="Low/no income").astype(float)
    for c in range(2,10): d[f"center_{c}"]=(d.center==c).astype(float)
    d["wl"]=(d.chs_wtloss==1).astype(float)
    d["pf"]=(d.chs_total-d.wl).clip(lower=0)
    d["mna_risk"]=(d.mna_scr_gr==2).astype(float); d["mna_mal"]=(d.mna_scr_gr==1).astype(float)
    d["nt_per5"]=-d.natural_teeth/5; d["fd_per5"]=-d.functional_dentition/5; d["imp_per2"]=d.dental_implant_count/2
    d["nt_def5"]=(20-d.natural_teeth).clip(lower=0)/5; d["fd_def5"]=(20-d.functional_dentition).clip(lower=0)/5
    d["nt_lt20"]=(d.natural_teeth<20).astype(float)
    d["any_x_ntlt20"]=d.any_dental_implant*d.nt_lt20
    d["reclass"]=((d.natural_teeth<20)&(d.functional_dentition>=20)).astype(float)
    d["stilllow"]=((d.natural_teeth<20)&(d.functional_dentition<20)).astype(float)
    def cat(x): return np.select([x>=20,x>=10,x>=1],["ge20","10_19","1_9"],"0")
    d["ntc"]=cat(d.natural_teeth.round()); d["fdc"]=cat(d.functional_dentition.round())
    return d
imp=[prep(mi[mi._imputation_id==m]) for m in range(1,M+1)]
C=[f"center_{c}" for c in range(2,10)]
M1=["age","female","cohort2017"]+C
SES=["edu","income_middle","income_low","smoking_history_ge100","ever_alcohol_use"]
M2=M1+SES+["systemic_disease_count","systemic_reserve_adverse_count"]
NUT=["wl","bmi","mna_risk","mna_mal"]
S={"1":M1,"2":M1+SES,"3":M1+SES+NUT,"4":M1+SES+NUT+["mmse_kc_score"],
   "5":M1+SES+NUT+["mmse_kc_score","systemic_disease_count"]}
S["6A"]=S["5"]+["pf","systemic_reserve_adverse_count"]; S["6B"]=S["5"]+["pf"]; S["6C"]=S["5"]+["systemic_reserve_adverse_count"]
M3=S["6A"]
def fit(exps, cov, sub=None, data=None, tcol="followup_years", ecol="death_event", k=0):
    B,V=[],[]; L=data if data is not None else imp
    for d in L:
        if sub is not None: d=d[sub(d)]
        cols=list(exps)+cov; s=d[[tcol,ecol]+cols].dropna()
        r=fit_coxph(s[tcol].values.astype(float),s[ecol].values.astype(float),s[cols].values.astype(float))
        B.append(r["beta"]);V.append(r["se"]**2)
    if len(B)==1:
        from scipy import stats as _s
        q=B[0]; se=np.sqrt(V[0]); h=np.exp(q); l=np.exp(q-1.96*se); u=np.exp(q+1.96*se); p=2*_s.norm.sf(abs(q/se))
    else:
        q,se,df=rubin_pool_vector(np.array(B),np.array(V)); h,l,u,p=pooled_summary(q,se,df)
    return dict(b=float(q[k]),hr=float(h[k]),lo=float(l[k]),hi=float(u[k]),p=float(p[k]),n=len(s),ev=int(s[ecol].sum()))
R={}
def put(key, r): R[key]=r; print(f"{key:45s} {r['hr']:.2f} ({r['lo']:.2f}-{r['hi']:.2f}) P={r['p']:.3f} n={r['n']}/{r['ev']}")
# Table 2
for e in ["nt_per5","natural_teeth_lt10","fd_per5","functional_dentition_lt20","functional_dentition_lt10","imp_per2","any_dental_implant"]:
    for lab,cov in [("M1",M1),("M2",M2),("M3",M3)]: put(f"T2|{e}|{lab}",fit([e],cov))
for e in ["imp_per2","any_dental_implant"]:
    for lab,cov in [("M2",M2),("M3",M3)]: put(f"T2|{e}+NT|{lab}",fit([e],cov+["natural_teeth"]))
# Table 3
for k,cov in S.items(): put(f"T3|{k}",fit(["functional_dentition_lt10"],cov))
# deficit
for e in ["nt_def5","fd_def5"]: put(f"DEF|{e}",fit([e],M2))
# categories (S6)
for v in ["ntc","fdc"]:
    for c in ["10_19","1_9","0"]:
        for d in imp: d["_c"]=(d[v]==c).astype(float)
        put(f"S6|{v}|{c}",fit(["_c"],M2,sub=lambda d,v=v,c=c: d[v].isin(["ge20",c])))
put("S6|nt_lt20",fit(["nt_lt20"],M2)); put("S6|fd_lt20",fit(["functional_dentition_lt20"],M2))
# month-level
ids_mid=set(pre.loc[pre.death_time_method=="midpoint","id"])
for e in ["functional_dentition_lt10","natural_teeth_lt10"]: put(f"S6|month|{e}",fit([e],M2,sub=lambda d: ~d.id.isin(ids_mid)))
# complete case full pathway (observed data)
cc=prep(pre.assign(income_level=pre.income2_1.map(lambda x: "High" if x in (1,2) else ("Middle" if x in (3,4) else ("Low/no income" if x in (5,6) else np.nan)))))
cc=cc[cc.income_level.notna() & cc.mna_scr_gr.notna() & cc.chs_total.notna() & (cc.chs_wtloss!=9)]
put("S6|cc6A",fit(["functional_dentition_lt10"],M3,data=[cc]))
# S7 reclassification
for lab,cov in [("M1",M1),("M2",M2)]:
    put(f"S7|reclass|{lab}",fit(["reclass"],cov,sub=lambda d: (d.natural_teeth>=20)|(d.reclass==1)))
    put(f"S7|stilllow|{lab}",fit(["stilllow"],cov,sub=lambda d: (d.natural_teeth>=20)|(d.stilllow==1)))
    put(f"S7|within_fd|{lab}",fit(["reclass"],cov,sub=lambda d: d.natural_teeth<20))
    put(f"S7|within_any|{lab}",fit(["any_dental_implant"],cov,sub=lambda d: d.natural_teeth<20))
put("S7|within_per2|M2",fit(["imp_per2"],M2,sub=lambda d: d.natural_teeth<20))
# S9 early deaths
for L in [1,2]:
    for d in imp: d["_t"]=d.followup_years-L
    for e in ["fd_per5","nt_per5","functional_dentition_lt10","natural_teeth_lt10"]:
        put(f"S9B|{L}|{e}",fit([e],M2,sub=lambda d: d.followup_years>L,tcol="_t"))
# S9C observed exposure only
obs_ids=set(pre.loc[pre.functional_dentition.notna() if "remaining" not in pre else pre.natural_teeth.notna(),"id"])
for e in ["fd_per5","functional_dentition_lt10","any_dental_implant","nt_per5"]:
    put(f"S9C|obs|{e}",fit([e],M2,sub=lambda d: d.id.isin(obs_ids)))
# S9D interaction
put("S9D|int",fit(["any_x_ntlt20","any_dental_implant","nt_lt20"],M2))
put("S9D|ge20",fit(["any_dental_implant"],M2,sub=lambda d: d.natural_teeth>=20))
put("S9D|lt20",fit(["any_dental_implant"],M2,sub=lambda d: d.natural_teeth<20))
json.dump(R,open("allres.json","w"),indent=1)
