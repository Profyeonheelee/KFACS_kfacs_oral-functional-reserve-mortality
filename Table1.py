import sys, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0,".")
from pooling import rubin_pool_vector
mi=pd.read_pickle("mi_long_v2.pkl"); phy=pd.read_pickle("physical_measures.pkl") if __import__("os").path.exists("physical_measures.pkl") else None
M=int(mi._imputation_id.max())
def prep(d):
    d=d.copy()
    if phy is not None: d=d.merge(phy,on="id",how="left")
    d["g"]=(d.functional_dentition.round()<20).astype(int)
    d["female"]=(d.sex==2).astype(float); d["mna_any"]=(d.mna_scr_gr>=2).astype(float)
    d["inc"]=d.income_level.map({"High":1,"Middle":2,"Low/no income":3})
    d["wl"]=(d.chs_wtloss==1).astype(float); d["anyimp"]=d.any_dental_implant
    return d
imp=[prep(mi[mi._imputation_id==m]) for m in range(1,M+1)]; d1=imp[0]
def pooled_diff(v):
    q,u=[],[]
    for d in imp:
        a=d.loc[d.g==0,v].dropna(); b=d.loc[d.g==1,v].dropna()
        q.append(a.mean()-b.mean()); u.append(a.var()/len(a)+b.var()/len(b))
    qb,se,df=rubin_pool_vector(np.array(q)[:,None],np.array(u)[:,None]); t=qb[0]/se[0]
    return 2*stats.t.sf(abs(t),df[0])
def smd(v,binary=False):
    a=d1.loc[d1.g==0,v]; b=d1.loc[d1.g==1,v]
    if binary: p1,p2=a.mean(),b.mean(); return (p1-p2)/np.sqrt((p1*(1-p1)+p2*(1-p2))/2)
    return (a.mean()-b.mean())/np.sqrt((a.var()+b.var())/2)
def msmd(var,levels):
    a=d1[d1.g==0]; b=d1[d1.g==1]
    p1=np.array([(a[var]==k).mean() for k in levels[1:]]); p2=np.array([(b[var]==k).mean() for k in levels[1:]])
    S=np.zeros((len(p1),len(p1)))
    for i in range(len(p1)):
        for j in range(len(p1)):
            S[i,j]=((p1[i]*(1-p1[i])+p2[i]*(1-p2[i]))/2) if i==j else ((-p1[i]*p1[j]-p2[i]*p2[j])/2)
    dlt=p1-p2; return -np.sqrt(dlt@np.linalg.inv(S)@dlt)
def fp(p): return "<0.001" if p<0.001 else f"{p:.3f}"
def ms(v,dec=1):
    f=lambda x: f"{x.mean():.{dec}f}±{x.std():.{dec}f}"
    return [f(d1[v]),f(d1.loc[d1.g==0,v]),f(d1.loc[d1.g==1,v])]
def npct(cond):
    f=lambda s: f"{int(s.sum()):,} ({s.mean()*100:.1f})"
    return [f(cond(d1)),f(cond(d1[d1.g==0])),f(cond(d1[d1.g==1]))]
n0,n1=(d1.g==0).sum(),(d1.g==1).sum(); print("N",len(d1),n0,n1)
rows=[]
def add(lab,vals,s="",p=""): rows.append([lab]+vals+[s,p]); print(lab,"|"," | ".join(vals),"|",s,"|",p)
add("Age, y",ms("age"),f"{smd('age'):.2f}",fp(pooled_diff("age")))
add("Female sex",npct(lambda d:d.female==1),f"{smd('female',1):.2f}",fp(pooled_diff("female")))
add("Education, y",ms("edu"),f"{smd('edu'):.2f}",fp(pooled_diff("edu")))
add("Income level",["","",""],f"{msmd('income_level',['High','Middle','Low/no income']):.2f}",fp(pooled_diff("inc")))
for k,lab in [("High","   High"),("Middle","   Middle"),("Low/no income","   Low or none")]: add(lab,npct(lambda d,k=k:d.income_level==k))
add("Smoking history ≥100 cigarettes",npct(lambda d:d.smoking_history_ge100==1),f"{smd('smoking_history_ge100',1):.2f}",fp(pooled_diff("smoking_history_ge100")))
add("Ever alcohol use",npct(lambda d:d.ever_alcohol_use==1),f"{smd('ever_alcohol_use',1):.2f}",fp(pooled_diff("ever_alcohol_use")))
add("Natural teeth, No.",ms("natural_teeth"),f"{smd('natural_teeth'):.2f}",fp(pooled_diff("natural_teeth")))
add("Implant-supported restorations, No.",ms("dental_implant_count"),f"{smd('dental_implant_count'):.2f}",fp(pooled_diff("dental_implant_count")))
add("Any implant-supported restoration",npct(lambda d:d.anyimp==1),f"{smd('anyimp',1):.2f}",fp(pooled_diff("anyimp")))
add("Functional dentition, No.",ms("functional_dentition"),f"{smd('functional_dentition'):.2f}",fp(pooled_diff("functional_dentition")))
add("Diagnosed chronic diseases, No.",ms("systemic_disease_count"),f"{smd('systemic_disease_count'):.2f}",fp(pooled_diff("systemic_disease_count")))
add("CHS weight loss",npct(lambda d:d.wl==1),f"{smd('wl',1):.2f}",fp(pooled_diff("wl")))
add("BMI, kg/m²",ms("bmi"),f"{smd('bmi'):.2f}",fp(pooled_diff("bmi")))
add("MNA-SF at risk or malnourished",npct(lambda d:d.mna_any==1),f"{smd('mna_any',1):.2f}",fp(pooled_diff("mna_any")))
add("Albumin, g/dL",ms("b_alb"),f"{smd('b_alb'):.2f}",fp(pooled_diff("b_alb")))
add("CHS frailty status",["","",""],f"{msmd('frailty_3cat',[0,1,2]):.2f}",fp(pooled_diff("frailty_3cat")))
for k,lab in [(0,"   Robust"),(1,"   Prefrail"),(2,"   Frail")]: add(lab,npct(lambda d,k=k:d.frailty_3cat==k))
if phy is not None:
    add("Grip strength, kg",ms("grip_strength_max"),f"{smd('grip_strength_max'):.2f}",fp(pooled_diff("grip_strength_max")))
    add("Gait speed, m/s",ms("gait_speed_m_per_s"),f"{smd('gait_speed_m_per_s'):.2f}",fp(pooled_diff("gait_speed_m_per_s")))
add("MMSE-KC score",ms("mmse_kc_score"),f"{smd('mmse_kc_score'):.2f}",fp(pooled_diff("mmse_kc_score")))
add("Adverse laboratory reserve count",ms("systemic_reserve_adverse_count"),f"{smd('systemic_reserve_adverse_count'):.2f}",fp(pooled_diff("systemic_reserve_adverse_count")))
add("Follow-up, y",ms("followup_years",2),f"{smd('followup_years'):.2f}",fp(pooled_diff("followup_years")))
py=[d1.followup_years.sum(),d1.loc[d1.g==0,"followup_years"].sum(),d1.loc[d1.g==1,"followup_years"].sum()]
add("Person-years",[f"{x:,.0f}" for x in py],"—")
add("Deaths",npct(lambda d:d.death_event==1),f"{smd('death_event',1):.2f}",fp(pooled_diff("death_event")))
ev=[d1.death_event.sum(),d1.loc[d1.g==0,"death_event"].sum(),d1.loc[d1.g==1,"death_event"].sum()]
rate=[]
for e,t in zip(ev,py):
    lo=stats.chi2.ppf(.025,2*e)/2/t*1000; hi=stats.chi2.ppf(.975,2*e+2)/2/t*1000; rate.append(f"{e/t*1000:.1f} ({lo:.1f}–{hi:.1f})")
add("Mortality per 1,000 person-years (95% CI)",rate,"—")
pd.DataFrame(rows,columns=["Characteristic","Overall","FD>=20","FD<20","SMD","P"]).to_csv("table1_ms.csv",index=False,encoding="utf-8-sig")
