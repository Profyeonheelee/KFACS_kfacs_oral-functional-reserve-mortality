import sys, json, numpy as np, pandas as pd
sys.path.insert(0,".")
src=open("03a_Cox_estimates.py",encoding="utf-8").read(); src=src[:src.index("R={}")]
src=src.replace('d["mna_risk"]=(d.mna_scr_gr==2).astype(float); d["mna_mal"]=(d.mna_scr_gr==1).astype(float)','d["mna_any"]=(d.mna_scr_gr>=2).astype(float)')
src=src.replace('NUT=["wl","bmi","mna_risk","mna_mal"]','NUT=["wl","bmi","mna_any"]')
exec(src)
R=json.load(open("allres.json"))
def put(key, r): R[key]=r; print(f"{key:40s} {r['hr']:.2f} ({r['lo']:.2f}-{r['hi']:.2f}) P={r['p']:.3f} n={r['n']}/{r['ev']}")
for k,cov in S.items(): put(f"T3|{k}",fit(["functional_dentition_lt10"],cov))
b1=R["T3|1"]["b"]; print("att",{k:round((b1-R[f"T3|{k}"]["b"])/b1*100,1) for k in S})
for e in ["nt_per5","natural_teeth_lt10","fd_per5","functional_dentition_lt20","functional_dentition_lt10","imp_per2","any_dental_implant"]:
    put(f"T2|{e}|M3",fit([e],M3))
for e in ["imp_per2","any_dental_implant"]: put(f"T2|{e}+NT|M3",fit([e],M3+["natural_teeth"]))
cc=prep(pre.assign(income_level=pre.income2_1.map(lambda x: "High" if x in (1,2) else ("Middle" if x in (3,4) else ("Low/no income" if x in (5,6) else np.nan)))))
cc=cc[cc.income_level.notna() & cc[["followup_years","death_event","functional_dentition_lt10"]+M3].notna().all(1)]
put("S6|cc6A",fit(["functional_dentition_lt10"],M3,data=[cc]))
json.dump(R,open("allres.json","w"),indent=1)
