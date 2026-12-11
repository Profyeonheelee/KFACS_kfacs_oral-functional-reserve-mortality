import numpy as np, pandas as pd
mi = pd.read_pickle("mi_long_v2.pkl"); d = mi[mi._imputation_id == 1]
ge20 = d.functional_dentition.round() >= 20
markers = {
    "Low albumin (<3.8 g/dL)": d.b_alb < 3.8,
    "Anemia (female <12.0, male <13.0 g/dL)": pd.Series(np.where(d.sex == 2, d.b_hb < 12.0, d.b_hb < 13.0), index=d.index),
    "Elevated hs-CRP (>3.0 mg/L)": d.b_hscrp > 3.0,
    "Vitamin D deficiency (<20 ng/mL)": d.b_25vtd < 20,
}
groups = {"Overall": d.index == d.index, "FD>=20": ge20, "FD<20": ~ge20}
rows = []
for name, x in markers.items():
    rows.append([name] + [f"{int(x[g].sum()):,}/{int(g.sum()):,} ({x[g].mean() * 100:.1f})" for g in groups.values()])
c = d.systemic_reserve_adverse_count
rows.append(["Adverse laboratory reserve count, mean±SD"] + [f"{c[g].mean():.1f}±{c[g].std():.1f}" for g in groups.values()])
pd.DataFrame(rows, columns=["Marker"] + list(groups)).to_csv("SuppTable1_laboratory_reserve.csv", index=False, encoding="utf-8-sig")
