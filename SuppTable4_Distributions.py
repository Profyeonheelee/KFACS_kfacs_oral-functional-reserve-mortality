import json, numpy as np, pandas as pd
mi = pd.read_pickle("mi_long_v2.pkl"); d = mi[mi._imputation_id == 1]
nt, im, fd = d.natural_teeth.round(), d.dental_implant_count.round(), d.functional_dentition.round()
out = {}
for k, x in [("nt", nt), ("im", im), ("fd", fd)]:
    q = x.quantile([.25, .5, .75]).values
    out[k] = dict(ms=f"{x.mean():.1f} ± {x.std():.1f}", med=f"{q[1]:.0f} [{q[0]:.0f}, {q[2]:.0f}]", mn=int(x.min()), mx=int(x.max()))
def cat(x): return pd.Series(np.select([x >= 20, x >= 10, x >= 1], ["≥20", "10–19", "1–9"], "0"), index=x.index)
def icat(x): return pd.Series(np.select([x == 0, x <= 2, x <= 4], ["0", "1–2", "3–4"], "≥5"), index=x.index)
N = len(d); O4 = ["≥20", "10–19", "1–9", "0"]
for k, s, order in [("ntc", cat(nt), O4), ("imc", icat(im), ["0", "1–2", "3–4", "≥5"]), ("fdc", cat(fd), O4)]:
    vc = s.value_counts(); out[k] = [(o, int(vc.get(o, 0)), f"{vc.get(o, 0) / N * 100:.1f}") for o in order]
ct = pd.crosstab(cat(nt), cat(fd)).reindex(index=O4, columns=O4).fillna(0).astype(int)
out["ct"] = ct.values.tolist(); out["ctrow"] = ct.sum(1).tolist(); out["ctcol"] = ct.sum(0).tolist()
json.dump(out, open("SuppTable4_distributions.json", "w"), ensure_ascii=False, indent=1)
