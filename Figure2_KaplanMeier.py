from pathlib import Path
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy.stats import chi2

# ============================================================
# Paths
# ============================================================
DATA_DIR = Path(__file__).resolve().parent
out_png = Path("Figure2_KM_FINAL.png")
out_tiff = Path("Figure2_KM_FINAL.tiff")

# ============================================================
# Load data
# ============================================================
mi = pd.read_pickle(DATA_DIR / "mi_long_v2.pkl")
d = mi.loc[mi["_imputation_id"] == 1].copy()   # representative imputation; withdrawals already excluded

# remaining-teeth count includes implant-restored sites: FD = remaining count, natural teeth = FD - implants
d["functional_dentition"] = d["functional_dentition"].round().clip(lower=0, upper=32)
d["dental_implant_count"] = d["dental_implant_count"].round().clip(lower=0)
d["natural_teeth"] = (d["functional_dentition"] - d["dental_implant_count"]).clip(lower=0)

# ============================================================
# Group variables
# ============================================================
def cat4(v):
    if v >= 20:
        return "≥20"
    if v >= 10:
        return "10–19"
    if v >= 1:
        return "1–9"
    return "0"

d["nt_cat"] = d["natural_teeth"].map(cat4)
d["fd_cat"] = d["functional_dentition"].map(cat4)
d["nt10"] = np.where(d["natural_teeth"] < 10, "<10 natural teeth", "≥10 natural teeth")
d["reclass"] = np.select(
    [
        d["natural_teeth"] >= 20,
        (d["natural_teeth"] < 20) & (d["functional_dentition"] >= 20),
        (d["natural_teeth"] < 20) & (d["functional_dentition"] < 20),
    ],
    [
        "Natural teeth ≥20",
        "Natural <20, functional ≥20",
        "Natural <20, functional <20",
    ],
    default="",
)

# ============================================================
# Kaplan–Meier and log-rank
# ============================================================
def km_with_loglog_ci(time, event, x_end=8.7):
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=int)

    event_times = np.sort(np.unique(time[event == 1]))
    surv = 1.0
    greenwood = 0.0

    xs, ss, lo, hi = [0.0], [1.0], [1.0], [1.0]
    z = 1.959963984540054

    for t in event_times:
        n_risk = np.sum(time >= t)
        d_event = np.sum((time == t) & (event == 1))
        if d_event <= 0 or n_risk <= 0:
            continue

        surv *= (1.0 - d_event / n_risk)

        if n_risk > d_event:
            greenwood += d_event / (n_risk * (n_risk - d_event))

        if 0 < surv < 1 and greenwood > 0:
            log_s = math.log(surv)
            se = math.sqrt(greenwood) / abs(log_s)
            theta = math.log(-log_s)
            lower = math.exp(-math.exp(theta + z * se))
            upper = math.exp(-math.exp(theta - z * se))
        else:
            lower = surv
            upper = surv

        xs.append(float(t))
        ss.append(float(surv))
        lo.append(float(lower))
        hi.append(float(upper))

    if xs[-1] < x_end:
        xs.append(x_end)
        ss.append(ss[-1])
        lo.append(lo[-1])
        hi.append(hi[-1])

    return np.array(xs), np.array(ss), np.array(lo), np.array(hi)

def multigroup_logrank(df, group_col, levels):
    time = df["followup_years"].to_numpy(dtype=float)
    event = df["death_event"].to_numpy(dtype=int)
    groups = df[group_col].to_numpy()

    event_times = np.sort(np.unique(time[event == 1]))
    k = len(levels)
    O = np.zeros(k)
    E = np.zeros(k)
    V = np.zeros((k, k))

    for t in event_times:
        at_risk = time >= t
        at_event = (time == t) & (event == 1)
        n = int(at_risk.sum())
        deaths = int(at_event.sum())

        if deaths == 0 or n <= 1:
            continue

        ng = np.array([np.sum(at_risk & (groups == lv)) for lv in levels], dtype=float)
        dg = np.array([np.sum(at_event & (groups == lv)) for lv in levels], dtype=float)

        O += dg
        E += deaths * ng / n

        factor = deaths * (n - deaths) / (n - 1)
        p = ng / n
        for i in range(k):
            for j in range(k):
                if i == j:
                    V[i, i] += factor * p[i] * (1 - p[i])
                else:
                    V[i, j] += -factor * p[i] * p[j]

    zvec = O - E
    stat = float(zvec[:-1] @ np.linalg.pinv(V[:-1, :-1]) @ zvec[:-1])
    pval = float(chi2.sf(stat, k - 1))
    return stat, pval

def n_at_risk(df, times):
    return [int((df["followup_years"] >= t).sum()) for t in times]

# ============================================================
# Colors (Okabe–Ito)
# ============================================================
OI = {
    "blue": "#0072B2",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "vermillion": "#D55E00",
}

# ============================================================
# Panel definitions
# ============================================================
panels = [
    {
        "letter": "A",
        "title": "Survival by natural teeth group",
        "group_col": "nt_cat",
        "levels": ["≥20", "10–19", "1–9", "0"],
        "legend_labels": ["≥20 natural teeth", "10–19", "1–9", "0"],
        "risk_labels": ["≥20", "10–19", "1–9", "0"],
        "colors": [OI["blue"], OI["green"], OI["orange"], OI["purple"]],
    },
    {
        "letter": "B",
        "title": "Survival by functional dentition group",
        "group_col": "fd_cat",
        "levels": ["≥20", "10–19", "1–9", "0"],
        "legend_labels": ["≥20 functional dentition", "10–19", "1–9", "0"],
        "risk_labels": ["≥20", "10–19", "1–9", "0"],
        "colors": [OI["blue"], OI["green"], OI["orange"], OI["purple"]],
    },
    {
        "letter": "C",
        "title": "Survival by severe natural tooth loss",
        "group_col": "nt10",
        "levels": ["≥10 natural teeth", "<10 natural teeth"],
        "legend_labels": ["≥10 natural teeth", "<10 natural teeth"],
        "risk_labels": ["≥10", "<10"],
        "colors": [OI["blue"], OI["vermillion"]],
    },
    {
        "letter": "D",
        "title": "Survival by functional reclassification",
        "group_col": "reclass",
        "levels": [
            "Natural teeth ≥20",
            "Natural <20, functional ≥20",
            "Natural <20, functional <20",
        ],
        "legend_labels": [
            "Natural teeth ≥20",
            "Natural <20, functional ≥20",
            "Natural <20, functional <20",
        ],
        "risk_labels": ["NT ≥20", "NT <20, FD ≥20", "NT <20, FD <20"],
        "colors": [OI["blue"], OI["orange"], OI["purple"]],
    },
]

# ============================================================
# Plot
# ============================================================
x_end = 8.7
risk_times = [0, 2, 4, 6, 8]

fig = plt.figure(figsize=(14.8, 11.4))
outer = GridSpec(
    2, 2,
    figure=fig,
    left=0.12,
    right=0.985,
    top=0.965,
    bottom=0.075,
    wspace=0.40,
    hspace=0.34,
)

for idx, panel in enumerate(panels):
    r, c = divmod(idx, 2)

    inner = GridSpecFromSubplotSpec(
        2, 1,
        subplot_spec=outer[r, c],
        height_ratios=[4.25, 1.55],
        hspace=0.10,
    )

    ax = fig.add_subplot(inner[0])
    risk_ax = fig.add_subplot(inner[1])

    for level, leg_label, color in zip(
        panel["levels"], panel["legend_labels"], panel["colors"]
    ):
        sub = d.loc[d[panel["group_col"]] == level]
        x, s, lower, upper = km_with_loglog_ci(
            sub["followup_years"].to_numpy(),
            sub["death_event"].to_numpy(),
            x_end=x_end,
        )

        ax.fill_between(
            x, lower, upper,
            step="post",
            color=color,
            alpha=0.16,
            linewidth=0,
        )
        ax.step(
            x, s,
            where="post",
            color=color,
            linewidth=2.2,
            label=leg_label,
        )

    ax.set_xlim(0, x_end)
    ax.set_ylim(0.70, 1.005)
    ax.set_xticks(risk_times)
    ax.set_yticks([0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00])

    ax.set_xlabel("")
    ax.set_ylabel("Survival probability", fontsize=11.8)
    ax.set_title(panel["title"], fontsize=13.6, fontweight="bold", pad=9)
    ax.tick_params(axis="x", labelsize=10.5, pad=5)
    ax.tick_params(axis="y", labelsize=10.2)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        -0.145, 1.07, panel["letter"],
        transform=ax.transAxes,
        fontsize=18.5,
        fontweight="bold",
        ha="left",
        va="top",
        clip_on=False,
    )

    _, pval = multigroup_logrank(d, panel["group_col"], panel["levels"])
    ptxt = "Log-rank $P$<0.001" if pval < .001 else f"Log-rank $P$={pval:.3f}"
    ax.text(
        0.985, 0.955, ptxt,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=10.3,
        bbox=dict(boxstyle="square,pad=0.25", facecolor="white", edgecolor="none", alpha=0.9),
        zorder=10,
    )

    ax.legend(
        loc="lower left",
        frameon=False,
        fontsize=9.4,
        handlelength=2.8,
        borderaxespad=0.45,
        labelspacing=0.28,
    )

    # Risk table
    risk_ax.set_xlim(0, x_end)
    risk_ax.set_ylim(0, 1)
    risk_ax.axis("off")

    label_x = -0.065
    if panel["group_col"] == "reclass":
        bar_x0, bar_x1 = -0.335, -0.275   # long labels: keep the colour key clear of the text
    else:
        bar_x0, bar_x1 = -0.245, -0.185

    risk_ax.text(
        label_x, 0.73, "Number at risk",
        transform=risk_ax.transAxes,
        ha="right",
        va="center",
        fontsize=10.2,
        fontweight="bold",
        clip_on=False,
    )

    nrows = len(panel["levels"])
    if nrows == 4:
        ys = [0.54, 0.39, 0.24, 0.09]
    elif nrows == 3:
        ys = [0.50, 0.30, 0.10]
    else:
        ys = [0.45, 0.15]

    for level, risk_label, color, y in zip(
        panel["levels"], panel["risk_labels"], panel["colors"], ys
    ):
        sub = d.loc[d[panel["group_col"]] == level]
        counts = n_at_risk(sub, risk_times)

        risk_ax.plot(
            [bar_x0, bar_x1], [y, y],
            transform=risk_ax.transAxes,
            color=color,
            linewidth=2.5,
            clip_on=False,
        )

        risk_ax.text(
            label_x, y, risk_label,
            transform=risk_ax.transAxes,
            ha="right",
            va="center",
            fontsize=8.9,
            clip_on=False,
        )

        for t, count in zip(risk_times, counts):
            risk_ax.text(
                t, y, f"{count:,}",
                ha="center",
                va="center",
                fontsize=9.3,
            )

    risk_ax.text(
        x_end / 2, -0.12, "Follow-up time, years",
        ha="center",
        va="top",
        fontsize=11.2,
        clip_on=False,
    )

fig.text(
    0.12, 0.018,
    "Note: y-axis truncated at 0.70.",
    ha="left",
    va="bottom",
    fontsize=9.3,
)

# ============================================================
# Save
# ============================================================
fig.savefig(
    out_png,
    dpi=300,
    bbox_inches="tight",
    facecolor="white",
)

fig.savefig(
    out_tiff,
    dpi=900,
    bbox_inches="tight",
    facecolor="white",
    pil_kwargs={"compression": "tiff_lzw"},
)

plt.close(fig)
