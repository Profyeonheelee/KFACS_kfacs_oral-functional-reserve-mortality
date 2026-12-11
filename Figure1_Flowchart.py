import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
plt.rcParams["font.family"] = "Arial"
W, TOP = 125, 160
UNIT = 7.8 / 100                       # inches per unit, same scale as before
fig = plt.figure(figsize=(W * UNIT, 10)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
GREY, BLUE, TAN, EDGE, SAGE = "#EFEFEF", "#DCE3EE", "#F2E4C2", "#333333", "#DCEBD8"
def T(x, y, s, **k): ax.text(x, y, s, **k)
def box(x, y, w, h, txt, fc=GREY, fs=8.4, bold=True):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8", fc=fc, ec=EDGE, lw=0.9))
    if txt: T(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.25)
def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.9, color=EDGE, mutation_scale=8, shrinkA=0, shrinkB=0))
def line(xs, ys): ax.plot(xs, ys, color=EDGE, lw=0.9)
def brace(x, y0, y1, side="right", w=2.0):
    m = (y0 + y1) / 2; s = 1 if side == "right" else -1
    line([x, x + s * w / 2, x + s * w / 2, x + s * w, x + s * w / 2, x + s * w / 2, x], [y1, y1, m + 0.7, m, m - 0.7, y0, y0])
def hbrace(x0, x1, y, h=2.0):          # opens upward, points down
    m = (x0 + x1) / 2
    line([x0, x0, m - 0.7, m, m + 0.7, x1, x1], [y + h, y + h / 2, y + h / 2, y, y + h / 2, y + h / 2, y + h])

# ---------- A: horizontal conceptual framework ----------
T(2, 157.5, "A. Conceptual framework", fontsize=13, fontweight="bold", va="top")
xs = [58, 74.5, 91, 107.5]
for x, t in zip(xs, ["Weight loss /\nnutrition", "Physical frailty\nburden", "Cognition", "Laboratory\nreserve"]):
    box(x, 145, 15, 7, t, fs=8.2)
T(55.5, 148.5, "Covariate domains\nadded sequentially\n(descriptive attenuation,\nnot mediation)", ha="right", va="center", fontsize=7.9, fontweight="bold", linespacing=1.25)
hbrace(58, 122.5, 141.5, 2.6)
arrow(90.25, 141.5, 90.25, 133.3)
box(3, 135, 24, 7, "Remaining natural teeth")
T(15, 131.5, "+", ha="center", va="center", fontsize=12, fontweight="bold")
box(3, 120, 24, 8, "Dental implant-supported\nrestorations")
brace(28.2, 120, 142, "right", 2.2); arrow(30.4, 131, 33, 131)
box(33, 126, 20, 10, "Functional dentition")
arrow(53, 131, 98, 131)
T(75.5, 128.6, "Association before and after adjustment", ha="center", va="center", fontsize=7.4)
box(98, 127, 24.5, 8, "All-cause mortality", fc=TAN)
T(3, 115.5, "Dental implant-supported restorations were incorporated as markers of restored oral function, not as causal treatment exposures.", fontsize=7.2, va="center")
line([0, W], [112.5, 112.5])

# ---------- B: cohort flow (shifted copy of the original panel) ----------
dx, dy = 12.5, 110.5 - 120.5
def B(x, y, w, h, txt, **k): box(x + dx, y + dy, w, h, txt, **k)
def BA(x0, y0, x1, y1): arrow(x0 + dx, y0 + dy, x1 + dx, y1 + dy)
def BL(xs, ys): line([v + dx for v in xs], [v + dy for v in ys])
def BT(x, y, s, **k): T(x + dx, y + dy, s, **k)
T(2, 110.5, "B. Analytic cohort and analysis workflow", fontsize=13, fontweight="bold", va="top")
X = 46.5
B(15, 109, 63, 6.2, "KFACS Wave 1 participants recruited at 10 centers in 2016–2017\nn = 3,014")
BL([X, X], [109, 100.6]); BA(X, 105.1, 56, 105.1); BA(X, 101.5, X, 100.0)
B(56, 102.2, 40, 5.8, "")
BT(76, 106.4, "Excluded  n = 299", ha="center", va="center", fontsize=8.4, fontweight="bold")
BT(76, 103.8, "Dental examination not performed at one of the 10 centers", ha="center", va="center", fontsize=7.0)
B(16, 94.6, 61, 5.4, "Baseline dental / panoramic assessment\nn = 2,715")
BL([X, X], [94.6, 87.6]); BA(X, 89.8, 56, 89.8); BA(X, 88.0, X, 86.4)
B(56, 87.2, 40, 5.2, "")
BT(76, 90.9, "Excluded  n = 3", ha="center", va="center", fontsize=8.4, fontweight="bold")
BT(76, 88.5, "Withdrew consent after baseline", ha="center", va="center", fontsize=7.0)
B(16, 80.6, 61, 5.8, "Baseline dental / panoramic records and mortality follow-up\nn = 2,712")
BL([X, X], [80.6, 79.0]); BL([25, 68], [79.0, 79.0]); BA(25, 79.0, 25, 77.8); BA(68, 79.0, 68, 77.8)
B(5, 74.4, 40, 3.4, "Oral variable availability", fc=SAGE)
B(50, 74.4, 36, 3.4, "Mortality follow-up", fc=SAGE)
B(5, 67.6, 40, 5.4, "Remaining teeth recorded (functional dentition)\nn = 2,700 (99.6%)", fs=8.0)
B(5, 60.8, 40, 5.4, "Implant-supported restoration count recorded\nn = 2,698 (99.5%)", fs=8.0)
B(5, 54.0, 40, 5.4, "Natural teeth calculable\nn = 2,698 (99.5%)", fs=8.0)
BA(25, 74.4, 25, 73.0); BA(25, 67.6, 25, 66.2); BA(25, 60.8, 25, 59.4)
B(50, 66.2, 36, 6.8, "All-cause death events identified\nduring follow-up\nn = 462 (17.0%)", fs=8.0)
B(50, 57.2, 36, 5.4, "Alive or censored at last follow-up\nn = 2,250 (83.0%)", fs=8.0)
BA(68, 74.4, 68, 73.0); BA(68, 66.2, 68, 62.6)
BL([25, 25], [54.0, 51.8]); BL([68, 68], [57.2, 51.8]); BL([25, 68], [51.8, 51.8]); BA(X, 51.8, X, 50.6)
B(16, 45.0, 61, 5.6, "Analyzed after multiple imputation (m = 20)   n = 2,712\n20,474 person-years; mean follow-up 7.5 years")
BA(X, 45.0, X, 43.6)
B(13, 38.0, 67, 5.6, "Repeated dental assessment at Wave 2 available for 2,203 participants;\n2,201 eligible for post hoc landmark analysis", fs=8.0)
BA(X, 38.0, X, 36.8)
# main analyses as a 2 x 2 grid using the full width
y = 36.8 + dy
cx = X + dx
box(cx - 30, y - 3.3, 60, 3.3, "Main analysis", fc=TAN, fs=10); y -= 3.8
L, R_, w = 4, W / 2 + 0.5, W / 2 - 4.5
cells = ["Baseline characteristics according to natural teeth,\nfunctional dentition, and implant-supported restorations",
         "Cox proportional hazards models for all-cause\nmortality according to dentition",
         "Sequential attenuation models for low functional\ndentition and all-cause mortality",
         "Incremental prognostic value beyond a multidimensional\ngeriatric model (Uno’s C, time-dependent AUC)"]
for k, t in enumerate(cells):
    x = L if k % 2 == 0 else R_
    yy = y - 5.4 - (k // 2) * 5.9
    box(x, yy, w, 5.4, t, fc=TAN, fs=8.0)
y = y - 5.4 - 5.9 - 0.5
arrow(cx, y, cx, y - 1.2); y -= 1.2
box(L, y - 5.0, W - 8, 5.0, "Supplementary analyses: oral exposure distributions, variable availability, extended/sensitivity analyses,\nexploratory implant-supported restoration analyses, and post hoc landmark analysis", fc=BLUE, fs=7.8)
T(2, y - 7.4, "KFACS: Korean Frailty and Aging Cohort Study.", fontsize=7.6, va="center")
bottom = y - 9.4
ax.set_xlim(0, W); ax.set_ylim(bottom, TOP)
fig.set_size_inches(W * UNIT, (TOP - bottom) * UNIT)
fig.savefig("Figure1_JPIS.png", dpi=200, facecolor="white")
fig.savefig("Figure1_JPIS.tiff", dpi=900, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
print("size in:", W * UNIT, (TOP - bottom) * UNIT)
