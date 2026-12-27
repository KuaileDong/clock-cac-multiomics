"""预测模型的出版用图，600 dpi，无背景网格。"""
import pandas as pd, numpy as np, matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.metrics import roc_curve

root = Path(__file__).resolve().parents[2]
o = root / "results/prediction"
d = root / "figures/prediction"
mpl.rcParams.update(
    {
        "font.size": 8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#687583",
        "axes.linewidth": 0.65,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "legend.frameon": False,
        "legend.fontsize": 7,
        "axes.labelcolor": "#203045",
        "axes.titlepad": 9,
    }
)
blue, red, teal, gray = "#24588B", "#C24C24", "#008474", "#76849A"


def read(n):
    return pd.read_csv(o / (n + ".csv"))


def start(titles, height=2.85):
    global fig, ax
    fig, ax = plt.subplots(1, 2, figsize=(7.15, height), layout="constrained")
    for k, w in enumerate(ax):
        w.set_title("AB"[k] + "    " + titles[k])
        w.grid(False)
        w.set_axisbelow(True)
    return ax


def save(n):
    from matplotlib.text import Text

    for txt in fig.findobj(match=Text):
        txt.set_color("black")
        txt.set_fontfamily("Times New Roman")
        txt.set_fontsize(max(10.5, txt.get_fontsize() * 1.25))
    for axis in fig.axes:
        axis.tick_params(colors="black")
        for spine in axis.spines.values():
            spine.set_color("black")
    for ext in ("pdf", "png", "svg"):
        fig.savefig(d / (n + "." + ext), dpi=600, bbox_inches="tight")
    plt.close(fig)


a, b = start(["Learning curves", "Training RNA permutation"])
r = read("trajectory")
r = r[r.rep == -1]
for k, col in [("train", gray), ("test", blue)]:
    s = r[r.subset == k].groupby("epoch").MSE.mean()
    a.plot(
        s.index,
        s.values,
        "o-",
        ms=4,
        label="Training" if k == "train" else "Out of fold",
        color=col,
    )
a.set(xlabel="Epoch", ylabel="Mean squared error", xticks=s.index)
a.legend()
s = read("permutation").set_index("epoch")
for i, (k, row) in enumerate(s.iterrows()):
    v = row.iloc[2:].values - row["-1"]
    b.scatter(i + np.linspace(-0.16, 0.16, len(v)), v, s=8, color=blue, alpha=0.6)
    b.plot(i, np.median(v), "D", color=red, ms=4)
b.axhline(0, color=gray, ls="--")
b.set(
    xticks=range(5),
    xticklabels=s.index,
    xlabel="Epoch",
    ylabel="MSE (permuted − paired)",
)
save("F1_diagnostics")
a, b = start(["Joint prediction error", "Paired differences in held-out MSE"], 3.8)
r = read("test_metrics").set_index("model")
v = read("metrics").set_index("model")
y = np.arange(len(r))
a.hlines(y, r.MSE, v.loc[r.index].MSE, color="#BBC5CD")
a.scatter(v.loc[r.index].MSE, y, s=17, c=gray, label="Development")
a.scatter(r.MSE, y, s=17, c=blue, label="Holdout")
a.set(yticks=y, yticklabels=r.index, xlabel="MSE of ln(1 + CAC)")
a.invert_yaxis()
a.legend(loc="upper right")
s = read("contrasts")
y = np.arange(len(s))
b.axvline(0, color=gray, ls="--")
b.hlines(y, s.low, s.high, color=blue)
b.scatter(s.delta, y, c=red, s=17)
b.set(
    yticks=y, yticklabels=s.A + " − " + s.B, xlabel="Difference with 95% bootstrap CI"
)
b.invert_yaxis()
save("F2_models")
a, b = start(["Any coronary calcium", "Probability calibration"])
s = read("test")
for nm, col in [("NN", red), ("MG", blue), ("Stack", teal)]:
    r = s[s.model == nm].copy()
    r["D"] = r.z > 0
    x, y, _ = roc_curve(r.D, r.p)
    a.plot(x, y, color=col, label=nm, lw=1.2)
    v = r.groupby(pd.qcut(r.p, 5), observed=True)[["p", "D"]].mean()
    b.plot(v.p, v.D, "o-", ms=3, color=col, lw=1)
for w in [a, b]:
    w.plot([0, 1], [0, 1], "--", color=gray, lw=0.8)
a.set(xlabel="False positive rate", ylabel="True positive rate")
b.set(xlabel="Mean prediction by quintile", ylabel="Observed proportion")
a.legend()
save("F3_calibration")
a, b = start(
    ["Positive burden in the holdout", "Sensitivity to model assumptions"], 3.3
)
v = s[(s.model == "MG") & (s.z > 0)]
a.scatter(v.mu, v.z, s=10, c=blue, alpha=0.5, edgecolors="none")
a.plot([0, 9], [0, 9], "--", c=gray)
a.set(
    xlabel="MG conditional prediction",
    ylabel="Observed ln(1 + CAC)",
    xlim=(0, 9),
    ylim=(0, 9),
)
r = read("sensitivity")
b.scatter(r.MSE, range(len(r)), color=teal)
b.set(
    yticks=range(len(r)),
    yticklabels=r.model.str.replace("_", " "),
    xlabel="Development MSE",
)
b.invert_yaxis()
save("F4_severity")
a, b = start(["Distribution of the frozen MG score", "PESA disease extent"], 2.95)
for nm, color, name in [
    ("nested", blue, "MESA development"),
    ("test", teal, "MESA holdout"),
    ("external", red, "PESA"),
]:
    r = read(nm)
    u = r[r.model == "MG"].pred
    a.hist(
        u,
        bins=np.linspace(0, 8, 27),
        density=True,
        histtype="step",
        color=color,
        label=name,
        lw=1.35,
    )
a.set(xlabel="Predicted ln(1 + CAC)", ylabel="Density")
a.legend(loc="upper right", fontsize=6)
a.set_ylim(0, 1.04)
r = read("PESA").iloc[1:4]
b.axvline(1, c=gray, ls="--")
b.hlines([2, 1, 0], r.low, r.high, color=blue)
b.scatter(r.OR, [2, 1, 0], s=22, c=red)
b.set(
    yticks=[0, 1, 2],
    yticklabels=["Generalized", "≥ Intermediate", "≥ Focal"],
    xlabel="Adjusted odds ratio per source SD (95% CI)",
    ylim=(-0.6, 2.6),
)
save("F5_external")
