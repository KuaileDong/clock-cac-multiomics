"""在留出样本和PESA中复核甲基化与表达关联。"""
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import t
from statsmodels.stats.multitest import multipletests

root = Path(__file__).resolve().parents[2]
o = root / "results/molecular"
d = root / "data/processed/cohorts"
e = pd.read_csv(o / "eQTM.csv")
e = e[e.FDR < 0.05]
for name in ["MESA", "PESA"]:
    m = pd.read_csv(root / f"results/qc/{name}.csv", index_col=0)
    m.index = m.index.astype(str)
    if name == "MESA":
        m = m[m.holdout & m.cac.notna()]
    x = pd.read_pickle(d / f"{name}_M.pkl")
    y = pd.read_pickle(d / f"{name}_RNA.pkl")
    a = e[e.id.isin(x.index) & e.gene.isin(y.index)].copy()
    adj = pd.get_dummies(
        m.racegendersite if name == "MESA" else m.gender, drop_first=True, dtype=float
    )
    Q = np.linalg.qr(np.c_[np.ones(len(m)), m.age, m.age**2, adj])[0]

    def unit(D):
        v = D[m.index].T
        v = v.fillna(v.mean()).values
        v = v - Q @ (Q.T @ v)
        return v / np.linalg.norm(v, axis=0)

    a["rep"] = (unit(x.loc[a.id]) * unit(y.loc[a.gene])).sum(0)
    a = a[np.isfinite(a.rep)].copy()
    df = len(m) - Q.shape[1] - 1
    a["repP"] = 2 * t.sf(abs(a.rep) * np.sqrt(df / (1 - a.rep**2)), df)
    a["repQ"] = multipletests(a.repP, method="fdr_bh")[1]
    print(
        name,
        len(a),
        (a.rep * a.r > 0).sum(),
        ((a.rep * a.r > 0) & (a.repQ < 0.05)).sum(),
    )
    a.to_csv(o / f"rep_{name}.csv", index=False)
