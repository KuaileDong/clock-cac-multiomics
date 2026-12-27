"""在独立ATAC与RNA数据中复核开放染色质关联。"""
from pathlib import Path
import numpy as np, pandas as pd
from pyliftover import LiftOver
from scipy.stats import t, fisher_exact
from statsmodels.stats.multitest import multipletests

root = Path(__file__).resolve().parents[2]
o = root / "results/molecular"


def f(n):
    return next((root / "data").rglob(n))


chain = LiftOver(str(f("hg19ToHg38.over.chain.gz")))
A = pd.read_csv(f("GSE193140_atac*gz"), sep=r"\s+")
r = pd.read_csv(f("GSE193141_rna*gz"))
m = pd.read_csv(f("ATAC_RNA_pairing_manifest.csv"))
assert len(m) == 157 and m.donor_id.is_unique


def cpm(a):
    return np.log1p(a / a.sum() * 1e6)


at = cpm(A.iloc[:, 3:])
at = np.column_stack([at[s.split(";")].mean(axis=1) for s in m.atac_count_columns])
rna = cpm(r.groupby("GeneSymbol")[m.rna_column].sum())
peaks = {}
for c, a in A.groupby("chr"):
    a = a.sort_values("start")
    peaks[str(c).replace("chr", "")] = (a.start.values, a.end.values, a.index.values)
x = pd.read_csv(o / "EWAS_Presence.csv", low_memory=False)
rows = []
for v in x.itertuples():
    c = str(v.chr)
    q = chain.convert_coordinate("chr" + c, int(v.coord) - 1)
    if not q or len(q) != 1 or q[0][0] != "chr" + c or c not in peaks:
        continue
    p = q[0][1]
    a, b, k = peaks[c]
    j = a.searchsorted(p, "right") - 1
    rows.append((v.id, v.gene, c, p, k[j] if j >= 0 and b[j] > p else -1))
x = pd.DataFrame(rows, columns=["id", "gene", "chr", "hg38_0based", "peak"])
print(len(x), (x.peak >= 0).sum(), flush=True)
x.to_csv(o / "ATAC_overlap.csv", index=False)
v = x[(x.peak >= 0) & x.gene.isin(rna.index)].drop_duplicates(["peak", "gene"]).copy()
Q = np.linalg.qr(np.c_[np.ones(len(m)), m.age, m.gender == "M"])[0]


def unit(X):
    X = X - X @ Q @ Q.T
    return X / np.maximum(np.linalg.norm(X, axis=1)[:, None], 1e-10)


v["r"] = (unit(at[v.peak]) * unit(rna.loc[v.gene].values)).sum(1)
v["p"] = 2 * t.sf(abs(v.r) * np.sqrt(153 / (1 - v.r**2)), 153)
v["FDR"] = multipletests(v.p, method="fdr_bh")[1]
v.to_csv(o / "ATAC_RNA.csv", index=False)
print(len(v), (v.FDR < 0.05).sum())
