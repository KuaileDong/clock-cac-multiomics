"""提取开发集全基因组数据。"""
from pathlib import Path
import numpy as np, pandas as pd, gzip

root = Path(__file__).resolve().parents[2]
d = root / "data/processed"
out = d / "molecular"
m = pd.read_csv(root / "results/qc/MESA.csv", index_col=0)
m = m[m.pass_qc & ~m.holdout & m.cac.notna()]
assert len(m) == 943 and m.index.is_unique
m.to_csv(out / "dev.csv")
y = pd.read_pickle(d / "cohorts/MESA_RNA.pkl")[m.index.astype(str)]
y.to_csv(out / "rna.tsv", sep="\t", index_label="gene", float_format="%.7g")
with gzip.open(next((root / "data").rglob("GSE56046_meth*gz")), "rt") as f, open(
    out / "m.bin", "wb"
) as dest, open(out / "cg.txt", "w") as names:
    h = f.readline().strip().split("\t")[1:]
    idx = pd.Index([int(s.split(".")[0]) for s in h[::2]]).get_indexer(m.index)
    assert idx.min() >= 0
    for j, a in enumerate(
        pd.read_csv(
            f,
            sep="\t",
            header=None,
            index_col=0,
            chunksize=2500,
            dtype={i: "float32" for i in range(1, len(h) + 1)},
        )
    ):
        x = a.values[:, 2 * idx].copy()
        p = a.values[:, 2 * idx + 1]
        x[(p > 0.01) | (p < 0) | ~np.isfinite(p) | ~np.isfinite(x)] = np.nan
        mask = (
            a.index.str.startswith("cg")
            & (np.isfinite(x).mean(1) >= 0.98)
            & (np.nanstd(x, axis=1) > 0.0001)
        )
        x = x[mask]
        i, k = np.where(np.isnan(x))
        x[i, k] = np.nanmean(x, axis=1)[i]
        x.tofile(dest)
        names.writelines(s + "\n" for s in a.index[mask])
        if j % 20 == 0:
            print(j, flush=True)
