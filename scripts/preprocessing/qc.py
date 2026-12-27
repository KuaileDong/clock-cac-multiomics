"""按公开供体编号配对并进行检测质量筛查。"""
from pathlib import Path
import gzip, pandas as pd, numpy as np, sys

root = Path(__file__).resolve().parents[2]


def file(s):
    return next((root / "data").rglob(s))


out = root / "data/processed/cohorts"
out.mkdir(parents=True, exist_ok=True)
q = root / "results/qc"
q.mkdir(parents=True, exist_ok=True)


def run(k):
    mesa = k == "MESA"
    meta = pd.read_csv(
        file("GSE56045_metadata.csv" if mesa else "PESA_pairing_manifest.csv"),
        dtype={"donor_id": str},
    ).set_index("donor_id", verify_integrity=True)
    if mesa:
        b = pd.read_csv(
            file("GSE56046_metadata.csv"), dtype={"donor_id": str}
        ).set_index("donor_id", verify_integrity=True)
        pd.testing.assert_frame_equal(
            meta[["age", "cac", "plaque"]], b.loc[meta.index, ["age", "cac", "plaque"]]
        )
        meta["holdout"] = meta.index.isin(
            pd.read_csv(file("GSE56581_metadata.csv"), dtype=str).donor_id
        )
        with gzip.open(file("GSE56045_series_matrix.txt.gz"), "rt") as f:
            for l in f:
                if l.startswith("!series_matrix_table_begin"):
                    break
            y = pd.read_csv(f, sep="\t", index_col=0, comment="!", low_memory=False)
        assert set(y.columns) == set(meta.geo_accession)
        y = y[meta.geo_accession]
        y.columns = meta.index
        with gzip.open(file("GPL10558.annot.gz"), "rt") as z:
            skip = next(i for i, l in enumerate(z) if l.startswith("ID\t"))
        anno = pd.read_csv(
            file("GPL10558.annot.gz"),
            skiprows=skip,
            sep="\t",
            comment="#",
            usecols=["ID", "Gene symbol"],
            index_col=0,
        )
        y.index = anno["Gene symbol"].reindex(y.index).values
    else:
        y = pd.read_csv(file("GSE221615_norm*gz"), sep="\t", index_col=1).drop(
            columns="ens_gene"
        )
        assert set(y.columns) == set(meta.rna_column)
        y = y[meta.rna_column]
        y.columns = meta.index
    y = (
        y.loc[y.index.str.fullmatch("[A-Za-z0-9.-]+", na=False)]
        .groupby(level=0)
        .median()
        .astype(float)
    )
    y = y.replace([np.inf, -np.inf], np.nan)
    y.to_pickle(out / (k + "_RNA.pkl"))
    print(k, y.shape, flush=True)
    markers = set()
    for n in ["Horvath1", "PhenoAge", "Hannum"]:
        markers.update(pd.read_csv(file(n + ".csv")).CpGmarker)
    bad = np.zeros(len(meta))
    total = 0
    keep = []
    with gzip.open(
        file("GSE56046_meth*gz" if mesa else "GSE220622_proc*gz"), "rt"
    ) as f:
        h = f.readline().strip().split("\t")[1:]
        ids = [s.split(".")[0] if mesa else s.replace("_meth_v1", "") for s in h[::2]]
        assert len(set(ids)) == len(ids) and set(ids) == set(meta.index)
        assert all(
            v == i + ".detectionPval" if mesa else v == "Detection Pval"
            for i, v in zip(ids, h[1::2])
        )
        for a in pd.read_csv(
            f,
            sep="\t",
            header=None,
            index_col=0,
            chunksize=1500,
            dtype={i: "float32" for i in range(1, len(h) + 1)},
        ):
            z = a.values
            v = z[:, ::2]
            p = z[:, 1::2]
            fail = (p > 0.01) | (p < 0) | ~np.isfinite(p) | ~np.isfinite(v)
            bad += fail.sum(0)
            total += len(a)
            mask = a.index.isin(markers) & a.index.str.startswith("cg")
            if mask.any():
                keep.append(
                    pd.DataFrame(
                        np.where(fail[mask], np.nan, v[mask]),
                        index=a.index[mask],
                        columns=ids,
                    )
                )
            if total % 90000 == 0:
                print(k, total, flush=True)
    x = pd.concat(keep, verify_integrity=True)[meta.index]
    x.to_pickle(out / (k + "_M.pkl"))
    meta["fail"] = pd.Series(bad / total, index=ids)
    meta["rna_missing"] = y.isna().mean()
    meta["rna_sd"] = y.std()
    meta["pass_qc"] = (
        (meta.fail <= 0.05) & (meta.rna_missing <= 0.05) & (meta.rna_sd > 0)
    )
    meta.to_csv(q / (k + ".csv"))
    print(k, total, x.shape, meta.pass_qc.sum(), meta.fail.max(), flush=True)


if __name__ == "__main__":
    run(sys.argv[1])
