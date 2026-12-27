"""从GEO矩阵头和实际列名建立供体配对，禁止按年龄或性别猜测。"""
import argparse
import csv
import gzip
from pathlib import Path
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def read_metadata(p):
    rows = []
    with gzip.open(p, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                rows.append(next(csv.reader([line], delimiter="\t")))
    n = len(next(r for r in rows if r[0] == "!Sample_geo_accession")) - 1
    out = [{} for _ in range(n)]
    for row in rows:
        key = row[0].removeprefix("!Sample_")
        if key in ("title", "geo_accession", "platform_id", "source_name_ch1"):
            for d, v in zip(out, row[1:]):
                d[key] = v
        elif key == "characteristics_ch1":
            for d, v in zip(out, row[1:]):
                if ": " in v:
                    k, value = v.split(": ", 1)
                    d[k.lower()] = value
    return pd.DataFrame(out)


def prepare(from_dir=None):
    source = Path(from_dir) if from_dir else ROOT / "data/raw"
    dest = ROOT / "data/metadata"
    dest.mkdir(parents=True, exist_ok=True)

    def find(n):
        return next(source.rglob(n))

    for accession in ["GSE56045", "GSE56046", "GSE56581"]:
        m = read_metadata(find(accession + "_series_matrix.txt.gz"))
        m["donor_id"] = m.title.str.extract(r"^(\d+)", expand=False)
        assert m.donor_id.notna().all() and m.donor_id.is_unique
        m.to_csv(dest / (accession + "_metadata.csv"), index=False)
    p = read_metadata(find("GSE220622_series_matrix.txt.gz"))
    p["donor_id"] = p.title.str.extract(r"(SUAZ_\d+)", expand=False)
    p["rna_column"] = p.donor_id + "_v1"
    with gzip.open(find("GSE221615_normalizedCounts.tsv.gz"), "rt") as f:
        cols = next(csv.reader(f, delimiter="\t"))
    assert p.donor_id.is_unique and set(p.rna_column).issubset(cols) and len(p) == 391
    p.to_csv(dest / "PESA_pairing_manifest.csv", index=False)
    p = read_metadata(find("GSE193140_series_matrix.txt.gz"))
    p["donor_id"] = p.title.str.replace(r"^ATAC_", "", regex=True)
    with gzip.open(find("GSE193141_rna_counts_011622.csv.gz"), "rt") as f:
        rc = next(csv.reader(f))
    with gzip.open(find("GSE193140_atac_counts_qval_0.05.txt.gz"), "rt") as f:
        ac = f.readline().split()
    p["rna_column"] = "RNA_" + p.donor_id
    p["atac_count_columns"] = p.donor_id.map(
        lambda x: ";".join(v for v in ac[3:] if v.startswith(x + "_"))
    )
    p = p[p.rna_column.isin(rc) & p.atac_count_columns.ne("")]
    assert len(p) == 157 and p.donor_id.is_unique
    p.to_csv(dest / "ATAC_RNA_pairing_manifest.csv", index=False)
    print("Metadata and pairing manifests ready")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--from-dir")
    args = p.parse_args()
    prepare(args.from_dir)
