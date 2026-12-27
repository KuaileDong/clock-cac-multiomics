"""下载公开处理矩阵；已有文件按清单校验后复用。"""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"
ANN = ROOT / "data/annotations"
SERIES = {
    "GSE56045": ("GSE56045_series_matrix.txt.gz",),
    "GSE56046": (
        "GSE56046_series_matrix.txt.gz",
        "GSE56046_methylome_normalized.txt.gz",
    ),
    "GSE56581": ("GSE56581_series_matrix.txt.gz",),
    "GSE220622": (
        "GSE220622_series_matrix.txt.gz",
        "GSE220622_processed_M-value.tsv.gz",
    ),
    "GSE221615": ("GSE221615_normalizedCounts.tsv.gz",),
    "GSE193140": (
        "GSE193140_series_matrix.txt.gz",
        "GSE193140_atac_counts_qval_0.05.txt.gz",
    ),
    "GSE193141": ("GSE193141_rna_counts_011622.csv.gz",),
}


def jobs():
    for accession, files in SERIES.items():
        for name in files:
            kind = "matrix" if "series_matrix" in name else "suppl"
            yield name, f"https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}/{kind}/{name}", RAW / name
    yield "GPL10558.annot.gz", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz", ANN / "GPL10558.annot.gz"
    yield "GPL13534_platform.soft", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=full", RAW / "GPL13534_platform.soft"
    yield "Hallmark_2020.gmt", "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020", ANN / "Hallmark_2020.gmt"
    yield "hg19ToHg38.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz", ANN / "hg19ToHg38.over.chain.gz"


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def download(url, p):
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists():
        return
    part = p.with_suffix(p.suffix + ".part")
    subprocess.run(
        [
            "curl",
            "--fail",
            "--location",
            "--retry",
            "5",
            "--retry-delay",
            "2",
            "--continue-at",
            "-",
            "--output",
            str(part),
            url,
        ],
        check=True,
    )
    part.replace(p)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotation-only", action="store_true")
    args = parser.parse_args()
    expected = {
        r["file"]: r for r in csv.DictReader((ROOT / "data/manifest.csv").open())
    }
    for name, url, p in jobs():
        if args.annotation_only and name.startswith("GSE"):
            continue
        download(url, p)
        if name in expected:
            assert p.stat().st_size == int(expected[name]["bytes"]), (
                name + " size changed"
            )
            assert digest(p) == expected[name]["sha256"], name + " checksum changed"
        print(name, p.stat().st_size)
    if not args.annotation_only:
        from metadata import prepare

        prepare()
    platform = ANN / "GPL13534_platform_table.tsv"
    if not platform.exists():
        with (RAW / "GPL13534_platform.soft").open("r") as src, platform.open(
            "w"
        ) as dst:
            active = False
            for line in src:
                if line.startswith("!platform_table_end"):
                    break
                if active:
                    dst.write(line)
                if line.startswith("!platform_table_begin"):
                    active = True
        if not active:
            raise ValueError("GPL13534 table missing")


if __name__ == "__main__":
    main()
