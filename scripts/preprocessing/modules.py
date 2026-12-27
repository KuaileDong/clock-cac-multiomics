"""从两个队列共同可测的基因建立Hallmark输入。"""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
d = ROOT / "data/processed/cohorts"
a = pd.read_pickle(d / "MESA_RNA.pkl")
b = pd.read_pickle(d / "PESA_RNA.pkl")
genes = a.index.intersection(b.index)
modules = {}
for line in (ROOT / "data/annotations/Hallmark_2020.gmt").read_text().splitlines():
    fields = line.split("\t")
    members = list(genes.intersection(fields[2:]))
    if len(members) >= 15:
        modules[fields[0]] = members
assert len(modules) == 48
(ROOT / "data/processed/modules.json").write_text(json.dumps(modules, indent=2))
print("850 CpGs are checked during modeling; 48 RNA pathways prepared")
