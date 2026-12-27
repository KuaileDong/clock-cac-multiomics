"""核对论文中的关键数值；不重新训练模型。"""
from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


pred = ROOT / "expected/prediction"
mol = ROOT / "expected/molecular"
m = {r["model"]: r for r in rows(pred / "test_metrics.csv")}
assert abs(float(m["NN"]["MSE"]) - 5.4831305905476455) < 1e-10
assert abs(float(m["NNM"]["MSE"]) - 5.73487528877732) < 1e-10
contrast = rows(pred / "contrasts.csv")[0]
assert contrast["A"] == "NN" and contrast["B"] == "NNM"
assert (
    abs(float(contrast["delta"]) - (float(m["NN"]["MSE"]) - float(m["NNM"]["MSE"])))
    < 1e-10
)
assert len(rows(mol / "replicated10.csv")) == 10
assert len(rows(mol / "IG.csv")) == 898
assert len(json.loads((ROOT / "expected/modules.json").read_text())) == 48
print(
    "Saved results verified: 10 replicated pairs, 850 CpGs + 48 pathways, holdout MSE difference -0.251745."
)
