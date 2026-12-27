"""按实测钙化状态比较配对预测误差。"""
from pathlib import Path
import csv, statistics as st

root = Path(__file__).resolve().parents[2]
base = root / "results/prediction"
out = []
for name in ["nested", "test"]:
    r = list(csv.DictReader(open(base / (name + ".csv"))))

    def get(k):
        return {a["id"]: a for a in r if a["model"] == k}

    A, B = get("NN"), get("NNM")
    assert A.keys() == B.keys() and len(A) == (943 if name == "nested" else 198)
    for group in ["all", "zero", "positive"]:
        v = []
        for i, a in A.items():
            z = float(a["z"])
            assert z == float(B[i]["z"])
            if group != "all" and (group == "positive") != (z > 0):
                continue
            v.append((float(a["pred"]) - z) ** 2 - (float(B[i]["pred"]) - z) ** 2)
        n = len(v)
        out.append(
            [
                name,
                group,
                n,
                sum(x < 0 for x in v),
                st.mean(v),
                st.median(v),
                sum(v) / len(A),
                (sum(v) - max(v)) / (n - 1),
                (sum(v) - min(v)) / (n - 1),
            ]
        )
        print(out[-1])
with open(base / "stratified_prediction_errors.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        "sample stratum n improved mean median contribution loo_min loo_max".split()
    )
    w.writerows(out)
