"""按两个替换顺序分解预测误差。"""
import csv, random, statistics as st, math
from pathlib import Path

base = Path(__file__).resolve().parents[2]
a = list(csv.DictReader(open(base / "results/prediction/test.csv")))


def model(k):
    return {
        v["id"]: tuple(float(v[j]) for j in ["p", "mu", "z"])
        for v in a
        if v["model"] == k
    }


A, B = model("NN"), model("NNM")
assert len(A) == 198 and A.keys() == B.keys()
rows = []
for i, (p, u, z) in A.items():
    q, v, y = B[i]
    assert y == z
    a0, b, c, d = [(w - z) ** 2 for w in [q * v, p * v, q * u, p * u]]
    rows.append(
        (
            (b - a0 + d - c) / 2,
            (c - a0 + d - b) / 2,
            d - a0,
            (p - (z > 0)) ** 2 - (q - (z > 0)) ** 2,
            (u - z) ** 2 - (v - z) ** 2 if z else None,
        )
    )
rng = random.Random(4236)


def means(r):
    return [sum(x) / len(x) for t in zip(*r) for x in [[j for j in t if j != None]]]


bs = list(zip(*(means(rng.choices(rows, k=len(rows))) for _ in range(5000))))
res = []
for label, x, s in zip(
    ["概率替换", "程度替换", "联合替换", "Brier 差", "阳性 MSE 差"], means(rows), bs
):
    l = st.quantiles(s, n=40, method="inclusive")
    res.append([label, *["%.4f" % k for k in [x, l[0], l[-1]]]])
with open(base / "results/prediction/branch_decomposition.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(["component", "delta", "lo", "hi"])
    w.writerows(res)
print(res)
for k in ["NNM", "NN", "MG", "Stack"]:
    t = [(u, z) for p, u, z in model(k).values() if z]
    x, y = zip(*t)
    print(
        k,
        len(t),
        st.stdev(x),
        float(__import__("numpy").corrcoef(x, y)[0, 1]),
        float(__import__("numpy").polyfit(x, y, 1)[0]),
    )
