"""计算冻结网络的积分梯度。"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "modeling"))
from train import *

save = root / "results/molecular"
folder = o / "models"
A = [t.tensor(x) for x in trans(dev, dev[:0])[:2]]
names = np.concatenate(
    [
        pd.read_csv(folder / f"transform{i}.csv", index_col=0).index.values
        for i in range(2)
    ]
)
assert len(names) == sum(x.shape[1] for x in A)
models = []
for i in [1, 2, 3]:
    net = Net([x.size(1) for x in A], False)
    net.load_state_dict(
        t.load(folder / f"net0_{i}_20.pt", map_location="cpu", weights_only=True)
    )
    net.eval()
    models.append(net)


def out(x):
    v = [model(x) for model in models]
    p = t.stack([i.sigmoid() for i, j in v]).mean(0)
    g = t.stack([j.exp() for i, j in v]).mean(0)
    return [p, g, p * g]


res = pd.DataFrame(
    {"feature": names, "type": ["M"] * A[0].size(1) + ["RNA"] * A[1].size(1)}
)
for k, n in enumerate(["prob", "severity", "joint"]):
    sums = [t.zeros_like(x) for x in A]
    for alpha in (np.arange(96) + 0.5) / 96:
        W = [(x * float(alpha)).requires_grad_() for x in A]
        g = t.autograd.grad(out(W)[k].sum(), W)
        for j in range(2):
            sums[j] += g[j] * A[j] / 96
    ig = t.cat(sums, 1)
    delta = out(A)[k] - out([x * 0 for x in A])[k]
    print(n, "mean completeness error", abs(ig.sum(1) - delta).mean().item())
    if k == 1:
        ig = ig[z.loc[dev].values > 0]
    res[n] = ig.abs().mean(0).numpy()
res.to_csv(save / "IG.csv", index=False)
