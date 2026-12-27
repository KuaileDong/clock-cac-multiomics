"""两部分模型与嵌套交叉验证。"""
from pathlib import Path
import numpy as np, pandas as pd, torch as t, json, sys, joblib
from sklearn.linear_model import Ridge, LogisticRegression, GammaRegressor
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits
from scipy.special import logit
import torch.nn as nn

threadpool_limits(1)
t.set_num_threads(1)
root = Path(__file__).resolve().parents[2]
o = root / "results/prediction"
q = root / "results/qc"
d = root / "data/processed/cohorts"


def read(k):
    m = pd.read_csv(q / (k + ".csv"), dtype={"donor_id": str}, index_col=0)
    m.index = m.index.astype(str)
    return (
        m,
        pd.read_pickle(d / (k + "_M.pkl")).T,
        pd.read_pickle(d / (k + "_RNA.pkl")).T,
    )


def features():
    genes = b.columns.intersection(h.columns)
    cg = a.columns.intersection(c.columns)
    sets = json.loads((root / "data/processed/modules.json").read_text())

    def data(x, y):
        r = y[genes].rank(axis=1, pct=True)
        return x[cg], pd.DataFrame({k: r[g].mean(axis=1) for k, g in sets.items()}), r

    return [pd.concat(pair) for pair in zip(data(a, b), data(c, h))]


def load_data():
    global m, a, b, e, c, h, X, dev, z
    m, a, b = read("MESA")
    e, c, h = read("PESA")
    X = features()
    dev = m.index[m.pass_qc & ~m.holdout & m.cac.notna()]
    z = np.log1p(m.cac)
    assert len(dev) == 943


if __import__("os").environ.get("CAC_SKIP_DATA") != "1":
    load_data()


def trans(i, j):
    """仅在训练索引i估计筛选、均值和标准差。"""
    w = []
    for n, x in enumerate(X):
        v = x.loc[i]
        sd = v.std(ddof=0)
        ok = sd[(sd > 1e-7) & (v.isna().mean() <= 0.05)]
        if n == 2:
            ok = ok.nlargest(250)
        mu = v[ok.index].mean()
        w.append(
            ((x.loc[i.append(j), ok.index] - mu) / ok)
            .fillna(0)
            .clip(-5, 5)
            .values.astype("f")
        )
    return w


class Net(nn.Module):
    def __init__(self, sizes, skip):
        super().__init__()
        self.skip = skip
        self.enc = nn.ModuleList(
            [nn.Sequential(nn.Linear(n, 8), nn.ReLU(), nn.Dropout(0.3)) for n in sizes]
        )
        self.head = nn.Sequential(
            nn.Linear(8 * len(sizes), 8), nn.ReLU(), nn.Linear(8, 2)
        )
        if skip:
            self.lin = nn.Linear(sum(sizes), 2, bias=False)
            nn.init.zeros_(self.lin.weight)

    def forward(self, x):
        a = self.head(t.cat([l(v) for l, v in zip(self.enc, x)], 1))
        if self.skip:
            a = a + self.lin(t.cat(x, 1))
        return a[:, 0], a[:, 1].clamp(-4, 4)


def neural(w, y, skip=False, seeds=(1, 2, 3), diag=None, init=True, save=None):
    n = len(y)
    D = (y > 0).astype(float)
    Y = t.tensor(y, dtype=t.float32)
    B = t.tensor(D, dtype=t.float32)
    W = [t.tensor(f) for f in w]
    X = [f[:n] for f in W]
    res = {}
    for seed in seeds:
        t.manual_seed(seed)
        model = Net([v.shape[1] for v in W], skip)
        if init:
            with t.no_grad():
                model.head[-1].weight.zero_()
                model.head[-1].bias.copy_(
                    t.tensor([logit(D.mean()), np.log(y[D > 0].mean())])
                )
        opt = t.optim.AdamW(
            model.parameters(), lr=0.001 if skip else 0.006, weight_decay=0.05
        )
        for epoch in range(1, 81):
            model.train()
            l, g = model(X)
            loss = (
                nn.functional.binary_cross_entropy_with_logits(l, B)
                + (B * (g + Y * t.exp(-g))).mean()
            )
            opt.zero_grad()
            loss.backward()
            opt.step()
            if epoch in (5, 10, 20, 45, 80):
                model.eval()
                with t.no_grad():
                    l, g = model(W)
                    pred = np.c_[l.sigmoid().numpy(), g.exp().numpy()]
                res.setdefault(epoch, []).append(pred)
                if save is not None:
                    t.save(
                        model.state_dict(), save / f"net{int(skip)}_{seed}_{epoch}.pt"
                    )
    return {k: np.mean(v, axis=0) for k, v in res.items()}


def grid(i, j, save=None):
    y = z.loc[i].values
    n = len(i)
    pos = y > 0
    M, R, G = trans(i, j)
    r = {}

    def add(k, p, g):
        r[k] = np.column_stack((p, g))[n:]

    one = np.ones(len(M))
    add("Null:0", one * pos.mean(), one * y[pos].mean())
    for nm, A in [
        ("M", M),
        ("R", R),
        ("MR", np.c_[M, R]),
        ("Genes", G),
        ("MG", np.c_[M, G]),
        ("Scaled", np.c_[M, R * 4]),
    ]:
        for lam in [100, 1000, 10000]:
            l = LogisticRegression(C=1 / lam, max_iter=300).fit(A[:n], pos)
            p = l.predict_proba(A)[:, 1]
            v = Ridge(alpha=lam).fit(A[:n][pos], y[pos])
            g = v.predict(A).clip(0.01, 10)
            add(nm + ":" + str(lam), p, g)
            if save:
                joblib.dump((l, v), save / f"{nm}_{lam}.pkl")
            if nm == "MR":
                u = GammaRegressor(alpha=lam / 1000, max_iter=300).fit(
                    A[:n][pos], y[pos]
                )
                add("Gamma:" + str(lam), p, u.predict(A))
                direct = Ridge(alpha=lam).fit(A[:n], y)
                add("Direct:" + str(lam), one, direct.predict(A).clip(0, 10))
                if save:
                    joblib.dump((u, direct), save / f"other_{lam}.pkl")
    for nm, W in [
        ("NN", [M, R]),
        ("Skip", [M, R]),
        ("NNM", [M]),
        ("NNR", [R]),
        ("Early", [np.c_[M, R]]),
    ]:
        for ep, v in neural(
            W, y, nm == "Skip", save=save if nm in ["NN", "Skip"] else None
        ).items():
            r[f"{nm}:{ep}"] = v[n:]
    return r


def split(ids, k):
    for a, b in StratifiedKFold(k, shuffle=True, random_state=732).split(
        ids, z.loc[ids] > 0
    ):
        yield ids[a], ids[b]


def tune(ids):
    """内折分别选择阳性概率与阳性程度的参数。"""
    parts = []
    ys = []
    for i, j in split(ids, 3):
        parts.append(grid(i, j))
        ys.extend(z.loc[j])
    y = np.array(ys)
    pos = y > 0
    r = {k: np.concatenate([a[k] for a in parts]) for k in parts[0]}
    cfg = {}
    for nm in sorted(set(k.split(":")[0] for k in r)):
        keys = [k for k in r if k.startswith(nm + ":")]
        if nm == "Direct":
            k = min(keys, key=lambda k: np.mean((r[k][:, 1] - y) ** 2))
            cfg[nm] = [k, k]
            continue
        l = min(keys, key=lambda k: np.mean((r[k][:, 0] - pos) ** 2))
        g = min(keys, key=lambda k: np.mean((r[k][pos, 1] - y[pos]) ** 2))
        cfg[nm] = [l, g]

    def blend(names, head):
        from scipy.optimize import minimize

        A = np.column_stack([r[cfg[n][head]][:, head] for n in names])
        v = pos.astype(float)
        if head:
            A = A[pos]
            v = y[pos]
        w = np.ones(len(names)) / len(names)
        fit = minimize(
            lambda x: np.mean((A @ x - v) ** 2),
            w,
            bounds=[(0, 1)] * len(w),
            constraints={"type": "eq", "fun": lambda x: x.sum() - 1},
            tol=1e-9,
        )
        assert fit.success
        return {cfg[n][head]: float(a) for n, a in zip(names, fit.x)}

    for nm, names in [
        ("Late", ["M", "R", "Null"]),
        ("Stack", ["M", "R", "MR", "MG", "Gamma", "NN", "Skip", "Null"]),
    ]:
        cfg[nm] = [blend(names, h) for h in (0, 1)]
    return cfg


def evaluate(cfg, r, ids):
    rows = []
    for nm, pair in cfg.items():
        p, g = [
            sum(w * r[k][:, h] for k, w in a.items())
            if isinstance(a, dict)
            else r[a][:, h]
            for h, a in enumerate(pair)
        ]
        rows.extend(zip(ids, [nm] * len(ids), p, g, p * g))
    return pd.DataFrame(rows, columns=["id", "model", "p", "mu", "pred"])


def metrics(f):
    rows = []
    for nm, a in f.groupby("model"):
        y = a.z
        pos = y > 0
        rows.append(
            [
                nm,
                ((a.pred - y) ** 2).mean(),
                abs(a.pred - y).mean(),
                roc_auc_score(pos, a.p) if nm != "Direct" else np.nan,
                ((a.p - pos.astype(float)) ** 2).mean() if nm != "Direct" else np.nan,
                abs(a.mu[pos] - y[pos]).mean() if nm != "Direct" else np.nan,
            ]
        )
    return pd.DataFrame(
        rows, columns=["model", "MSE", "MAE", "AUC", "Brier", "MAEpos"]
    ).sort_values("MSE")


if __name__ == "__main__":
    frames = []
    for fold, (i, j) in enumerate(split(dev, 5)):
        cfg = tune(i)
        (o / f"inner{fold}.json").write_text(json.dumps(cfg, indent=2))
        f = evaluate(cfg, grid(i, j), j)
        f["fold"] = fold
        f["z"] = f.id.map(z)
        frames.append(f)
        print(fold, flush=True)
        pd.concat(frames).to_csv(o / "nested.csv", index=False)
    s = metrics(pd.concat(frames))
    s.to_csv(o / "metrics.csv", index=False)
    print(s)
    cfg = tune(dev)
    (o / "frozen.json").write_text(
        json.dumps(
            dict(
                config=cfg,
                primary="NN",
                single=s[s.model.isin(["NNM", "NNR"])].model.iloc[0],
                winner=s[
                    s.model.isin(
                        [
                            "NN",
                            "Skip",
                            "Stack",
                            "Late",
                            "MR",
                            "MG",
                            "Scaled",
                            "Gamma",
                            "Early",
                        ]
                    )
                ].model.iloc[0],
            ),
            indent=2,
        )
    )
