"""RNA置换、训练轨迹与固定惩罚敏感性分析。"""
from train import *
from sklearn.metrics import mean_squared_error

rows = []
sens = []
for fold, (i, j) in enumerate(split(dev, 5)):
    M, R, G = trans(i, j)
    n = len(i)
    y = z.loc[i].values
    v = z.loc[j].values
    for rep in range(-2, 20):
        A = R.copy()
        if rep >= 0:
            A[:n] = np.random.default_rng(
                22 if rep == 0 else 100 * rep + fold
            ).permutation(A[:n])
        for ep, pred in neural([M, A], y, init=rep != -2).items():
            for subset, f, Y in [("train", pred[:n], y), ("test", pred[n:], v)]:
                p, g = f.T
                pos = Y > 0
                rows.append(
                    [
                        fold,
                        rep,
                        ep,
                        subset,
                        len(f),
                        np.mean((p * g - Y) ** 2),
                        np.mean((p - pos) ** 2),
                        np.mean(abs(g[pos] - Y[pos])),
                        g[pos].mean(),
                        Y[pos].mean(),
                    ]
                )
    pd.DataFrame(
        rows, columns="fold rep epoch subset n MSE Brier MAEpos fitted actual".split()
    ).to_csv(o / "trajectory.csv", index=False)
    # Fixed-penalty sensitivity analyses, no holdout
    from sklearn.preprocessing import OneHotEncoder

    C = pd.get_dummies(m.loc[i.append(j), "racegendersite"].astype(str)).to_numpy(float)
    age = m.loc[i.append(j), "age"].to_numpy()
    age = (age - age[:n].mean()) / age[:n].std()
    C = np.c_[age, age**2, C] * 12
    for nm, X in [
        ("baseline", C),
        ("adjusted", np.c_[C, M, R]),
        ("standard", np.c_[M, R]),
        ("M_only", M),
        ("RNA_only", R),
        ("raw_rank_genes", np.c_[M, G]),
        ("strict_clip", np.c_[M, R].clip(-2, 2)),
        ("trim99", np.c_[M, R]),
        ("lognormal", np.c_[M, R]),
        ("rawGamma", np.c_[M, R]),
        ("constant_pos", np.c_[M, R]),
    ]:
        keep = y <= np.quantile(y, 0.99) if nm == "trim99" else np.ones(n, bool)
        pos = keep & (y > 0)
        p = (
            LogisticRegression(C=0.001, max_iter=500)
            .fit(X[:n][keep], y[keep] > 0)
            .predict_proba(X[n:])[:, 1]
        )
        g = GammaRegressor(alpha=1, max_iter=500).fit(X[:n][pos], y[pos]).predict(X[n:])
        if nm == "constant_pos":
            g[:] = y[pos].mean()
        if nm == "lognormal":
            L = np.log(np.expm1(y[pos]))
            fit = Ridge(alpha=1000).fit(X[:n][pos], L)
            sd = np.std(L - fit.predict(X[:n][pos]))
            nodes, weights = np.polynomial.hermite.hermgauss(40)
            g = (
                np.logaddexp(0, fit.predict(X[n:])[:, None] + sd * np.sqrt(2) * nodes)
                @ weights
                / np.sqrt(np.pi)
            )
        if nm == "rawGamma":
            from scipy.stats import gamma

            Y = np.expm1(y[pos])
            fit = GammaRegressor(alpha=10, max_iter=500).fit(X[:n][pos], Y)
            k = 1 / np.mean((Y / fit.predict(X[:n][pos]) - 1) ** 2)
            g = np.log1p(
                fit.predict(X[n:])[:, None]
                * gamma.ppf((np.arange(1000) + 0.5) / 1000, k, scale=1 / k)
            ).mean(1)
        sens.extend(zip(j, [nm] * len(j), p, g, p * g, v))
    print(fold, flush=True)
f = pd.DataFrame(sens, columns="id model p mu pred z".split())
f.to_csv(o / "sensitivity_oof.csv", index=False)
metrics(f).to_csv(o / "sensitivity.csv", index=False)
