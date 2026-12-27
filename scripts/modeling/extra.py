"""人口学基准、概率校准及比例优势检验。"""
from train import *
import statsmodels.api as sm
from scipy.stats import chi2
from sklearn.preprocessing import OneHotEncoder
from sklearn.metrics import roc_curve
from scipy.special import logit

test = m.index[m.pass_qc & m.holdout & m.cac.notna()]
rows = []
for i, j in list(split(dev, 5)) + [(dev, test)]:
    M, R, G = trans(i, j)
    n = len(i)
    y = z.loc[i].values
    pos = y > 0
    V = m.loc[i.append(j)]
    age = (V.age - V.age[:n].mean()) / V.age[:n].std()
    cat = (
        OneHotEncoder(handle_unknown="ignore", sparse_output=False)
        .fit(V.iloc[:n][["racegendersite"]])
        .transform(V[["racegendersite"]])
    )
    C = np.c_[age, age**2, cat] * 12
    for name, x in [("Age", C[:, :2]), ("Base", C), ("BaseMG", np.c_[C, M, G])]:
        p = (
            LogisticRegression(C=0.001, max_iter=500)
            .fit(x[:n], pos)
            .predict_proba(x[n:])[:, 1]
        )
        g = GammaRegressor(alpha=1, max_iter=500).fit(x[:n][pos], y[pos]).predict(x[n:])
        rows.extend(
            zip(
                j,
                [name] * len(j),
                p,
                g,
                p * g,
                z.loc[j],
                ["test" if len(j) == 198 else "dev"] * len(j),
            )
        )
f = pd.DataFrame(rows, columns="id model p mu pred z phase".split())
f.to_csv(o / "clinical.csv", index=False)
for k, v in f.groupby("phase"):
    print(k, metrics(v))
a = pd.read_csv(o / "test.csv")
rng = np.random.default_rng(234)
rows = []
for name, w in a.groupby("model"):
    if name == "Direct":
        continue
    Y = w.z.values
    D = Y > 0
    P = w.p.values
    G = w.mu.values
    fit = sm.Logit(D, sm.add_constant(logit(P))).fit(disp=False)
    idx = rng.integers(0, len(Y), (2000, len(Y)))
    loss = (P * G - Y) ** 2
    rows.append(
        [
            name,
            *np.quantile(loss[idx].mean(1), [0.025, 0.975]),
            *fit.params,
            abs(w.pred - w.z).mean() * 7.25,
            np.mean((G[D] - Y[D]) ** 2),
            np.mean(G[D] - Y[D]),
            1 - loss.mean() / np.mean((Y - z.loc[dev].mean()) ** 2),
        ]
    )
pd.DataFrame(
    rows, columns="model low high intercept slope ageMAE MSEpos biasPos R2".split()
).to_csv(o / "calibration.csv", index=False)
# Joint threshold-slope diagnostic using clustered stacked binary logits
U = pd.read_csv(o / "external.csv")
U = U[U.model == "MG"].set_index("id").loc[e.index]
Y = (
    e["pesa score"]
    .map({"No": 0, "Focal": 1, "Intermediate": 2, "Generalized": 3})
    .values
)
age = e.age.values - 48
A = np.c_[np.ones(len(Y)), U.pred, age, age**2, (e.gender == "Male").astype(int)]
from scipy.linalg import block_diag

fit = sm.GLM(
    np.concatenate([Y >= j for j in [1, 2, 3]]).astype(int),
    block_diag(A, A, A),
    family=sm.families.Binomial(),
).fit(cov_type="cluster", cov_kwds={"groups": np.tile(np.arange(len(Y)), 3)})
H = np.eye(15)
B = np.r_[H[1:5] - H[6:10], H[6:10] - H[11:15]]
for name, T in [("global", B), ("score", B[[0, 4]])]:
    print(name, fit.wald_test(T, scalar=True).pvalue)
df = pd.read_csv(o / "trajectory.csv")
s = (
    df[df.subset == "test"]
    .groupby(["epoch", "rep"])
    .apply(lambda x: np.average(x.MSE, weights=x.n), include_groups=False)
    .unstack()
)
print(s[[-1, 0]], s.loc[:, 0:].lt(s[-1], axis=0).sum(1))
s.to_csv(o / "permutation.csv")
v = pd.read_csv(o / "nested.csv")
sd = v[v.model == "MG"].pred.std()
C = np.column_stack(
    [np.tile(U.pred.values / sd, 3), block_diag(*[A[:, [0, 2, 3, 4]]] * 3)]
)
fit2 = sm.GLM(fit.model.endog, C, family=sm.families.Binomial()).fit(
    cov_type="cluster", cov_kwds={"groups": np.tile(np.arange(len(Y)), 3)}
)
print(
    "Common score, threshold-specific covariates",
    np.exp(fit2.params[0]),
    np.exp(fit2.conf_int()[0]),
    fit2.pvalues[0],
)
