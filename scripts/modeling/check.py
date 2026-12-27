"""样本泄漏检查与分层误差评价。"""
from train import *
import statsmodels.api as sm
from scipy.stats import spearmanr

test = m.index[m.pass_qc & m.holdout & m.cac.notna()]
s = pd.read_csv(o / "test.csv", dtype={"id": str})
r = pd.read_csv(o / "nested.csv", dtype={"id": str})
for f, ids in [(s, test), (r, dev)]:
    assert (
        not f.duplicated(["id", "model"]).any()
        and len(f) == 16 * len(ids)
        and set(f.id) == set(ids)
    )
    assert np.allclose(f.p * f.mu, f.pred) and np.allclose(z.loc[f.id], f.z)
assert set(s.id).isdisjoint(r.id)
T = s[s.model == "MG"].set_index("id")
B = r[r.model == "MG"].set_index("id")
F = pd.concat([T, B])
print("severity", T[T.z > 0][["mu", "z"]].std())
g = m.loc[F.index].dropna(subset=["plaque"]).copy()
g["score"] = F.pred
A = pd.get_dummies(g.racegendersite.astype(str), drop_first=True, dtype=float)
A["score"] = (g.score - g.score.mean()) / g.score.std()
A["age"] = g.age - 60
A["age2"] = A.age**2
A["hold"] = g.holdout.astype(float)
fit = sm.GLM(g.plaque, sm.add_constant(A), family=sm.families.Poisson()).fit(
    cov_type="HC0"
)
print(
    "plaque exploratory",
    len(g),
    np.exp(fit.params.score),
    np.exp(fit.conf_int().loc["score"]),
    fit.pvalues.score,
)
out = []
for name, idx in [
    ("all", test),
    ("age<60", test[m.loc[test].age < 60]),
    ("age>=60", test[m.loc[test].age >= 60]),
    ("nonextreme", test[z.loc[test] <= z.loc[dev].quantile(0.99)]),
]:
    for nm in ["M", "MG", "NN", "NNM", "Stack"]:
        h = s[(s.model == nm) & s.id.isin(idx)]
        out.append(
            [name, nm, len(h), ((h.z - h.pred) ** 2).mean(), abs(h.z - h.pred).mean()]
        )
pd.DataFrame(out, columns="subset model n MSE MAE".split()).to_csv(
    o / "subgroups.csv", index=False
)
v = pd.read_csv(o / "clinical.csv", dtype={"id": str})
X = v[v.phase == "test"].pivot(index="id", columns="model", values="pred")
for k in ["MG", "NN", "Stack"]:
    X[k] = s[s.model == k].set_index("id").pred
E = X.sub(z.loc[X.index], axis=0) ** 2
idx = np.random.default_rng(123).integers(0, len(E), (2000, len(E)))
print("clinical comparisons")
for k in E:
    w = (E[k] - E.Base).to_numpy()
    print(k, w.mean(), np.quantile(w[idx].mean(1), [0.025, 0.975]))
print("OK")
