"""冻结模型的留出评价与PESA分级关联。"""
from train import *
import hashlib, statsmodels.api as sm
from statsmodels.miscmodels.ordinal_model import OrderedModel
from statsmodels.stats.multitest import multipletests

lock = json.loads((o / "frozen.json").read_text())
cfg = lock["config"]
winner = lock["winner"]
assert winner == "MG" and lock["single"] == "NNM"
s = o / "models"
s.mkdir(exist_ok=True)
test = m.index[m.pass_qc & m.holdout & m.cac.notna()]
ext = e.index[e.pass_qc]
assert len(test) == 198 and len(ext) == 391 and not set(test) & set(dev)
f = evaluate(cfg, grid(dev, test.append(ext), s), test.append(ext))
for n, x in enumerate(X):
    v = x.loc[dev]
    sd = v.std(ddof=0)
    ok = sd[(sd > 1e-7) & (v.isna().mean() <= 0.05)]
    if n == 2:
        ok = ok.nlargest(250)
    pd.DataFrame({"mean": v[ok.index].mean(), "sd": ok}).to_csv(s / f"transform{n}.csv")
f["age_equiv"] = 39.1 + 7.25 * f.pred
a = f[f.id.isin(test)].copy()
a["z"] = a.id.map(z)
a.to_csv(o / "test.csv", index=False)
metrics(a).to_csv(o / "test_metrics.csv", index=False)
rng = np.random.default_rng(878)
idx = rng.integers(0, len(test), (2000, len(test)))
P = a.pivot(index="id", columns="model", values="pred")
L = P.sub(z.loc[P.index], axis=0) ** 2
rows = []
for k, j in [
    ("NN", "NNM"),
    ("MG", "M"),
    ("MG", "NN"),
    ("MG", "Null"),
    ("MG", "Genes"),
    ("Stack", "MG"),
    ("NN", "Early"),
    ("NN", "MR"),
]:
    v = (L[k] - L[j]).to_numpy()
    b = v[idx].mean(1)
    rows.append(
        [
            k,
            j,
            v.mean(),
            *np.quantile(b, [0.025, 0.975]),
            (1 + sum(abs(b - v.mean()) >= abs(v.mean()))) / 2001,
        ]
    )
r = pd.DataFrame(rows, columns="A B delta low high p".split())
r.loc[1:, "holm"] = multipletests(r.p[1:], method="holm")[1]
r.to_csv(o / "contrasts.csv", index=False)
extf = f[f.id.isin(ext)].copy()
extf.to_csv(o / "external.csv", index=False)
Y = (
    e.loc[ext, "pesa score"]
    .map({"No": 0, "Focal": 1, "Intermediate": 2, "Generalized": 3})
    .astype(int)
)
devf = pd.read_csv(o / "nested.csv")
rows = []
for nm in ["MG", "NN", "M", "Genes", "MR"]:
    u = extf[extf.model == nm].set_index("id").loc[ext, "pred"]
    v = devf[devf.model == nm].pred
    age = e.loc[ext, "age"].astype(float) - 48
    A = pd.DataFrame(
        dict(
            score=(u - v.mean()) / v.std(),
            age=age,
            age2=age**2,
            male=(e.loc[ext, "gender"] == "Male").astype(float),
        )
    )
    fit = OrderedModel(Y, A, distr="logit").fit(method="bfgs", maxiter=1000, disp=False)
    assert fit.mle_retvals["converged"]
    for j in range(4):
        g = (
            fit
            if not j
            else sm.Logit((Y >= j).astype(int), sm.add_constant(A)).fit(disp=False)
        )
        rows.append(
            [
                nm,
                j,
                u.mean(),
                u.std(),
                v.mean(),
                v.std(),
                np.exp(g.params.score),
                *np.exp(g.conf_int().loc["score"]),
                g.pvalues.score,
            ]
        )
pd.DataFrame(
    rows,
    columns="model threshold target_mean target_sd source_mean source_sd OR low high p".split(),
).to_csv(o / "PESA.csv", index=False)
