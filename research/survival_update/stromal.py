"""Colon overall survival with a common stromal comparator in every model.

Run after paired/manual.py. Both clinical designs use the same local data as
the parent analysis. The time split is retrospective, prompted by diagnostics.
Exports are aggregate only. No prognostic model is used for treatment decisions.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm
from lifelines import CoxPHFitter, CoxTimeVaryingFitter
from lifelines.statistics import proportional_hazard_test

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
SPLIT = 2 * 365.25
CORE = ["age10", "male", "stage_II", "stage_III", "stage_IV"]
MARKERS = {"reference": [], "AI": ["AI10"], "epithelial": ["epithelial"],
           "both": ["AI10", "epithelial"]}


def data():
    frame = pd.read_csv(ROOT.parent / "paired/cache/manual_paired.csv")
    assert len(frame) == frame.patient_id.nunique() == 392 and frame.site.eq("COAD").all()
    x = frame[frame.OS_days.gt(0)].dropna(
        subset=["OS", "age", "stage", "sex", "TIL_pct", "TIL_grade", "stromal_grade"]
    ).copy().reset_index(drop=True)
    assert len(x) == 366 and x.OS.sum() == 79
    assert x.stage.isin(["I", "II", "III", "IV"]).all()
    x["age10"] = (x.age - 65) / 10
    x["male"] = x.sex.map({"MALE": 1, "FEMALE": 0})
    for k in ("II", "III", "IV"):
        x["stage_" + k] = x.stage.eq(k).astype(int)
    x["AI10"] = x.TIL_pct / 10
    x["epithelial"] = x.TIL_grade
    x["stromal"] = x.stromal_grade
    x["MSI_high"] = x.MSI.map({"MSS": 0, "MSI-H": 1, "MSI-H/POLE": 1})
    y = x.dropna(subset=["MSI_high", "differentiation"]).copy().reset_index(drop=True)
    assert len(y) == 340 and y.OS.sum() == 74
    return {"colon": (x, CORE), "MSI": (y, CORE + ["MSI_high", "differentiation"])}


def split_records(x, columns):
    # Intervals (0, 730.5] and (730.5, t]. Subjects who fail earlier have a
    # single record. All other covariate effects remain constant across time.
    early = x[["patient_id", "OS_days", "OS", "stromal"] + columns].rename(
        columns={"OS_days": "stop", "OS": "event"}).copy()
    late = early.loc[early.stop.gt(SPLIT)].copy()
    early["start"], late["start"] = 0.0, SPLIT
    early.loc[early.stop.gt(SPLIT), "event"] = 0
    early["stop"] = early.stop.clip(upper=SPLIT)
    d = pd.concat([early, late], ignore_index=True)
    d["stromal_early"] = d.stromal * d.start.eq(0)
    d["stromal_late"] = d.stromal * d.start.gt(0)
    assert d.event.sum() == x.OS.sum() and d.stop.gt(d.start).all()
    assert np.allclose(d.groupby("patient_id").event.sum(),
                       x.set_index("patient_id").OS.sort_index())
    return d.drop(columns="stromal")


def fit_one(x, columns, tag, coefs, changes):
    a = x[["OS_days", "OS"] + columns + ["stromal"]].copy()
    f = CoxPHFitter().fit(a, duration_col="OS_days", event_col="OS")
    ph = proportional_hazard_test(f, a, time_transform="rank").summary
    d = split_records(x, columns)
    g = CoxTimeVaryingFitter().fit(d, id_col="patient_id", event_col="event",
                                  start_col="start", stop_col="stop")
    for form, model in [("constant", f), ("split", g)]:
        for term, r in model.summary.iterrows():
            coefs.append(dict(**tag, form=form, term=term, beta=r["coef"], se=r["se(coef)"],
                              HR=r["exp(coef)"], lower=r["exp(coef) lower 95%"],
                              upper=r["exp(coef) upper 95%"], p=r["p"],
                              PH_rank_p=ph.at[term, "p"] if form == "constant" else np.nan,
                              loglik=model.log_likelihood_))
    # The paired Wald contrast permits covariance between early and late effects.
    c = pd.Series(0., index=g.params_.index)
    c["stromal_early"] = -1.
    c["stromal_late"] = 1.
    beta = c @ g.params_
    se = np.sqrt(c.values @ g.variance_matrix_.values @ c.values)
    lr = 2 * (g.log_likelihood_ - f.log_likelihood_)
    assert lr >= -1e-6
    y = d.start.gt(0)
    changes.append(dict(
        **tag, split_days=SPLIT, late_at_risk=y.sum(), early_deaths=d.loc[~y, "event"].sum(),
        late_deaths=d.loc[y, "event"].sum(), stromal_PH_rank_p=ph.at["stromal", "p"],
        ratio_late_early=np.exp(beta), lower=np.exp(beta - norm.ppf(.975)*se),
        upper=np.exp(beta + norm.ppf(.975)*se), wald_p=chi2.sf((beta/se)**2, 1),
        split_LR=lr, split_LR_p=chi2.sf(lr, 1)))


def main():
    OUT.mkdir(exist_ok=True)
    coefs, changes = [], []
    for cohort, (x, base) in data().items():
        for name, extra in MARKERS.items():
            tag = dict(cohort=cohort, model=name, n=len(x), deaths=int(x.OS.sum()))
            fit_one(x, base + extra, tag, coefs, changes)
    b = pd.DataFrame(coefs)
    s = pd.DataFrame(changes)
    b.to_csv(OUT / "coefficients.csv", index=False)
    s.to_csv(OUT / "stromal_interaction.csv", index=False)
    print(b.loc[(b.form == "split") & (b.model == "both")].round(5).to_string(index=False))
    print(s.round(6).to_string(index=False))
    ll = b.groupby(["cohort", "form", "model"]).loglik.first().unstack()
    comp = []
    for (cohort, form), loglik in ll.iterrows():
        for ref, added, df in [("reference", "AI", 1), ("reference", "epithelial", 1),
                               ("reference", "both", 2), ("epithelial", "both", 1),
                               ("AI", "both", 1)]:
            lr = 2 * (loglik[added] - loglik[ref])
            assert lr >= -1e-6
            comp.append(dict(cohort=cohort, form=form, reference=ref, larger=added,
                             df=df, lr=lr, p=chi2.sf(lr, df)))
    pd.DataFrame(comp).to_csv(OUT / "nested.csv", index=False)


if __name__ == "__main__":
    main()
