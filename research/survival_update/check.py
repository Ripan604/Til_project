"""Direct Efron risk-set verification, rank score diagnostics and MSI sensitivity.

Before this script run stromal.py. The validation uses a separate Newton solver
which operates on one record per person. It never constructs start-stop records.
Only the MSI-stratified sensitivity fit additionally uses lifelines here.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm
from lifelines import CoxTimeVaryingFitter
from stromal import OUT, SPLIT, data, split_records


def at_events(frame, terms, strata=None):
    """Collect individual risk sets and Efron failures, midrank tied deaths."""
    times = frame.OS_days.to_numpy()
    deaths = frame.OS.eq(1).to_numpy()
    groups = frame[strata].to_numpy() if strata else np.zeros(len(times))
    n = deaths.sum()
    # The diagnostic tests time interactions of baseline covariates by a
    # centered rank of death time. Use the actual (time-varying) design in
    # computing the nuisance information. Test a common residual trend for
    # stromal grade under the two-interval model, after fitting both slopes.
    baseline = [k for k in terms if k not in ("stromal_early", "stromal_late")]
    if "stromal" not in baseline:
        baseline += ["stromal"]
    z = frame[baseline].to_numpy(float)
    risk = []
    for t in np.unique(times[deaths]):
        alive = times >= t
        event = deaths & (times == t)
        rank = (np.sum(deaths & (times < t)) + 0.5 * event.sum()) / n - .5
        d = frame[baseline].copy()
        d["stromal_early"] = d.stromal * (t <= SPLIT)
        d["stromal_late"] = d.stromal * (t > SPLIT)
        m = d[terms].to_numpy(float)
        for g in np.unique(groups[event]):
            ids = alive & (groups == g)
            risk.append((m[ids], event[ids], rank * z[ids]))
    return risk, baseline


def efron(risk, b, diagnostic=False):
    p = len(b) + diagnostic * risk[0][2].shape[1]
    total, u, h = 0., np.zeros(p), np.zeros((p, p))
    for x, fail, z in risk:
        eta = x @ b
        w = np.exp(eta)
        total += eta[fail].sum()
        m = np.column_stack((x, z)) if diagnostic else x
        u += m[fail].sum(axis=0)
        for j in range(fail.sum()):
            v = w * (1 - fail * j / fail.sum())
            total -= np.log(v.sum())
            v /= v.sum()
            mu = v @ m
            u -= mu
            h += m.T @ (m * v[:, None]) - np.outer(mu, mu)
    return total, u, h


def check(frame, fit, tag, diagnostics, tests, strata=None):
    terms = fit.term.tolist()
    p = len(terms)
    risk, baseline = at_events(frame, terms, strata)
    b = np.zeros(p)
    for _ in range(50):
        ll, u, info = efron(risk, b)
        if np.max(abs(u)) < 1e-9:
            break
        delta = np.linalg.solve(info, u)
        step = 1.
        while step > 1e-6 and efron(risk, b + step * delta)[0] < ll - 1e-11:
            step /= 2.
        b += step * delta
    assert np.max(abs(u)) < 1e-8
    se = np.sqrt(np.diag(np.linalg.inv(info)))
    err = dict(beta_error=np.max(abs(b - fit.beta.to_numpy())),
               se_error=np.max(abs(se - fit.se.to_numpy())),
               loglik_error=abs(ll - fit.loglik.iloc[0]))
    diagnostics.append(dict(**tag, **err))
    assert max(err.values()) < .0002, (tag, err)
    # Efficient score and information for adding centered rank-by-predictor
    # terms at the restricted MLE. This differs from the published lifelines
    # single-term scaled-residual test and is a supplementary model check.
    _, u, info = efron(risk, b, diagnostic=True)
    nuisance = info[p:, :p] @ np.linalg.inv(info[:p, :p])
    score = u[p:] - nuisance @ u[:p]
    cov = info[p:, p:] - nuisance @ info[:p, p:]
    entries = {"global": list(range(len(baseline))),
               "stage_block": [baseline.index("stage_" + k) for k in ["II", "III", "IV"]]}
    entries.update({nm: [i] for i, nm in enumerate(baseline)})
    for term, idx in entries.items():
        v = score[idx]
        stat = v @ np.linalg.solve(cov[np.ix_(idx, idx)], v)
        tests.append(dict(**tag, term=term, statistic=stat, df=len(v), p=chi2.sf(stat, len(v))))


def sensitivity(x, base, strata):
    cols = [c for c in base if c != strata] + ["AI10", "epithelial"]
    d = split_records(x, cols + [strata])
    fit = CoxTimeVaryingFitter().fit(d, id_col="patient_id", start_col="start",
                                    stop_col="stop", event_col="event", strata=[strata])
    hr = []
    for name, s in fit.summary.iterrows():
        hr.append(dict(term=name, n=len(x), deaths=int(x.OS.sum()),
                       loglik=fit.log_likelihood_, beta=s["coef"], se=s["se(coef)"],
                       HR=s["exp(coef)"], lower=s["exp(coef) lower 95%"],
                       upper=s["exp(coef) upper 95%"], p=s["p"]))
    return pd.DataFrame(hr)


def main():
    inputs = data()
    results = pd.read_csv(OUT / "coefficients.csv")
    tests, diagnostics = [], []
    for (cohort, model, form), fit in results.groupby(["cohort", "model", "form"]):
        tag = dict(cohort=cohort, model=model, form=form)
        check(inputs[cohort][0], fit, tag, diagnostics, tests)
    x, base = inputs["MSI"]
    hr = sensitivity(x, base, "MSI_high")
    check(x, hr, dict(cohort="MSI_stratified", model="both", form="split"),
          diagnostics, tests, "MSI_high")
    hr.to_csv(OUT / "MSI_stratified.csv", index=False)
    print(hr.round(6).to_string(index=False))
    d = pd.DataFrame(diagnostics)
    d.to_csv(OUT / "independent_verification.csv", index=False)
    print("Worst discrepancy among", len(d), "Cox fits")
    print(d[["beta_error", "se_error", "loglik_error"]].max())
    t = pd.DataFrame(tests)
    t.to_csv(OUT / "rank_score.csv", index=False)
    print(t.query("model == 'both' and (term == 'global' or p < .05 or term == 'stromal')").round(6).to_string(index=False))


if __name__ == "__main__":
    main()
