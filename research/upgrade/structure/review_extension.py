"""Post hoc checks in ../REVIEW_EXTENSIONS.md. Requires prepared source caches.
Run after structure/msi.py. No patient-level data are written.
"""
from inputs import get, out, rng
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm, rankdata
import latent
import msi

B = 10_000
RNA_SEED = 26122601
MSI_SEED = 26122602

def check_direct(y, result):
    """Independent unweighted implementation on expanded bootstrap records."""
    n = len(y)
    scores = norm.ppf((rankdata(y[:, :6], axis=0) - 0.5) / n)
    scores = (scores - scores.mean(axis=0)) / scores.std(axis=0)
    for j in range(2):
        grade = y[:, 6 + j].astype(int)
        counts = np.bincount(grade, minlength=4)
        cuts = norm.ppf(np.cumsum(counts + 0.5)[:-1] / (n + 2))
        ref = (scores.T @ (grade - grade.mean())) / n / norm.pdf(cuts).sum()
        np.testing.assert_allclose(ref, result[:, j], atol=1e-11, rtol=0)

def pointwise(values):
    return np.percentile(values, [2.5, 97.5], axis=0)

def common_scale():
    y = latent.source()
    n = len(y)
    assert n == 391
    assert latent.NAMES == ['CD3E', 'CD8A', 'CD3D', 'CD8B', 'PTPRC', 'X', 'E', 'S']
    rg = np.random.Generator(np.random.PCG64(RNA_SEED))
    def moments(w):
        # The last two columns are latent E and S correlations, respectively.
        return latent.targets(y, w)[2][:, :6, 6:8]
    pt = moments(np.ones((1, n)))[0]
    check_direct(y, pt)
    pieces = []
    for k in range(0, B, 100):
        ix = rg.integers(n, size=(100, n))
        # A multinomial count is the multiplicity of an entire patient's row.
        w = np.stack([np.bincount(row, minlength=n) for row in ix]).astype(float)
        block = moments(w)
        if k in [0, 4900, 9900]:
            check_direct(y[ix[0]], block[0])
        pieces.append(block)
    draws = np.concatenate(pieces, axis=0)
    ok = (np.isfinite(draws) & (np.abs(draws) <= 1)).all(axis=(1, 2))
    assert draws.shape == (B, 6, 2) and np.isfinite(pt).all() and (np.abs(pt) <= 1).all()
    est = pt[:, 1] - pt[:, 0]
    d = draws[ok, :, 1] - draws[ok, :, 0]
    deltas = d[:, 5, None] - d[:, :5]
    # No subtraction of marginal interval endpoints.
    l, h = pointwise(d)
    lo, hi = pointwise(deltas)
    records = []
    for i in (5, 0, 1, 2, 3, 4):
        rec = dict(indicator='Saltz' if i == 5 else latent.NAMES[i],
                   n=n, seed=RNA_SEED, replicates=B, valid=int(ok.sum()),
                   r_stromal=pt[i, 1], r_epithelial=pt[i, 0], gap=est[i],
                   gap_lower=l[i], gap_upper=h[i])
        if i != 5:
            rec.update(ai_minus_gene=est[5] - est[i], lower=lo[i], upper=hi[i])
        records.append(rec)
    tab = pd.DataFrame(records)
    tab.to_csv(out / 'common_scale.csv', index=False)
    print(tab.to_string(index=False), flush=True)

def directional_scenario():
    d = get()
    assert d.MSI.isna().sum() + d.MSI.isin(['MSS','MSI-H','MSI-H/POLE','POLE']).sum() == len(d)
    a = d.loc[d.MSI.isin(['MSI-H','MSI-H/POLE']), msi.cols].to_numpy(float)
    b = d.loc[d.MSI.eq('MSS'), msi.cols].to_numpy(float)
    unknown = int(d.MSI.isna().sum())
    pole = int(d.MSI.eq('POLE').sum())
    assert [len(a),len(b),unknown,pole] == [61,302,18,11]
    assert len(a) + len(b) + pole + unknown == len(d)
    interaction = json.loads((out / 'interaction.json').read_bytes())
    settings = json.loads((out / 'copula.json').read_bytes())
    delta = interaction['estimate']
    assert abs((msi.ranks(a[None]) - msi.ranks(b[None]))[0] - delta) < 1e-12
    x = np.vstack((a,b))
    freq = np.stack([np.bincount(x[:, i].astype(int), minlength=4) for i in (1,2)]) / len(x)
    np.testing.assert_array_equal(freq, settings['frequencies'])
    assert settings['reps'] == msi.B == B and settings['null_valid'] == B
    cutoff = settings['cutoff']
    null_t, _ = msi.simulate(rng(25122605, 2), freq, 0.)
    assert abs(np.quantile(abs(null_t), 0.95) - cutoff) < 1e-12
    rg = np.random.Generator(np.random.PCG64(MSI_SEED))
    t, differences = msi.simulate(rg, freq, delta)
    valid = np.isfinite(t)
    n = int(valid.sum())
    x = int((np.abs(t[valid]) > cutoff).sum())
    l, h = msi.wilson(x, n)
    np.testing.assert_allclose([l,h], binomtest(x,n).proportion_ci(method='wilson'), atol=1e-12, rtol=0)
    A = msi.structure(freq, delta)
    cov = A.T @ A
    rec = dict(msi_high=len(a), stable=len(b), unknown=unknown, pole_only=pole,
               target=delta, latent_ep=cov[0,1], latent_st=cov[0,2], latent_ES=cov[1,2],
               seed=MSI_SEED, replicates=B, cutoff=cutoff,
               average_observed=np.mean(differences[valid]), valid=n, rejected=x,
               proportion=x/n, mc_low=l, mc_high=h)
    pd.DataFrame([rec]).to_csv(out / 'negative_scenario.csv', index=False)
    print(rec, flush=True)

if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Python assertions must remain enabled')
    common_scale()
    directional_scenario()

