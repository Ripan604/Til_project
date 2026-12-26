"""Audit Grasso Tables S1, S12 and S23 and test the paired correlation contrast.

Run after paired/manual.py. Source DOI 10.1158/2159-8290.22532702.v1.
Outputs include no individual case identifiers. Merging grades is exploratory.
No assumption about slide-to-patient multiplicity is needed.
"""
from hashlib import sha256
from pathlib import Path
from warnings import catch_warnings, filterwarnings

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "paired" / "cache"
OUT = HERE / "results"
BOOK = CACHE / "grasso.xlsx"
HASH = "940a2fe4fabec65aaee1fe665c448c9ee120afe2656e6864034ce165500f65ec"


def read_input():
    assert sha256(BOOK.read_bytes()).hexdigest() == HASH
    with catch_warnings(), pd.ExcelFile(BOOK) as file:
        filterwarnings("ignore", category=UserWarning, module=r"openpyxl\..*")
        path = file.parse("Table S12- Path. assessment", header=5)
        legend = file.parse("Table S12- Path. assessment", header=None, nrows=4).iloc[3, 0]
        s1 = file.parse(next(k for k in file.sheet_names if k.startswith("Table S1-")), header=2)
        s23 = file.parse(next(k for k in file.sheet_names if k.startswith("Table S23-")), header=2)
    assert "0 (no), 1 (mild), 2 (moderate), 3 (severe)" in legend
    assert path.columns[1] == "CASE ID"
    assert "(TIL)" in path.columns[5] and "stroma" in path.columns[6]
    assert len(path) == path["CASE ID"].nunique() == 595
    assert path.iloc[:, 3:].isna().eq(path.iloc[:, 5].isna(), axis="index").all().all()
    d = path.iloc[:, [1, 5, 6]].copy()
    d.columns = ["patient_id", "ep", "st"]
    for k in ["ep", "st"]:
        assert set(d[k].dropna()) == {0, 1, 2, 3}
    a, b = set(s1.Sample.dropna()), set(s23.Sample.dropna())
    assert (len(a), len(b)) == (592, 38) and a.isdisjoint(b)
    assert set(d.patient_id) <= a | b
    d["in_S1"] = d.patient_id.isin(a)
    paired = pd.read_csv(CACHE / "manual_paired.csv")
    z = d.merge(paired, on="patient_id", validate="one_to_one")
    assert len(z) == len(paired) == 392
    assert z.ep.eq(z.TIL_grade).all() and z.st.eq(z.stromal_grade).all()
    return d, z.sort_values("patient_id").reset_index(drop=True)


def audit(d, z):
    g = d.dropna(subset=["ep", "st"])
    assert (len(g), len(d) - len(g)) == (425, 170)
    results = []
    for group, cat in [("S12", d), ("S12_grades", g), ("paired", z)]:
        for subtype, sub in [("all", cat), ("S1", cat[cat.in_S1]), ("S23", cat[~cat.in_S1])]:
            results.append(dict(group=group, source=subtype, n=len(sub), missing=sub.ep.isna().sum(),
                                **{f"{k}{v}": sub[k].eq(v).sum() for k in ["ep", "st"] for v in range(4)}))
    pd.DataFrame(results).to_csv(OUT / "counts.csv", index=False)


def correlation(x):
    a = rankdata(x, method="average", axis=-1)
    a -= a.mean(axis=-1, keepdims=True)
    a /= np.linalg.norm(a, axis=-1, keepdims=True)
    ep, st = (a[:, 0] * a[:, 1]).sum(-1), (a[:, 0] * a[:, 2]).sum(-1)
    return np.column_stack([ep, st, st - ep])


def sensitivity(z):
    # Identical case draws for competing recodings. Restriction to S1 has its own draws.
    rows = []
    for label, sub in [("paired", z), ("paired_in_S1", z[z.in_S1])]:
        x = sub[["TIL_pct", "ep", "st"]].to_numpy(dtype=float)
        draws = np.random.default_rng(22886).integers(0, len(x), size=(10000, len(x)))
        for scheme, lower in [("four_codes", None), ("merge_01", 0), ("merge_12", 1), ("merge_23", 2)]:
            y = x.copy()
            if lower is not None:
                # Collapse one adjacent pair in BOTH grades, preserving order.
                y[:, 1:] -= (x[:, 1:] > lower).astype(float)
            point = correlation(y.T[None])[0]
            assert np.allclose(point[:2], [spearmanr(y[:, 0], y[:, j]).statistic for j in (1, 2)])
            b = np.concatenate([correlation(y[a].transpose(0, 2, 1)) for a in np.split(draws, 50)])
            assert np.isfinite(b).all()
            lo, hi = np.quantile(b, [.025, .975], axis=0)
            for term, est, left, right in zip(["ep", "st", "st_minus_ep"], point, lo, hi):
                rows.append(dict(sample=label, n=len(y), scheme=scheme, term=term,
                                 estimate=est, low=left, high=right))
    results = pd.DataFrame(rows)
    results.to_csv(OUT / "recoding.csv", index=False)
    print(results[results.term.eq("st_minus_ep")].round(4).to_string(index=False))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    x, h = read_input()
    audit(x, h)
    sensitivity(h)
