"""Exploratory molecular reference using UCSC Xena's public GDC hub.

Run python extension/rna/molecular.py from the root of the analysis repository
after paired/manual.py. Only aggregate results leave the local cache.
"""
import os
for key in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"]:
    os.environ[key] = "1"
from pathlib import Path
from hashlib import sha256
import json
import sys
import argparse
import numpy as np
import pandas as pd
import requests
import scipy
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
OUT = HERE / "results"
HUB = "https://gdc.xenahubs.net"
DATA = "TCGA-COAD.star_tpm.tsv"
MAP = "gencode.v36.annotation.gtf.gene.probemap"
KEYS = {"CD3E": "ENSG00000198851.10", "CD8A": "ENSG00000153563.16",
        "CD3D": "ENSG00000167286.10", "CD8B": "ENSG00000172116.23",
        "PTPRC": "ENSG00000081237.20"}
LOCKS = {DATA+".json": "2dc38e3a156e69759b961b4c3781986b9b737da8e602e418d8456346cdfeef48",
         MAP: "f027752d663b1da74f4113998bf008e6ebecfa3732607513e027bb6eb1f635b5",
         "matrix": "5c20c72e7893e7c402696b00ced35f0fabd0654b7399f6dadf9b36a5524dd7d2"}
SEED = 867241
B = 10000
NAMES = ["Saltz", "epithelial", "stromal", "stromal_minus_epithelial"]
MEASURES = ["TIL_pct", "TIL_grade", "stromal_grade"]


def source(name):
    p = CACHE / name
    if not p.is_file():
        r = requests.get(HUB+"/download/"+name, timeout=90)
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == LOCKS[name], "Changed Xena source file"
        p.write_bytes(r.content)
    assert sha256(p.read_bytes()).hexdigest() == LOCKS[name], "Check cached source"
    return p


def xena(query):
    # Query the entire public COAD dataset for these genes. Do not send local
    # clinical records or a list of linked participants to any server.
    r = requests.post(HUB+"/data/", headers={"Content-Type":"text/plain"},
                      data=query.encode("utf-8"), timeout=90)
    r.raise_for_status()
    return r.json()


def expression():
    m = json.loads(source(DATA+".json").read_bytes())
    assert m["version"] == "05-09-2024" and m["unit"] == "log2(tpm+1)"
    assert m[":probeMap"] == MAP
    fields = [line.split("\t")[:2] for line in source(MAP).read_text(encoding="utf8").splitlines()]
    probes = [k for k,g in fields if g in KEYS]
    assert len(probes) == len(KEYS)
    assert {g:k for k,g in fields if g in KEYS} == KEYS
    path = CACHE / "extract.json"
    if path.is_file():
        samples, columns, vals = json.loads(path.read_bytes())
    else:
        samples = xena('(xena-query {:select ["sampleID"] :from ["'+DATA+'"]})')["sampleID"]
        columns = probes
        vals = xena('(fetch [{:table "' + DATA + '" :columns ' + json.dumps(columns)
                    + ' :samples ' + json.dumps(samples) + '}])')
    assert np.shape(vals) == (5,514)
    assert len(samples) == len(set(samples)) == 514 and sorted(columns)==sorted(probes)
    matrix = sorted((k,sorted(zip(columns,a))) for k,a in zip(samples,zip(*vals)))
    canonical = json.dumps(matrix,separators=(',',':')).encode()
    assert sha256(canonical).hexdigest() == LOCKS["matrix"], "Xena data snapshot changed"
    if not path.is_file():
        path.write_text(json.dumps([samples,columns,vals]),encoding='utf8')
    df = pd.DataFrame(np.array(vals,float).T, index=samples, columns=columns)
    assert np.isfinite(df.values).all() and (df.values >= 0).all()
    df = df.loc[:,list(KEYS.values())]
    df.columns=list(KEYS)
    assert df.index.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]").all()
    primary = df[df.index.str[13:15] == "01"].copy().sort_index()
    primary["patient_id"] = primary.index.str[:12]
    assert len(primary)==471 and primary.patient_id.nunique()==458
    return primary


def estimates(a):
    # a is a batch of patient matrices with grades, score and 5 genes.
    x = rankdata(a, method="average", axis=1)
    x -= x.mean(axis=1,keepdims=True)
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    cor = np.swapaxes(x[:,:,:3], 1, 2) @ x[:,:,3:]
    return np.concatenate([cor, cor[:,2:3,:]-cor[:,1:2,:]],axis=1)


def main(paired_path):
    assert __debug__, "Run with assertions enabled"
    CACHE.mkdir(exist_ok=True, parents=True)
    OUT.mkdir(exist_ok=True)
    x = expression()
    clinical = pd.read_csv(paired_path, usecols=["patient_id","site"]+MEASURES)
    assert clinical.site.eq("COAD").all() and clinical.patient_id.nunique()==len(clinical)==392
    clinical=clinical.sort_values("patient_id").set_index("patient_id")
    grouped=x.groupby("patient_id",sort=True)
    inputs={"mean_vials":grouped.mean(),"first_vial":grouped.first()}
    linked=clinical.join(inputs["mean_vials"], how="inner",validate="one_to_one")
    assert len(linked)==391 and not linked.isnull().values.any()
    vial_n=grouped.size().loc[linked.index]
    assert vial_n.value_counts().to_dict()=={1:380,2:11}
    rows=[]
    for variant,values in inputs.items():
        d=clinical.join(values, how="inner",validate="one_to_one")
        assert d.index.equals(linked.index)
        a=d[MEASURES+list(KEYS)].to_numpy(float)
        point=estimates(a[None,:,:])[0]
        # Verify every marginal estimate directly with SciPy.
        for j in range(3):
            for k in range(5):
                assert np.isclose(point[j,k],spearmanr(a[:,j],a[:,k+3]).statistic,atol=1e-12,rtol=0)
        rng=np.random.default_rng(SEED)
        draws=np.concatenate([estimates(a[rng.integers(0,len(a),(100,len(a)))])
                              for _ in range(B//100)])
        assert np.isfinite(draws).all()
        lo,hi=np.quantile(draws,[.025,.975],axis=0)
        for k,gene in enumerate(KEYS):
            for j,label in enumerate(NAMES):
                rows.append(dict(vial_rule=variant,marker=gene,measure=label,n=len(a),
                                 estimate=point[j,k],low=lo[j,k],high=hi[j,k]))
    res=pd.DataFrame(rows)
    res.to_csv(OUT/"correlations.csv",index=False)
    meta={"hub":HUB,"dataset":DATA,"data_version":"05-09-2024","unit":"log2(tpm+1)",
          "sha256":LOCKS,"genes":KEYS,"matrix_samples":514,"excluded_nonprimary":43,
          "primary_vials":471,"unique_primary_patients":458,"eligible":392,
          "common_complete":len(linked),"unmatched":392-len(linked),
          "matched_vials":int(vial_n.sum()),"one_vial":380,"two_vials":11,
          "bootstrap_draws":B,"seed":SEED,"python":sys.version.split()[0],"numpy":np.__version__,
          "scipy":scipy.__version__,"pandas":pd.__version__,"requests":requests.__version__}
    (OUT/"provenance.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")
    print(res.round(4).to_string(index=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--paired",type=Path,default=HERE.parents[1]/"paired/cache/manual_paired.csv")
    main(ap.parse_args().paired)
