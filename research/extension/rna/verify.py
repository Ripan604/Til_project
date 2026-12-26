"""Compare a second, keyed Xena query with the cached array and rerun estimates.

The rerun uses a separate, row-oriented Pandas implementation. Repeating
this optional script requires the same live Xena version as molecular.py.
"""
import argparse
import json
import numpy as np
import pandas as pd
from molecular import CACHE,DATA,HERE,KEYS,OUT,SEED,xena


def verify(paired_path):
    ids,names,vals=json.loads((CACHE/'extract.json').read_bytes())
    fields=json.dumps(["sampleID"]+list(KEYS.values()))
    obj=xena('(xena-query {:select '+fields+' :from ["'+DATA+'"]})')
    clean=pd.DataFrame(obj).set_index("sampleID",verify_integrity=True)
    assert clean.shape==(514,5) and np.array_equal(np.asarray(vals).T,clean.loc[ids,names].values)
    clean=clean.rename(columns={v:k for k,v in KEYS.items()})
    clinical=pd.read_csv(paired_path, usecols=["patient_id","TIL_pct","TIL_grade","stromal_grade"])
    data=clean.reset_index().assign(
        patient_id=[s.rsplit("-",1)[0] for s in clean.index],
        type_code=[s.split("-")[-1][:2] for s in clean.index])
    linked=data[data.type_code=="01"].merge(clinical,validate="many_to_one").sort_values("sampleID")
    agg=pd.read_csv(OUT/"correlations.csv").set_index(["vial_rule","marker","measure"]).sort_index()
    for rule in ["mean_vials","first_vial"]:
        group=linked.groupby("patient_id",sort=True)[[*KEYS,"TIL_pct","TIL_grade","stromal_grade"]]
        d=group.mean() if rule=="mean_vials" else group.first()
        assert len(d)==391 and len(linked)==402
        cor=d.corr("spearman")
        for gene in KEYS:
            ai,ep,st=cor.loc[gene,["TIL_pct","TIL_grade","stromal_grade"]]
            est=agg.loc[(rule,gene),"estimate"].to_dict()
            for k,v in {"Saltz":ai,"epithelial":ep,"stromal":st,"stromal_minus_epithelial":st-ep}.items():
                assert abs(est[k]-v)<1e-12
        # Independent reranking of all 10,000 resamples for the CD3E contrast.
        ranks=d[["CD3E","TIL_grade","stromal_grade"]].to_numpy()
        rng=np.random.default_rng(SEED)
        differences=[]
        for i in range(10000):
            f=pd.DataFrame(ranks[rng.integers(0,len(d),size=len(d))])
            c=f.corr('spearman')
            differences.append(c.iloc[0,2]-c.iloc[0,1])
        expected=agg.loc[(rule,"CD3E","stromal_minus_epithelial"),["low","high"]].values
        assert np.allclose(np.quantile(differences,[.025,.975]),expected,atol=1e-12,rtol=0)
    print('Keyed query returned 2,570 matching values. All 40 observed estimates matched.')
    print('Both sets of CD3E correlation difference interval bounds matched within 1e-12.')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument("--paired",type=str,default=HERE.parents[1]/"paired/cache/manual_paired.csv")
    verify(ap.parse_args().paired)
