"""Link published TCGA tables, compute cohort summaries and fit supplementary models."""
from pathlib import Path
import argparse
from hashlib import sha256
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import numpy as np
import pandas as pd
from scipy.stats import chi2
from sklearn.model_selection import RepeatedStratifiedKFold
from lifelines.utils import concordance_index
from lifelines import KaplanMeierFitter, CoxPHFitter, CoxTimeVaryingFitter
from lifelines.statistics import logrank_test, proportional_hazard_test

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cache"
OUT = HERE / "results"
for folder in (CACHE, OUT):
    folder.mkdir(exist_ok=True)
SOURCES = {
    # https://gdc.cancer.gov/about-data/publications/tilmap
    "til": ("08096f8f-7b56-495a-be45-62d5a56f2ee8",
            "c87d325c9cdcf6391728e36d1a830734b5e334f10d3f85eba28c8ad0bd8e713a"),
    # https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018
    "cdr": ("1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
            "ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a"),
}

def source(key):
    uid, digest = SOURCES[key]
    path = CACHE / (key + ".xlsx")
    if not path.exists():
        s = requests.Session()
        s.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=1,
                  status_forcelist=[429, 500, 502, 503, 504])))
        r = s.get("https://api.gdc.cancer.gov/data/" + uid, timeout=(20, 150))
        r.raise_for_status()
        if sha256(r.content).hexdigest() != digest:
            raise ValueError("GDC file changed: " + key)
        path.write_bytes(r.content)
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("Check cached file: " + key)
    return pd.read_excel(path, sheet_name=0)

def link():
    sites = ["COAD","READ"]
    t, c = source("til"), source("cdr")
    t = t[t.Study.isin(sites)].copy()
    c = c[c.type.isin(sites)].copy()
    assert (t.ParticipantBarcode == t.Slide.str[:12]).all()
    assert t.til_percentage.between(0,100).all()
    joined = t[["ParticipantBarcode","Study","til_percentage"]].merge(
        c, left_on="ParticipantBarcode", right_on="bcr_patient_barcode",
        how="inner", validate="one_to_one")
    assert (joined.Study == joined.type).all()
    d = joined[joined.Redaction.isna()].copy().rename(columns={
        "ParticipantBarcode":"patient_id", "Study":"site", "til_percentage":"TIL_pct",
        "age_at_initial_pathologic_diagnosis":"age", "gender":"sex",
        "OS.time":"OS_days", "PFI.time":"PFI_days", "DFI.time":"DFI_days"})
    d["stage"] = d.ajcc_pathologic_tumor_stage.str.extract(
        r"^Stage (IV|III|II|I)[A-C]?$", expand=False)
    d = d[["patient_id","site","TIL_pct","age","sex","stage",
           "OS","OS_days","PFI","PFI_days","DFI","DFI_days"]].reset_index(drop=True)
    d.to_csv(CACHE / "linked.csv", index=False)
    rows = []
    for name,df,site in [
        ("Saltz S1", t, "Study"), ("TCGA-CDR", c, "type"),
        ("Linked", joined, "Study"), ("Linked, non-redacted", d, "site")]:
        rows.append({"cohort":name, "n":len(df), **df[site].value_counts().reindex(sites,fill_value=0).to_dict()})
    for ep in ["OS","PFI","DFI"]:
        for name,df in [
            ("Missing status/time",d[d[[ep,ep+"_days"]].isna().any(axis=1)]),
            ("Zero time",d[d[ep+"_days"]==0]),
            ("Positive time and status available",eligible(d,ep)),
            ("Complete cases",eligible(d,ep,True))]:
            rows.append({"cohort":ep+" - "+name, "n":len(df),
                         "events":df[ep].sum(), **df.site.value_counts().reindex(sites,fill_value=0).to_dict()})
    pd.DataFrame(rows).to_csv(OUT/"flow.csv",index=False)
    return d

def eligible(data, ep, complete=False, include_zero=False):
    cols = ["age","stage","site","sex"] if complete else []
    d = data.dropna(subset=[ep,ep+"_days"] + cols).copy()
    assert d[ep].isin([0,1]).all()
    if include_zero:
        d.loc[d[ep+"_days"].eq(0),ep+"_days"] = .5
    return d[d[ep+"_days"].gt(0)].copy()

def km(d, prefix=""):
    """Unadjusted OS Kaplan-Meier curves using each cohort median."""
    m = d.TIL_pct.median()
    high = d.TIL_pct.ge(m)
    lr = logrank_test(d.OS_days[high],d.OS_days[~high],d.OS[high],d.OS[~high])
    frames, risk = [], []
    for label,a in [("Below",d[~high]),("At or above",d[high]),("All",d)]:
        k = KaplanMeierFitter().fit(a.OS_days,a.OS)
        follow = KaplanMeierFitter().fit(a.OS_days,1-a.OS)
        curves = k.survival_function_.copy()
        curves.columns = ["survival"]
        curves[["lower95","upper95"]] = k.confidence_interval_.values
        curves["days"] = curves.index
        curves["group"] = label
        frames.append(curves)
        for year in range(6):
            day = 365.25*year
            cut = curves.loc[:day].iloc[-1]
            risk.append(dict(group=label, years=year, at_risk=(a.OS_days>=day).sum(),
                n=len(a), deaths=int(a.OS.sum()), median_cutpoint=m, logrank_p=lr.p_value,
                follow_up_median_days=follow.median_survival_time_, survival=cut.survival,
                lower95=cut.lower95,upper95=cut.upper95))
    pd.concat(frames).to_csv(OUT/(prefix+"km.csv"),index=False)
    pd.DataFrame(risk).to_csv(OUT/(prefix+"risk.csv"),index=False)

def profile(cohorts):
    rec = []
    for name,d in cohorts.items():
        row = dict(cohort=name,n=len(d),male=d.sex.eq("MALE").sum(),COAD=d.site.eq("COAD").sum(),
                   **d.stage.value_counts().to_dict())
        for col in ("TIL_pct","age","TIL_grade","stromal_grade"):
            if col in d:
                for item,x in d[col].describe().items():
                    row[col+"_"+item] = x
        rec.append(row)
    pd.DataFrame(rec).to_csv(OUT/"profiles.csv",index=False)

def cox(d, ep, name, covariates, results, strata=None):
    frame = d[[ep+"_days", ep]+covariates+(strata or [])].copy().reset_index(drop=True)
    fit = CoxPHFitter().fit(frame,duration_col=ep+"_days",event_col=ep,strata=strata)
    # Rank-transformed event-time association of scaled Schoenfeld residuals.
    ph = proportional_hazard_test(fit,frame,time_transform="rank").summary
    for variable,r in fit.summary.iterrows():
        results.append(dict(endpoint=ep,model=name,term=variable,n=len(frame),
            events=int(d[ep].sum()),HR=r["exp(coef)"],lower95=r["exp(coef) lower 95%"],
            upper95=r["exp(coef) upper 95%"],p=r["p"],ph_rank_p=ph.loc[variable,"p"],
            apparent_c=fit.concordance_index_,loglik=fit.log_likelihood_))
    return fit


if __name__=="__main__":
    d=link()
    d["til10"]=d.TIL_pct/10
    d["age10"]=d.age/10
    d["male"]=d.sex.map({"MALE":1,"FEMALE":0})
    d["rectal"]=d.site.map({"COAD":0,"READ":1})
    stage=["stage_II","stage_III","stage_IV"]
    for col in stage:d[col]=(d.stage==col.split("_")[1]).astype(float)
    g=d.merge(pd.read_csv(HERE.parent/"paired/cache/manual.csv"),on="patient_id",validate="one_to_one")
    o=eligible(d,"OS",True);a=eligible(g,"OS",True)
    assert len(a)==366 and len(o)==515 and len(g)==392
    profile({"Graded":g,"Paired OS":a,"Colorectal":o})
    km(o)
    k=KaplanMeierFitter().fit(a.OS_days,1-a.OS)
    assert k.median_survival_time_==822
    rows=[]
    cox(o,"OS","Context only",["til10","age10","male","rectal"]+stage,rows)
    for x in ["til10","TIL_grade","stromal_grade"]:cox(a,"OS","Univariable",[x],rows)
    pd.DataFrame(rows).to_csv(OUT/"cox.csv",index=False)
