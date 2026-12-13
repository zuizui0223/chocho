#!/usr/bin/env python3
"""Reproduce the 119-footprint stage isolation contrasts from aggregate ZIPs."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t
from audit_partial_stage_bridge_20261213 import summarize,match_partner

SHA={"repair":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51",
     "geo":"57507353d9bfb81689618b1876b41df29428b197c07444f0eef9f2fc55454682",
     "prior":"b8887643b6c30c52105b61a342c4edaa6f5ccc349e653435bfc8a90426e1fde8",
     "partner":"a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6"}
def load(path,key):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA[key],key
    return zipfile.ZipFile(path)
def isolation(d,f):
    a=d.assign(A=d.Adult.gt(0).astype(int),L=d.Larva.gt(0).astype(int)).groupby(["region","category"])[["A","L","Adult","Larva"]].sum().unstack(fill_value=0)
    a.columns=["_".join(x) for x in a.columns];a=a.reset_index()
    a["stage_records"]=a[[c for c in a if c.startswith("Adult_") or c.startswith("Larva_")]].sum(axis=1)
    a=a.merge(f,on="region",validate="one_to_one")
    a["adult_supported"]=a.A_N+a.A_I>0;a["larva_supported"]=a.L_N+a.L_I>0
    out={}
    for label,z in [("adult_all",a[a.adult_supported]),("larva_all",a[a.larva_supported]),("paired",a[a.adult_supported&a.larva_supported])]:
        z=z.copy().reset_index(drop=True);n=len(z);ng=z.level1.nunique()
        if n<40 or ng<5:
            out[label]={"status":"INSUFFICIENT_SUPPORT","regions":n,"divisions":ng};continue
        X=pd.DataFrame({"intercept":np.ones(n)})
        for nm,col in [("distance","log_distance_calc"),("ports","log_port_calc"),("area","log_area_calc"),("latitude","abs_centroid_latitude")]:
            X[nm]=(z[col]-z[col].mean())/z[col].std(ddof=1)
        v=np.log1p(z.stage_records);X["record_count"]=(v-v.mean())/v.std(ddof=1)
        for lv in sorted(z.level1.unique())[1:]:X["lv"+str(lv)]=(z.level1==lv).astype(float)
        assert np.linalg.matrix_rank(X)==X.shape[1]
        ya=np.log((z.A_I+.5)/(z.A_N+.5));yl=np.log((z.L_I+.5)/(z.L_N+.5))
        def fit(y):
            m=sm.OLS(y,X).fit(cov_type="cluster",cov_kwds={"groups":z.level1})
            b=float(m.params["distance"]);se=float(m.bse["distance"])
            return {"beta":b,"ci":[b-t.ppf(.975,ng-1)*se,b+t.ppf(.975,ng-1)*se],"p":float(2*t.sf(abs(b/se),ng-1))}
        out[label]={"regions":n,"divisions":ng}
        if label=="paired":
            aa=fit(ya);ll=fit(yl);diff=fit(yl-ya)
            out[label].update({"adult_beta":aa["beta"],"larva_beta":ll["beta"],"difference":diff["beta"],"difference_ci":diff["ci"],"p":diff["p"]})
        else:out[label].update(fit(ya if label=="adult_all" else yl))
    def quarters(z,paired=False):
        q={}
        for k in ("near","far"):
            h=z[z.distance_quartile==k]
            q[k]={"adult_N":int(h.A_N.sum()),"adult_I":int(h.A_I.sum()),"larva_N":int(h.L_N.sum()),"larva_I":int(h.L_I.sum())}
            if paired:q[k]["regions"]=len(h)
            else:q[k].update({"adult_regions":int(h.adult_supported.sum()),"larva_regions":int(h.larva_supported.sum())})
        return q
    out["quartiles"]=quarters(a);out["paired_quartiles"]=quarters(a[a.adult_supported&a.larva_supported],True)
    return out
def main():
    p=argparse.ArgumentParser()
    for k in SHA:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    z={k:load(getattr(a,k),k) for k in SHA}
    d=pd.read_csv(z["repair"].open("stage_island_species_counts.csv"));old=pd.read_csv(z["prior"].open("stage_island_species_counts.csv"))
    f=pd.read_csv(z["geo"].open("island_aggregates.csv")).rename(columns={"code":"region"})
    assert len(d)==119*224 and len(old)==84*224 and f.region.nunique()==126
    assert d.species.nunique()==224 and not d.duplicated(["region","species"]).any()
    assert int(d.Adult.sum())==157467 and int(d.Larva.sum())==2902
    m=old.merge(d,on=["region","species"],suffixes=("_old","_new"),validate="one_to_one")
    assert len(m)==18816 and all((m[k+"_old"]==m[k+"_new"]).all() for k in ["Adult","Larva","category"])
    r={"all":isolation(d,f),"without_monarch":isolation(d[d.species!="Danaus plexippus"],f),"adult_partner25":match_partner(d,z["partner"]),"record_bridge":summarize(d)}
    expect=json.loads((Path(__file__).resolve().parents[1]/"results/life_stage_coverage_20261213/VERIFIED_STAGE_ISOLATION_LOCAL.json").read_text())
    def compare(o,e,path):
        if isinstance(e,dict):
            for k,v in e.items():compare(o[k],v,path+"."+k)
        elif isinstance(e,list):
            assert len(o)==len(e),path
            for i,v in enumerate(e):compare(o[i],v,path)
        elif isinstance(e,(int,float)):assert abs(o-e)<1e-8,(path,o,e)
        else:assert o==e,path
    for key in ("all","without_monarch"):compare(r[key],expect[key],key)
    assert r["adult_partner25"]["both_recorded_cells"]==52
    assert r["record_bridge"]["intro_larval_cells"]["cells"]==42
    assert r["record_bridge"]["intro_larval_cells"]["species"]==18
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("PASS exact archive joins, original 84 count equivalence, paired stage slopes, support and quartile checks")
    print(json.dumps(r,allow_nan=False))
if __name__=="__main__":main()
