#!/usr/bin/env python3
"""Exact equal-record-count geographic spread on fixed iNaturalist aggregates."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import gammaln
SHA="2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb"
SEED=20261213
DRAWS=10000
def inclusion(c,m):
    c=np.asarray(c,dtype=np.int64);N=int(c.sum())
    assert (c>=0).all() and N>=m>=1
    def logcomb(n,k):return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    valid=N-c>=m
    p=np.ones(len(c));p[valid]=-np.expm1(logcomb(N-c[valid],m)-logcomb(N,m))
    return np.clip(p,0,1)
def make(x,m,panel=None):
    r=[]
    for s,g in x.groupby("species",sort=True):
        if panel is not None and s not in panel:continue
        if min(g.Adult.sum(),g.Larva.sum())<m:continue
        a=inclusion(g.Adult,m);l=inclusion(g.Larva,m)
        i=g.category.eq("I").to_numpy();known=g.category.isin(["N","I"]).to_numpy()
        r.append(dict(species=s,adult_records=int(g.Adult.sum()),larva_records=int(g.Larva.sum()),
            adult_expected_regions=float(a.sum()),larva_expected_regions=float(l.sum()),adult_minus_larva=float(a.sum()-l.sum()),
            adult_I_share_expected_positive_regions=float(a[i].sum()/a[known].sum()) if a[known].sum()>0 else None,
            larva_I_share_expected_positive_regions=float(l[i].sum()/l[known].sum()) if l[known].sum()>0 else None))
    return r
def describe(rows,seed):
    if not rows:return {"species":0,"status":"NO_SUPPORT"}
    n=len(rows);r=pd.DataFrame(rows);d=r.adult_minus_larva.to_numpy();rng=np.random.default_rng(seed)
    ci=np.quantile(d[rng.integers(0,n,(DRAWS,n))].mean(axis=1),[.025,.975]).tolist() if n>=5 else None
    h=(r.larva_I_share_expected_positive_regions-r.adult_I_share_expected_positive_regions).dropna().to_numpy();nh=len(h)
    hc=np.quantile(h[rng.integers(0,nh,(DRAWS,nh))].mean(axis=1),[.025,.975]).tolist() if nh>=5 else None
    return dict(species=n,adult_mean_expected_regions=float(r.adult_expected_regions.mean()),larva_mean_expected_regions=float(r.larva_expected_regions.mean()),
        mean_adult_minus_larva=float(d.mean()),species_bootstrap_95=ci,adult_greater=int((d>1e-8).sum()),larva_greater=int((d< -1e-8).sum()),equal=int((abs(d)<=1e-8).sum()),
        leave_one_species_out_mean_range=[float((d.sum()-d).min()/(n-1)),float((d.sum()-d).max()/(n-1))] if n>1 else None,
        larva_minus_adult_I_share_ratio_of_expected_counts=float(h.mean()) if nh else None,I_share_species=nh,I_share_species_bootstrap_95=hc)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--provider",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    assert hashlib.sha256(a.provider.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(a.provider) as z:d=pd.read_csv(z.open("provider119_stage_cells.csv"))
    assert len(d)==1748 and d.region.nunique()==76 and d.species.nunique()==146
    assert not d.duplicated(["species","region","period"]).any()
    assert d.Adult.sum()==22596 and d.Larva.sum()==1565 and d.ALL.sum()==35467
    assert (d[["Adult","Larva","ALL"]]>=0).all().all()
    assert np.allclose(inclusion([2,3],2),[.7,.9])
    out={};allrows=[]
    for j,scope in enumerate(["late","pooled","early"]):
        x=d[d.period.eq(scope)] if scope!="pooled" else d
        x=x.groupby(["species","region","category"],as_index=False)[["Adult","Larva"]].sum()
        counts=x.groupby("species")[["Adult","Larva"]].sum()
        fixed=set(counts.index[counts.min(axis=1)>=20])
        for k,m in enumerate([5,10,20]):
            r=make(x,m);tag=f"{scope}_m{m}";out[tag]=describe(r,SEED+100*j+k)
            allrows.extend(dict(scope=scope,draw=m,**v) for v in r)
            if scope=="late":
                out[tag+"_fixed20_panel"]=describe(make(x,m,fixed),SEED+200+k)
                out[tag+"_without_monarch"]=describe([v for v in r if v["species"]!="Danaus plexippus"],SEED+300+k)
                largest=max(r,key=lambda v:v["adult_minus_larva"])["species"]
                out[tag+"_without_largest_positive"]={"excluded":largest,**describe([v for v in r if v["species"]!=largest],SEED+400+k)}
    expected={"late_m5":(26,.3624529671989963),"late_m10":(19,.6946251917085458),"late_m20":(14,.9183730605680637),
        "late_m20_without_monarch":(13,1.004225027154182),"late_m20_without_largest_positive":(13,.5990542286368759)}
    for k,(n,b) in expected.items():
        assert out[k]["species"]==n and abs(out[k]["mean_adult_minus_larva"]-b)<1e-8,k
    assert np.allclose(out["late_m20"]["species_bootstrap_95"],[.28930628817843435,1.7262067066324476],atol=1e-8,rtol=0)
    assert np.allclose(out["late_m20"]["I_share_species_bootstrap_95"],[-.03843736299497807,.06724412278276622],atol=1e-8,rtol=0)
    report={"status":"EXPLORATORY_EQUAL_RECORD_COUNT_GEOGRAPHIC_SPREAD","source_sha256":SHA,
       "method":"Equal-count hypergeometric expected recorded-region richness; equal-weight species; 10000 species bootstrap draws with fixed seeds. The ratio of expected introduced-only to known-positive region counts is not an expected ratio or resource dependence.",
       "results":out,"limits":["Post hoc descriptive audit. 20-record late primary is 14 species, not a random global species sample.",
         "Same provider and period do not equalize season, observer effort, stage-specific spatial detectability or annotation completeness. Stage counts are record incidences, not necessarily distinct individuals.",
         "No inferred occupancy, biological range size, dispersal, actual feeding, breeding or dependence. Species bootstrap does not correct phylogenetic dependence."]}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/"rarefaction_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(allrows).to_csv(a.out/"species_rarefaction.csv",index=False)
    print("RAREFACTION_RESULT",json.dumps(report,allow_nan=False))
if __name__=="__main__":main()
