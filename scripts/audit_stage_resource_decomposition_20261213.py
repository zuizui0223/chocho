#!/usr/bin/env python3
"""Algebraic decomposition of introduced partner-list coverage, not causal attribution."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA={"counts":"cfe3f3080a33e2a20121987430d0c3a7f9cd3430b856e61d9e473c6992d8ce51",
     "island":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51",
     "eu":"a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6",
     "dopi":"1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19"}
def openzip(p,k):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA[k],k
    return zipfile.ZipFile(p)
def main():
    p=argparse.ArgumentParser()
    for k in SHA:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    src={k:openzip(getattr(a,k),k) for k in SHA}
    assert hashlib.sha256(src["counts"].read("partner_counts.csv")).hexdigest()=="e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335"
    z=pd.read_csv(src["counts"].open("partner_counts.csv"))
    d=pd.read_csv(src["island"].open("stage_island_species_counts.csv"))
    assert len(z)==705528 and not z.duplicated(["species","region","mode"]).any()
    assert (z.current>=z.native).all() and (z.current-z.native==z.introduced_increment).all() and (z.current<=z.list_size).all()
    islands=sorted(d.region.unique());assert len(islands)==119
    fixed=set()
    for k in ("eu","dopi"):
        s=pd.read_csv(src[k].open("adult_partner_species_summary.csv"))
        fixed|=set(s.loc[s.resolved_distributed_plant_species.ge(5)&s.resolved_source_studies.ge(2),"species"])
    assert len(fixed)==26
    result={}
    for i,mode in enumerate(["eu_dopi","restricted_union","all_three"]):
        q=z[z["mode"].eq(mode)].merge(z[z["mode"].eq("larva")],on=["species","region"],suffixes=("_A","_L"),validate="one_to_one")
        q=q[q.region.isin(islands)&q.list_size_A.gt(0)&q.list_size_L.gt(0)]
        for j,(label,x) in enumerate([("fixed26",q[q.species.isin(fixed)]),("all",q)]):
            assert x.groupby("species").size().eq(119).all()
            g=x.groupby("species").agg({c:"mean" for c in ["current_A","current_L","native_A","native_L","introduced_increment_A","introduced_increment_L","list_size_A","list_size_L"]})
            n=len(g)
            for t in "AL":
                g["C"+t]=g["current_"+t]/g["list_size_"+t]
                g["D"+t]=g["introduced_increment_"+t]/g["list_size_"+t]
                g["Q"+t]=g["D"+t]/g["C"+t].replace(0,np.nan)
            excluded=list(g.index[g[["QA","QL"]].isna().any(axis=1)])
            g=g.dropna(subset=["QA","QL"]);nn=len(g)
            g["diff"]=g.DL-g.DA
            g["breadth"]=(g.CL-g.CA)*(g.QL+g.QA)/2
            g["composition"]=(g.QL-g.QA)*(g.CL+g.CA)/2
            g["share_diff"]=g.QL-g.QA
            assert np.allclose(g["diff"],g.breadth+g.composition)
            for t in "AL":g["gapfill"+t]=g["D"+t]/(1-g["native_"+t]/g["list_size_"+t])
            g["gapfill_diff"]=g.gapfillL-g.gapfillA
            g["log_list_ratio"]=np.log(g.list_size_L/g.list_size_A)
            rng=np.random.default_rng(20261213+10*i+j);ix=rng.integers(0,nn,(20000,nn))
            out={"n":nn,"original_n":n,"excluded_no_current_coverage":excluded,
                 "list_size_median":{t:float(g["list_size_"+t].median()) for t in "AL"}}
            for v in ["CA","CL","DA","DL","QA","QL","diff","breadth","composition","share_diff","gapfillA","gapfillL","gapfill_diff"]:
                ar=g[v].to_numpy()
                out[v]={"mean":float(ar.mean()),"ci":np.quantile(ar[ix].mean(axis=1),[.025,.975]).tolist(),"positive":int((ar>1e-12).sum())}
            out["list_depth_spearman"]=float(g.log_list_ratio.corr(g["diff"],method="spearman"))
            for cutoff in (5,10,20):
                h=g[g[["list_size_A","list_size_L"]].min(axis=1)>=cutoff]
                out["min_both_"+str(cutoff)]={"n":len(h),"diff":float(h["diff"].mean()) if len(h) else None,"composition":float(h.composition.mean()) if len(h) else None}
            result[mode+"_"+label]=out
            if mode=="eu_dopi" and label=="fixed26":g.to_csv(a.out/"species_decomposition.csv")
    p=result["eu_dopi_fixed26"];assert p["n"]==26
    for k,v in {"diff":.033160058576756406,"breadth":.02815641960512455,"composition":.005003638971631855,"share_diff":.054367010236821806}.items():
        assert abs(p[k]["mean"]-v)<1e-10,k
    assert np.allclose(p["breadth"]["ci"],[.014928323456768353,.04165646245275151],atol=1e-10,rtol=0)
    assert np.allclose(p["composition"]["ci"],[-.0018313587499639722,.01211019283401787],atol=1e-10,rtol=0)
    report={"status":"EXPLORATORY_EXACT_DECOMPOSITION","method":"For each species, C=current partner-region incidences/(119 * list size), Q=added/current partner-region incidences; D=C*Q. Symmetric exact difference decomposition of D_L-D_A = (C_L-C_A)*(Q_L+Q_A)/2 + (Q_L-Q_A)*(C_L+C_A)/2. Species equal weight, 20,000 paired species bootstrap draws. Q undefined if either current count zero; report excluded species in broader panels. Not causal mediation.",
            "results":result,"limits":["C includes introduced distribution; not a pre-introduction baseline. Q is a ratio of mapped plant-region incidences, not actual diet fraction/dependence.","Fixed catalogue coverage, not complete diets. Uniform equal-list-size subsampling preserves expected D by linearity; selective inclusion of widely distributed plants is not removed.","Species bootstrap describes the fixed roster with 119 geography units held fixed; not phylogenetically corrected or generalizable to randomly selected butterflies."]}
    (a.out/"decomposition_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("STAGE_DECOMPOSITION",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
