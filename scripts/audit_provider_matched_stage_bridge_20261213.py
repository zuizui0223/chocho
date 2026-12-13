#!/usr/bin/env python3
"""Provider- and time-matched record comparison on frozen observed cells.
Only aggregate GBIF facets are requested. No individual records are published.
"""
import argparse, csv, hashlib, json, math, time, urllib.parse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
from audit_life_stage_coverage_20261213 import ROOT,CAND,BASE,get,gitsha,rows,write_json
from audit_partial_stage_bridge_20261213 import OLD_SHA,loadzip,load_island

OUT=ROOT/"_stage_provider"; OUT.mkdir(exist_ok=True)
PROVIDER="50c9509d-22c7-4a22-a47d-8c48425ef4a7"
PERIODS={"early":"2001,2017","late":"2018,2024"}
STAGES=("ALL","Adult","Larva")
MAX_URL=3770

def query_url(keys,period,stage,ws,provider):
    p=[("taxonKey",k) for k in keys]+[("year",period),
        ("basisOfRecord","HUMAN_OBSERVATION"),("occurrenceStatus","PRESENT"),
        ("hasCoordinate","true"),("hasGeospatialIssue","false"),
        ("coordinateUncertaintyInMeters","0,1000"),("datasetKey",provider),
        ("limit",0),("facet","speciesKey"),("facetLimit",1000)]
    if stage!="ALL":p.append(("lifeStage",stage))
    p += [("geometry",s) for s in ws]
    return BASE+"occurrence/search?"+urllib.parse.urlencode(p)
def query(keys,period,stage,ws):
    url=query_url(keys,period,stage,ws,PROVIDER)
    if len(url)>MAX_URL:raise RuntimeError("URL cap")
    data,_,status=get(url)
    v=json.loads(data)
    if status!=200 or "count" not in v:raise RuntimeError("missing count")
    n=int(v["count"])
    fs=[f for f in v.get("facets",[]) if f["field"].replace("_","").lower()=="specieskey"]
    if n and len(fs)!=1:raise RuntimeError("missing speciesKey facet")
    cs={str(r["name"]):int(r["count"]) for r in fs[0]["counts"]} if fs else {}
    if set(cs)-set(keys) or sum(cs.values())!=n:raise RuntimeError("facet partition mismatch")
    return cs,{"url":url,"total":n,"sha256":hashlib.sha256(data).hexdigest()}
def summary(d):
    if d.empty:return {"status":"NO_COMPLETE_CELLS"}
    def cat_summary(g):
        return {c:{"cells":int(len(h)),"species":int(h.species.nunique()),
                "regions":int(h.region.nunique()),"adult_records":int(h.Adult.sum()),
                "larval_records":int(h.Larva.sum()),"any_larval_record":int((h.Larva>0).sum()),
                "fraction_larva_positive":float((h.Larva>0).mean())}
                for c,h in g.groupby("category")}
    result={"complete_cells":int(len(d)),"species":int(d.species.nunique()),"regions":int(d.region.nunique()),
        "records":{s:int(d[s].sum()) for s in STAGES},"periods":{},"models":{}}
    d=d.copy();d["intro"]=(d.category=="I").astype(int);d["has_larva"]=(d.Larva>0).astype(int)
    d["log_adult"]=np.log1p(d.Adult); d["log_all"]=np.log1p(d.ALL)
    for period in ("late","early","pooled"):
        z=d if period=="pooled" else d[d.period==period]
        result["periods"][period]={"all_categories":cat_summary(z),
          "adult_supported":{str(t):cat_summary(z[z.Adult>=t]) for t in (1,5,20)}}
        for name,th,effort,drop in [
            ("primary",1,"log_adult",False),("min5",5,"log_adult",False),
            ("min20",20,"log_adult",False),("all_record_effort",1,"log_all",False),
            ("without_monarch",1,"log_adult",True)]:
            q=z[(z.Adult>=th)&z.category.isin(["N","I"])].copy()
            if drop:q=q[q.species!="Danaus plexippus"]
            ns=q.species.nunique();nr=q.region.nunique()
            bs=int((q.groupby("species").category.nunique()==2).sum());br=int((q.groupby("region").category.nunique()==2).sum())
            meta={"n":int(len(q)),"species":int(ns),"regions":int(nr),"both_category_species":bs,"both_category_regions":br,
                  "native_cells":int((q.category=="N").sum()),"introduced_only_cells":int((q.category=="I").sum())}
            tag=period+"_"+name
            # Fixed support gate: cross-category identification in >=10
            # species/regions, >=20 clusters of each, >=20 cells/category.
            if bs<10 or br<10 or min(ns,nr)<20 or min(meta["native_cells"],meta["introduced_only_cells"])<20:
                result["models"][tag]={"status":"INSUFFICIENT_SUPPORT",**meta};continue
            formula="has_larva ~ intro + "+effort+" + C(species) + C(region)"
            if period=="pooled":formula+=" + C(period)"
            try:
                m=smf.ols(formula,data=q).fit()
                if m.df_resid<20:raise RuntimeError("insufficient residual df")
                # Explicit rank identification gate, not just pseudoinverse coefficient.
                x=m.model.exog;j=m.model.exog_names.index("intro")
                if np.linalg.matrix_rank(x)<=np.linalg.matrix_rank(np.delete(x,j,axis=1)):
                    raise RuntimeError("intro not identified after FE")
                cov,*_=cov_cluster_2groups(m,pd.factorize(q.species)[0],pd.factorize(q.region)[0])
                est=float(m.params["intro"]);variance=float(cov[j,j])
                if not np.isfinite(variance) or variance<=0:raise RuntimeError("invalid cluster variance")
                se=math.sqrt(variance)
                result["models"][tag]={"status":"EXPLORATORY_RECORD_CONTRAST",**meta,
                    "estimate_probability_difference":est,"two_way_cluster_normal_95":[est-1.96*se,est+1.96*se],
                    "residual_df":float(m.df_resid)}
            except Exception as e:result["models"][tag]={"status":"UNESTIMABLE","reason":str(e),**meta}
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument("--island",type=Path,required=True);a=p.parse_args()
    z=loadzip(a.island,OLD_SHA);d=load_island(z)
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    keys={r["species"]:r["taxon_key"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"}
    assert len(keys)==224
    # Freeze support independently of any new provider-specific results.
    positive=d[(d.Adult>0)|(d.Larva>0)].copy()
    assert len(positive)==567 and positive.region.nunique()==48 and positive.species.nunique()==135
    q=json.loads(z.read("query_receipts.json"))
    geom={}
    for r in q["queries"]:
        if r["region"] not in set(positive.region):continue
        w=urllib.parse.parse_qs(urllib.parse.urlparse(r["query"]).query)["geometry"]
        if r["region"] in geom:assert w==geom[r["region"]]
        geom[r["region"]]=w
    assert set(geom)==set(positive.region)
    raw,_,status=get(BASE+"dataset/"+PROVIDER)
    meta=json.loads(raw);assert status==200 and str(meta["key"])==PROVIDER
    title=meta.get("title","")
    if "inaturalist" not in title.lower():raise RuntimeError("provider identity mismatch: "+title)
    # Six calls per region (2 disjoint periods x 3 scopes), exact keys.
    # Split further only by URL length, not biology/outcome.
    tasks=[]
    for c,g in positive.groupby("region",sort=True):
        batch=sorted([keys[s] for s in g.species],key=int)
        for period,yr in PERIODS.items():
            for stage in STAGES:
                chunk=[]
                for k in batch:
                    if len(query_url(chunk+[k],yr,stage,geom[c],PROVIDER))>MAX_URL:
                        if not chunk:raise RuntimeError("single-key geometry exceeds cap")
                        tasks.append((c,period,stage,chunk));chunk=[]
                    chunk.append(k)
                if chunk:tasks.append((c,period,stage,chunk))
    def work(t):
        c,period,stage,ks=t
        try:
            cs,r=query(ks,PERIODS[period],stage,geom[c])
            return c,period,stage,ks,cs,r,None
        except Exception as e:return c,period,stage,ks,None,None,str(e)
    values={};receipts=[];errors=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i,(c,period,stage,ks,cs,r,e) in enumerate(pool.map(work,tasks),1):
            if e:errors.append({"region":c,"period":period,"stage":stage,"keys":ks,"error":e})
            else:
                receipts.append({"region":c,"period":period,"stage":stage,**r})
                for k in ks:
                    k0=(c,k,period,stage)
                    if k0 in values:raise RuntimeError("duplicate source key")
                    values[k0]=cs.get(k,0)
            if i%24==0:print("provider query progress",i,"/",len(tasks),"errors",len(errors),flush=True)
    out=[];missing=0
    for r in positive.itertuples():
        k=keys[r.species]
        for period in PERIODS:
            names=[(r.region,k,period,s) for s in STAGES]
            if not all(n in values for n in names):missing+=1;continue
            cs={s:values[n] for s,n in zip(STAGES,names)}
            if max(cs["Adult"],cs["Larva"])>cs["ALL"]:raise RuntimeError("stage count exceeds ALL")
            out.append({"region":r.region,"species":r.species,"category":r.category,"period":period,**cs})
    write_json(OUT/"provider_query_receipts.json",{"queries":receipts,"errors":errors})
    x=pd.DataFrame(out)
    if x.empty:raise RuntimeError("No complete provider cells")
    assert not x.duplicated(["region","species","period"]).any()
    x.to_csv(OUT/"provider_stage_cells.csv",index=False)
    result=summary(x)
    sum_stage=x.groupby(["region","species"])[["Adult","Larva"]].sum().reset_index()
    chk=sum_stage.merge(positive,on=["region","species"],suffixes=("_new_provider","_old_all_sources"),validate="one_to_one")
    result.update({"status":"PROVIDER_MATCHED_COMPLETE" if not errors and not missing else "PROVIDER_MATCHED_PARTIAL",
       "scope":"48 fixed regions, 567 previously stage-positive butterfly-region cells, iNaturalist only; adult/larva and all-stage record incidences over two disjoint periods, not original archive or all eligible islands.",
       "provider":{"key":PROVIDER,"title":title,"metadata_sha256":hashlib.sha256(raw).hexdigest()},
       "expected_species_region_period_cells":1134,"missing_cells":missing,"queries":len(receipts),"errors":len(errors),
       "new_provider_counts_exceed_old_all_source_cells":int(((chk.Adult_new_provider>chk.Adult_old_all_sources)|(chk.Larva_new_provider>chk.Larva_old_all_sources)).sum()),
       "original_scope_conditioning":"The frozen 567 cells were selected because either life stage was recorded in the previous all-source snapshot. No new region/species coverage or absences inferred.",
       "limits":["Same dataset and period reduce source-mix differences but do not equalize stage detectability, observer behavior, seasonal sampling or annotation completeness.",
                 "Primary late-period comparison uses adult-supported N/I cells; fixed effects and record counts do not identify a host effect or a demographic rate.",
                 "Stage facets are incidence counts; multiple life-stage values may overlap. Unknown is not adult.",
                 "N includes possible introduced hosts, I only mapped introduced hosts, Z no documented mapped host.",
                 "Provider-specific current queries can change with indexing. Counts exceeding old totals are reported, not suppressed."]})
    write_json(OUT/"provider_stage_summary.json",result)
    print(json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
