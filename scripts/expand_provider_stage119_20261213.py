#!/usr/bin/env python3
"""Extend the fixed iNaturalist stage comparison from 84 to 119 footprints.
Reuse successful archived 1,103 species-region-period cells, fill the 645
missing targets only. Archive the two acquisition vintages separately.
"""
import argparse,hashlib,json,time,urllib.parse,zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
from audit_life_stage_coverage_20261213 import ROOT,CAND,BASE,get,gitsha,rows,write_json
from audit_provider_matched_stage_bridge_20261213 import PROVIDER,PERIODS,STAGES,MAX_URL,query_url,query,summary

OUT=ROOT/"_stage_provider119";OUT.mkdir(exist_ok=True)
REPAIR_SHA="27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51"
PRIOR_SHA="aa44f5cd2cbfab567a8fe380d14d940d74924a404749aa1d2ef468b564e2d1ce"
def archive(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return zipfile.ZipFile(p)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--repair",type=Path,required=True);ap.add_argument("--prior",type=Path,required=True);a=ap.parse_args()
    z=archive(a.repair,REPAIR_SHA);o=archive(a.prior,PRIOR_SHA)
    d=pd.read_csv(z.open("stage_island_species_counts.csv"));old=pd.read_csv(o.open("provider_stage_cells.csv"))
    assert len(d)==119*224 and d.region.nunique()==119 and d.species.nunique()==224
    assert d.Adult.sum()==157467 and d.Larva.sum()==2902
    assert len(old)==1103 and old.ALL.sum()==22156 and old.Adult.sum()==13999 and old.Larva.sum()==884
    assert not old.duplicated(["region","species","period"]).any()
    positive=d[(d.Adult>0)|(d.Larva>0)].copy()
    assert len(positive)==874 and positive.region.nunique()==76 and positive.species.nunique()==146
    targets=positive.merge(pd.DataFrame({"period":list(PERIODS)}),how="cross")
    assert len(targets)==1748
    idx=["region","species","period"]
    verify=old.merge(targets,on=idx,suffixes=("_old","_target"),validate="one_to_one")
    assert len(verify)==1103 and (verify.category_old==verify.category_target).all()
    missing=targets.merge(old[idx],on=idx,how="left",indicator=True).query('_merge=="left_only"')
    assert len(missing)==645 and missing.region.nunique()==31
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    keys={r["species"]:r["taxon_key"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"}
    assert len(keys)==224
    rec=json.loads(z.read("short_query_receipts.json"))
    geom={}
    for r in rec["queries"]:
        if r["stage"]!="Larva":continue
        w=urllib.parse.parse_qs(urllib.parse.urlparse(r["pages"][0]["query"]).query)["geometry"]
        assert r["region"] not in geom
        geom[r["region"]]=w
    assert set(missing.region)<=set(geom)
    # Check unchanged provider identity before new calls.
    raw,_,status=get(BASE+"dataset/"+PROVIDER);meta=json.loads(raw)
    assert status==200 and str(meta["key"])==PROVIDER and "inaturalist" in meta["title"].lower()
    old_receipts=json.loads(o.read("provider_query_receipts.json"))
    prior_geom={}
    for r in old_receipts["queries"]:
        w=urllib.parse.parse_qs(urllib.parse.urlparse(r["url"]).query)["geometry"]
        if r["region"] in prior_geom:assert w==prior_geom[r["region"]]
        prior_geom[r["region"]]=w
    assert all(geom[c]==w for c,w in prior_geom.items())
    tasks=[]
    for (c,period),g in missing.groupby(["region","period"],sort=True):
        batch=sorted([keys[s] for s in g.species],key=int)
        for stage in STAGES:
            chunk=[]
            for k in batch:
                if len(query_url(chunk+[k],PERIODS[period],stage,geom[c],PROVIDER))>MAX_URL:
                    if not chunk:raise RuntimeError("single key URL cap "+c)
                    tasks.append((c,period,stage,chunk));chunk=[]
                chunk.append(k)
            if chunk:tasks.append((c,period,stage,chunk))
    # Preflight URL validation uses query geometry, not new ecological outcomes.
    assert all(len(query_url(ks,PERIODS[period],stage,geom[c],PROVIDER))<=MAX_URL for c,period,stage,ks in tasks)
    print("PROVIDER119_PLAN",json.dumps({"targets":1748,"reused":1103,"new_targets":645,"regions_new_query":31,"tasks":len(tasks)}),flush=True)
    def run(t):
        c,period,stage,ks=t
        try:
            cs,r=query(ks,PERIODS[period],stage,geom[c])
            time.sleep(.45)
            return c,period,stage,ks,cs,r,None
        except Exception as e:return c,period,stage,ks,None,None,str(e)
    values={};receipts=[];errors=[]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for i,(c,period,stage,ks,cs,r,e) in enumerate(pool.map(run,tasks),1):
            if e:errors.append({"region":c,"period":period,"stage":stage,"keys":ks,"error":e})
            else:
                receipts.append({"region":c,"period":period,"stage":stage,**r})
                for k in ks:
                    k0=(c,k,period,stage)
                    assert k0 not in values
                    values[k0]=cs.get(k,0)
            if i%24==0:print("provider119 query",i,"/",len(tasks),"errors",len(errors),flush=True)
    write_json(OUT/"new_query_receipts.json",{"queries":receipts,"errors":errors})
    new=[]
    for r in missing.itertuples():
        kk=[(r.region,keys[r.species],r.period,s) for s in STAGES]
        if not all(k in values for k in kk):continue
        cs={s:values[k] for s,k in zip(STAGES,kk)}
        assert max(cs["Adult"],cs["Larva"])<=cs["ALL"]
        new.append({"region":r.region,"species":r.species,"category":r.category,"period":r.period,**cs})
    old=old.assign(vintage="prior1103")
    added=pd.DataFrame(new,columns=["region","species","category","period",*STAGES]).assign(vintage="new119")
    x=pd.concat([old,added],ignore_index=True)
    assert not x.duplicated(idx).any() and len(x)<=1748
    x.to_csv(OUT/"provider119_stage_cells.csv",index=False)
    # New-only geographic cohort is determined before acquisition.
    prior_regions=set(old.region);new_region=sorted(set(positive.region)-prior_regions)
    assert len(new_region)==28
    results={"combined":summary(x),"new_28_regions_only":summary(x[x.region.isin(new_region)]),
             "prior_48_regions_completed":summary(x[x.region.isin(prior_regions)])}
    total=x.groupby(["species","region"])[["Adult","Larva"]].sum().reset_index().merge(positive,on=["species","region"],suffixes=("_provider","_allsource"),validate="one_to_one")
    excess=((total.Adult_provider>total.Adult_allsource)|(total.Larva_provider>total.Larva_allsource))
    # Snapshot drift is diagnostic. Do not force equality by changing counts.
    report={"status":"PROVIDER119_COMPLETE" if len(x)==1748 else "PROVIDER119_PARTIAL",
            "frozen_positive_cells":874,"frozen_positive_species":146,"frozen_active_footprints":76,
            "original_eligible_region_count":119,"target_species_region_period_cells":1748,
            "prior_cells_reused":1103,"new_cells_completed":len(added),"missing_cells":1748-len(x),
            "query_successes":len(receipts),"query_errors":len(errors),"provider_title":meta["title"],
            "provider_counts_exceed_old_all_source_cells":int(excess.sum()),"new_region_codes":new_region,
            "results":results,
            "limits":["The 874 observed cells were fixed using all-source stage-positive records; 119 footprints include regions without stage evidence. Active support is 76 regions, not 119 independent fitted regions.",
                      "Combines two same-day live-index acquisitions; no exact archival identity assumed. Provider-specific counts exceeding earlier totals are reported.",
                      "Same source/period and adult-count adjustment reduce but do not eliminate stage annotation/detection bias. Adult-supported records do not establish local population presence or true larval absence.",
                      "Late-period primary model and fixed sensitivity/support gates inherited from prior analysis. New 28-region subset is geographic transfer evidence, not an independent experiment.",
                      "No ecological equivalence, actual feeding, establishment, or performance inferred."]}
    write_json(OUT/"provider119_summary.json",report)
    # Compact stdout avoids huge nested job logs; full report in artifact.
    compact={k:v for k,v in report.items() if k!="results"}
    compact["combined_primary"]={k:v for k,v in results["combined"].get("models",{}).items() if k in ("late_primary","early_primary","pooled_primary","late_without_monarch","late_min5","late_all_record_effort")}
    compact["new_regions_primary"]={k:v for k,v in results["new_28_regions_only"].get("models",{}).items() if k in ("late_primary","pooled_primary")}
    print("PROVIDER119_RESULT",json.dumps(compact,allow_nan=False),flush=True)
if __name__=="__main__":main()
