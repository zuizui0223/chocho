#!/usr/bin/env python3
"""Map-level union and support audit; source IDs are not independent studies."""
import argparse,gzip,hashlib,json,zipfile
from pathlib import Path
import pandas as pd
import numpy as np
SHA={"eu":"a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6","dopi":"1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19","globi":"24cf74f96d538d4222362c5885a80e485ceee83b2e70b614da1b414be3325111","island":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51","provider":"2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb"}
def load(p,k):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA[k],k
    return zipfile.ZipFile(p)
def mapped(x):return set(zip(x.species,x.region))
def nsp(x):return {s for s,c in x}
def support(d,roster,mp):
    x=d[d.species.isin(roster)&d.Adult.gt(0)&d.category.isin(["N","I"])].copy()
    x["adult_map"]=[int((s,c) in mp) for s,c in zip(x.species,x.region)]
    crossS=int((x.groupby("species").adult_map.nunique()==2).sum())
    crossR=int((x.groupby("region").adult_map.nunique()==2).sum())
    groups={str(k):{"cells":len(g),"larval":int(g.Larva.gt(0).sum())} for k,g in x.groupby("adult_map")}
    return {"panel_species":len(roster),"n":len(x),"observed_species":int(x.species.nunique()),"regions":int(x.region.nunique()),"cross_species":crossS,"cross_regions":crossR,"groups":groups,"support_gate":bool(crossS>=10 and crossR>=10 and min(x.species.nunique(),x.region.nunique())>=20 and len(groups)==2 and min(v["cells"] for v in groups.values())>=20)}
def main():
    p=argparse.ArgumentParser()
    for k in SHA:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--subset-map",type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    z={k:load(getattr(a,k),k) for k in SHA}
    d=pd.read_csv(z["island"].open("stage_island_species_counts.csv"));prov=pd.read_csv(z["provider"].open("provider119_stage_cells.csv"))
    assert len(d)==26656 and len(prov)==1748 and d.Adult.sum()==157467 and d.Larva.sum()==2902
    assert not d.duplicated(["species","region"]).any()
    q=d[d.category.eq("I")&d.Larva.gt(0)];focal=set(q.species);regions=set(d.region)
    assert len(q)==42 and len(focal)==18 and q.Larva.sum()==818
    S={};R={}
    for k in ("eu","dopi","globi"):
        x=pd.read_csv(z[k].open("adult_partner_resource_cells.csv"));r=pd.read_csv(z[k].open("adult_partner_species_summary.csv"))
        assert len(r)==224 and not x.duplicated(["species","region"]).any() and x.adult_current.eq(1).all()
        S[k]=mapped(x);R[k]=r
    S["union"]=S["eu"]|S["dopi"];S["all_three"]=S["union"]|S["globi"]
    assert [len(S[k]) for k in ("eu","dopi","globi","union","all_three")]==[8147,3916,4647,9468,12885]
    assert len(nsp(S["all_three"]))==63
    e=pd.read_csv(z["globi"].open("source_candidate_edges.csv"));v=e[e.interaction.eq("visitsFlowersOf")].copy()
    ns=v.source_namespace.str.lower()
    v["source_group"]=np.where(ns.str.contains("euppollnet|/dopi$"),"explicit_EU_or_DoPI",np.where(ns.str.contains("/inaturalist$"),"iNaturalist","other_unverified_overlap"))
    sourcegroups={k:{"edge_rows":len(g),"unique_raw_pairs":int(g[["butterfly","plant"]].drop_duplicates().shape[0]),"species":int(g.butterfly.nunique()),"namespaces":int(g.source_namespace.nunique()),"explicit_adult_rows":int(g.source_stage_label.fillna("").str.lower().eq("adult").sum())} for k,g in v.groupby("source_group")}
    assert [sourcegroups[k]["edge_rows"] for k in ("explicit_EU_or_DoPI","iNaturalist","other_unverified_overlap")]==[624,2388,1314]
    # Produce input for exact WCVP remap. Namespace labels are not studies.
    sub=v[v.source_group.eq("other_unverified_overlap")][["plant","butterfly","source_namespace"]].drop_duplicates()
    sub.columns=["Plant_accepted_name","Pollinator_accepted_name","Study_id"]
    sub.to_csv(a.out/"non_inat_non_EU_DoPI_input.csv.gz",index=False,compression="gzip")
    if a.subset_map:
        x=pd.read_csv(a.subset_map)
        assert not x.duplicated(["species","region"]).any()
        S["globi_restricted"]=mapped(x)
        assert S["globi_restricted"]<=S["globi"]
        S["restricted_union"]=S["union"]|S["globi_restricted"]
    support_roster=set()
    for k in ("eu","dopi"):
        r=R[k];support_roster|=set(r.loc[r.resolved_distributed_plant_species.ge(5)&r.resolved_source_studies.ge(2),"species"])
    assert len(support_roster)==26
    coverage={k:{"species":len(nsp(s)),"global_cells":len(s),"island119_cells":sum(c in regions for _,c in s),"focal18_species":len(nsp(s)&focal),"focal42_cells":sum((r.species,r.region) in s for r in q.itertuples())} for k,s in S.items()}
    result={"status":"MAPPED_RESOURCE_OVERLAP_NOT_FIELD_VALIDATION","coverage":coverage,
       "dopi_added_global":len(S["dopi"]-S["eu"]),"globi_added_global":len(S["globi"]-S["union"]),
       "sourcegroups":sourcegroups,"support":{},
       "limits":["Union deduplicates mapped species-region cells only, not independent source studies or field observations.","GloBI contains iNaturalist, EuPPollNet and DoPI; the restricted proxy excludes explicit matching namespaces but does not certify the remaining sources independent.","Unlabelled flower visits are not explicit adult or nectar observations.","Resource presence map becomes nearly saturated; unmapped is unknown, not absence. Do not interpret FE coefficients where the fixed support gate fails."]}
    for label,f in [("all_source",d),("inat_late",prov[prov.period.eq("late")])]:
        for k in ("union","all_three","restricted_union"):
            if k not in S:continue
            for cohort,roster in [("any",nsp(S[k])),("fixed_supported26",support_roster),("focal_mapped",nsp(S[k])&focal)]:
                result["support"][label+"_"+k+"_"+cohort]=support(f,roster,S[k])
    assert coverage["all_three"]=={"species":63,"global_cells":12885,"island119_cells":2974,"focal18_species":16,"focal42_cells":25}
    assert result["support"]["all_source_all_three_focal_mapped"]["cross_species"]==2
    (a.out/"map_union_support.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("ADULT_UNION_SUPPORT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
