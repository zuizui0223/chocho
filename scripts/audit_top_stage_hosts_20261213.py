#!/usr/bin/env python3
"""Lock top ten plants to prior contributions and audit exact-locality HOSTS.
The original HOSTS catalogue is not independent observation evidence."""
import argparse,csv,hashlib,json,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import pandas as pd
P=Path("_tophost_input");O=Path("_tophost_result")
SHA={"concentration":"ee5ff088d54e55fa766d8204f0e77d8b8bdfd66887cb096b5798f68f00ce4d58","attributes":"02ffe002661e9cea5007fa8565aaee09e8fd7ce22bd247f15878fb97130eab5d","island":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51","provider":"2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb","host":"8577c2398f8749c1c679a0f048bd87e3bf1de03302860c65a499f82580521ad0"}
def archive(k):
    f=P/(k+".zip");assert hashlib.sha256(f.read_bytes()).hexdigest()==SHA[k],k
    return zipfile.ZipFile(f)
def read(k,member,**kw):
    with archive(k) as z:return pd.read_csv(z.open(member),**kw)
def blob(f):
    v=f.read_bytes();return hashlib.sha1(b"blob "+str(len(v)).encode()+b"\0"+v).hexdigest()
def clean(x):return str(x or "").strip()
def base():
    with archive("concentration") as z:r=json.loads(z.read("plant_concentration_summary.json"))
    assert r["status"]=="EXPLORATORY_PLANT_IDENTITY_CONTRIBUTION_AND_REWEIGHTING" and r["unique_plants"]==675
    top=r["top_positive_plants"];assert len(top)==10
    fixed=set(read("attributes","listed_exact_species_aggregate.csv").species);assert len(fixed)==26
    stage=read("island","stage_island_species_counts.csv")
    prov=read("provider","provider119_stage_cells.csv")
    assert len(stage)==26656 and stage.region.nunique()==119 and len(prov)==1748
    assert not stage.duplicated(["species","region"]).any()
    assert (stage.Adult.sum(),stage.Larva.sum())==(157467,2902)
    assert (prov.Adult.sum(),prov.Larva.sum())==(22596,1565)
    grass=set(next(x for x in r["leave_one_family"]["families"] if x["family"]=="Poaceae")["lost_species"])
    assert len(grass)==9 and grass<=fixed
    return top,fixed,grass,stage,prov
def prepare():
    top,fixed,grass,stage,prov=base()
    res=read("host","_host_WCVP_resolution/host_name_resolution.csv",dtype=str,keep_default_na=False)
    t=[]
    for row in top:
        q=res[res.match_status.eq("matched")&res.accepted_name.eq(row["plant"])]
        ids=q.accepted_plant_name_id.unique();assert len(ids)==1,row["plant"]
        t.append({"id":ids[0],**row})
    pd.DataFrame(t).to_csv(P/"top_plant_ids.csv",index=False)
    pd.DataFrame({"region":sorted(stage.region.unique())}).to_csv(P/"regions.csv",index=False)
def describe(x):
    return {"rows":len(x),"butterflies":int(x.species.nunique()),"regions":int(x.region.nunique()),"species_region_cells":len(x[["species","region"]].drop_duplicates())}
def analysis():
    top,fixed,grass,stage,prov=base()
    td=pd.read_csv(P/"top_plant_ids.csv",dtype={"id":str})
    assert td.plant.tolist()==[x["plant"] for x in top]
    geo=pd.read_csv(P/"top_plant_geography.csv",dtype={"id":str,"region":str,"origin":str})
    assert not geo.duplicated(["id","region"]).any()
    assert geo.origin.isin(["native","introduced"]).all()
    assert set(geo.region)<=set(stage.region) and set(geo.id)<=set(td.id)
    for r in td.itertuples():
        assert len(geo[geo.id.eq(r.id)&geo.origin.eq("introduced")])==r.introduced_island_region_count,r.plant
    raw=P/"hosts.csv";cw=P/"crosswalk.csv"
    assert blob(raw)=="06749c04bd5b7a754d6f7717a31c01c51357cae8"
    assert blob(cw)=="3a785937aa3413c37b552ddeabd5f8fb6ec8249d"
    res=read("host","_host_WCVP_resolution/host_name_resolution.csv",dtype=str,keep_default_na=False)
    rr=res[res.match_status.eq("matched")&res.accepted_plant_name_id.isin(td.id)]
    assert not rr.input_host_name.duplicated().any()
    idmap=dict(zip(rr.input_host_name,rr.accepted_plant_name_id))
    names=dict(zip(td.id,td.plant))
    loc=pd.read_csv(cw,dtype=str,keep_default_na=False)
    assert not loc.HOSTS_location.duplicated().any()
    loc=loc[(loc.mapping_tier=="exact")&(~loc.WGSRPD3_codes.str.contains("|",regex=False))]
    cross=dict(zip(loc.HOSTS_location,loc.WGSRPD3_codes))
    h=pd.read_csv(raw,dtype=str,keep_default_na=False)
    assert len(h)==140485
    h["species"]=h["Insect Genus"].str.strip()+" "+h["Insect Species"].str.strip()
    h["input_plant"]=h["Hostplant Genus"].str.strip()+" "+h["Hostplant Species"].str.strip()
    h["id"]=h.input_plant.map(idmap)
    h=h[h.id.notna()&h.species.isin(stage.species)].copy()
    h["region"]=h.Location.map(cross)
    h["rearing"]=h["Lab Rearing"].str.strip().str.upper()
    edge=h[["species","id"]].drop_duplicates()
    for r in td.itertuples():
        assert len(edge[edge.id.eq(r.id)&edge.species.isin(fixed)])==r.larva_butterflies,r.plant
    g=edge.merge(geo,on="id",validate="many_to_many").merge(stage,on=["species","region"],validate="many_to_one")
    assert not g.duplicated(["species","region","id"]).any()
    g["plant"]=g.id.map(names)
    local=h[h.region.notna()&h.region.isin(stage.region)].copy()
    local=local[["_id","species","id","region","rearing"]].drop_duplicates()
    local=local.merge(g,on=["species","id","region"],validate="many_to_one",how="inner")
    local["plant"]=local.id.map(names)
    cohort={"fixed26":fixed,"all224":set(stage.species)}
    report={"status":"SOURCE_LOCKED_TOP10_HOST_GEOGRAPHY_AND_LOCALITY_REPORTS",
      "sources":SHA,"expected_top10_names":td.plant.tolist(),"global_larval_edges_224":len(edge),
      "top10_plant_region_counts":geo.groupby(["id","origin"]).size().unstack(fill_value=0).rename(index=names).to_dict("index"),
      "cohorts":{},"limits":["Top10 ranked previously by potential stage gap in fixed26; all224 transfer is exploratory, not independent species selection.",
        "A plant–butterfly–region combination counts when exact HOSTS pair and WCVP geography coincide. A larval record in the same region does not identify the consumed plant.",
        "Local HOSTS reports use the original same catalogue and exact single-region crosswalk; blank rearing flag does not establish wild feeding. No locality match is unknown, not absence.",
        "Fixed stage record geography is a contained footprint and plant distributions are entire botanical regions. No true occupancy, introduction pathway, performance or breeding dependence inferred."]}
    for k,sp in cohort.items():
        x=g[g.species.isin(sp)];y=local[local.species.isin(sp)]
        rr={}
        for o in ("native","introduced"):
            a=x[x.origin.eq(o)];ob=a[a.Larva.gt(0)]
            u=y[y.origin.eq(o)];u2=u[u.rearing.ne("Y")];uu=u2[u2.Larva.gt(0)]
            rr[o]={"potential_plant_species_region_triples":len(a),"potential_cells":describe(a),
                 "larval_record_overlap_triples":len(ob),"larval_overlap_cells":describe(ob),
                 "larval_record_incidences_in_unique_overlap_cells":int(ob[["species","region","Larva"]].drop_duplicates().Larva.sum()),
                 "exact_locality_report_rows":len(u),"non_explicit_rearing_report_rows":len(u2),
                 "local_report_triples":len(u2[["species","id","region"]].drop_duplicates()),
                 "local_report_and_larva_overlap_triples":len(uu[["species","id","region"]].drop_duplicates()),
                 "local_report_groups":[dict(species=s,plant=p,region=c,rows=int(len(hh)),larva_records=int(hh.Larva.iloc[0]),rearing_flags=sorted(set(hh.rearing))) for (s,p,c),hh in u2.groupby(["species","plant","region"],sort=True)]}
        report["cohorts"][k]=rr
    # Predefined targeted independent record screen: fixed26 and any mapped
    # introduced-only larval-positive cells in the full original panel.
    target=g[g.origin.eq("introduced")&g.Larva.gt(0)&(g.species.isin(fixed)|g.category.eq("I"))].copy()
    target=target[["species","region","category","Larva","id","plant"]].drop_duplicates()
    target.to_csv(P/"target_plant_cells.csv",index=False)
    rr2=res[res.match_status.eq("matched")&res.accepted_plant_name_id.isin(td.id)]
    rr2[["input_host_name","accepted_plant_name_id","accepted_name"]].to_csv(P/"target_synonyms.csv",index=False)
    report["targeted_metadata_scope"]={"triples":len(target),"cells":describe(target),"archived_larval_record_incidences":int(target[["species","region","Larva"]].drop_duplicates().Larva.sum())}
    support={}
    for k,sp in (("all26",fixed),("grass_empty9",grass),("residual17",fixed-grass)):
        q=stage[stage.species.isin(sp)&stage.Larva.gt(0)]
        lp=prov[prov.species.isin(sp)&prov.period.eq("late")&prov.Larva.gt(0)]
        support[k]={"panel_species":len(sp),"larval_records":int(q.Larva.sum()),"larval_cells":describe(q),"introduced_only_cells":describe(q[q.category.eq("I")]),"late_inat_larval_records":int(lp.Larva.sum()),"late_inat_larval_cells":describe(lp)}
    assert support["all26"]["larval_records"]==747 and support["grass_empty9"]["larval_records"]==28 and support["grass_empty9"]["late_inat_larval_records"]==0
    report["observation_support"]=support
    O.mkdir(exist_ok=True);(O/"top_host_bridge.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("TOP_HOST_BRIDGE",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("mode",choices=["prepare","analyze"]);p=a.parse_args();(prepare if p.mode=="prepare" else analysis)()
