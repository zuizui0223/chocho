#!/usr/bin/env python3
"""Equal TDWG-division island-mainland sensitivity, with exact source replay."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA={"counts":"cfe3f3080a33e2a20121987430d0c3a7f9cd3430b856e61d9e473c6992d8ce51",
     "island":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51",
     "eu":"a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6",
     "dopi":"1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19",
     "provider":"2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb"}
def main():
    p=argparse.ArgumentParser()
    for k in SHA:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--geo",type=Path,default=Path("results/island-mainland-resource-q1/region_metrics.csv"))
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    z={}
    for k,h in SHA.items():
        f=getattr(a,k);assert hashlib.sha256(f.read_bytes()).hexdigest()==h,k
        z[k]=zipfile.ZipFile(f)
    counts=pd.read_csv(z["counts"].open("partner_counts.csv"))
    assert len(counts)==705528 and not counts.duplicated(["species","region","mode"]).any()
    assert hashlib.sha256(z["counts"].read("partner_counts.csv")).hexdigest()=="e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335"
    islands=set(pd.read_csv(z["island"].open("stage_island_species_counts.csv")).region)
    sp=set()
    for k in ("eu","dopi"):
        d=pd.read_csv(z[k].open("adult_partner_species_summary.csv"))
        sp|=set(d.loc[d.resolved_distributed_plant_species.ge(5)&d.resolved_source_studies.ge(2),"species"])
    assert len(sp)==26 and len(islands)==119
    raw=a.geo.read_bytes()
    assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="4aba89565354edc6c44d566523864cec66a30cbe"
    g=pd.read_csv(a.geo).rename(columns={"area_code_l3":"region","level1":"division","class":"geo"})
    geo=g.loc[g.geo.eq("mainland")|(g.geo.eq("island")&g.region.isin(islands)),["region","division","geo"]]
    assert len(geo)==356 and not geo.region.duplicated().any()
    N=geo.groupby(["division","geo"]).size().unstack(fill_value=0)
    keep=N.index[(N>=3).all(axis=1)].tolist();assert keep==[1,2,3,4,5,7,8]
    rng=np.random.default_rng(20261213);result={}
    for mode in ("eu_dopi","restricted_union","all_three"):
        sub=counts[counts.species.isin(sp)&counts.region.isin(geo.region)&counts["mode"].isin([mode,"larva"])].copy()
        assert sub.list_size.gt(0).all()
        sub["D"]=sub.introduced_increment/sub.list_size
        t=sub.pivot(index=["species","region"],columns="mode",values="D").reset_index().merge(geo,on="region",validate="many_to_one")
        assert len(t)==26*356
        t["gap"]=t.larva-t[mode]
        u=t[t.division.isin(keep)].groupby(["species","division","geo"]).gap.mean().unstack()
        d=(u.island-u.mainland).unstack();assert d.shape==(26,len(keep)) and not d.isna().any().any()
        ds=d.to_numpy();v=ds.mean(1);ix=rng.integers(0,26,(20000,26))
        ci=np.quantile(v[ix].mean(1),[.025,.975])
        jx=rng.integers(0,len(keep),(20000,len(keep)))
        both=np.quantile(ds[ix[:,:,None],jx[:,None,:]].mean(axis=(1,2)),[.025,.975])
        result[mode]={"divisions":keep,"division_gap":{str(k):float(v) for k,v in d.mean().items()},"equal_division_species_mean":float(v.mean()),"species_bootstrap95":ci.tolist(),"species_division_bootstrap95":both.tolist(),
            "leave_one_division_range":[float(min(d.drop(columns=c).to_numpy().mean() for c in keep)),float(max(d.drop(columns=c).to_numpy().mean() for c in keep))],"positive_species":int((v>0).sum())}
    expected={"eu_dopi":(-.015036868977751697,[-.03563056608073703,.0026541181333554443]),"restricted_union":(-.012294211853837719,[-.03200477339361844,.004440265305253386]),"all_three":(-.013058634272222359,[-.03210884231417483,.003674487410053262])}
    for k,(m,ci) in expected.items():
        assert abs(result[k]["equal_division_species_mean"]-m)<1e-10
        assert np.allclose(result[k]["species_division_bootstrap95"],ci,atol=1e-10,rtol=0)
    # Audit support overlap before joining distinct endpoints into a mechanism.
    pr=pd.read_csv(z["provider"].open("provider119_stage_cells.csv"));assert len(pr)==1748
    late=pr[pr.period.eq("late")].groupby("species")[["Adult","Larva"]].sum()
    rare=set(late.index[late.min(axis=1)>=20]);assert len(rare)==14
    overlap={"rarefaction14":len(rare),"fixed26":len(rare&sp)}
    for mode in ("eu_dopi","restricted_union","all_three"):
        mapped=set(counts.loc[counts["mode"].eq(mode)&counts.list_size.gt(0),"species"])
        overlap[mode]=len(rare&mapped)
    assert overlap=={"rarefaction14":14,"fixed26":4,"eu_dopi":4,"restricted_union":7,"all_three":9}
    report={"status":"EXPLORATORY_LOCAL_GEOGRAPHY_SENSITIVITY","geo_blob":"4aba89565354edc6c44d566523864cec66a30cbe",
        "method":"Fixed26 species; paired L-A introduced fraction, subtract mainland mean from island mean within each TDWG level1 division with >=3 geographic units each. Equal weights over 26 species and seven divisions. Species-only and paired species+division bootstrap (20,000 draws). Fixed observed lists and regions; post hoc sensitivity, not causal or a random global sample.",
        "region_counts":{k:{str(a):int(b) for a,b in v.items()} for k,v in N.to_dict().items()},
        "results":result,"endpoint_overlap":overlap,
        "limits":["Seven common-support divisions; Pacific excluded (zero mainland), Antarctic division excluded (one mainland). No general island effect inferred from this subset.",
          "Plants shared across species and regions; bootstrap does not correct phylogeny or all spatial dependence. Seven division clusters are few.",
          "The equal-record breadth and resource-richness findings are mostly on different species. Only four species overlap fixed26 and rarefaction14; do not claim a within-species mechanism joining these endpoints."]}
    a.out.mkdir(parents=True,exist_ok=True);(a.out/"division_balanced_stage_gap.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("DIVISION_BALANCED_STAGE_GAP",json.dumps(report,allow_nan=False))
if __name__=="__main__":main()
