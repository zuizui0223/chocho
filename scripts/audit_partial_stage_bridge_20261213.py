#!/usr/bin/env python3
"""Read archived aggregate cells, never individual occurrences.
Exploratory record-composition endpoint; no population or causal interpretation.
"""
import argparse, hashlib, json, zipfile, math
from pathlib import Path
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
P=Path(__file__).resolve().parents[1]
OLD_SHA="b8887643b6c30c52105b61a342c4edaa6f5ccc349e653435bfc8a90426e1fde8"
PARTNER_SHA="a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6"
def loadzip(path,sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    return zipfile.ZipFile(path)
def load_island(z):
    d=pd.read_csv(z.open("stage_island_species_counts.csv"))
    assert len(d)==84*224 and d.region.nunique()==84 and d.species.nunique()==224
    assert not d.duplicated(["region","species"]).any()
    assert d.Adult.sum()==14874 and d.Larva.sum()==1014
    assert set(d.category)=={"N","I","Z"} and (d[["Adult","Larva"]]>=0).all().all()
    return d
def summarize(d):
    intro=d[(d.category=="I")&(d.Larva>0)]
    ext=intro[intro.species!="Danaus plexippus"]
    r={"regions":int(d.region.nunique()),"cells":int(len(d)),
       "intro_larval_cells":{"cells":int(len(intro)),"species":int(intro.species.nunique()),
         "regions":int(intro.region.nunique()),"records":int(intro.Larva.sum()),
         "without_monarch_cells":int(len(ext)),"without_monarch_species":int(ext.species.nunique()),
         "without_monarch_regions":int(ext.region.nunique())},
       "intro_larval_species":[{"species":str(s),"regions":int(len(g)),"records":int(g.Larva.sum())}
          for s,g in intro.groupby("species")],
       "adult_thresholds":{},"exploratory_adjusted":{}}
    for t in [1,5,20]:
        sub=d[d.Adult>=t]
        r["adult_thresholds"][str(t)]={c:{"cells":int(len(g)),"larva_positive":int((g.Larva>0).sum()),
          "fraction":float((g.Larva>0).mean())} for c,g in sub.groupby("category")}
    a=d[(d.Adult>0)&d.category.isin(["I","N"])].copy()
    a["has_larva"]=(a.Larva>0).astype(int); a["intro"]=(a.category=="I").astype(int);a["log_adult"]=np.log1p(a.Adult)
    for label,g in [("all",a),("without_monarch",a[a.species!="Danaus plexippus"])]:
        m=smf.ols("has_larva ~ intro + log_adult + C(species) + C(region)",data=g).fit()
        cov,*_=cov_cluster_2groups(m,pd.factorize(g.species)[0],pd.factorize(g.region)[0])
        j=m.model.exog_names.index("intro"); b=float(m.params["intro"]); se=math.sqrt(float(cov[j,j]))
        r["exploratory_adjusted"][label]={"n":int(len(g)),"species":int(g.species.nunique()),"regions":int(g.region.nunique()),
           "rank":int(m.model.rank),"estimate_probability_difference":b,"two_way_cluster_normal_95":[b-1.96*se,b+1.96*se],
           "species_with_both_categories":int((g.groupby("species").category.nunique()==2).sum()),
           "regions_with_both_categories":int((g.groupby("region").category.nunique()==2).sum())}
    return r
def match_partner(d,z):
    p=pd.read_csv(z.open("adult_partner_species_summary.csv"))
    t=pd.read_csv(z.open("adult_partner_resource_cells.csv"))
    assert len(p)==224 and not t.duplicated(["species","region"]).any()
    p=p[(p.resolved_distributed_plant_species>=5)&(p.resolved_source_studies>=2)]
    assert len(p)==25
    x=d[d.species.isin(p.species)].merge(t,on=["species","region"],how="left",validate="one_to_one")
    x["adult_map"]=x.adult_current.eq(1);x["larva_map"]=x.category.ne("Z")
    out={"species":25,"adult_records":int(x.Adult.sum()),"larval_records":int(x.Larva.sum()),
          "adult_positive_species":int(x.loc[x.Adult>0,"species"].nunique()),"larva_positive_species":int(x.loc[x.Larva>0,"species"].nunique()),
          "both_recorded_cells":int(((x.Adult>0)&(x.Larva>0)).sum()),"map_overlap":{}}
    for (a,l),g in x.groupby(["adult_map","larva_map"]):
        out["map_overlap"][f"adult_{int(a)}_larva_{int(l)}"]={"cells":int(len(g)),"adult_positive":int((g.Adult>0).sum()),"larva_positive":int((g.Larva>0).sum())}
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--island",type=Path,required=True);p.add_argument("--partner",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    z=loadzip(a.island,OLD_SHA);d=load_island(z);r=summarize(d)
    r["matched_adult_partner"]=match_partner(d,loadzip(a.partner,PARTNER_SHA))
    assert r["intro_larval_cells"]["cells"]==22 and r["intro_larval_cells"]["species"]==9
    assert r["intro_larval_cells"]["without_monarch_cells"]==13
    assert abs(r["exploratory_adjusted"]["all"]["estimate_probability_difference"]-.04714444436872846)<1e-9
    assert abs(r["exploratory_adjusted"]["without_monarch"]["estimate_probability_difference"]-.06119062211212742)<1e-9
    assert r["matched_adult_partner"]["both_recorded_cells"]==29
    r["scope"]="84 contained island footprints; exploratory probability of at least one indexed larval record given an adult record, not occupancy or confirmed feeding. Provider/annotation differences remain; two-way clustered normal intervals descriptive. Adult partner catalogue is European and incomplete."
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print(json.dumps(r,allow_nan=False))
if __name__=="__main__":main()
