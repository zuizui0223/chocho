#!/usr/bin/env python3
"""Exploratory dual mapped resources vs larval recording, no inferred absences."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
def main():
    p=argparse.ArgumentParser();p.add_argument("--island",type=Path,required=True);p.add_argument("--partner",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert hashlib.sha256(a.island.read_bytes()).hexdigest()=="27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51"
    assert hashlib.sha256(a.partner.read_bytes()).hexdigest()=="a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6"
    with zipfile.ZipFile(a.island) as z:d=pd.read_csv(z.open("stage_island_species_counts.csv"))
    with zipfile.ZipFile(a.partner) as z:
        roster=pd.read_csv(z.open("adult_partner_species_summary.csv"))
        mp=pd.read_csv(z.open("adult_partner_resource_cells.csv"))
    assert len(d)==26656 and len(roster)==224 and d.Adult.sum()==157467 and d.Larva.sum()==2902
    assert not mp.duplicated(["species","region"]).any()
    d=d.merge(mp,on=["species","region"],how="left",validate="one_to_one")
    d["nectar_map"]=d.adult_current.eq(1).astype(int)
    d["has_larva"]=d.Larva.gt(0).astype(int)
    d["log_adult"]=np.log1p(d.Adult)
    d["intro"]=(d.category=="I").astype(int)
    out=[]
    for plants,studies in [(1,1),(3,1),(5,2),(10,2)]:
        s=roster.query("resolved_distributed_plant_species>=@plants and resolved_source_studies>=@studies")
        x=d[d.species.isin(s.species)]
        g=x[(x.Adult>0)&x.category.isin(["N","I"])].copy()
        m=smf.ols("has_larva ~ nectar_map + intro + log_adult + C(species) + C(region)",data=g).fit()
        cov,*_=cov_cluster_2groups(m,pd.factorize(g.species)[0],pd.factorize(g.region)[0])
        j=m.model.exog_names.index("nectar_map")
        b=float(m.params["nectar_map"]);se=float(np.sqrt(cov[j,j]))
        cross=int((g.groupby("species").nectar_map.nunique()==2).sum())
        cr=int((g.groupby("region").nectar_map.nunique()==2).sum())
        a0=g[g.nectar_map==0];a1=g[g.nectar_map==1]
        X=m.model.exog;full=int(np.linalg.matrix_rank(X));reduced=int(np.linalg.matrix_rank(np.delete(X,j,axis=1)))
        out.append(dict(plants=plants,studies=studies,cohort=len(s),N=len(g),species=int(g.species.nunique()),regions=int(g.region.nunique()),
            cross_species=cross,cross_regions=cr,unmapped_n=len(a0),unmapped_larva=int(a0.has_larva.sum()),
            mapped_n=len(a1),mapped_larva=int(a1.has_larva.sum()),coefficient=b,interval=[b-1.96*se,b+1.96*se],
            rank=full,reduced_rank=reduced,df=float(m.df_resid),
            passes_previous_support_gate=bool(cross>=10 and cr>=10 and min(g.species.nunique(),g.region.nunique())>=20 and min(len(a0),len(a1))>=20)))
    receipt=json.loads((Path(__file__).resolve().parents[1]/"results/life_stage_coverage_20261213/VERIFIED_DUAL_RESOURCE_EXPLORATORY.json").read_text())
    for actual,expected in zip(out,receipt["results"]):
        for k,v in expected.items():
            if isinstance(v,list):assert np.allclose(actual[k],v,atol=1e-8,rtol=0),k
            elif isinstance(v,float):assert abs(actual[k]-v)<1e-8,k
            else:assert actual[k]==v,k
    assert all(not r["passes_previous_support_gate"] for r in out)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("PASS all four source-locked exploratory dual-resource contrasts; all fail minimum cross-category species support")
if __name__=="__main__":main()
