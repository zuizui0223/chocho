#!/usr/bin/env python3
"""Conditional count allocation diagnostic, not a demographic null."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import gammaln

PROVIDER_SHA='2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb'
GEO_SHA='57507353d9bfb81689618b1876b41df29428b197c07444f0eef9f2fc55454682'
SEED=20261213
B=10000
M=20

def load(p, sha, member):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member))

def richness(c,m):
    c=np.asarray(c,dtype=np.int64)
    N=c.sum(axis=-1,keepdims=True)
    assert np.all(N>=m)
    n=N-c
    logden=gammaln(N+1)-gammaln(N-m+1)
    k=np.maximum(n-m,0)
    return np.where(n<m,1.,-np.expm1(np.minimum(0.,gammaln(n+1)-gammaln(k+1)-logden))).sum(axis=-1)

def run(x, strata):
    rng=np.random.default_rng(SEED+int(strata))
    out=[];sim=[]
    for s,g in x.groupby('species',sort=True):
        a=g.Adult.to_numpy(np.int64);l=g.Larva.to_numpy(np.int64);pool=a+l
        if min(a.sum(),l.sum())<M:continue
        groups=g.level1.to_numpy() if strata else np.zeros(len(g),dtype=int)
        sa=np.zeros((B,len(a)),dtype=np.int64)
        for k in np.unique(groups):
            idx=np.flatnonzero(groups==k);p=pool[idx];n=int(a[idx].sum())
            if n==p.sum():sa[:,idx]=p
            elif n==0:pass
            else:sa[:,idx]=rng.multivariate_hypergeometric(p,n,size=B)
        sl=pool[None,:]-sa
        assert np.all(sa.sum(axis=1)==a.sum()) and np.all(sl.sum(axis=1)==l.sum())
        delta=richness(sa,M)-richness(sl,M)
        ob=float(richness(a,M)-richness(l,M));sim.append(delta)
        out.append({'species':s,'adult_records':int(a.sum()),'larva_records':int(l.sum()),'regions_positive_either':int((pool>0).sum()),'level1_positive_either':int(g.loc[pool>0,'level1'].nunique()),'observed_difference':ob,'null_mean':float(delta.mean()),'null_q025':float(np.quantile(delta,.025)),'null_q975':float(np.quantile(delta,.975)),'excess':ob-float(delta.mean())})
    d=pd.DataFrame(out);sim=np.stack(sim,axis=1)
    assert len(d)==14 and abs(d.observed_difference.mean()-.9183730605680637)<1e-8
    def summarize(idx):
        ob=float(d.loc[idx,'observed_difference'].mean());null=sim[:,idx].mean(axis=1)
        return {'species':int(idx.sum()),'observed_mean':ob,'null_mean':float(null.mean()),'null_95':np.quantile(null,[.025,.975]).tolist(),'observed_minus_null_mean':ob-float(null.mean()),'upper_tail_monte_carlo':float((1+(null>=ob).sum())/(B+1)),'lower_tail_monte_carlo':float((1+(null<=ob).sum())/(B+1))}
    return d,{'all':summarize(np.ones(len(d),dtype=bool)),'without_monarch':summarize(d.species.ne('Danaus plexippus').to_numpy()),'without_largest_observed_difference':{'excluded':d.loc[d.observed_difference.idxmax(),'species'],**summarize(d.index!=d.observed_difference.idxmax())}}

def main():
    p=argparse.ArgumentParser();p.add_argument('--provider',type=Path,required=True);p.add_argument('--geo',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    d=load(a.provider,PROVIDER_SHA,'provider119_stage_cells.csv');g=load(a.geo,GEO_SHA,'island_aggregates.csv')
    assert len(d)==1748 and d.Adult.sum()==22596 and d.Larva.sum()==1565 and g.code.nunique()==126
    x=d[d.period.eq('late')].merge(g[['code','level1']],left_on='region',right_on='code',validate='many_to_one');assert len(x)==874 and x.level1.notna().all()
    a.out.mkdir(parents=True,exist_ok=True)
    report={'status':'EXPLORATORY_STAGE_RECORD_ALLOCATION_DIAGNOSTIC','period':'2018-2024','draw_per_stage':M,'simulations':B,'seed':SEED,'results':{},'limits':['The randomization treats labelled-stage incidences as exchangeable conditional on pooled region counts and stage totals. Stage-specific detectability, observer effort, annotation and possible overlapping stage labels can violate this null.','The stratified version fixes stage totals within TDWG level1 divisions, not within each survey, observer, season or island.','Species selected for >=20 incidences per stage; neither range occupancy, biological dispersal nor resource causation inferred. Monte Carlo tails refer only to the stated count-allocation null.']}
    for s in [False,True]:
        t='species_level1_fixed' if s else 'species_fixed';table,result=run(x,s);table.to_csv(a.out/(t+'.csv'),index=False);report['results'][t]=result
    (a.out/'stage_allocation_null.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print("STAGE_ALLOCATION_NULL",json.dumps(report,allow_nan=False))
if __name__=='__main__':main()
