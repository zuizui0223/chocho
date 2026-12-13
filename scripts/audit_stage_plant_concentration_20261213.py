#!/usr/bin/env python3
"""Audit whether a few shared plant identities drive the fixed-stage resource contrast.

All calculations are on mapped partner-list fractions, not consumption or
actual demographic effects. Source-derived individual memberships stay temporary.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
P=Path("_quantity_input");O=Path("_quantity_result")
SEED=20261213;B=20000
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stats(a):
    a=np.asarray(a,float)
    assert np.isfinite(a).all() and len(a)>0
    return {"mean":float(a.mean()),"min":float(a.min()),"max":float(a.max()),"positive":int((a>0).sum()),"n":len(a)}
def loo(a):
    a=np.asarray(a,float);return stats((a.sum()-a)/(len(a)-1))
def main():
    assert sha(O/"partner_counts.csv")=="e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335"
    x=pd.read_csv(P/"temporary_plant_attributes.csv",dtype={"id":str},keep_default_na=False)
    assert len(x)==1246 and x.id.nunique()==675 and x.species.nunique()==26
    assert not x.duplicated(["species","id"]).any()
    assert x.adult.sum()==778 and x.larva.sum()==493
    assert ((x.adult==1)&(x.larva==1)).sum()==25
    assert x.listed_exact.isin([0,1]).all()
    x["D"]=(x.current_island-x.native_island)/119
    assert x.D.between(0,1).all()
    # Each plant's geometry and source attributes are fixed across butterflies.
    for c in ("D","family","listed_exact","listed_wildcard","lifeform_raw","genus"):
        assert x.groupby("id")[c].nunique(dropna=False).max()==1,c
    names=pd.read_csv(P/"temporary_accepted_plant_names.csv",dtype={"id":str},keep_default_na=False)
    assert not names.id.duplicated().any() and set(names.id)==set(x.id)
    plants=sorted(x.id.unique());species=sorted(x.species.unique())
    # 26 x 675 incidence matrices; same plant identity used for both stages.
    A=x.pivot(index="species",columns="id",values="adult").reindex(index=species,columns=plants).fillna(0).to_numpy(float)
    L=x.pivot(index="species",columns="id",values="larva").reindex(index=species,columns=plants).fillna(0).to_numpy(float)
    u=x.drop_duplicates("id").set_index("id").loc[plants]
    D=u.D.to_numpy(float);crop=u.listed_exact.to_numpy(bool)
    wild=u.listed_wildcard.to_numpy(bool);families=u.family.replace("","UNKNOWN").to_numpy(str)
    name=names.set_index("id").loc[plants].name.to_numpy(str)
    AN=A.sum(1);LN=L.sum(1);assert min(AN)>0 and min(LN)>0
    # Signed contributions to the original mean gap at fixed list denominators.
    C=(L/LN[:,None]-A/AN[:,None])*D[None,:]
    cp=C.mean(0);gap=float(cp.sum())
    assert abs(gap-.033374359254466364)<1e-12
    assert abs(cp[crop].sum()-.019907524250083686)<1e-12
    assert abs(cp[~crop].sum()-.01346683500438268)<1e-12
    assert abs(cp[wild].sum()-.014082450781825899)<1e-12
    def row(i):
        return {"plant":name[i],"family":families[i],"listed_exact":bool(crop[i]),"listed_wildcard":bool(wild[i]),
          "introduced_island_region_count":int(round(D[i]*119)),"adult_butterflies":int(A[:,i].sum()),"larva_butterflies":int(L[:,i].sum()),
          "signed_contribution":float(cp[i])}
    pos=np.argsort(-cp,kind="stable");pos=pos[cp[pos]>0]
    neg=np.argsort(cp,kind="stable");neg=neg[cp[neg]<0]
    def concentration(ii):
        v=cp[ii];posv=np.sort(v[v>0])[::-1]
        return {"plant_count":len(ii),"positive_count":int((v>0).sum()),"negative_count":int((v<0).sum()),
                "net":float(v.sum()),"positive_total":float(posv.sum()),"negative_total":float(v[v<0].sum()),
                "top_positive_share":{str(k):float(posv[:k].sum()/posv.sum()) if len(posv) else None for k in (1,3,5,10,20)}}
    # Recompute normalized stage lists after removal. Never count an empty
    # residual list as zero resources; report lost butterflies explicitly.
    def remove(indices):
        k=np.ones(len(plants),bool);k[np.asarray(indices,dtype=int)]=False
        na=A[:,k].sum(1);nl=L[:,k].sum(1);ok=(na>0)&(nl>0)
        assert ok.any()
        orig=C.sum(1)[ok];v=L[ok][:,k]@D[k]/nl[ok]-A[ok][:,k]@D[k]/na[ok]
        return {"removed_plants":int((~k).sum()),"retained_species":int(ok.sum()),
                "lost_species":[s for s,o in zip(species,ok) if not o],
                "renormalized_gap":float(v.mean()),"same_species_full_gap":float(orig.mean()),
                "change":float((orig-v).mean()),"positive_species":int((v>0).sum())}
    # All single plants and all single families; signed contribution ordering
    # is post hoc diagnostic rather than a random deletion null.
    one=[remove([i]) for i in range(len(plants))]
    fnames=sorted(set(families));fi={f:np.flatnonzero(families==f) for f in fnames}
    frows=[{"family":f,"plants":len(ii),"contribution":float(cp[ii].sum()),**remove(ii)} for f,ii in fi.items()]
    frows.sort(key=lambda r:(-r["contribution"],r["family"]))
    onefull=[v["renormalized_gap"] for v in one if v["retained_species"]==26]
    ffull=[v["renormalized_gap"] for v in frows if v["retained_species"]==26]
    assert onefull and ffull
    result={"status":"EXPLORATORY_PLANT_IDENTITY_CONTRIBUTION_AND_REWEIGHTING",
      "species":26,"unique_plants":675,"full_gap":gap,"families":len(fnames),
      "concentration":{"all":concentration(np.arange(len(plants))),"listed_exact":concentration(np.flatnonzero(crop)),"unlisted_exact":concentration(np.flatnonzero(~crop))},
      "top_positive_plants":[row(i) for i in pos[:10]],"top_negative_plants":[row(i) for i in neg[:5]],
      "top_positive_listed_plants":[row(i) for i in pos[crop[pos]][:10]],
      "leave_one_plant":{"all_26_retained":len(onefull),"with_empty_stage_list":len(one)-len(onefull),"gap_range":[float(min(onefull)),float(max(onefull))],
         "all_cohorts_range":[float(min(v["renormalized_gap"] for v in one)),float(max(v["renormalized_gap"] for v in one))]},
      "leave_one_family":{"all_26_retained":len(ffull),"with_empty_stage_list":len(frows)-len(ffull),"gap_range":[float(min(ffull)),float(max(ffull))],"families":frows},
      "ranked_removal":{str(k):remove(pos[:k]) for k in (1,3,5,10,20)},
      "ranked_listed_removal":{str(k):remove(pos[crop[pos]][:k]) for k in (1,3,5,10,20)},
      "all_listed_removal":remove(np.flatnonzero(crop)),
      "species_leave_one":{"full":loo(C.sum(1)),"listed":loo(C[:,crop].sum(1)),"unlisted":loo(C[:,~crop].sum(1))}}
    assert abs(result["all_listed_removal"]["renormalized_gap"]-.021151700736850514)<1e-12
    # Multiplicative exponential reweighting sensitivity: normalized within
    # each stage list, common plant (or family) weight across all butterflies.
    # This is not a population sampling CI. All weights positive, preserving
    # all 26 species and each original partner list's support.
    rng=np.random.default_rng(SEED)
    fidx=np.array([fnames.index(f) for f in families])
    G={"species_only":[],"plant_only":[],"species_and_plant":[],"species_and_family":[]}
    for start in range(0,B,250):
        m=min(250,B-start)
        sw=rng.exponential(1,(m,26));sw/=sw.sum(1,keepdims=True)
        pw=rng.exponential(1,(m,len(plants)))
        fw=rng.exponential(1,(m,len(fnames)))[:,fidx]
        def weighted(w,s):
            al=w@A.T;ll=w@L.T
            assert np.all(al>0) and np.all(ll>0)
            def v(d):return (w*d)@L.T/ll-(w*d)@A.T/al
            g=v(D);c=v(D*crop);u=v(D*~crop)
            assert np.allclose(g,c+u,atol=1e-12)
            return np.column_stack([(z*s).sum(1) for z in (g,c,u)])
        G["species_only"].append(weighted(np.ones((m,len(plants))),sw))
        G["plant_only"].append(weighted(pw,np.full((m,26),1/26)))
        G["species_and_plant"].append(weighted(pw,sw))
        G["species_and_family"].append(weighted(fw,sw))
    result["weight_sensitivity"]={}
    for k,parts in G.items():
        m=np.concatenate(parts);assert m.shape==(B,3) and np.isfinite(m).all()
        result["weight_sensitivity"][k]={label:{"median":float(np.median(v)),"central95_range":np.quantile(v,[.025,.975]).tolist(),"fraction_positive":float((v>0).mean())} for label,v in zip(("full","listed_component","unlisted_component"),m.T)}
    result["limits"]=["Signed contributions and ranked removal are descriptive accounting; removal renormalizes each remaining list and may change the butterfly cohort.",
      "One plant's records may recur across butterflies; common plant/family random weights preserve those repeated identities. Reweighting ranges are a sensitivity to list and species weighting, not population confidence intervals or formal control of dependence.",
      "FAO exact-listed does not mean all crops, and unlisted does not mean uncultivated; 37 unresolved source labels remain. No inference of introduction pathways, resource dependence, actual feeding or performance.",
      "Fixed26 cohort, 119 geography units and documented partner identities. No generalization to all butterflies. No raw butterfly-plant memberships exported."]
    O.mkdir(exist_ok=True);(O/"plant_concentration_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("PLANT_CONCENTRATION_RESULT",json.dumps({k:v for k,v in result.items() if k!="leave_one_family"},allow_nan=False),flush=True)
if __name__=="__main__":main()
