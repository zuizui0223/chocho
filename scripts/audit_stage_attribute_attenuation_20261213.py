#!/usr/bin/env python3
"""Replay paired attenuation on an identical species panel, not causal mediation."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA="02ffe002661e9cea5007fa8565aaee09e8fd7ce22bd247f15878fb97130eab5d"
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert hashlib.sha256(a.source.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(a.source) as z:
        x=pd.read_csv(z.open("matched_species_aggregate.csv"))
        r=json.loads(z.read("plant_attribute_summary.json"))
        e=pd.read_csv(z.open("listed_exact_species_aggregate.csv"))
        w=pd.read_csv(z.open("listed_wildcard_species_aggregate.csv"))
    assert r["status"]=="EXPLORATORY_CROP_AND_LIFEFORM_DIAGNOSTIC" and r["species"]==26 and r["memberships"]==1246
    assert len(e)==len(w)==26 and e.species.nunique()==w.species.nunique()==26
    assert not x.duplicated(["species","method"]).any()
    assert x.groupby("method").size().to_dict()=={"lifeform":22,"native":25,"native_crop":25,"native_lifeform":21,"native_lifeform_crop":19}
    d=x.pivot(index="species",columns="method",values="D")
    q=d.dropna(subset=["native_lifeform_crop"])
    assert q.shape==(19,5) and not q.isna().any().any()
    rng=np.random.default_rng(20261213)
    rng.integers(0,len(q),(20000,len(q)))  # preserve local calculation RNG sequence
    def describe(v):
        v=np.asarray(v,dtype=float);i=rng.integers(0,len(v),(20000,len(v)))
        return {"n":len(v),"mean":float(v.mean()),"species_bootstrap_95":np.quantile(v[i].mean(axis=1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"negative":int((v<0).sum())}
    pairs={}
    for aa,bb in [("native","native_crop"),("native","native_lifeform"),("native","native_lifeform_crop"),("native_lifeform","native_lifeform_crop"),("native_crop","native_lifeform_crop")]:
        pairs[aa+"_minus_"+bb]=describe(q[aa]-q[bb])
    y=x[x.method.eq("native_lifeform_crop")]
    pairs["unmatched_minus_joint"]=describe(y.same_species_unmatched_D-y.D)
    assert abs(pairs["unmatched_minus_joint"]["mean"]-.028571202541434117)<1e-10
    assert abs(pairs["native_minus_native_crop"]["mean"]-.01154102334568301)<1e-10
    assert abs(pairs["native_minus_native_lifeform_crop"]["mean"]-.016898404990192913)<1e-10
    full=r["primary_full_gap"]["mean"];part={}
    for k in ("listed_exact","listed_wildcard"):
        c=r["crop"][k]
        assert abs(c["listed_contribution_gap"]["mean"]+c["unlisted_contribution_gap"]["mean"]-full)<1e-12
        part[k]={"listed_fraction_of_mean_gap":c["listed_contribution_gap"]["mean"]/full,
                 "remaining_renormalized_gap":c["renormalized_gap"],"listed_removal_paired_difference":c["paired_full_minus_renormalized"]}
    out={"status":"EXPLORATORY_FIXED19_ATTENUATION_REPLAY","source_sha256":SHA,"common_species":19,
         "fixed19_method_means":{k:float(v) for k,v in q.mean().items()},
         "paired_changes":pairs,"crop_partitions":part,
         "limits":["Same species across matched specifications, but plant pairs/stratum weights differ; attenuation is not a causal effect or an explained fraction.",
                   "Matched sets select common support. FAO unlisted does not mean uncultivated. WCVP lifeform is a primary descriptor. Plant family still poorly matched.",
                   "Species bootstrap holds geographic units and documented lists fixed; no phylogenetic or plant-level dependence correction. No proof of biological equivalence."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FIXED19_ATTENUATION",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
