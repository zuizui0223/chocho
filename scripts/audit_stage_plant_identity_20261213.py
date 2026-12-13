#!/usr/bin/env python3
"""Fixed 26 butterfly diagnostic: shared plants and native-range matched stage-exclusive plants."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
P=Path("_quantity_input");O=Path("_quantity_result")
def chk(p,h):assert hashlib.sha256(p.read_bytes()).hexdigest()==h,str(p)
def read(n,member,h):
    p=P/n;chk(p,h)
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member))
def prep():
    panel=set()
    for n,h in [("eu.zip","a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6"),("dopi.zip","1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19")]:
        d=read(n,"adult_partner_species_summary.csv",h);panel|=set(d.loc[d.resolved_distributed_plant_species.ge(5)&d.resolved_source_studies.ge(2),"species"])
    d=read("island.zip","stage_island_species_counts.csv","27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51")
    regs=set(d.region);assert len(panel)==26 and len(regs)==119
    gf=Path("results/island-mainland-resource-q1/region_metrics.csv");raw=gf.read_bytes()
    assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="4aba89565354edc6c44d566523864cec66a30cbe"
    g=pd.read_csv(gf);main=set(g.loc[g["class"].eq("mainland"),"area_code_l3"])
    assert len(main)==237 and not main&regs
    pd.DataFrame([(t,s) for t,ss in (("species",panel),("island",regs),("mainland",main)) for s in sorted(ss)],columns=["type","species"]).to_csv(P/"plant_scope.csv",index=False)
def analysis():
    chk(O/"partner_counts.csv","e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335")
    x=pd.read_csv(P/"temporary_plant_membership.csv",dtype={"id":str})
    assert not x.duplicated(["species","id"]).any()
    assert x.species.nunique()==26 and x.adult.isin([0,1]).all() and x.larva.isin([0,1]).all()
    assert (x.adult+x.larva>=1).all()
    x["membership"]=np.select([x.adult.eq(1)&x.larva.eq(1),x.adult.eq(1)],["shared","adult_only"],default="larva_only")
    # Pre-fixed native range bins in numbers of 369 botanical regions.
    x["native_bin"]=pd.cut(x.native_global,[-1,0,1,5,15,40,369],labels=["0","1","2-5","6-15","16-40","41+"])
    assert x.native_bin.notna().all()
    x["family"]=x.family.fillna("")
    x["delta_i"]=(x.current_island-x.native_island)/119
    x["delta_m"]=(x.current_mainland-x.native_mainland)/237
    x["delta_g"]=(x.current_global-x.native_global)/369
    x["nat_i"]=x.native_island/119;x["nat_g"]=x.native_global/369
    cols=["delta_i","delta_m","delta_g","nat_i","nat_g"]
    rows=[]
    for s,g in x.groupby("species",sort=True):
        aa=g[g.adult.eq(1)];ll=g[g.larva.eq(1)]
        assert len(aa)>0 and len(ll)>0
        a=g[g.membership.eq("adult_only")];l=g[g.membership.eq("larva_only")];shared=g[g.membership.eq("shared")]
        rr={"species":s,"adult_list":len(aa),"larva_list":len(ll),"shared":len(shared),"adult_only":len(a),"larva_only":len(l)}
        for c in cols:
            rr["full_"+c]=float(ll[c].mean()-aa[c].mean())
            rr["exclusive_"+c]=float(l[c].mean()-a[c].mean()) if len(a) and len(l) else np.nan
        for label,strata in (("family",["family"]),("native",["native_bin"]),("both",["family","native_bin"])):
            total=0;vals={c:0. for c in cols}
            # Shared taxa omitted. Family missing is not a matching stratum.
            e=g[g.membership.ne("shared")].copy()
            if "family" in strata:e=e[e.family.ne("")]
            for key,q in e.groupby(strata,observed=True,dropna=False):
                u=q[q.membership.eq("adult_only")];v=q[q.membership.eq("larva_only")]
                w=min(len(u),len(v))
                if not w:continue
                total+=w
                for c in cols:vals[c]+=w*float(v[c].mean()-u[c].mean())
            rr[label+"_matched_weight"]=total
            for c in cols:rr[label+"_"+c]=vals[c]/total if total else np.nan
        rows.append(rr)
    r=pd.DataFrame(rows);rng=np.random.default_rng(20261213)
    def describe(v):
        v=np.asarray(v.dropna(),dtype=float);n=len(v)
        if not n:return {"species":0,"mean":None,"species_bootstrap_95":None}
        return {"species":n,"mean":float(v.mean()),"species_bootstrap_95":np.quantile(v[rng.integers(0,n,(20000,n))].mean(axis=1),[.025,.975]).tolist() if n>=5 else None}
    out={"status":"EXPLORATORY_PLANT_MEMBERSHIP_MATCHING","species":26,"union_memberships":len(x),"shared_memberships":int(x.membership.eq("shared").sum()),"adult_only_memberships":int(x.membership.eq("adult_only").sum()),"larva_only_memberships":int(x.membership.eq("larva_only").sum()),"species_with_shared":int(r.shared.gt(0).sum()),"full_common_origin":{c:describe(r["full_"+c]) for c in cols},"exclusive":{c:describe(r["exclusive_"+c]) for c in cols},"matched":{},
         "limits":["Catalogue-derived partner lists, not measured diets. Common-origin restriction may differ from original larval mapping; full diagnostic contrast reported separately.",
                   "Matching uses only stage-exclusive taxa and minimum counts in common strata. Each species equal weight. Native region count is a coarse distribution proxy; matched subset is not random.",
                   "At least 10 species with matched weight >=2 required for interpretable contrast. Species bootstrap fixes observed plant lists, regions and shared taxa; no phylogenetic correction.",
                   "Does not remove selective sampling or identify causal effects of life stage. No raw plant memberships exported."]}
    for k in ("family","native","both"):
        y=r[r[k+"_matched_weight"]>=2]
        out["matched"][k]={"eligible_species":len(y),"total_common_support_weight":int(y[k+"_matched_weight"].sum()),"support_gate":len(y)>=10,"matched_contrasts":{c:describe(y[k+"_"+c]) for c in cols},"same_species_unmatched_exclusive":{c:describe(y["exclusive_"+c]) for c in cols},"same_species_full":{c:describe(y["full_"+c]) for c in cols}}
    (O/"plant_match_summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    r.to_csv(O/"species_plant_match_aggregate.csv",index=False)
    print("PLANT_MATCH_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("mode",choices=["prepare","analyze"]);p=a.parse_args()
    (prep if p.mode=="prepare" else analysis)()
