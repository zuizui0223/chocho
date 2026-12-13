#!/usr/bin/env python3
"""Separate named crop contributions and lifeform-stratified plant geography."""
import argparse,hashlib,json,zipfile,re
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
P=Path("_quantity_input");O=Path("_quantity_result")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def prepare():
    p=P/"fao.zip";assert sha(p)=="8577c2398f8749c1c679a0f048bd87e3bf1de03302860c65a499f82580521ad0"
    with zipfile.ZipFile(p) as z:raw=z.read("_source_fao/fao_crop_taxa_v0.1.json")
    assert hashlib.sha256(raw).hexdigest()=="3581141d95ebfa3997054a1b759a48e4fcd40cf8912e3f10462a2b5570ab5d34"
    f=json.loads(raw);assert f["schema"]=="chocho_fao_crop_taxa_v0.1" and len(f["exact_binomials"])==179 and len(f["genus_wildcards"])==42
    pd.DataFrame([(k,n) for k,l in (("exact",f["exact_binomials"]),("wildcard",f["genus_wildcards"])) for n in l],columns=["type","name"]).to_csv(P/"fao_taxa.csv",index=False)
def main():
    assert sha(O/"partner_counts.csv")=="e9dbca1b660271bb49317b757d7711cc34abeeb2c89d9b4256e0861ca136a335"
    x=pd.read_csv(P/"temporary_plant_attributes.csv",dtype={"id":str},keep_default_na=False)
    f=pd.read_csv(P/"temporary_fao_resolution.csv",dtype=str,keep_default_na=False)
    assert len(x)==1246 and x.species.nunique()==26 and not x.duplicated(["species","id"]).any()
    assert ((x.adult==1)&(x.larva==1)).sum()==25
    assert len(f)==179 and x.listed_exact.le(x.listed_wildcard).all()
    assert x.listed_exact.isin([0,1]).all() and x.listed_wildcard.isin([0,1]).all()
    # WCVP documentation: most common lifeform first. Keep the original
    # primary term without converting ambiguous forms into herb or woody.
    def lifeform(s):
        s=re.sub(r"\s+"," ",str(s)).strip().lower()
        if s in ("","na","unknown","not known","-"):return ""
        return re.split(r"\s*(?:[,;/]|\bor\b|\band\b)\s*",s,maxsplit=1)[0].strip()
    x["lifeform"]=x.lifeform_raw.map(lifeform)
    x["native_bin"]=pd.cut(x.native_global,[-1,0,1,5,15,40,369],labels=["0","1","2-5","6-15","16-40","41+"])
    assert x.native_bin.notna().all()
    x["D"]=(x.current_island-x.native_island)/119
    x["Dm"]=(x.current_mainland-x.native_mainland)/237
    x["Dg"]=(x.current_global-x.native_global)/369
    x["native_fraction"]=x.native_global/369
    x["membership"]=np.select([x.adult.eq(1)&x.larva.eq(1),x.adult.eq(1)],["shared","adult_only"],default="larva_only")
    rng=np.random.default_rng(20261213)
    def desc(v):
        v=np.asarray(pd.Series(v).dropna(),dtype=float);n=len(v)
        if n==0:return {"n":0,"mean":None,"ci":None,"positive":0}
        return {"n":n,"mean":float(v.mean()),"ci":np.quantile(v[rng.integers(0,n,(20000,n))].mean(axis=1),[.025,.975]).tolist() if n>=5 else None,"positive":int((v>1e-12).sum()),"negative":int((v< -1e-12).sum())}
    base=[]
    for s,g in x.groupby("species",sort=True):
        a=g[g.adult.eq(1)];l=g[g.larva.eq(1)]
        base.append({"species":s,"A_D":a.D.mean(),"L_D":l.D.mean(),"gap":l.D.mean()-a.D.mean(),
                     "A_lifeform_known":a.lifeform.ne("").mean(),"L_lifeform_known":l.lifeform.ne("").mean()})
    base=pd.DataFrame(base)
    assert abs(base.gap.mean()-.033374359254466364)<1e-10
    report={"status":"EXPLORATORY_CROP_AND_LIFEFORM_DIAGNOSTIC",
       "species":26,"memberships":len(x),"unique_plants":int(x.id.nunique()),
       "fao_source":{"exact_labels":179,"resolved_exact_labels":int(f.id.ne("").sum()),"resolved_unique_plant_ids":int(f.loc[f.id.ne(""),"id"].nunique()),
                     "unresolved_labels":f.loc[f.id.eq(""),"name"].tolist(),"genus_wildcards":42},
       "primary_full_gap":desc(base.gap),"crop":{},"lifeform":{},"matched":{},
       "limits":["FAO listed means named in the fixed agricultural crop list, not all cultivation, ornamental uses or introduction pathways. Unlisted is not verified uncultivated. Genus wildcard based on accepted WCVP genus is sensitivity only.",
                 "Crop contribution partitions the original mean over the fixed lists; removal changes list denominators. Neither is causal attribution.",
                 "Lifeform uses the primary WCVP descriptor; unknown remains unknown. Not actual dispersal traits, performance, measured flower abundance or host preference.",
                 "Species bootstrap holds the observed lists and geographic units fixed, not phylogenetically corrected. Matching selects common-support subsets. No generalization to all butterflies."]}
    for flag in ("listed_exact","listed_wildcard"):
        rows=[]
        for s,g in x.groupby("species",sort=True):
            d={"species":s}
            for t,col in (("A","adult"),("L","larva")):
                q=g[g[col].eq(1)];listed=q[flag].eq(1)
                d[t+"_n"]=len(q);d[t+"_n_listed"]=int(listed.sum())
                d[t+"_share"]=listed.mean()
                d[t+"_full"]=q.D.mean()
                d[t+"_listed_contribution"]=q.D.where(listed,0).mean()
                d[t+"_unlisted_contribution"]=q.D.where(~listed,0).mean()
                d[t+"_renormalized_without_listed"]=q.loc[~listed,"D"].mean()
            for v in ("share","full","listed_contribution","unlisted_contribution","renormalized_without_listed"):
                d["gap_"+v]=d["L_"+v]-d["A_"+v]
            assert abs(d["gap_full"]-d["gap_listed_contribution"]-d["gap_unlisted_contribution"])<1e-12
            rows.append(d)
        r=pd.DataFrame(rows);h=r[r.gap_renormalized_without_listed.notna()]
        report["crop"][flag]={"A_listed_memberships":int(r.A_n_listed.sum()),"L_listed_memberships":int(r.L_n_listed.sum()),
          "A_total_memberships":int(r.A_n.sum()),"L_total_memberships":int(r.L_n.sum()),
          "species_with_A_listed":int(r.A_n_listed.gt(0).sum()),"species_with_L_listed":int(r.L_n_listed.gt(0).sum()),
          "A_share":desc(r.A_share),"L_share":desc(r.L_share),"gap_share":desc(r.gap_share),
          "full_gap":desc(r.gap_full),"listed_contribution_gap":desc(r.gap_listed_contribution),"unlisted_contribution_gap":desc(r.gap_unlisted_contribution),
          "renormalized_gap":desc(h.gap_renormalized_without_listed),"same_species_full_gap":desc(h.gap_full),
          "paired_full_minus_renormalized":desc(h.gap_full-h.gap_renormalized_without_listed),
          "excluded_no_unlisted_stage":r.loc[r.gap_renormalized_without_listed.isna(),"species"].tolist()}
        r.to_csv(O/(flag+"_species_aggregate.csv"),index=False)
    lf={}
    for t,col in (("A","adult"),("L","larva")):
        g=x[x[col].eq(1)]
        counts=g.lifeform.replace("","UNKNOWN").value_counts()
        p=g.groupby(["species","lifeform"]).size().unstack(fill_value=0)
        p=p.div(p.sum(axis=1),axis=0)
        lf[t]={"known_memberships":int(g.lifeform.ne("").sum()),"all_memberships":len(g),
               "raw_primary_label_counts":{str(k):int(v) for k,v in counts.items()},
               "equal_species_mean_shares":{str(k or "UNKNOWN"):float(v) for k,v in p.mean().items()}}
    report["lifeform"]=lf
    # Stage-exclusive taxa, fixed strata. For crop status matching, unlisted
    # is merely a source category. Unknown lifeform excluded only in lifeform matching.
    choices=[("native",["native_bin"]),("native_crop",["native_bin","listed_exact"]),
      ("lifeform",["lifeform"]),("native_lifeform",["native_bin","lifeform"]),
      ("native_lifeform_crop",["native_bin","lifeform","listed_exact"])]
    per=[]
    for tag,strata in choices:
        vals=[]
        for s,g in x[x.membership.ne("shared")].groupby("species",sort=True):
            if "lifeform" in strata:g=g[g.lifeform.ne("")]
            aa=g[g.membership.eq("adult_only")];ll=g[g.membership.eq("larva_only")]
            total=0;v={k:0. for k in ("D","Dm","Dg","native_fraction")}
            for _,q in g.groupby(strata,observed=True,dropna=False):
                a=q[q.membership.eq("adult_only")];l=q[q.membership.eq("larva_only")]
                w=min(len(a),len(l))
                if w:
                    total+=w
                    for k in v:v[k]+=w*(l[k].mean()-a[k].mean())
            if total>=2:
                vals.append({"species":s,"weight":total,**{k:w/total for k,w in v.items()},
                             "same_species_unmatched_D":ll.D.mean()-aa.D.mean()})
        d=pd.DataFrame(vals,columns=["species","weight","D","Dm","Dg","native_fraction","same_species_unmatched_D"])
        report["matched"][tag]={"n":len(d),"support_gate":len(d)>=10,"total_weight":int(d.weight.sum()),"contrasts":{k:desc(d[k]) for k in ("D","Dm","Dg","native_fraction","same_species_unmatched_D")}}
        if len(d):per.append(d.assign(method=tag))
    if per:pd.concat(per,ignore_index=True).to_csv(O/"matched_species_aggregate.csv",index=False)
    (O/"plant_attribute_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("PLANT_ATTRIBUTE_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["prepare","analyze"]);a=p.parse_args()
    (prepare if a.mode=="prepare" else main)()
