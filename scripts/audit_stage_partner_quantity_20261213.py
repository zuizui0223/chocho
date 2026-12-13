#!/usr/bin/env python3
"""Count-based descriptive contrasts and guarded record-composition fits."""
import hashlib,json,zipfile,gzip
from pathlib import Path
import numpy as np,pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
P=Path("_quantity_input");O=Path("_quantity_result")
F=Path("_frozen/provenance/reviewer_defenses/results/global_colonial_resource_beta_20261031")
def hashp(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def zread(n,f,h):
    p=P/n;assert hashp(p)==h,n
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(f))
def main():
    z=pd.read_csv(O/"partner_counts.csv");assert len(z)==239*369*8
    assert not z.duplicated(["species","region","mode"]).any()
    assert (z.current>=z.native).all() and (z.current<=z.list_size).all()
    assert hashp(F/"beta_baseline_v3.matrix.csv.gz")=="ec6a5530d65ac0b04f230e0c51fd68bf543555641a17b94795996bf11ce257d0"
    assert hashp(F/"beta_baseline_v3.json")=="ccda0bc669fb5ffe7326175fcc0501dbb1447790925c06add92501d1d30f255b"
    order=json.loads((F/"beta_baseline_v3.json").read_text())["resource_matrix"]["species_order"]
    bit=pd.read_csv(F/"beta_baseline_v3.matrix.csv.gz",dtype=str).set_index("wgsrpd3_code")
    masks={c:(int(r.native_bits_hex,16),int(r.current_bits_hex,16)) for c,r in bit.iterrows()}
    ix={s:1<<i for i,s in enumerate(order)}
    l=z[z["mode"]=="larva"].copy()
    assert len(l)==239*369
    mismatch=sum(bool(r.native)!=bool(masks[r.region][0]&ix[r.species]) or bool(r.current)!=bool(masks[r.region][1]&ix[r.species]) for r in l.itertuples())
    assert mismatch==0,("larval count reconstruction drift",mismatch)
    hashes={"eu":("eu.zip","a524f5c256ee0bd252c5f5d583cb408a37c2c6250a5662f1d1347f626161b1e6"),"dopi":("dopi.zip","1753fbcb5a8245058f226bb4128a1cb6658e82475c2072d3e37888998f38be19"),"globi":("globi.zip","24cf74f96d538d4222362c5885a80e485ceee83b2e70b614da1b414be3325111")}
    check={};excluded=[]
    official=set(masks)
    assert len(official)==369 and set(z.region)==official
    primary=set()
    for mode,(n,h) in hashes.items():
        a=zread(n,"adult_partner_resource_cells.csv",h)
        excluded.extend(dict(mode=mode,**r) for r in a[~a.region.isin(official)].to_dict("records"))
        a=a[a.region.isin(official)]
        new=z[(z["mode"]==mode)&z.current.gt(0)]
        m=new.merge(a,on=["species","region"],validate="one_to_one",how="outer",indicator=True)
        assert m._merge.eq("both").all() and m.native.gt(0).eq(m.adult_native.eq(1)).all(),mode
        check[mode]=len(m)
        if mode in ("eu","dopi"):
            s=zread(n,"adult_partner_species_summary.csv",h)
            primary|=set(s.loc[s.resolved_distributed_plant_species.ge(5)&s.resolved_source_studies.ge(2),"species"])
    assert len(primary)==26
    assert excluded==[{"mode":"globi","species":"Pieris rapae","region":"wau","adult_native":0,"adult_current":1}],excluded
    d=zread("island.zip","stage_island_species_counts.csv","27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51")
    p=zread("provider.zip","provider119_stage_cells.csv","2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb")
    assert len(d)==26656 and len(p)==1748
    regs=set(d.region);l=l[l.region.isin(regs)].copy()
    l=l.rename(columns={x:"L_"+x for x in ["native","current","introduced_increment","list_size"]}).drop(columns="mode")
    q=z[z["mode"]=="eu_dopi"]; assert q.current.gt(0).sum()==9468
    assert z[z["mode"]=="restricted_union"].current.gt(0).sum()==11005
    assert z[z["mode"]=="all_three"].current.gt(0).sum()==12884
    report={"status":"SOURCE_REPLAY_PASSED_EXPLORATORY_PARTNER_RICHNESS","original_larval_binary_cells_verified":len(order)*369,"original_larval_mismatches":mismatch,"adult_binary_replay":check,"excluded_nonofficial_cells":excluded,"cohorts":{},"models":{},"geography_interaction":{},
            "limits":["Partner plant counts are distinct documented taxa with mapped ranges, not resource abundance, flowering phenology or actual consumption.",
            "Adult/larval lists come from different catalogues; fractions normalize list depth but do not remove selective documentation.",
            "GloBI source exclusion is incomplete; focal additions were selected on larval evidence. EU+DoPI fixed documented cohort is the primary comparison.",
            "Adult-supported recording compositions are not occupancy, performance or establishment. Same source/period reduces but does not remove annotation and stage detectability bias."]}
    def fit(x,formula,terms):
        info={"cells":len(x),"species":int(x.species.nunique()),"regions":int(x.region.nunique())}
        # Require within-species continuous variation in at least 10 taxa
        # and within-region variation in at least 10 regions per predictor.
        info["support"]={t:{"species":int((x.groupby("species")[t].nunique()>1).sum()),"regions":int((x.groupby("region")[t].nunique()>1).sum())} for t in terms}
        if min(info["species"],info["regions"])<20 or min(v for a in info["support"].values() for v in a.values())<10:
            return {"status":"INSUFFICIENT_SUPPORT",**info}
        try:
            m=smf.ols(formula,data=x).fit();X=m.model.exog;rank=np.linalg.matrix_rank(X)
            if m.df_resid<20:raise ValueError("residual df")
            for t in terms:
                j=m.model.exog_names.index(t)
                if rank<=np.linalg.matrix_rank(np.delete(X,j,axis=1)):raise ValueError("term not identified: "+t)
            cov,*_=cov_cluster_2groups(m,pd.factorize(x.species)[0],pd.factorize(x.region)[0])
            out={}
            for t in terms:
                j=m.model.exog_names.index(t);v=float(cov[j,j]);b=float(m.params[t])
                if v<=0 or not np.isfinite(v):raise ValueError("invalid cluster variance")
                se=np.sqrt(v);out[t]={"coef":b,"ci":[b-1.96*se,b+1.96*se]}
            return {"status":"EXPLORATORY_RECORD_CONTRAST",**info,"terms":out,"rank":int(rank),"residual_df":float(m.df_resid)}
        except Exception as e:return {"status":"UNESTIMABLE",**info,"reason":str(e)}
    for mode in ("eu_dopi","restricted_union","all_three"):
        a=z[(z["mode"]==mode)&z.region.isin(regs)].rename(columns={x:"A_"+x for x in ["native","current","introduced_increment","list_size"]}).drop(columns="mode")
        x=l.merge(a,on=["species","region"],validate="one_to_one")
        x=x[x.A_list_size.gt(0)&x.L_list_size.gt(0)].copy()
        for panel,xx in (("fixed26",x[x.species.isin(primary)]),("any_mapped",x)):
            xx=xx.copy()
            for st in "AL":
                for f in ("native","current","introduced_increment"):
                    xx[st+"_"+f+"_fraction"]=xx[st+"_"+f]/xx[st+"_list_size"]
            # Equal species and equal island cells; stages measured against each
            # documented partner list, rather than comparing raw richness.
            med={}
            for st in "AL":
                u=xx.groupby("species")[[st+"_native_fraction",st+"_current_fraction",st+"_introduced_increment_fraction"]].mean()
                med[st]={"median_species_native_fraction":float(u.iloc[:,0].median()),"median_species_current_fraction":float(u.iloc[:,1].median()),"median_species_increment_fraction":float(u.iloc[:,2].median()),"total_partner_region_units":int(xx[st+"_current"].sum()),"total_added_units":int(xx[st+"_introduced_increment"].sum())}
            pairs={};rng=np.random.default_rng(20261213)
            for f in ("native","current","introduced_increment"):
                u=xx.groupby("species")[[st+"_"+f+"_fraction" for st in "AL"]].mean()
                delta=(u.iloc[:,0]-u.iloc[:,1]).to_numpy();nn=len(delta)
                pairs[f]={"species":nn,"adult_mean":float(u.iloc[:,0].mean()),"larva_mean":float(u.iloc[:,1].mean()),"adult_minus_larva":float(delta.mean()),
                    "species_bootstrap_95":np.quantile(delta[rng.integers(0,nn,(10000,nn))].mean(axis=1),[.025,.975]).tolist(),
                    "adult_greater":int((delta>1e-10).sum()),"larva_greater":int((delta< -1e-10).sum()),"equal":int((np.abs(delta)<=1e-10).sum())}
            report["cohorts"][mode+"_"+panel]={"species":int(xx.species.nunique()),"cells":len(xx),"summary":med,"paired_equal_species":pairs}
            for label,rec in (("all_sources",d),("inat_late",p[p.period.eq("late")])):
                g=rec.merge(xx,on=["species","region"],validate="one_to_one")
                g=g[g.Adult.gt(0)&g.category.isin(["N","I"])].copy()
                g["has_larva"]=g.Larva.gt(0).astype(int);g["log_adult"]=np.log1p(g.Adult)
                # Scale to 10-percentage-point change in fraction of fixed list.
                for st in "AL":
                    for f in ("native","current","introduced_increment"):
                        g[st+"_"+f+"10"]=10*g[st+"_"+f+"_fraction"]
                base="has_larva ~ log_adult + C(species) + C(region)"
                terms=["A_current10","L_current10"]
                k=mode+"_"+panel+"_"+label
                report["models"][k+"_current"]=fit(g,base+" + "+" + ".join(terms),terms)
                # Decompose current fraction into native and added components.
                terms=[st+"_"+f+"10" for st in "AL" for f in ("native","introduced_increment")]
                report["models"][k+"_origin"]=fit(g,base+" + "+" + ".join(terms),terms)
    # Geography specificity diagnostic: the identical fixed 26 species in
    # the exact 119 recovered island footprints and 237 original mainland regions.
    gfile=Path("results/island-mainland-resource-q1/region_metrics.csv")
    raw=gfile.read_bytes();assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="4aba89565354edc6c44d566523864cec66a30cbe"
    geo=pd.read_csv(gfile);mainland=set(geo.loc[geo["class"].eq("mainland"),"area_code_l3"])
    assert len(mainland)==237 and len(regs)==119 and not mainland&regs and mainland<=official
    sub=z[z.species.isin(primary)&z.region.isin(regs|mainland)].copy()
    sub["geo"]=np.where(sub.region.isin(regs),"island","mainland")
    rng=np.random.default_rng(20261213)
    for mode in ("eu_dopi","restricted_union","all_three"):
        a=sub[sub["mode"].eq(mode)].merge(sub[sub["mode"].eq("larva")],on=["species","region","geo"],suffixes=("_A","_L"),validate="one_to_one")
        assert len(a)==26*356
        a["adult"]=a.introduced_increment_A/a.list_size_A;a["larva"]=a.introduced_increment_L/a.list_size_L
        g=a.groupby(["species","geo"])[["adult","larva"]].mean().unstack()
        delta=(g[("larva","island")]-g[("adult","island")])-(g[("larva","mainland")]-g[("adult","mainland")])
        ci=np.quantile(delta.to_numpy()[rng.integers(0,26,(10000,26))].mean(axis=1),[.025,.975])
        report["geography_interaction"][mode]={"island_adult":float(g[("adult","island")].mean()),"island_larva":float(g[("larva","island")].mean()),"mainland_adult":float(g[("adult","mainland")].mean()),"mainland_larva":float(g[("larva","mainland")].mean()),"island_minus_mainland_larva_minus_adult":float(delta.mean()),"species_bootstrap_95":ci.tolist(),"positive_species":int((delta>1e-10).sum()),"negative_species":int((delta< -1e-10).sum())}
    # Locked to numerical results from the independent local reanalysis.
    c=report["cohorts"]["eu_dopi_fixed26"]["paired_equal_species"]
    assert abs(c["introduced_increment"]["adult_minus_larva"]+.033160058576756406)<1e-8
    assert np.allclose(c["introduced_increment"]["species_bootstrap_95"],[-.049109929247501065,-.01664753257579576],atol=1e-8,rtol=0)
    assert abs(report["geography_interaction"]["eu_dopi"]["island_minus_mainland_larva_minus_adult"]+.018650009970802066)<1e-8
    assert abs(report["models"]["eu_dopi_fixed26_inat_late_current"]["terms"]["A_current10"]["coef"]-.0003969978146517658)<1e-8
    (O/"quantity_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("QUANTITY_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
