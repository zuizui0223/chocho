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
    check={}
    primary=set()
    for mode,(n,h) in hashes.items():
        a=zread(n,"adult_partner_resource_cells.csv",h)
        new=z[(z["mode"]==mode)&z.current.gt(0)]
        m=new.merge(a,on=["species","region"],validate="one_to_one",how="outer",indicator=True)
        assert m._merge.eq("both").all() and m.native.gt(0).eq(m.adult_native.eq(1)).all(),mode
        check[mode]=len(m)
        if mode in ("eu","dopi"):
            s=zread(n,"adult_partner_species_summary.csv",h)
            primary|=set(s.loc[s.resolved_distributed_plant_species.ge(5)&s.resolved_source_studies.ge(2),"species"])
    assert len(primary)==26
    d=zread("island.zip","stage_island_species_counts.csv","27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51")
    p=zread("provider.zip","provider119_stage_cells.csv","2fd7001299d828e9b2eadcac41e32f827daac1788769d600e303357a0fdea0cb")
    assert len(d)==26656 and len(p)==1748
    regs=set(d.region);l=l[l.region.isin(regs)].copy()
    l=l.rename(columns={x:"L_"+x for x in ["native","current","introduced_increment","list_size"]}).drop(columns="mode")
    q=z[z["mode"]=="eu_dopi"]; assert q.current.gt(0).sum()==9468
    assert z[z["mode"]=="restricted_union"].current.gt(0).sum()==11005
    assert z[z["mode"]=="all_three"].current.gt(0).sum()==12885
    report={"status":"SOURCE_REPLAY_PASSED_EXPLORATORY_PARTNER_RICHNESS","original_larval_binary_cells_verified":len(order)*369,"original_larval_mismatches":mismatch,"adult_binary_replay":check,"cohorts":{},"models":{},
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
            report["cohorts"][mode+"_"+panel]={"species":int(xx.species.nunique()),"cells":len(xx),"summary":med}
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
    (O/"quantity_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("QUANTITY_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
