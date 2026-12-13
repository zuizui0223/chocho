#!/usr/bin/env python3
"""Source-locked post hoc audit of family contribution vs list-removal support."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
SHA={"concentration":"ee5ff088d54e55fa766d8204f0e77d8b8bdfd66887cb096b5798f68f00ce4d58","attributes":"02ffe002661e9cea5007fa8565aaee09e8fd7ce22bd247f15878fb97130eab5d"}
B=20000;SEED=20261213
def archive(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h,str(p)
    return zipfile.ZipFile(p)
def main():
    p=argparse.ArgumentParser()
    for k in SHA:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    with archive(a.concentration,SHA['concentration']) as z:r=json.loads(z.read('plant_concentration_summary.json'))
    with archive(a.attributes,SHA['attributes']) as z:d=pd.read_csv(z.open('listed_exact_species_aggregate.csv')).sort_values('species')
    assert r['status']=='EXPLORATORY_PLANT_IDENTITY_CONTRIBUTION_AND_REWEIGHTING'
    assert r['species']==len(d)==d.species.nunique()==26 and r['unique_plants']==675
    f=next(x for x in r['leave_one_family']['families'] if x['family']=='Poaceae')
    assert len(r['leave_one_family']['families'])==71 and f['plants']==31 and f['retained_species']==17
    assert len(set(f['lost_species']))==9 and set(f['lost_species'])<=set(d.species)
    assert abs(sum(x['contribution'] for x in r['leave_one_family']['families'])-r['full_gap'])<1e-12
    assert abs(d.gap_full.mean()-r['full_gap'])<1e-12
    d['empty_after_Poaceae_removal']=d.species.isin(f['lost_species'])
    assert d.empty_after_Poaceae_removal.sum()==9
    rng=np.random.default_rng(SEED);groups={}
    for c in ['gap_full','gap_listed_contribution','gap_unlisted_contribution','gap_renormalized_without_listed','gap_share']:
        g=d.loc[d.empty_after_Poaceae_removal,c].to_numpy();h=d.loc[~d.empty_after_Poaceae_removal,c].to_numpy()
        assert len(g)==9 and len(h)==17 and np.isfinite(g).all() and np.isfinite(h).all()
        gg=g[rng.integers(0,len(g),(B,len(g)))].mean(1);hh=h[rng.integers(0,len(h),(B,len(h)))].mean(1)
        def desc(v,bb):return {'n':len(v),'mean':float(v.mean()),'species_bootstrap95':np.quantile(bb,[.025,.975]).tolist(),'positive':int((v>0).sum())}
        groups[c]={'empty_9':desc(g,gg),'nonempty_17':desc(h,hh),'empty_minus_nonempty':{'mean':float(g.mean()-h.mean()),'species_bootstrap95':np.quantile(gg-hh,[.025,.975]).tolist()}}
    assert abs(groups['gap_full']['nonempty_17']['mean']-f['same_species_full_gap'])<1e-12
    assert abs(groups['gap_full']['empty_9']['mean']-.047072827162282276)<1e-12
    assert np.allclose(groups['gap_full']['empty_minus_nonempty']['species_bootstrap95'],[-.009083523199478033,.05160954023402268],atol=1e-10,rtol=0)
    out={'status':'EXPLORATORY_FAMILY_REMOVAL_COMMON_SUPPORT_AUDIT','source_sha256':SHA,
         'fixed26_full_gap':r['full_gap'],'poaceae_fixed_denominator_contribution':f['contribution'],
         'poaceae_fraction_of_signed_net':f['contribution']/r['full_gap'],
         'other_families_fixed_denominator_contribution':r['full_gap']-f['contribution'],
         'poaceae_removal':f,'group_contrasts':groups,
         'top10_positive_grasses':sum(x['family']=='Poaceae' for x in r['top_positive_plants']),
         'top10_positive_share':r['concentration']['all']['top_positive_share']['10'],
         'top5_listed_positive_share':r['concentration']['listed_exact']['top_positive_share']['5'],
         'renormalized_ranked_removal':r['ranked_removal'],
         'identity_reweighting':r['weight_sensitivity'],
         'limits':['The group of nine means a documented stage list becomes empty after excluding Poaceae; it is not an independently established feeding guild or proof of biological dependence.',
                   'Fixed-denominator contribution and renormalized deletion are different estimands. Do not interpret the 94% arithmetic ratio causally.',
                   'Group labels derived post hoc from the archived partner lists, with only nine versus seventeen species. Species bootstrap fixes plant identities and region units and does not account for all phylogenetic or spatial dependence.',
                   'Resource map opportunity is not observed use, abundance, performance or demographic limitation. No extrapolation beyond fixed26.']}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('POACEAE_SUPPORT_RESULT',json.dumps(out,allow_nan=False))
if __name__=='__main__':main()
