#!/usr/bin/env python3
"""Same-cohort geography, adult European visitation vs original larval map."""
import csv,gzip,hashlib,json,statistics
from pathlib import Path
from collections import Counter
from audit_life_stage_coverage_20261213 import ROOT,CAND,gitsha,rows,write_json
OUT=ROOT/"_adult_partner"
Q1=ROOT/"results/island-mainland-resource-q1/region_metrics.csv"
P=ROOT/"_resource"/"provenance/reviewer_defenses/results/global_colonial_resource_beta_20261031"
M=P/"beta_baseline_v3.matrix.csv.gz";R=P/"beta_baseline_v3.json"
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(M)=="ec6a5530d65ac0b04f230e0c51fd68bf543555641a17b94795996bf11ce257d0"
assert sha(R)=="ccda0bc669fb5ffe7326175fcc0501dbb1447790925c06add92501d1d30f255b"
assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
assert gitsha(Q1)=="4aba89565354edc6c44d566523864cec66a30cbe"
taxa=json.loads(R.read_text())["resource_matrix"]["species_order"]
with gzip.open(M,"rt") as f:mat={r["wgsrpd3_code"]:(int(r["native_bits_hex"],16),int(r["current_bits_hex"],16)) for r in csv.DictReader(f)}
assert len(taxa)==239 and len(mat)==369
assert sum(x[0].bit_count() for x in mat.values())==26530 and sum(x[1].bit_count() for x in mat.values())==41083
q=rows(Q1);islands={r["area_code_l3"] for r in q if r["class"]=="island"}
mainlands={r["area_code_l3"] for r in q if r["class"]=="mainland"}
assert len(islands)==126 and len(mainlands)==237
s=rows(OUT/"adult_partner_species_summary.csv"); assert len(s)==224 and len({r["species"] for r in s})==224
assert {r["species"] for r in s}=={r["species"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"}
adult={}
for r in rows(OUT/"adult_partner_resource_cells.csv"):
    k=(r["species"],r["region"])
    if k in adult:raise RuntimeError("duplicate adult map cell")
    adult[k]="N" if int(r["adult_native"]) else "I"
unknown_regions=sorted({c for _,c in adult}-set(mat))
if unknown_regions:raise RuntimeError("adult geography outside fixed roster "+repr(unknown_regions))
def summarize(panel,geos):
    n=len(panel)*len(geos); cross=Counter()
    per=[]
    for s in panel:
        bit=1<<taxa.index(s)
        a_n=a_c=l_n=l_c=0
        for c in geos:
            x=adult.get((s,c),"Z"); nn,cc=mat[c]
            y="N" if nn&bit else "I" if cc&bit else "Z"
            cross[x+"_"+y]+=1
            a_n+=x=="N";a_c+=x!="Z";l_n+=y=="N";l_c+=y!="Z"
        per.append((a_n,a_c,l_n,l_c))
    def stage(k):
        n=sum(r[k] for r in per);c=sum(r[k+1] for r in per)
        return {"native":n,"current":c,"added":c-n,
                "introduced_only_share":(c-n)/c if c else None,
                "native_coverage":n/(len(panel)*len(geos)) if panel else None,
                "gap_filling":(c-n)/(len(panel)*len(geos)-n) if panel and len(panel)*len(geos)>n else None}
    return {"species":len(panel),"cells":n,"adult":stage(0),"larva":stage(2),
            "stage_category_cross_tab":{x+"_"+y:cross[x+"_"+y] for x in "NIZ" for y in "NIZ"},
            "both_current":sum(cross[x+"_"+y] for x in "NI" for y in "NI"),
            "adult_current_larval_unmapped":sum(cross[x+"_Z"] for x in "NI"),
            "larval_current_adult_unmapped":sum(cross["Z_"+y] for y in "NI")}
out={}
for cutoff,studies in ((1,1),(3,1),(5,2),(10,2)):
    panel=[r["species"] for r in s if int(r["resolved_distributed_plant_species"])>=cutoff and int(r["resolved_source_studies"])>=studies]
    out[f"plants_ge_{cutoff}_studies_ge_{studies}"]={k:summarize(panel,g) for k,g in (("global",set(mat)),("islands",islands),("mainland",mainlands))}
report={"status":"SOURCE_LOCKED_EXPLORATORY_ADULT_PARTNER_MAP","source":{"EuPPollNet_DOI":"10.1111/geb.70000","version":"v1.3.0","commit":"54bcb8e23bdc221d930a6d212778103bbbff5287","interaction_blob":"6e639d4af81feee76eefa6804622f8b901c39feb","WCVP_commit":"65bed76bae9d644ccb6ad200c05f9f5071d89e05","larval_matrix_sha256":sha(M)},
        "source_taxonomy_qa":rows(OUT/"source_taxonomy_qa.csv"),"cohorts":out,
        "limits":["Adult resource map projects European recorded flower-visitor partners; it is not a global nectar catalogue or observed feeding.","Exact butterfly names only, unambiguous WCVP accepted species; unmatched taxa not zero-use.","No comparison of adult-vs-larva biological resource restriction from unmatched catalogue coverage. Unequal partner-list completeness and geographic source coverage confound cross-stage contrast.","Same source-derived region mapping and separate within-stage native vs contemporary accounting; no historical arrivals or realized reproduction.","Thresholds are fixed before results. No new manuscript claim."]}
write_json(OUT/"adult_larval_resource_summary.json",report)
print(json.dumps(report,ensure_ascii=False,allow_nan=False))
