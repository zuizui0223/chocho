#!/usr/bin/env python3
"""Short-URL stage requery on the exact eligible island geometry design.
Use a taxonomically verified broader order + exhaustive species facets;
check against exact original-key counts on all 84 completed footprints.
Never sum overlapping geometry queries or convert failed requests into zeros.
"""
import csv, gzip, hashlib, json, time, urllib.parse, zipfile, argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shapely.geometry import shape
from shapely.validation import make_valid
from shapely.ops import unary_union
from shapely.strtree import STRtree
from audit_island_stage_coverage_20261213 import (
    ROOT,CAND,Q1,MATRIX,MRECEIPT,MATRIX_SHA,RECEIPT_SHA,GEO,STAGES,params,count,
    footprint,polygons,sha,get,gitsha,rows,write_json,BASE,contrast_table)
from audit_partial_stage_bridge_20261213 import OLD_SHA,loadzip,load_island,summarize
OUT=ROOT/"_stage_repair";OUT.mkdir(exist_ok=True)
URL_CAP=3770
def fetchjson(url):
    data,_,status=get(url)
    if status!=200:raise RuntimeError("HTTP "+str(status))
    return json.loads(data),hashlib.sha256(data).hexdigest()
def taxon_verify(keys):
    d,h=fetchjson(BASE+"species/match?name=Lepidoptera&rank=ORDER")
    assert d.get("rank")=="ORDER" and d.get("matchType")=="EXACT"
    order=str(d["usageKey"])
    def one(k):
        x,h=fetchjson(BASE+"species/"+k)
        if str(x.get("orderKey"))!=order:raise RuntimeError("order mismatch for "+k)
        # The original exact speciesKey facet check already establishes
        # identity for positive source records; enforce live order membership.
        return {"key":k,"orderKey":order,"rank":x.get("rank"),"sha256":h}
    with ThreadPoolExecutor(max_workers=3) as pool: rec=list(pool.map(one,keys))
    write_json(OUT/"taxonomy_receipt.json",{"order":order,"order_match_sha256":h,"species":rec})
    return order
def broad(order,keys,stage,ws,dataset=None):
    root=params([order],stage,ws,dataset)
    allcounts={};pages=[];n=None
    for offset in range(0,20000,1000):
        url=root+("&facetOffset="+str(offset) if offset else "")
        if len(url)>URL_CAP:raise RuntimeError("short URL cap")
        v,h=fetchjson(url)
        total=int(v["count"])
        if n is None:n=total
        if n!=total:raise RuntimeError("facet total changed during pagination")
        f=[q for q in v.get("facets",[]) if q["field"].replace("_","").lower()=="specieskey"]
        if total and len(f)!=1:raise RuntimeError("missing species facet")
        page=f[0]["counts"] if f else []
        p={str(x["name"]):int(x["count"]) for x in page}
        if len(p)!=len(page) or set(p)&set(allcounts):raise RuntimeError("facet pagination overlaps")
        allcounts.update(p);pages.append({"offset":offset,"query":url,"sha256":h,"count":total,"facet_entries":len(p)})
        if len(page)<1000:break
    else:raise RuntimeError("facet pagination limit reached")
    if sum(allcounts.values())>n:raise RuntimeError("facet counts exceed record total")
    # Counts without speciesKey are outside the focal speciesKey endpoint.
    return {k:allcounts.get(k,0) for k in keys},{"order_records":n,"facet_records":sum(allcounts.values()),"pages":pages}
def main():
    p=argparse.ArgumentParser();p.add_argument("--original",type=Path,required=True);a=p.parse_args()
    old=loadzip(a.original,OLD_SHA);oldcells=load_island(old)
    oldg=json.loads(old.read("geometry_gates.json"));oldq=json.loads(old.read("query_receipts.json"))
    assert len(oldq["errors"])==144 and len(oldq["queries"])==336
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20" and gitsha(Q1)=="4aba89565354edc6c44d566523864cec66a30cbe"
    assert sha(MATRIX)==MATRIX_SHA and sha(MRECEIPT)==RECEIPT_SHA
    roster={r["taxon_key"]:r["species"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"}
    keys=sorted(roster,key=int);assert len(keys)==224
    taxa=json.loads(MRECEIPT.read_text())["resource_matrix"]["species_order"]
    with gzip.open(MATRIX,"rt") as f:mat={r["wgsrpd3_code"]:(int(r["native_bits_hex"],16),int(r["added_bits_hex"],16),int(r["current_bits_hex"],16)) for r in csv.DictReader(f)}
    bits={k:1<<taxa.index(s) for k,s in roster.items()}
    islands={r["area_code_l3"] for r in rows(Q1) if r["class"]=="island"}
    data,_,_=get(GEO);assert hashlib.sha256(data).hexdigest()==oldg["source_sha256"]
    geos={}
    for f in json.loads(data)["features"]:
        c=str(f["properties"].get("LEVEL3_COD") or "").strip()
        if not c:continue
        g=shape(f["geometry"])
        if not g.is_valid:g=make_valid(g)
        geos[c]=unary_union(polygons(g))
    assert set(geos)==set(mat) and len(islands)==126
    names=sorted(geos);gg=[geos[c] for c in names];tree=STRtree(gg)
    footprints={}
    for c in sorted(islands):
        g=geos[c];others=[gg[int(i)] for i in tree.query(g,predicate="intersects") if names[int(i)]!=c]
        ws,m=footprint(g,unary_union(others) if others else None)
        prev=oldg["regions"][c]
        assert m["reason"]==prev["reason"],c
        if ws:
            for k in ("polygons","encoded_length","erosion_degrees"):assert m[k]==prev[k],(c,k)
            assert abs(m["retained_planar_area_fraction"]-prev["retained_planar_area_fraction"])<1e-10,c
            footprints[c]=ws
    assert len(footprints)==120
    # Exact WKT equality for all available historical request URLs.
    for q in oldq["queries"]:
        w=urllib.parse.parse_qs(urllib.parse.urlparse(q["query"]).query)["geometry"]
        assert w==footprints[q["region"]],q["region"]
    print("PASS same 120 eligible geometries; exact WKT replay on 84 successful regions",flush=True)
    order=taxon_verify(keys)
    # Fresh all-region snapshot avoids mixing old and recovered counts.
    tasks=[(c,stage) for c in sorted(footprints) for stage in STAGES]
    def work(t):
        c,s=t
        try:
            vals,r=broad(order,keys,s,footprints[c]);return c,s,vals,r,None
        except Exception as e:return c,s,None,None,str(e)
    vals={};receipts=[];errors=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for j,(c,s,v,r,e) in enumerate(pool.map(work,tasks),1):
            if e:errors.append({"region":c,"stage":s,"error":e})
            else:vals[(c,s)]=v;receipts.append({"region":c,"stage":s,**r})
            if j%20==0:print("short query progress",j,"/",len(tasks),"errors",len(errors),flush=True)
    write_json(OUT/"short_query_receipts.json",{"queries":receipts,"errors":errors})
    complete=[c for c in sorted(footprints) if all((c,s) in vals for s in STAGES)]
    oldmap={(r.region,r.species):(int(r.Adult),int(r.Larva)) for r in oldcells.itertuples()}
    overlap=[c for c in complete if c in set(oldcells.region)]
    mismatch=[];checked=0
    for c in overlap:
        for k in keys:
            new=tuple(vals[(c,s)][k] for s in STAGES);old=oldmap[(c,roster[k])];checked+=1
            if new!=old:mismatch.append({"region":c,"species":roster[k],"old":old,"new":new})
    # Same-snapshot exact-key validation for 8 fixed keys per stage on
    # one old-success and two old-failed geometries, selected by URL length.
    failed=sorted(set(footprints)-set(oldcells.region),key=lambda c:oldg["regions"][c]["encoded_length"])
    controls=[min(overlap,key=lambda c:oldg["regions"][c]["encoded_length"])] if overlap else []
    controls+= [c for c in (failed[0],failed[len(failed)//2]) if c in complete]
    testkeys=keys[::28]
    tests=[]
    for c in controls:
        for s in STAGES:
            if len(params(testkeys,s,footprints[c]))>URL_CAP:continue
            direct,r=count(testkeys,s,footprints[c])
            eq=all(direct.get(k,0)==vals[(c,s)][k] for k in testkeys)
            tests.append({"region":c,"stage":s,"match":eq,"species_checked":len(testkeys),"receipt":r})
    verification={"old_regions_compared":len(overlap),"old_cells_compared":checked,"old_cells_mismatched":len(mismatch),
        "mismatch_examples":mismatch[:30],"fresh_exact_key_controls":tests,"old_coverage_unchanged":len(overlap)==84 and not mismatch}
    write_json(OUT/"verification.json",verification)
    if len(overlap)<80 or not tests or not all(t["match"] for t in tests):
        raise RuntimeError("broader order facet equivalence control failed")
    if mismatch:
        raise RuntimeError("Old snapshot overlap mismatch; diagnose before promotion")
    cells=[]
    for c in complete:
        n,i,_=mat[c]
        for k in keys:cells.append({"region":c,"species":roster[k],"category":"N" if n&bits[k] else "I" if i&bits[k] else "Z",**{s:vals[(c,s)][k] for s in STAGES}})
    assert cells
    with (OUT/"stage_island_species_counts.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(cells[0]));w.writeheader();w.writerows(cells)
    import pandas as pd
    d=pd.DataFrame(cells);r=summarize(d)
    r.update({"status":"SHORT_QUERY_VERIFIED_COUNTS_COMPLETE" if len(complete)==120 else "SHORT_QUERY_VERIFIED_COUNTS_PARTIAL",
              "eligible_footprints":120,"complete_regions":len(complete),"newly_recovered_regions":len(set(complete)-set(oldcells.region)),
              "complete_region_codes":complete,"errors":len(errors),"adult_records":int(d.Adult.sum()),"larval_records":int(d.Larva.sum()),
              "verification":verification,
              "limits":["Current snapshot; geometry footprints retain at least 80% planar area, not exact full regional coverage.",
                        "No biological absences, confirmed larval host feeding, or stage-specific occupancy inferred.",
                        "Provider/annotation differences not controlled; fixed effects and adult-record count describe record composition only."]})
    write_json(OUT/"short_query_summary.json",r);print(json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
