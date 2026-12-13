#!/usr/bin/env python3
"""Conservative island-footprint stage counts and host-map correspondence.

No raw GBIF records are downloaded. Geometrical approximation is chosen
without looking at biological data. Stage counts are not absences or occupancy.
"""
import csv, json, hashlib, math, time, urllib.parse
from concurrent.futures import ThreadPoolExecutor
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from shapely.geometry import shape, Polygon, box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from shapely.validation import make_valid
from shapely.strtree import STRtree
from shapely import wkt
from audit_life_stage_coverage_20261213 import get, gitsha, rows, write_json, BASE, ROOT, CAND

OUT=ROOT/"_island_stage"
OUT.mkdir(exist_ok=True)
GEO="https://raw.githubusercontent.com/tdwg/wgsrpd/52da7828aba9d461dd133c27b3bd7a4407161f54/geojson/level3.geojson"
Q1=ROOT/"results/island-mainland-resource-q1/region_metrics.csv"
FROZEN=ROOT/"_resource"/"provenance/reviewer_defenses/results/global_colonial_resource_beta_20261031"
MATRIX=FROZEN/"beta_baseline_v3.matrix.csv.gz"
MRECEIPT=FROZEN/"beta_baseline_v3.json"
MATRIX_SHA="ec6a5530d65ac0b04f230e0c51fd68bf543555641a17b94795996bf11ce257d0"
RECEIPT_SHA="ccda0bc669fb5ffe7326175fcc0501dbb1447790925c06add92501d1d30f255b"
STAGES=("Adult","Larva")
MIN_AREA=.80
MAX_GEOM_ENCODED=3400
MAX_URL=7600
PERIOD="2001,2024"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def polygons(g):
    if g.is_empty:return []
    if g.geom_type=="Polygon":return [g]
    if hasattr(g,"geoms"):return [p for x in g.geoms for p in polygons(x)]
    return []
def encode(p):
    return wkt.dumps(orient(p,sign=1.),rounding_precision=5,trim=True)
def params(keys,stage,ws=(),dataset=None):
    p=[("taxonKey",k) for k in keys]+[("year",PERIOD),
       ("basisOfRecord","HUMAN_OBSERVATION"),("occurrenceStatus","PRESENT"),
       ("hasCoordinate","true"),("hasGeospatialIssue","false"),
       ("coordinateUncertaintyInMeters","0,1000"),("lifeStage",stage),
       ("limit",0),("facet","speciesKey"),("facetLimit",1000)]
    p += [("geometry",s) for s in ws]
    if dataset:p.append(("datasetKey",dataset))
    return BASE+"occurrence/search?"+urllib.parse.urlencode(p)
def count(keys,stage,ws,dataset=None):
    u=params(keys,stage,ws,dataset)
    if len(u)>MAX_URL:raise RuntimeError("URL length gate")
    data,_,status=get(u)
    v=json.loads(data)
    if status!=200 or "count" not in v:raise RuntimeError("Invalid response")
    n=int(v["count"])
    ff=[f for f in v.get("facets",[]) if f["field"].replace("_","").lower()=="specieskey"]
    if n and len(ff)!=1:raise RuntimeError("Missing species-key facet")
    cs={str(x["name"]):int(x["count"]) for x in ff[0]["counts"]} if ff else {}
    if set(cs)-set(keys) or sum(cs.values())!=n:raise RuntimeError("Facet partition failed")
    return cs,{"query":u,"n":n,"response_sha256":hashlib.sha256(data).hexdigest()}
def footprint(g,others):
    # Preserve only spatially unambiguous land. Shared original boundaries
    # are removed by erosion. The rounded submitted polygons must be
    # entirely contained in the unambiguous original geometry.
    original_area=g.area
    u=g.difference(others) if others is not None else g
    if u.is_empty or original_area<=0:return None,{"reason":"empty"}
    # Fixed sequence; select first geometry that fits length and area gates.
    # All planar area fractions are diagnostics, not observation coverage.
    for tol in (0.00003,0.0001,0.0003,0.001,0.002,0.004,0.008,0.015,0.03,0.06,0.1):
        inner=u.buffer(-tol).simplify(tol*.5,preserve_topology=True)
        ps=sorted(polygons(inner),key=lambda p:-p.area)
        if not ps:continue
        kept=[];ws=[]
        for p in ps:
            # Dateline-crossing individual polygons are not silently wrapped.
            if p.bounds[2]-p.bounds[0]>180:continue
            s=encode(p)
            q=wkt.loads(s)
            if not q.is_valid or not u.covers(q):continue
            if len(urllib.parse.urlencode([("geometry",x) for x in ws+[s]]))>MAX_GEOM_ENCODED:continue
            kept.append(q);ws.append(s)
        if not kept:continue
        merged=unary_union(kept)
        frac=merged.area/original_area
        if frac>=MIN_AREA and abs(sum(x.area for x in kept)-merged.area)<1e-8 and u.covers(merged):
            return ws,{"reason":"eligible","retained_planar_area_fraction":frac,
                       "erosion_degrees":tol,"polygons":len(ws),"encoded_length":len(urllib.parse.urlencode([("geometry",x) for x in ws]))}
    return None,{"reason":"no_contained_footprint_meeting_area_and_URL_gates"}
def contrast_table(cells):
    # Same species/island resource category; comparisons of recording
    # composition only. Categories come from the fixed 239 resource map.
    out={}
    for label,ds in (("all_sources",cells),("inat_only",[])):
        if not ds:continue
        for threshold in (1,5,20):
            sub=[r for r in ds if r["Adult"]>=threshold]
            by={}
            for cat in ("N","I","Z"):
                z=[r for r in sub if r["category"]==cat]
                by[cat]={"adult_recorded_cells":len(z),"larva_recorded_cells":sum(r["Larva"]>0 for r in z),
                         "adult_records":sum(r["Adult"] for r in z),"larval_records":sum(r["Larva"] for r in z),
                         "species":len({r["species"] for r in z}),"regions":len({r["region"] for r in z})}
            # A paired descriptive cell-level contrast within species and
            # island strata is reserved for a subsequent provider-aware test.
            out[f"{label}_adult_ge_{threshold}"]=by
    return out
def main():
    import gzip
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    assert gitsha(Q1)=="4aba89565354edc6c44d566523864cec66a30cbe"
    assert sha(MATRIX)==MATRIX_SHA and sha(MRECEIPT)==RECEIPT_SHA
    roster={r["taxon_key"]:r["species"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"}
    assert len(roster)==224
    taxa=json.loads(MRECEIPT.read_text())["resource_matrix"]["species_order"]
    with gzip.open(MATRIX,"rt",encoding="utf8") as f: mat={r["wgsrpd3_code"]:(int(r["native_bits_hex"],16),int(r["added_bits_hex"],16),int(r["current_bits_hex"],16)) for r in csv.DictReader(f)}
    assert len(taxa)==239 and len(mat)==369 and set(roster.values())<=set(taxa)
    assert [sum(v[j].bit_count() for v in mat.values()) for j in range(3)]==[26530,14553,41083]
    bits={k:1<<taxa.index(s) for k,s in roster.items()}
    q=rows(Q1);islands={r["area_code_l3"]:r for r in q if r["class"]=="island"}
    assert len(islands)==126
    data,_,_=get(GEO);doc=json.loads(data)
    geos={}
    for f in doc["features"]:
        code=str(f["properties"].get("LEVEL3_COD") or "").strip()
        if not code:continue
        g=shape(f["geometry"])
        if not g.is_valid:g=make_valid(g)
        geos[code]=unary_union(polygons(g))
    assert set(geos)==set(mat)
    names=sorted(geos);gg=[geos[c] for c in names];tree=STRtree(gg)
    footprints={};gates={}
    for code in sorted(islands):
        g=geos[code]
        others=[gg[int(i)] for i in tree.query(g,predicate="intersects") if names[int(i)]!=code]
        ws,meta=footprint(g,unary_union(others) if others else None)
        gates[code]=meta
        if ws:footprints[code]=ws
    print("eligible geometries",len(footprints),"of 126",flush=True)
    write_json(OUT/"geometry_gates.json",{"source_sha256":hashlib.sha256(data).hexdigest(),"regions":gates,"eligible":len(footprints)})
    # Check repeated geometry parameter semantics on two disjoint boxes
    # in butterfly-rich regions before using multi-polygon requests.
    keys=sorted(roster,key=int)
    testkeys=[k for k in keys if roster[k]=="Vanessa cardui"]
    assert len(testkeys)==1
    x=encode(box(-1,50,0,51));y=encode(box(2,48,3,49))
    a,_=count(testkeys,"Adult",[x]);b,_=count(testkeys,"Adult",[y]);ab,rr=count(testkeys,"Adult",[x,y])
    repeat_ok=sum(a.values())>0 and sum(b.values())>0 and sum(ab.values())==sum(a.values())+sum(b.values())
    print("repeated geometry OR check",sum(a.values()),sum(b.values()),sum(ab.values()),repeat_ok,flush=True)
    if not repeat_ok:
        footprints={k:v for k,v in footprints.items() if len(v)==1}
    # 2 fixed disjoint key groups; no missing calls converted into zeros.
    batches=[keys[:112],keys[112:]]
    tasks=[(c,stage,b,ws) for c,ws in footprints.items() for stage in STAGES for b in batches]
    def work(t):
        c,stage,ks,ws=t
        try:
            cs,r=count(ks,stage,ws)
            return c,stage,ks,cs,r,None
        except Exception as e:return c,stage,ks,None,None,str(e)
    values=defaultdict(dict);receipts=[];errors=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for j,(c,stage,ks,cs,r,e) in enumerate(pool.map(work,tasks),1):
            if e:errors.append({"region":c,"stage":stage,"first_key":ks[0],"error":e})
            else:
                receipts.append({"region":c,"stage":stage,**r})
                for k in ks:values[(c,k)][stage]=cs.get(k,0)
            if j%24==0:print("completed",j,"of",len(tasks),"errors",len(errors),flush=True)
    complete=[c for c in footprints if all(len(values[(c,k)])==2 for k in keys)]
    cells=[]
    for c in complete:
        n,i,cur=mat[c]
        for k in keys:
            cells.append({"region":c,"species":roster[k],"category":"N" if n&bits[k] else "I" if i&bits[k] else "Z",**values[(c,k)]})
    if cells:
        with (OUT/"stage_island_species_counts.csv").open("w",newline="",encoding="utf8") as f:
            w=csv.DictWriter(f,fieldnames=list(cells[0]));w.writeheader();w.writerows(cells)
    write_json(OUT/"query_receipts.json",{"queries":receipts,"errors":errors})
    counts={s:sum(r[s] for r in cells) for s in STAGES}
    stages={s:{"species":len({r["species"] for r in cells if r[s]>0}),"regions":len({r["region"] for r in cells if r[s]>0}),
               "positive_species_region_cells":sum(r[s]>0 for r in cells)} for s in STAGES}
    both=[r for r in cells if r["Adult"]>0 and r["Larva"]>0]
    report={"status":"ISLAND_FOOTPRINT_COUNTS_COMPLETE" if not errors else "ISLAND_FOOTPRINT_COUNTS_PARTIAL",
            "scope":"Current 2001–2024 stage-labelled HUMAN_OBSERVATION records in geometrically contained approximations of original island regions; not full original archived records.",
            "original_islands":126,"eligible_footprints":len(footprints),"complete_regions":len(complete),
            "complete_region_codes":complete,"queries":len(receipts),"errors":len(errors),"counts":counts,"stage_support":stages,
            "both_stages_positive_cells":len(both),"both_stages_positive_species":len({r["species"] for r in both}),
            "both_stages_positive_regions":len({r["region"] for r in both}),
            "species_with_20_of_each_on_island_footprints":sum(sum(r["Adult"] for r in cells if r["species"]==s)>=20 and sum(r["Larva"] for r in cells if r["species"]==s)>=20 for s in roster.values()),
            "descriptive_host_categories":contrast_table(cells),
            "geometry_OR_check":repeat_ok,"source_matrix_sha256":MATRIX_SHA,
            "limits":["At least 80% planar area retained for eligible island footprints; exact original regional observation coverage is not established.","Record counts, not abundance, occupancy, or breeding; zeros are no matching indexed records.","Adult/larva detection and provider stage reporting differ. Raw contrasts do not establish stronger ecological host constraints or actual host use.","N includes possible introduced hosts, I introduced-only documented hosts, Z no documented mapped host."]}
    write_json(OUT/"island_stage_summary.json",report)
    print(json.dumps(report,ensure_ascii=False),flush=True)
    if not complete:raise SystemExit(2)
if __name__=="__main__":main()
