#!/usr/bin/env python3
"""Stage availability, not occupancy. No individual records are retained.
Check the original DOI/archive schema; separately query the current GBIF index.
Original cohort and previous selected reproductive witnesses are Git-pinned.
"""
import csv, hashlib, io, json, time, urllib.parse, urllib.request, struct, zlib
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"_stage_coverage"
OUT.mkdir(exist_ok=True)
BASE="https://api.gbif.org/v1/"
DOI="10.15468/dl.umqmsf"
DOWNLOAD="0013264-261023074918325"
CAND=ROOT/"provenance/reviewer_defenses/results/host_forecast_validation_20261029/forecast_all_225_disposition.csv"
PILOT=ROOT/"results/island_breeding_relay/verified_stage_records.csv"
PINS={CAND:"d4abc2edd762ef1003fff7c84c096c38883f0c20",PILOT:"64262f364e9084fb91bd7112c0b07891d68a159f"}
def gitsha(p):
    data=p.read_bytes()
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
def write_json(path,data):
    path.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def rows(path):
    with path.open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def get(url,headers=None,cap=None):
    last=None
    for i in range(4):
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"chocho-life-stage-coverage/1.0 research contact: repository zuizui0223/chocho",**(headers or {})})
            with urllib.request.urlopen(req,timeout=45) as f:
                data=f.read() if cap is None else f.read(cap)
                return data,dict(f.headers),f.status
        except Exception as e:
            last=e
            time.sleep(2**i)
    raise RuntimeError(str(last))
def original_header():
    # The archived SIMPLE_CSV zip has one occurrence member. Only read a prefix;
    # the original full SHA256 is a previous audit, not newly verified here.
    url=BASE+"occurrence/download/request/"+DOWNLOAD+".zip"
    data,h,status=get(url,{"Range":"bytes=0-2097151","Accept-Encoding":"identity"},2097152)
    if len(data)<30 or data[:4]!=b"PK\x03\x04":
        raise RuntimeError("Archive prefix is not a ZIP local file header")
    f=struct.unpack("<4s5H3I2H",data[:30])
    flags,method=f[2],f[3];n,e=f[-2:]
    name=data[30:30+n].decode("utf-8",errors="strict")
    if flags&1 or not name.endswith(".csv"):
        raise RuntimeError("Unexpected first ZIP member: "+name)
    compressed=data[30+n+e:]
    if method==8: clear=zlib.decompressobj(-15).decompress(compressed,1048576)
    elif method==0: clear=compressed
    else: raise RuntimeError("Unsupported ZIP compression "+str(method))
    header=clear.split(b"\n",1)[0].decode("utf-8-sig").rstrip("\r")
    sep="\t" if header.count("\t")>header.count(",") else ","
    cols=next(csv.reader([header],delimiter=sep));norm={x.casefold().strip() for x in cols}
    if not {"species","specieskey","year","decimallatitude","decimallongitude"}<=norm:
        raise RuntimeError("Not the archived occurrence header")
    return {"status":"HEADER_OBSERVED","download_key":DOWNLOAD,"http_status":status,
            "content_range":h.get("Content-Range",h.get("content-range")),
            "prefix_sha256":hashlib.sha256(data).hexdigest(),"member":name,"columns":cols,
            "lifeStage_present":"lifestage" in norm,"full_archive_revalidated":False}

def query(keys,stage=None):
    # Fixed, documented live-index scope. The metadata predicate is reported
    # separately: the query does not reproduce archived GBIF rows.
    p=[("taxonKey",k) for k in keys]+[("year","2001,2024"),
        ("basisOfRecord","HUMAN_OBSERVATION"),("occurrenceStatus","PRESENT"),
        ("hasCoordinate","true"),("hasGeospatialIssue","false"),
        ("coordinateUncertaintyInMeters","0,1000"),("limit",0),
        ("facet","speciesKey"),("facetLimit",1000)]
    if stage is not None:p.append(("lifeStage",stage))
    u=BASE+"occurrence/search?"+urllib.parse.urlencode(p)
    data,_,status=get(u)
    v=json.loads(data)
    if status!=200 or "count" not in v:raise RuntimeError("Invalid GBIF response")
    n=int(v["count"])
    f=[x for x in v.get("facets",[]) if x["field"].replace("_","").lower()=="specieskey"]
    if n and len(f)!=1:raise RuntimeError("Missing species-key facet")
    counts={str(x["name"]):int(x["count"]) for x in f[0]["counts"]} if f else {}
    if set(counts)-set(keys) or sum(counts.values())!=n:
        raise RuntimeError("Species facet did not partition query exactly")
    return counts,{"scope":stage or "ALL","species_keys":keys,"count":n,"query":u,
                   "response_sha256":hashlib.sha256(data).hexdigest()}

def main():
    for p,s in PINS.items():
        if gitsha(p)!=s:raise RuntimeError("Frozen input drift "+str(p))
    roster=rows(CAND);keymap={r["taxon_key"]:r["species"] for r in roster}
    assert len(roster)==len(keymap)==225 and len(set(keymap.values()))==225
    # Original mapped cohort excludes Achalarus lyciades per exact annual audit.
    matched={k:v for k,v in keymap.items() if v!="Achalarus lyciades"}
    assert len(matched)==224
    pilot=rows(PILOT)
    assert len({r["gbif_id"] for r in pilot})==len(pilot)
    pc={"records":len(pilot),"species":len({r["key"] for r in pilot}),
        "physical_islands":len({r["island"] for r in pilot}),
        "larva":sum(r["larva"]=="True" for r in pilot),"egg":sum(r["egg"]=="True" for r in pilot),
        "explicit_laying":sum(r["laying"]=="True" for r in pilot),
        "stage_flags_can_overlap":True,"matched_frozen_species":len({r["key"] for r in pilot}&set(matched)),
        "selected_pilot_not_coverage_denominator":True}
    report={"status":"PREFLIGHT","timestamp_utc":datetime.now(timezone.utc).isoformat(),
            "original_DOI":DOI,"original_download_key":DOWNLOAD,
            "previous_source_rows":14637152,"previous_mapped_rows":13587452,
            "frozen_species":224,"pilot":pc,
            "scope":"Current GBIF-indexed HUMAN_OBSERVATION records 2001-2024 with coordinates, no geospatial issue, PRESENT and uncertainty 0-1000 m. This is a new index snapshot, not an exact archived replay.",
            "limitations":["Life-stage nonreporting is unknown, never adult.","Stage queries may overlap when records have multiple interpreted values; no subtraction to infer unlabelled or exact completeness unless a disjoint record-level audit is performed.","Counts are record incidences, not individuals or abundance, and not restricted to islands.","A larval record is evidence of an observed immature stage, not proof of the host taxon, successful development or population establishment.","No stage-specific ecological effect or port association is estimated in this preflight."]}
    try:
        data,_,_=get(BASE+"occurrence/download/"+DOWNLOAD)
        meta=json.loads(data)
        report["original_metadata"]={k:meta.get(k) for k in ("key","doi","status","totalRecords","size")}
        report["original_predicate"]=meta.get("request",{}).get("predicate")
        report["original_format"]=meta.get("request",{}).get("format")
    except Exception as e:report["original_metadata_error"]=str(e)
    try:report["original_archive_header"]=original_header()
    except Exception as e:report["original_archive_header"]={"status":"HEADER_UNVERIFIED","error":str(e)}
    write_json(OUT/"coverage.json",report)
    # Batch by 16 fixed species keys, each query must account for every hit in
    # species-key facets. No new authenticated download request.
    counts={k:{} for k in matched}
    receipts=[];errors=[]
    stages=(None,"Adult","Larva","Egg","Pupa")
    keys=sorted(matched,key=int)
    for start in range(0,len(keys),16):
        batch=keys[start:start+16]
        for stage in stages:
            try:
                got,r=query(batch,stage)
                receipts.append(r)
                for k in batch:counts[k][stage or "ALL"]=got.get(k,0)
            except Exception as e:
                errors.append({"species_keys":batch,"stage":stage or "ALL","error":str(e)})
            time.sleep(.35)
        print("batch",start//16+1,"of",len(keys)//16,"queries",len(receipts),"errors",len(errors),flush=True)
    with (OUT/"species_stage_counts.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f);w.writerow(["species","taxon_key","all","adult","larva","egg","pupa"])
        for k in keys:w.writerow([matched[k],k]+[counts[k].get(s or "ALL","") for s in stages])
    write_json(OUT/"query_receipts.json",{"queries":receipts,"errors":errors})
    complete=[k for k in keys if len(counts[k])==5]
    sums={s or "ALL":sum(counts[k][s or "ALL"] for k in complete) for s in stages}
    assert all(all(counts[k][s]<=counts[k]["ALL"] for s in stages[1:]) for k in complete)
    report.update({"status":"LIVE_INDEX_COVERAGE_COMPLETE" if len(complete)==224 else "PARTIAL_LIVE_INDEX_COVERAGE",
                   "complete_species":len(complete),"failed_query_count":len(errors),
                   "totals_complete_species":sums,
                   "species_positive_by_stage":{s:sum(counts[k][s]>0 for k in complete) for s in ("Adult","Larva","Egg","Pupa")},
                   "species_adult_and_larva_positive":sum(counts[k]["Adult"]>0 and counts[k]["Larva"]>0 for k in complete),
                   "species_at_least_20_adult_and_20_larva_records":sum(counts[k]["Adult"]>=20 and counts[k]["Larva"]>=20 for k in complete),
                   "queries":len(receipts)})
    write_json(OUT/"coverage.json",report)
    print(json.dumps(report,ensure_ascii=False))
    if errors:raise SystemExit(2)
if __name__=="__main__":main()
