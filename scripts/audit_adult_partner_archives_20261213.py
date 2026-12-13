#!/usr/bin/env python3
"""Acquire direct archived partner sources; no inference from failed downloads.
DoPI: explicit nectar collection subset, not all inferred pollination.
Dryad: discover immutable versions and exact data file schemas for NA studies.
"""
import argparse,csv,gzip,hashlib,io,json,re,time,urllib.parse,urllib.request
from collections import Counter,defaultdict
from pathlib import Path
from audit_life_stage_coverage_20261213 import ROOT,CAND,get,gitsha,rows,write_json
OUT=ROOT/"_adult_archive";OUT.mkdir(exist_ok=True)
TMP=ROOT/"_adult_archive_input";TMP.mkdir(exist_ok=True)
DOPI="https://zenodo.org/records/22876365/files/DoPI_dataset_2.0.csv"
MD5="d1c76fc0fd4df6a6828550c5866e4af1"
DRYAD="https://datadryad.org"
def norm(x):return re.sub(r"\s+"," ",str(x or "")).strip()
def binom(x):return bool(re.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][a-z-]+",x))
def download(u,p,limit=450_000_000):
    h=hashlib.sha256();m=hashlib.md5();n=0
    req=urllib.request.Request(u,headers={"User-Agent":"chocho research source audit / github zuizui0223/chocho","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=120) as r,p.open("wb") as f:
        if r.status!=200:raise RuntimeError("HTTP "+str(r.status))
        for block in iter(lambda:r.read(1<<20),b""):
            n+=len(block)
            if n>limit:raise RuntimeError("size cap")
            f.write(block);h.update(block);m.update(block)
    return {"bytes":n,"sha256":h.hexdigest(),"md5":m.hexdigest()}
def dopi(panel):
    p=TMP/"DoPI_dataset_2.0.csv";receipt=download(DOPI,p)
    if receipt["md5"]!=MD5:raise RuntimeError("DoPI source MD5 mismatch")
    required={"publication","doi","pollinator_species","plant_species","resource_collected","methodology","country"}
    focal=Counter();nectar=Counter();all_source=Counter();accepted=set();countries=defaultdict(set);cites=defaultdict(set);n=0;headers=[]
    with p.open(newline="",encoding="utf-8-sig") as f:
        rr=csv.DictReader(f);headers=rr.fieldnames or []
        if not required<=set(headers):raise RuntimeError("source headers "+repr(headers))
        for r in rr:
            n+=1
            s=norm(r["pollinator_species"])
            if s not in panel:continue
            focal[s]+=1;all_source[norm(r["resource_collected"]) or "blank"]+=1
            plant=norm(r["plant_species"])
            # Explicit reported nectar collection only. No pollen-only or
            # ambiguous visitation converted to confirmed nectar use.
            label=norm(r["resource_collected"]).lower()
            if not re.search(r"\bnectar\b",label):continue
            if re.search(r"\b(?:no|not|unknown)\b",label):continue
            if not binom(plant):continue
            src=norm(r["doi"]) or norm(r["publication"])
            if not src:continue
            nectar[s]+=1
            accepted.add((s,plant,src))
            if norm(r["country"]):countries[s].add(norm(r["country"]))
            cites[src].add(norm(r["publication"]))
    # Metadata only plus unique documented species-pair / source rows.
    with gzip.open(TMP/"dopi_nectar.csv.gz","wt",encoding="utf8",newline="") as f:
        w=csv.writer(f);w.writerow(["Plant_accepted_name","Pollinator_accepted_name","Study_id"])
        w.writerows((p,s,src) for s,p,src in sorted(accepted))
    result={"status":"ARCHIVE_MD5_VERIFIED","DOI":"10.5281/zenodo.22876365","download":receipt,"columns":headers,"source_rows":n,
            "exact_panel_rows":sum(focal.values()),"exact_panel_species":len(focal),"resource_labels":dict(all_source),
            "named_nectar_rows":sum(nectar.values()),"named_nectar_species":len(nectar),
            "distinct_species_plant_pairs":len({(s,p) for s,p,_ in accepted}),
            "distinct_original_sources":len(cites),"species_counts":dict(nectar),"countries_by_species":{s:sorted(c) for s,c in countries.items()},
            "source_citations":[{"reference":k,"publications":sorted(v)} for k,v in sorted(cites.items())],
            "limits":["European archive, not a global adult nectar catalogue. Explicit resource_collected nectar label is source-reported, not independently reobserved.","Original study overlap with EuPPollNet must be resolved before pooled study counts. No raw observation rows exported."]}
    write_json(OUT/"dopi_nectar_summary.json",result)
    print("DOPI_ARCHIVE",json.dumps({k:v for k,v in result.items() if k not in ("source_citations","countries_by_species")}),flush=True)
    return result
def api(u):
    data,_,status=get(u,headers={"Accept":"application/json"})
    if status!=200:raise RuntimeError("HTTP "+str(status))
    return json.loads(data),hashlib.sha256(data).hexdigest()
def absolute(u):return urllib.parse.urljoin(DRYAD,u)
def link(obj,key):
    x=obj.get("_links",{}).get(key)
    if not isinstance(x,dict) or not x.get("href"):raise RuntimeError("missing link "+key)
    return absolute(x["href"])
def dryad(doi,targets):
    endpoint=DRYAD+"/api/v2/datasets/"+urllib.parse.quote("doi:"+doi,safe=":")
    meta,mhash=api(endpoint)
    if meta.get("identifier")!="doi:"+doi:raise RuntimeError("DOI metadata mismatch")
    version,vhash=api(link(meta,"stash:version"))
    vu=link(version,"stash:files")
    files,fhash=api(vu)
    fs=files.get("_embedded",{}).get("stash:files",[])
    if not fs:raise RuntimeError("empty file metadata")
    out={"doi":doi,"metadata_sha256":mhash,"version_sha256":vhash,"files_metadata_sha256":fhash,
         "version_id":version.get("id"),"version_number":version.get("versionNumber"),"files":[]}
    for x in fs:
        name=x.get("path") or x.get("name")
        if not name or Path(name).name not in targets:continue
        path=TMP/(doi.split(".")[-1]+"_"+Path(name).name)
        try:
            rr=download(link(x,"stash:download"),path,limit=25_000_000)
            d=x.get("digest");dt=str(x.get("digestType") or "").lower().replace("-","")
            if d and dt in rr and rr[dt]!=d:raise RuntimeError("file digest mismatch")
            entry={"name":name,"metadata_digest":d,"metadata_digest_type":dt,"download":rr}
            if path.suffix==".csv":
                with path.open(newline="",encoding="utf-8-sig") as f:
                    rd=csv.reader(f);header=next(rd);entry["columns"]=header[:200];entry["column_count"]=len(header);entry["rows"]=sum(1 for _ in rd)
            out["files"].append(entry)
        except Exception as e:out["files"].append({"name":name,"error":str(e)})
    out["status"]="FILES_INSPECTED" if any("download" in r for r in out["files"]) else "FILES_UNAVAILABLE"
    return out
def main():
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    panel={r["species"] for r in rows(CAND) if r["species"]!="Achalarus lyciades"};assert len(panel)==224
    result={}
    # Small NA sources first: separate archive metadata and schema inventory.
    for doi,targets in [("10.5061/dryad.2547d7wvp",{"Nectaring.csv","PlantList.csv","ColumnDefinitions.csv"}),("10.5061/dryad.tb2rbp0cg",{"pht_rare.csv"})]:
        try:result[doi]=dryad(doi,targets)
        except Exception as e:result[doi]={"status":"SOURCE_UNAVAILABLE","error":str(e)}
    write_json(OUT/"north_american_source_inventory.json",result)
    print("NORTH_AMERICAN_ARCHIVES",json.dumps(result,ensure_ascii=False),flush=True)
    try:dopi(panel)
    except Exception as e:
        write_json(OUT/"dopi_nectar_summary.json",{"status":"SOURCE_UNAVAILABLE","error":str(e)})
        print("DOPI_SOURCE_UNAVAILABLE",str(e),flush=True)
        raise SystemExit(2)
if __name__=="__main__":main()
