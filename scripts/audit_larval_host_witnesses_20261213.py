#!/usr/bin/env python3
"""Recover the fixed 42 larval-positive I cells and screen explicit host evidence.
Raw responses, observer data and coordinates are never saved or printed.
Only plant-name candidates, source evidence types and an ephemeral join key
are passed to the WCVP/HOSTS resolution stage.
"""
import argparse,csv,hashlib,json,math,re,time,urllib.parse,zipfile
from collections import Counter,defaultdict
from pathlib import Path
from audit_life_stage_coverage_20261213 import ROOT,CAND,BASE,get,gitsha,rows,write_json
P=ROOT/"_private_stage_hosts";P.mkdir(exist_ok=True)
OUT=ROOT/"_host_evidence";OUT.mkdir(exist_ok=True)
SHA="27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51"
INAT="50c9509d-22c7-4a22-a47d-8c48425ef4a7"
API="https://api.inaturalist.org/v1/"
def request(url):
    data,_,status=get(url)
    if status!=200:raise RuntimeError("HTTP "+str(status))
    return json.loads(data),hashlib.sha256(data).hexdigest()
def plain(x):
    return re.sub(r"\s+"," ",re.sub(r"<[^>]+>"," ",str(x or ""))).strip()
def candidate_names(s):
    # Match potential binomials; exact WCVP resolution is mandatory later.
    # Case-sensitive genus for prose limits accidental words; structured
    # taxon values may have lower-case initial letter.
    return sorted(set(m.group(1)+" "+m.group(2) for m in re.finditer(r"\b([A-Z][a-z]{2,})\s+([a-z][a-z-]{2,})\b",plain(s))))
def feeding_names(s):
    # Explicit event-style phrase, not generic 'feeds on', future potential,
    # or unsupported inferred feeding. Human review still required.
    s=plain(s)
    if re.search(r"\b(?:probably|possibly|perhaps|might|may be|could be|not sure|suspect|not feeding|not eating|usually|typically|can feed)\b",s,re.I):return []
    out=[]
    for m in re.finditer(r"\b(?:feeding on|eating|chewing|consuming|observed feeding on)\s+(?:the\s+)?(?:leaves of\s+)?([A-Z][a-z]{2,}\s+[a-z][a-z-]{2,})\b",s):
        out.append(m.group(1))
    return sorted(set(out))
def stage_tokens(raw):
    vals=raw if isinstance(raw,list) else [raw]
    out=set()
    for v in vals:
        if v is None:continue
        for term in re.split(r"[|;,/]+",str(v)):
            t=term.strip().lower()
            if t in ("larva","larval","larvae","caterpillar","caterpillars","larva (caterpillar)"):out.add("larva")
            elif t in ("adult","imago","pupa","pupal","pupae","egg","eggs","juvenile","nymph","teneral","unknown"):
                out.add({"pupal":"pupa","pupae":"pupa","eggs":"egg","imago":"adult"}.get(t,t))
            elif t:out.add("unresolved")
    return out
def source_stage(o):
    if not o:return set()
    return {str(x.get("controlled_value_id")) for x in o.get("annotations",[]) or [] if str(x.get("controlled_attribute_id"))=="1" and (x.get("vote_score") or 0)>=0}
def stage_grade(r,o):
    gb=stage_tokens(r.get("lifeStage")); src=source_stage(o)
    if src=={"6"} and gb in ({"larva"},set(),{"unresolved"},{"unknown"}):return "source_larva_consistent"
    if gb=={"larva"} and not src:return "gbif_explicit_larva_only"
    if ("larva" in gb and len(gb)>1) or ("6" in src and len(src)>1):return "multiple_stage_values"
    if src and src!={"6"}:return "source_stage_disagreement"
    if gb-{"unknown","unresolved"} and gb!={"larva"}:return "gbif_stage_disagreement"
    return "stage_unresolved"
def id_from_record(r):
    for field in ("occurrenceID","references","identifier"):
        v=str(r.get(field,"") or "")
        m=re.search(r"(?:inaturalist\.org/observations/|inaturalist\.org:observations:)(\d+)(?:\b|$)",v,re.I)
        if m:return m.group(1)
    return None
def save_csv(path,items,cols):
    with path.open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(items)
def main():
    a=argparse.ArgumentParser();a.add_argument("--repair",type=Path,required=True);args=a.parse_args()
    assert hashlib.sha256(args.repair.read_bytes()).hexdigest()==SHA
    z=zipfile.ZipFile(args.repair)
    with z.open("stage_island_species_counts.csv") as f:
        tab=list(csv.DictReader(__import__("io").TextIOWrapper(f,encoding="utf8")))
    assert len(tab)==119*224 and len({(r["species"],r["region"]) for r in tab})==len(tab)
    cells=sorted([r for r in tab if r["category"]=="I" and int(r["Larva"])>0],key=lambda x:(x["region"],x["species"]))
    assert len(cells)==42 and sum(int(r["Larva"]) for r in cells)==818 and len({r["species"] for r in cells})==18 and len({r["region"] for r in cells})==28
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    key={r["species"]:r["taxon_key"] for r in rows(CAND)}
    receipt=json.loads(z.read("short_query_receipts.json"))
    geom={}
    for r in receipt["queries"]:
        if r["stage"]!="Larva":continue
        qs=urllib.parse.parse_qs(urllib.parse.urlparse(r["pages"][0]["query"]).query)
        geom[r["region"]]=qs["geometry"]
    assert {r["region"] for r in cells}<=set(geom)
    records=[];qreport=[];fail=[];seen=set()
    for c in cells:
        region,s=c["region"],c["species"];expected=int(c["Larva"])
        p=[("taxonKey",key[s]),("year","2001,2024"),("basisOfRecord","HUMAN_OBSERVATION"),("occurrenceStatus","PRESENT"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("coordinateUncertaintyInMeters","0,1000"),("lifeStage","Larva"),("limit",300)]+[("geometry",w) for w in geom[region]]
        local=[];ids=set();hashes=[];total=None;err=None
        try:
            for offset in range(0,10000,300):
                url=BASE+"occurrence/search?"+urllib.parse.urlencode(p+[("offset",offset)])
                if len(url)>3770:raise RuntimeError("URL cap")
                data,h=request(url);hashes.append(h);n=int(data["count"])
                if total is None:total=n
                if n!=total:raise RuntimeError("count changed during paging")
                rr=data.get("results",[])
                for r in rr:
                    rid=str(r.get("key",r.get("gbifID","")))
                    if not rid or rid in ids or str(r.get("speciesKey"))!=key[s]:
                        raise RuntimeError("nonmatching or duplicate GBIF record")
                    # Do not discard an entire cell because one row has
                    # contradictory or unrecognized stage metadata.
                    ids.add(rid);local.append(r)
                if data.get("endOfRecords") or offset+len(rr)>=n:break
                if not rr:raise RuntimeError("empty page")
            if len(local)!=total:raise RuntimeError("pagination count mismatch")
            if seen&ids:raise RuntimeError("duplicate between disjoint cells")
            seen|=ids
        except Exception as e:err=str(e);fail.append({"region":region,"species":s,"expected":expected,"reason":err});local=[]
        qreport.append({"region":region,"species":s,"expected":expected,"retrieved":len(local) if not err else None,"live_count":total,"hashes":hashes,"error":err})
        for r in local:records.append((region,s,r))
        time.sleep(.45)
    print("FIXED_LARVAL_SCOPE",json.dumps({"cells":42,"expected":818,"retrieved":len(records),"complete_queries":42-len(fail),"count_identical_cells":sum(q["retrieved"]==q["expected"] for q in qreport)},ensure_ascii=False),flush=True)
    # Recover original iNaturalist records only for exact linked identifiers.
    requested={id_from_record(r) for _,_,r in records if r.get("datasetKey")==INAT}
    requested.discard(None)
    obs={};obs_errors=[];obs_hashes=[]
    wanted=sorted(requested,key=int)
    for i in range(0,len(wanted),30):
        batch=wanted[i:i+30]
        try:
            url=API+"observations?"+urllib.parse.urlencode({"id":",".join(batch),"per_page":30,"page":1})
            v,h=request(url);obs_hashes.append(h)
            for r in v.get("results",[]):
                k=str(r["id"])
                if k not in batch or k in obs:raise RuntimeError("iNat identifier mismatch")
                obs[k]=r
        except Exception as e:obs_errors.append({"batch_size":len(batch),"error":str(e)})
        time.sleep(1.15)
    # Find explicit plant-related fields, resolving taxon-valued fields
    # through the source's own taxonomy. Do not infer plant from a generic tag.
    def hostfield(n):
        return bool(re.search(r"\b(?:host\s*plant|food\s*plant|larval\s*host|larva[l]?\s*food|feeding\s*plant|plant\s*(?:species|taxon|name|eaten)|caterpillar\s*host|eating\s*plant|plant\s*on\s*which)\b",n,re.I))
    taxids=set();field_names=Counter(); taxon_errors=[]
    for o in obs.values():
        for f in o.get("ofvs",[]) or []:
            name=plain(f.get("name") or (f.get("observation_field") or {}).get("name"))
            if hostfield(name):
                field_names[name]+=1
                if str(f.get("value","")).isdigit():
                    taxids.add(str(f["value"]))
    taxa={}
    ids=sorted(taxids,key=int)
    for tid in ids:
        try:
            v,_=request(API+"taxa/"+tid)
            for t in v.get("results",[]):
                if str(t.get("id"))==tid and t.get("rank")=="species" and t.get("iconic_taxon_name")=="Plantae":
                    taxa[tid]=str(t["name"])
        except Exception as e:taxon_errors.append({"error":str(e)})
        time.sleep(.5)
    # Store only temporary name candidates and evidence flags. No full
    # observation metadata is written; event_id is a local ordinal.
    candidates=[];events=[];meta_counts=Counter(); raw_stages=Counter(); source_stages=Counter(); grade_counts=Counter(); grades_by_cell=defaultdict(Counter)
    for eid,(region,s,r) in enumerate(records,1):
        iid=id_from_record(r) if r.get("datasetKey")==INAT else None
        o=obs.get(iid)
        raw_stages[json.dumps(r.get("lifeStage"),ensure_ascii=False,sort_keys=True)]+=1
        source_stages["|".join(sorted(source_stage(o))) or "NONE"]+=1
        grade=stage_grade(r,o);grade_counts[grade]+=1;grades_by_cell[(s,region)][grade]+=1
        source_name=str((o.get("taxon") or {}).get("name","")) if o else ""
        source_rank=str((o.get("taxon") or {}).get("rank","")) if o else ""
        source_taxon_match=bool(o and (source_name==s or (source_rank in ("subspecies","variety","form") and source_name.startswith(s+" "))))
        gbif_fields={k:plain(r.get(k)) for k in ("associatedTaxa","occurrenceRemarks","dynamicProperties","behavior")}
        for k,v in gbif_fields.items():
            if v:meta_counts[k]+=1
        if iid:meta_counts["inat_linked"]+=1
        if o is not None:meta_counts["inat_recovered"]+=1
        link="https://www.inaturalist.org/observations/"+iid if o is not None else "https://www.gbif.org/occurrence/"+str(r.get("key",r.get("gbifID","")))
        ev={"event":eid,"region":region,"species":s,"inat_recovered":int(o is not None),"associatedTaxa":int(bool(gbif_fields["associatedTaxa"])),"description_present":0,"host_field_present":0,"stage_grade":grade,"source_taxon_match":int(source_taxon_match)}
        found=set()
        def add(names,tier):
            for n in names:
                if n and n!=s:found.add((n,tier))
        # Associated taxa may be non-hosts; strict host relation needed.
        ast=gbif_fields["associatedTaxa"]
        if re.search(r"\b(?:host|food plant|feeding|eating)\b",ast,re.I):add(candidate_names(ast),"gbif_host_association_candidate")
        for k in ("occurrenceRemarks","behavior"):
            add(feeding_names(gbif_fields[k]),"explicit_feeding_text_candidate")
        if o is not None:
            desc=plain(o.get("description"))
            ev["description_present"]=int(bool(desc))
            add(feeding_names(desc),"explicit_feeding_text_candidate")
            # Free-text plant mention is separately retained, not feeding.
            add(candidate_names(desc),"description_plant_mention")
            for f in o.get("ofvs",[]) or []:
                name=plain(f.get("name") or (f.get("observation_field") or {}).get("name"))
                if not hostfield(name):continue
                ev["host_field_present"]=1
                val=plain(f.get("value"));tn=taxa.get(val)
                ft=f.get("taxon")
                if isinstance(ft,dict) and ft.get("rank")=="species" and ft.get("iconic_taxon_name")=="Plantae":tn=ft.get("name")
                if tn:add([tn],"structured_host_plant_candidate")
                else:
                    add(candidate_names(val),"structured_host_plant_candidate")
        events.append(ev)
        for n,tier in sorted(found):
            candidates.append({"event":eid,"region":region,"species":s,"plant":n,"tier":tier,"source_link":link,"stage_grade":grade,"source_taxon_match":int(source_taxon_match)})
    save_csv(P/"events.csv",events,["event","region","species","inat_recovered","associatedTaxa","description_present","host_field_present","stage_grade","source_taxon_match"])
    save_csv(P/"candidates.csv",candidates,["event","region","species","plant","tier","source_link","stage_grade","source_taxon_match"])
    # source_link is only used for one representative public witness per
    # strict group, not uploaded as a raw record-level table.
    summary={"scope_cells":42,"scope_species":18,"scope_regions":28,"expected_records":818,
       "retrieved_records":len(records),"complete_query_cells":42-len(fail),
       "count_identical_cells":sum(q["retrieved"]==q["expected"] for q in qreport),
       "live_snapshot_count_drift_cells":sum(q["retrieved"] is not None and q["retrieved"]!=q["expected"] for q in qreport),
       "record_retrieval_errors":fail,"record_query_receipts":qreport,"metadata":dict(meta_counts),
       "inat_ids_requested":len(wanted),"inat_ids_recovered":len(obs),"inat_query_errors":obs_errors,
       "inat_response_sha256":obs_hashes,"host_related_field_names":dict(field_names),"taxon_field_ids":len(ids),"resolved_plant_taxon_ids":len(taxa),
       "events_with_host_field":sum(r["host_field_present"] for r in events),"events_with_description":sum(r["description_present"] for r in events),
       "candidate_rows":len(candidates),"candidate_events":len({r["event"] for r in candidates}),
       "gbif_returned_stage_payload_counts":dict(raw_stages),"inat_annotation_value_counts":dict(source_stages),
       "stage_grades":dict(grade_counts),"stage_grades_by_cell":[{"species":k[0],"region":k[1],"grades":dict(v)} for k,v in sorted(grades_by_cell.items())],
       "source_taxon_exact_or_infraspecific_matches":sum(r["source_taxon_match"] for r in events),"taxon_lookup_errors":taxon_errors,
       "candidate_tiers":dict(Counter(r["tier"] for r in candidates)),
       "limits":["Fresh exact-key GBIF queries on frozen geometries, not reconstruction of original occurrence IDs from aggregate counts.","Original iNaturalist records linked by identifiers; descriptions and observer-provided fields are self-reported and not photo-verified.",
                 "GBIF stage payload and iNaturalist Life Stage annotation IDs are audited separately. Multi-stage, contradictory and unresolved records are retained as diagnostics but cannot be counted as strict larval evidence.","Missing text or fields is not absence of host use.","Candidate names and explicit feeding phrases require WCVP/host matching and source review. No individual-level source dump, coordinates or observer details published."]}
    write_json(OUT/"acquisition_summary.json",summary)
    print("HOST_METADATA_COVERAGE",json.dumps({k:v for k,v in summary.items() if k not in ("record_query_receipts","inat_response_sha256")},ensure_ascii=False),flush=True)
if __name__=="__main__":main()
