#!/usr/bin/env python3
"""Recover source-linked larval observations for frozen top-plant overlap cells.
No raw observation dump; structured field and text candidates are not feeding proof."""
import csv,hashlib,json,re,time,urllib.parse,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import pandas as pd
from audit_life_stage_coverage_20261213 import BASE,CAND,gitsha,rows,get
from audit_larval_host_witnesses_20261213 import request,plain,stage_grade,source_stage,id_from_record,INAT,API
P=Path("_tophost_input");O=Path("_tophost_result")
def main():
    t=pd.read_csv(P/"target_plant_cells.csv",dtype={"id":str})
    if t.empty:
        (O/"top_host_metadata.json").write_text(json.dumps({"status":"NO_TARGET_CELLS"})+"\n");return
    cells=t[["species","region","category","Larva"]].drop_duplicates().sort_values(["region","species"])
    assert not cells.duplicated(["species","region"]).any()
    assert gitsha(CAND)=="d4abc2edd762ef1003fff7c84c096c38883f0c20"
    keys={r["species"]:r["taxon_key"] for r in rows(CAND)}
    with zipfile.ZipFile(P/"island.zip") as z:r=json.loads(z.read("short_query_receipts.json"))
    geom={q["region"]:urllib.parse.parse_qs(urllib.parse.urlparse(q["pages"][0]["query"]).query)["geometry"] for q in r["queries"] if q["stage"]=="Larva"}
    expected=int(cells.Larva.sum());records=[];receipts=[];errors=[];seen=set()
    for c in cells.itertuples():
        p=[("taxonKey",keys[c.species]),("year","2001,2024"),("basisOfRecord","HUMAN_OBSERVATION"),("occurrenceStatus","PRESENT"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("coordinateUncertaintyInMeters","0,1000"),("lifeStage","Larva"),("limit",300)]+[("geometry",w) for w in geom[c.region]]
        local=[];ids=set();total=None;hashes=[]
        try:
            for offset in range(0,10000,300):
                url=BASE+"occurrence/search?"+urllib.parse.urlencode(p+[("offset",offset)])
                if len(url)>3770:raise RuntimeError("URL cap")
                v,h=request(url);hashes.append(h);n=int(v["count"])
                if total is None:total=n
                if n!=total:raise RuntimeError("paging drift")
                rr=v.get("results",[])
                for q in rr:
                    k=str(q.get("key",""))
                    if not k or k in ids or str(q.get("speciesKey"))!=keys[c.species]:raise RuntimeError("record key mismatch")
                    ids.add(k);local.append(q)
                if v.get("endOfRecords") or offset+len(rr)>=n:break
                if not rr:raise RuntimeError("empty page")
            if len(local)!=total or seen&ids:raise RuntimeError("record count or duplicate")
            seen|=ids
            records.extend((c.species,c.region,q) for q in local)
            receipts.append({"species":c.species,"region":c.region,"expected":int(c.Larva),"actual":len(local),"hashes":hashes})
        except Exception as e:errors.append({"species":c.species,"region":c.region,"expected":int(c.Larva),"error":str(e)})
        time.sleep(.35)
    wanted=sorted({v for s,c,q in records if q.get("datasetKey")==INAT for v in [id_from_record(q)] if v},key=int)
    obs={};oe=[]
    for i in range(0,len(wanted),30):
        batch=wanted[i:i+30]
        try:
            v,_=request(API+"observations?"+urllib.parse.urlencode({"id":",".join(batch),"per_page":30,"page":1}))
            for q in v.get("results",[]):
                k=str(q["id"])
                if k not in batch or k in obs:raise RuntimeError("observation key mismatch")
                obs[k]=q
        except Exception as e:oe.append({"batch_size":len(batch),"error":str(e)})
        time.sleep(1.1)
    sy=pd.read_csv(P/"target_synonyms.csv",dtype=str,keep_default_na=False)
    aliases=defaultdict(set)
    for x in sy.itertuples():
        aliases[x.accepted_plant_name_id].update((x.input_host_name,x.accepted_name))
    idbyname={}
    for k,ss in aliases.items():
        for s in ss:
            s=plain(s).casefold()
            if s in idbyname and idbyname[s]!=k:raise RuntimeError("ambiguous alias")
            idbyname[s]=k
    def hostfield(n):return bool(re.search(r"\b(?:host\s*plant|food\s*plant|larval\s*host|larval?\s*food|feeding\s*plant|plant\s*(?:species|taxon|name|eaten|id)|caterpillar\s*host|eating\s*plant|plant\s*on\s*which)\b",n,re.I))
    fields=defaultdict(list);taxids=set()
    for ident,o in obs.items():
        for f in o.get("ofvs",[]) or []:
            label=plain(f.get("name") or (f.get("observation_field") or {}).get("name"))
            if not hostfield(label):continue
            v=plain(f.get("value"))
            fields[ident].append(v)
            if v.isdigit():taxids.add(v)
    taxa={};te=[]
    for tid in sorted(taxids,key=int):
        try:
            v,_=request(API+"taxa/"+tid)
            for q in v.get("results",[]):
                if str(q.get("id"))==tid and q.get("rank")=="species" and q.get("iconic_taxon_name")=="Plantae":
                    taxa[tid]=plain(q.get("name")).casefold()
        except Exception as e:te.append(str(e))
        time.sleep(.5)
    targets={(s,c):set(x.id) for (s,c),x in t.groupby(["species","region"])}
    plantnames=dict(zip(t.id,t.plant));found=defaultdict(set);witness={};grades=Counter();nmeta=Counter()
    for s,c,r in records:
        iid=id_from_record(r) if r.get("datasetKey")==INAT else None
        o=obs.get(iid);grade=stage_grade(r,o);grades[grade]+=1
        rid=str(r.get("key"));link="https://www.inaturalist.org/observations/"+iid if o else "https://www.gbif.org/occurrence/"+rid
        key="inat:"+iid if o else "gbif:"+rid
        sn=plain((o.get("taxon") or {}).get("name")) if o else ""
        source_match=bool(o and (sn==s or ((o.get("taxon") or {}).get("rank") in ("subspecies","form","variety") and sn.startswith(s+" "))))
        if source_match:nmeta["source_taxon_match"]+=1
        if o:nmeta["source_recovered"]+=1
        text=plain(o.get("description")) if o else plain(r.get("occurrenceRemarks"))
        if text:nmeta["description_or_remarks"]+=1
        fs=fields.get(iid,[])
        if fs:nmeta["source_host_fields"]+=1
        for pid in targets[(s,c)]:
            names=aliases[pid]
            mentions=any(re.search(r"(?<![\w-])"+re.escape(n)+r"(?![\w-])",text,re.I) for n in names)
            structured=any(idbyname.get(taxa.get(v,plain(v).casefold()))==pid for v in fs)
            # Explicit named feeding text is an event candidate, not proof;
            # case-insensitive and exact plant binomial, no generic list.
            hypothetical=bool(re.search(r"\b(?:probably|possibly|perhaps|might|may be|could be|not sure|suspect|not feeding|usually|typically|can feed|food plants|host plants)\b",text,re.I))
            feeding=not hypothetical and any(re.search(r"\b(?:feeding on|eating|chewing|consuming|trenching on)\s+(?:the\s+)?(?:leaves of\s+)?"+re.escape(n)+r"(?![\w-])",text,re.I) for n in names)
            for tier,ok in (("plant_mention",mentions),("structured_source_host_field",structured),("explicit_named_feeding_or_trenching_text",feeding)):
                if not ok:continue
                g=(s,c,pid,tier,grade,source_match);found[g].add(key)
                if g not in witness:witness[g]=link
    group=[{"species":s,"region":c,"plant":plantnames[p],"tier":tier,"stage_grade":grade,"source_taxon_exact_or_infraspecific":sm,"records":len(v),"example_public_source":witness[(s,c,p,tier,grade,sm)]} for (s,c,p,tier,grade,sm),v in sorted(found.items())]
    report={"status":"TOP_HOST_METADATA_SCREEN_COMPLETE" if not(errors or oe or te) and len(obs)==len(wanted) else "TOP_HOST_METADATA_SCREEN_PARTIAL",
       "target_cells":len(cells),"target_records_archived":expected,"complete_cells":len(receipts),"identical_count_cells":sum(x["expected"]==x["actual"] for x in receipts),"retrieved_records":len(records),"query_errors":errors,
       "iNat_requested":len(wanted),"iNat_recovered":len(obs),"source_errors":oe,"taxon_lookup_errors":te,"stage_grades":dict(grades),"metadata":dict(nmeta),
       "candidate_groups":group,"limits":["Exact named-plant metadata screen only; common names, missing descriptions, unlinked data, spelling and synonyms not in archived HOSTS crosswalk can be missed.",
       "Source-linked observations and stage/taxon checks are stronger than co-occurrence, but structured host fields or feeding text still require source review; no photo assessment.",
       "Do not infer non-use from zero hits; no rate of actual larval feeding or population persistence."]}
    (O/"top_host_metadata.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    (O/"top_host_query_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
    print("TOP_HOST_METADATA",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
