#!/usr/bin/env python3
"""Small source-aware GloBI discovery pilot, not a stable exhaustive census."""
import argparse,csv,gzip,hashlib,io,json,re,time,urllib.parse,zipfile
from collections import Counter,defaultdict
from pathlib import Path
from audit_life_stage_coverage_20261213 import ROOT,get,write_json
OUT=ROOT/"_globi_adult";OUT.mkdir(exist_ok=True)
PRIVATE=ROOT/"_globi_input";PRIVATE.mkdir(exist_ok=True)
SHA="27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51"
FIELDS=("source_taxon_name","source_taxon_path","source_specimen_life_stage","interaction_type","interaction_type_id","target_taxon_name","target_taxon_path","study_source_id","study_source_citation","study_doi","study_source_doi","study_source_archive_uri","study_citation","latitude","longitude")
LIMIT=1000
def clean(x):return re.sub(r"\s+"," ",str(x or "").strip())
def binomial(s):return bool(re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-z-]+",s))
API="https://api.globalbioticinteractions.org/"
# Inspect actual response structure before any new focal acquisition.
# Normalize spelling only (e.g. sourceTaxonName -> source_taxon_name);
# never substitute a biologically different field.
def canonical(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
CORE=("source_taxon_name","interaction_type","target_taxon_name","target_taxon_path","source_specimen_life_stage","study_source_id")
MODE=None
ACTIVE_FIELDS=FIELDS
def decode(data,mode):
    if mode=="json":
        v=json.loads(data)
        if not isinstance(v,dict) or not isinstance(v.get("columns"),list) or not isinstance(v.get("data"),list):
            raise RuntimeError("JSON schema not columns/data")
        cols=v["columns"]
        if any(not isinstance(c,str) for c in cols):raise RuntimeError("non-string columns")
        table=[]
        for row in v["data"]:
            if not isinstance(row,list) or len(row)!=len(cols):raise RuntimeError("JSON row width")
            table.append(dict(zip(cols,row)))
    else:
        raw=data.decode("utf-8-sig")
        reader=csv.DictReader(io.StringIO(raw))
        cols=reader.fieldnames or []
        table=list(reader)
        if any(None in row for row in table):raise RuntimeError("CSV row width")
    keys={canonical(c):c for c in cols}
    if len(keys)!=len(cols):raise RuntimeError("normalized duplicate field")
    missing=[f for f in CORE if canonical(f) not in keys]
    diag={"actual_columns":[str(c)[:120] for c in cols[:80]],"missing_core":missing,"row_count":len(table)}
    if missing:return None,diag
    rows=[{f:row.get(keys.get(canonical(f),""),"") for f in FIELDS} for row in table]
    return rows,diag
def fetch_query(s,t,offset,limit,mode,fields):
    p=[("sourceTaxon",s),("interactionType",t),("includeObservations","true"),("refutes","false"),("limit",limit),("skip",offset)]
    if fields:p += [("field",f) for f in fields]
    if mode=="rglobi_csv":p.append(("type","csv"));endpoint="interaction"
    elif mode=="json":endpoint="interaction"
    else:endpoint="interaction.csv"
    url=API+endpoint+"?"+urllib.parse.urlencode(p)
    data,h,status=get(url)
    if status!=200:raise RuntimeError("HTTP "+str(status))
    row,diag=decode(data,mode)
    diag.update({"sha256":hashlib.sha256(data).hexdigest(),"content_type":h.get("Content-Type",h.get("content-type","")),"bytes":len(data),"url":url})
    return row,diag
REL={"visitsFlowersOf":"RO_0002622","pollinates":"RO_0002455"}
def relation_match(row,t):
    v=canonical(clean(row.get("interaction_type")))
    term=clean(row.get("interaction_type_id")).rsplit("/",1)[-1]
    # Known RO URI is the reference semantic relation, not an inferred one.
    if term and term!=REL[t]:return False
    return term==REL[t] or v==canonical(t)
def source_match(row,s):
    name=clean(row.get("source_taxon_name"))
    path={clean(x) for x in str(row.get("source_taxon_path") or "").split("|")}
    return name==s or s in path
def plant_path(row):
    return bool({clean(x) for x in str(row.get("target_taxon_path") or "").split("|")} & {"Plantae","Viridiplantae","Streptophyta"})
def preflight():
    global MODE,ACTIVE_FIELDS
    raw,_,_=get(API+"interactionFields");schema=json.loads(raw)
    fields=tuple(f for f in FIELDS if f in schema)
    if not set(CORE)<=set(fields):raise RuntimeError("documented core field absent")
    diag=[]
    for s in ("Vanessa cardui","Danaus plexippus","Pieris rapae"):
        try:
            rows,r=fetch_query(s,"visitsFlowersOf",0,20,"json",fields)
            r["species"]=s
            # Print actual biological labels, not only header metadata.
            # No individual record identifiers or coordinates in diagnostic.
            r["returned_labels"]=[dict(zip(("source","target","relation","relation_id","source_name_match","relation_match","plant_path"),key),n=n) for key,n in sorted(Counter((clean(x["source_taxon_name"]),clean(x["target_taxon_name"]),clean(x["interaction_type"]),clean(x["interaction_type_id"]),source_match(x,s),relation_match(x,"visitsFlowersOf"),plant_path(x)) for x in (rows or [])).items())]
            r["positive_control"]=any(source_match(x,s) and relation_match(x,"visitsFlowersOf") and plant_path(x) and bool(clean(x["study_source_id"])) for x in rows or [])
            diag.append(r)
        except Exception as e:diag.append({"species":s,"error":str(e)})
        time.sleep(.5)
    if any(r.get("positive_control") for r in diag):
        MODE="json";ACTIVE_FIELDS=fields
    result={"status":"SEMANTIC_POSITIVE_CONTROL_PASSED" if MODE else "SEMANTIC_CONTROL_UNRESOLVED",
            "documented_field_schema_sha256":hashlib.sha256(raw).hexdigest(),"selected_mode":MODE,
            "selected_fields":list(ACTIVE_FIELDS) if MODE else [],"tests":diag}
    write_json(OUT/"schema_preflight.json",result)
    print("GLOBI_SCHEMA_PREFLIGHT",json.dumps(result,ensure_ascii=False),flush=True)
    if MODE is None:raise RuntimeError("No verified semantic control; inspect returned labels and use original archives")
def query(s,t,offset):
    rows,d=fetch_query(s,t,offset,LIMIT,MODE,ACTIVE_FIELDS)
    if rows is None:raise RuntimeError("response schema differs: "+repr(d["missing_core"]))
    if len(rows)>LIMIT:raise RuntimeError("pagination limit not respected")
    return rows,{"url":d["url"],"sha256":d["sha256"],"returned_columns":d["actual_columns"]}
def main():
    a=argparse.ArgumentParser();a.add_argument("--repair",type=Path,required=True);p=a.parse_args()
    assert hashlib.sha256(p.repair.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(p.repair) as z:
        with z.open("stage_island_species_counts.csv") as f:
            r=list(csv.DictReader(io.TextIOWrapper(f,encoding="utf8")))
    panel=sorted({x["species"] for x in r if x["category"]=="I" and int(x["Larva"])>0})
    assert len(panel)==18
    preflight()
    results=[];receipts=[];edges=[];geo=Counter();reject=Counter();sources=defaultdict(set)
    for s in panel:
        for t in ("visitsFlowersOf","pollinates"):
            rows=[];hashes=set();err=None
            try:
                for k in range(12):
                    rr,q=query(s,t,k*LIMIT)
                    if rr and q["sha256"] in hashes:raise RuntimeError("repeated page")
                    hashes.add(q["sha256"]);receipts.append({"species":s,"interaction":t,"page":k,"rows":len(rr),**q})
                    rows.extend(rr)
                    if len(rr)<LIMIT:break
                    time.sleep(.7)
                else:raise RuntimeError("page cap reached")
            except Exception as e:err=str(e)
            if err:results.append({"species":s,"interaction":t,"status":"INCOMPLETE","error":err,"partial_rows":len(rows)});continue
            accepted=set()
            for row in rows:
                source=clean(row["source_taxon_name"]);target=clean(row["target_taxon_name"])
                if not source_match(row,s):reject["source_exact_name_or_exact_path"]+=1;continue
                if not relation_match(row,t):reject["interaction_type"]+=1;continue
                if not binomial(target) or not plant_path(row):
                    reject["target_binomial_or_plant_path"]+=1;continue
                stage=clean(row["source_specimen_life_stage"]).lower()
                if re.search(r"larv|caterpillar|pupa|egg|juvenile|immature",stage):reject["immature_stage"]+=1;continue
                namespace=clean(row["study_source_id"])
                if not namespace:reject["missing_source_id"]+=1;continue
                # Preserve source citations and dataset IDs, not individual
                # event/observer IDs or location coordinates.
                cite=tuple(clean(row[k]) for k in ("study_source_citation","study_source_doi","study_source_archive_uri","study_doi"))
                sources[namespace].add(cite)
                accepted.add((s,target,t,namespace,stage))
                try:
                    lat=float(row["latitude"]);lon=float(row["longitude"])
                    if -90<=lat<=90 and -180<=lon<=180:
                        # Broad latitude/longitude proxy only; do not call
                        # this exact biogeographical assignment.
                        geo[(namespace,"coordinate_reported")]+=1
                except (ValueError,TypeError):pass
            edges.extend(sorted(accepted))
            results.append({"species":s,"interaction":t,"status":"QUERY_FINISHED","api_rows":len(rows),"distinct_candidate_plants":len({e[1] for e in accepted}),"dataset_namespaces":len({e[3] for e in accepted})})
            print("GLOBI_SPECIES",s,t,"api",len(rows),"accepted",len(accepted),flush=True)
            time.sleep(.6)
    unique=sorted(set(edges))
    with (OUT/"source_candidate_edges.csv").open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f);w.writerow(["butterfly","plant","interaction","source_namespace","source_stage_label"]);w.writerows(unique)
    # Use existing exact WCVP mapper on visits only; source namespaces are
    # dataset groups, NOT independent studies.
    visits=sorted({(p,s,ns) for s,p,t,ns,stage in unique if t=="visitsFlowersOf"})
    with gzip.open(PRIVATE/"visits.csv.gz","wt",newline="",encoding="utf8") as f:
        w=csv.writer(f);w.writerow(["Plant_accepted_name","Pollinator_accepted_name","Study_id"]);w.writerows(visits)
    report={"status":"EXPLORATORY_GLOBI_LIVE_QUERY_REPAIRED","species_panel":panel,
            "query_complete":sum(x["status"]=="QUERY_FINISHED" for x in results),"query_expected":36,
            "rows_by_query":results,"rejections":dict(reject),"distinct_visitor_species":len({s for s,p,t,n,st in unique if t=="visitsFlowersOf"}),
            "distinct_visitor_pairs":len({(s,p) for s,p,t,n,st in unique if t=="visitsFlowersOf"}),
            "distinct_visitor_datasets":len({n for s,p,t,n,st in unique if t=="visitsFlowersOf"}),
            "source_catalogue":[{"namespace":n,"citations":[dict(zip(("source_citation","source_doi","archive_uri","study_doi"),v)) for v in sorted(c)] ,"coordinate_reported_rows":geo[(n,"coordinate_reported")]} for n,c in sorted(sources.items())],
            "limits":["GloBI live API discovery, not a stable complete data release. Finished query indicates pagination ended, not verified completeness of GloBI ingestion.",
                      "Exact butterfly name or exact species name within the source taxonomic path; species binomial and plant taxonomy path required. Unlabelled life stage not recoded as observed adult; flower visitation is an adult-resource proxy, not verified nectar feeding.",
                      "Pollination kept separate and not used in visitor resource map. Dataset namespaces not independent studies; identify overlap with EuPPollNet before combining.",
                      "No geographic origin of flower visitation is inferred from host plant distribution; source geography needs verification. No raw event coordinates or observers retained."]}
    write_json(OUT/"pilot.json",report);write_json(OUT/"query_receipts.json",receipts)
    print("GLOBI_PILOT",json.dumps({k:v for k,v in report.items() if k not in ("source_catalogue","rows_by_query")}),flush=True)
    if report["query_complete"]==0:raise SystemExit(2)
if __name__=="__main__":main()
