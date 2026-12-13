#!/usr/bin/env python3
"""Aggregate evidence levels and provide one source link per explicit group.
Links are public witness pointers, not a raw record dump. No photos or text copied.
"""
import csv,json
from collections import Counter,defaultdict
from pathlib import Path
from audit_life_stage_coverage_20261213 import ROOT,write_json,rows
P=ROOT/"_private_stage_hosts";OUT=ROOT/"_host_evidence"
a=rows(P/"resolved_candidates.csv");events=rows(P/"events.csv")
src=json.loads((OUT/"acquisition_summary.json").read_text())
assert len(events)==src["retrieved_records"] and len({r["event"] for r in events})==len(events)
assert all(r["event"] in {e["event"] for e in events} for r in a)
def describe(rr):
    return {"rows":len(rr),"events":len({r["event"] for r in rr}),"cells":len({(r["species"],r["region"]) for r in rr}),
            "butterflies":len({r["species"] for r in rr}),"regions":len({r["region"] for r in rr}),
            "plants":len({r["accepted_plant"] for r in rr if r["accepted_plant"]})}
res=[r for r in a if r["accepted_id"]]
report={"status":"SOURCE_SCREEN_COMPLETE" if src["complete_query_cells"]==42 and src["inat_ids_recovered"]==src["inat_ids_requested"] else "SOURCE_SCREEN_PARTIAL",
        "denominators":{k:src[k] for k in ("scope_cells","scope_species","scope_regions","expected_records","retrieved_records","complete_query_cells","count_identical_cells","inat_ids_requested","inat_ids_recovered","events_with_host_field","events_with_description")},
        "all_resolved_mentions":describe(res),"by_tier":{},"strict_group_witnesses":[],
        "limits":["Observed field or text is a candidate, not verified actual feeding unless the source has been manually checked.","Description mention alone is not host use. Structured host relation alone does not establish observed feeding.","WCVP origin is botanical-region classification; original HOSTS exact insect-name lookup may miss synonyms.","No estimates of host preference, performance, reproduction or population establishment.","Public source links are limited to one witness per candidate group; no coordinates, observer details or raw text republished."]}
for tier in ("structured_host_plant_candidate","gbif_host_association_candidate","explicit_feeding_text_candidate","description_plant_mention"):
    t=[r for r in res if r["tier"]==tier]
    report["by_tier"][tier]={"resolved":describe(t),"introduced":describe([r for r in t if r["origin"]=="introduced"]),"native":describe([r for r in t if r["origin"]=="native"]),"introduced_known_HOSTS":describe([r for r in t if r["origin"]=="introduced" and r["known_HOSTS_pair"]=="TRUE"])}
g=defaultdict(list)
for r in res:
    if r["tier"]!="description_plant_mention" and r["origin"] in ("native","introduced"):
        g[(r["species"],r["region"],r["accepted_plant"],r["origin"],r["tier"],r["known_HOSTS_pair"])].append(r)
for (s,c,p,o,t,k),rr in sorted(g.items()):
    report["strict_group_witnesses"].append({"butterfly":s,"region":c,"plant":p,"origin":o,"tier":t,"known_HOSTS_pair":k=="TRUE","records":len({r["event"] for r in rr}),"example_public_source":rr[0]["source_link"]})
write_json(OUT/"host_evidence_summary.json",report)
print("HOST_EVIDENCE_RESULT",json.dumps(report,ensure_ascii=False,allow_nan=False))
