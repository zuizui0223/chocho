#!/usr/bin/env python3
"""Prepare pinned adult edges, not individual occurrences."""
import csv,gzip,hashlib,zipfile,json,re,io
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[1];P=ROOT/"_quantity_input"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(p):
    b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def ck(n,h):
    p=P/n;assert digest(p)==h,n;return p
def clean(x):return re.sub(r"\s+"," ",str(x or "")).strip()
def binom(x):return bool(re.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][a-z-]+",x))
panel={r["species"] for r in csv.DictReader(open(ROOT/"provenance/reviewer_defenses/results/host_forecast_validation_20261029/forecast_all_225_disposition.csv",encoding="utf-8-sig")) if r["species"]!="Achalarus lyciades"};assert len(panel)==224
assert blob(P/"eu.csv.gz")=="6e639d4af81feee76eefa6804622f8b901c39feb"
assert blob(P/"hosts.csv")=="06749c04bd5b7a754d6f7717a31c01c51357cae8"
assert digest(P/"dopi.csv")=="b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
edges=set()
# The hash-locked CSV includes non-UTF-8 bytes in some fields.
# Surrogateescape is lossless, unlike ignoring bytes or guessing encodings.
# No changed scientific names are accepted; keep exact ASCII binomial gates.
eu_qa=Counter()
def has_undecodable(x):
    return isinstance(x,str) and any(0xDC80<=ord(c)<=0xDCFF for c in x)
with gzip.open(P/"eu.csv.gz","rt",encoding="utf-8-sig",errors="surrogateescape",newline="") as f:
    for r in csv.DictReader(f):
        eu_qa["rows"]+=1
        s=clean(r["Pollinator_accepted_name"]);p=clean(r["Plant_accepted_name"])
        if has_undecodable(s):eu_qa["pollinator_name_has_undecodable_bytes"]+=1
        if has_undecodable(p):eu_qa["plant_name_has_undecodable_bytes"]+=1
        if s in panel:
            eu_qa["exact_focal_rows"]+=1
            if binom(p):
                eu_qa["focal_named_plant_rows"]+=1
                edges.add(("eu",s,p))
print("QUANTITY_EU_ENCODING_QA",json.dumps(dict(eu_qa)),flush=True)
assert eu_qa["rows"]==623476
assert eu_qa["exact_focal_rows"]==3998 and eu_qa["focal_named_plant_rows"]==3923
dopi_rows=0
with open(P/"dopi.csv",encoding="utf-8-sig",newline="") as f:
    for r in csv.DictReader(f):
        s=clean(r["pollinator_species"]);p=clean(r["plant_species"]);label=clean(r["resource_collected"]).lower()
        if s in panel and binom(p) and re.search(r"\bnectar\b",label) and not re.search(r"\b(?:no|not|unknown)\b",label) and (clean(r["doi"]) or clean(r["publication"])):
            edges.add(("dopi",s,p));dopi_rows+=1
assert dopi_rows==869
with zipfile.ZipFile(ck("globi.zip","24cf74f96d538d4222362c5885a80e485ceee83b2e70b614da1b414be3325111")) as z:
    for r in csv.DictReader(io.TextIOWrapper(z.open("source_candidate_edges.csv"),encoding="utf8")):
        if r["interaction"]!="visitsFlowersOf":continue
        s=r["butterfly"];p=r["plant"];ns=r["source_namespace"].lower()
        assert s in panel and binom(p)
        edges.add(("globi",s,p))
        if not re.search(r"euppollnet|/dopi$|/inaturalist$",ns):edges.add(("restricted",s,p))
with (P/"adult_edges.csv").open("w",newline="",encoding="utf8") as f:
    w=csv.writer(f);w.writerow(["source","species","plant"]);w.writerows(sorted(edges))
print("QUANTITY_RAW_EDGES",json.dumps(dict(Counter(x[0] for x in edges))),flush=True)
