#!/usr/bin/env python3
"""Join frozen 42 cells to prior HOSTS locality derivations and review witnesses.
HOSTS is the same catalogue used in the resource map, not independent field data.
Retain aggregated reports; no raw text or observer metadata.
"""
import argparse,csv,hashlib,io,json,re,time,zipfile
from collections import Counter,defaultdict
from pathlib import Path
from audit_life_stage_coverage_20261213 import ROOT,get,gitsha,rows,write_json
OUT=ROOT/"_host_review";OUT.mkdir(exist_ok=True)
HASHES={"repair":"27c93d0b2fe9af2756744555f90d95df6e101afc95cae14b582275e32ed7dc51",
        "host":"8577c2398f8749c1c679a0f048bd87e3bf1de03302860c65a499f82580521ad0",
        "witness":"42523115d4d5f2f028b4cf0fc348532a1ed45092bf095eefd085d885dfafcbd5"}
def need(x,m):
    if not x:raise RuntimeError(m)
def zrows(z,p):
    with z.open(p) as f:return list(csv.DictReader(io.TextIOWrapper(f,encoding="utf-8-sig")))
def loadzip(p,k):
    need(hashlib.sha256(p.read_bytes()).hexdigest()==HASHES[k],"archive drift "+k)
    return zipfile.ZipFile(p)
def clean(s):return re.sub(r"\s+"," ",str(s or "").strip())
def binomial(s):
    p=clean(s).split()
    return " ".join(p[:2]) if len(p)>=2 and re.fullmatch(r"[A-Z][a-zA-Z-]+",p[0]) and re.fullmatch(r"[a-z][a-z-]+",p[1]) else ""
def direct_origin(id,code,origins):
    vals=origins.get((id,code),set())
    return "introduced" if vals=={"1"} else "native" if vals=={"0"} else "unresolved"
def summary(rr):
    return {"rows":len(rr),"species_region_cells":len({(r["species"],r["region"]) for r in rr}),
            "butterflies":len({r["species"] for r in rr}),"regions":len({r["region"] for r in rr}),
            "distinct_species_region_plant":len({(r["species"],r["region"],r["plant"]) for r in rr})}
def main():
    p=argparse.ArgumentParser()
    for k in ("repair","host","witness","raw","crosswalk"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    z=loadzip(a.repair,"repair");h=loadzip(a.host,"host");w=loadzip(a.witness,"witness")
    need(gitsha(a.raw)=="06749c04bd5b7a754d6f7717a31c01c51357cae8","HOSTS raw blob")
    need(gitsha(a.crosswalk)=="3a785937aa3413c37b552ddeabd5f8fb6ec8249d","crosswalk blob")
    focal={(r["species"],r["region"]):int(r["Larva"]) for r in zrows(z,"stage_island_species_counts.csv") if r["category"]=="I" and int(r["Larva"])>0}
    need(len(focal)==42 and sum(focal.values())==818,"focal scope")
    # Previous frozen taxonomy and region origins, no new taxonomic model.
    res={r["input_host_name"]:r for r in zrows(h,"_host_WCVP_resolution/host_name_resolution.csv")}
    origins=defaultdict(set)
    for r in zrows(h,"_host_WCVP_resolution/region_native_introduced.csv"):
        origins[r["accepted_plant_name_id"],r["area_code_l3"]].add(r["introduced"])
    loc={r["HOSTS_location"]:r for r in rows(a.crosswalk)}
    allraw=rows(a.raw);need(len(allraw)==140485,"HOSTS row count")
    eligible_species={s for s,c in focal};counter=Counter();matches=[];seen=set()
    for r in allraw:
        s=clean(r.get("Insect Genus"))+" "+clean(r.get("Insect Species"))
        if s not in eligible_species:continue
        l=loc.get(clean(r.get("Location")))
        if not l:continue
        codes=l["WGSRPD3_codes"].split("|")
        if not any((s,c) in focal for c in codes):continue
        counter["location_overlaps_focal_rows"]+=1
        # Primary evidence: source locale maps exactly and unambiguously
        # to one botanical region. Composite locality is not cell proof.
        if l["mapping_tier"]!="exact" or len(codes)!=1:
            counter["not_exact_single_region"]+=1;continue
        c=codes[0]
        if (s,c) not in focal:continue
        inp=clean(r.get("Hostplant Genus"))+" "+clean(r.get("Hostplant Species"))
        q=res.get(inp)
        if not q or q["match_status"]!="matched":
            counter["unresolved_plant"]+=1;continue
        plant=binomial(q["accepted_name"])
        if not plant:counter["unresolved_plant"]+=1;continue
        id=q["accepted_plant_name_id"]
        k=(r.get("_id"),s,c,id)
        if k in seen:counter["duplicate"]+=1;continue
        seen.add(k)
        matches.append({"species":s,"region":c,"plant":plant,"origin":direct_origin(id,c,origins),
                        "rearing":clean(r.get("Lab Rearing"))})
    # Report all and exclude explicit lab-rearing Y; neither means wild.
    modes={}
    for tag,rr in [("all_exact",matches),("exclude_explicit_lab", [r for r in matches if r["rearing"].upper()!="Y"])]:
        modes[tag]={"total":summary(rr),"origins":{o:summary([r for r in rr if r["origin"]==o]) for o in ("introduced","native","unresolved")},
                    "rearing_labels":dict(Counter(r["rearing"] or "blank" for r in rr))}
    groups=Counter((r["species"],r["region"],r["plant"],r["origin"],r["rearing"] or "blank") for r in matches)
    local={"status":"SOURCE_LOCKED_LOCALITY_REPORT_OVERLAP","expected_cells":42,"expected_larval_records":818,
           "source_raw_rows":len(allraw),"source_filter_counts":dict(counter),"modes":modes,
           "groups":[{"species":s,"region":c,"plant":p,"origin":o,"rearing":lab,"reports":n} for (s,c,p,o,lab),n in sorted(groups.items())],
           "limits":["Same HOSTS catalogue as fixed resource construction; not independent confirmation of feeding.",
                     "Location report is not tied to the same GBIF individual or year. A blank lab-rearing flag does not prove field feeding.",
                     "Only exact single botanical-region locality crosswalk; composite and approximate excluded. Unmatched data are unknown."]}
    write_json(OUT/"local_HOSTS_overlap.json",local)
    print("LOCAL_HOSTS_OVERLAP",json.dumps(local,ensure_ascii=False),flush=True)
    # Exact 11 representative original observation links. Capture only
    # short plant-related contexts for verification, not full descriptions.
    src=json.loads(w.read("host_evidence_summary.json"))
    refs=defaultdict(list)
    for r in src["review_witnesses"]:
        m=re.fullmatch(r"https://www.inaturalist.org/observations/(\d+)",r["example_public_source"])
        if m:refs[m.group(1)].append(r)
    need(len(refs)==11,"review witness set")
    out=[];errors=[]
    for ident,rr in sorted(refs.items(),key=lambda x:int(x[0])):
        try:
            data,_,status=get("https://api.inaturalist.org/v1/observations/"+ident)
            v=json.loads(data);o=v["results"][0]
            need(status==200 and str(o["id"])==ident,"observation identity")
            desc=clean(re.sub(r"<[^>]+>"," ",str(o.get("description") or "")))
            taxon=o.get("taxon") or {}
            ann=[str(x.get("controlled_value_id")) for x in o.get("annotations",[]) or [] if str(x.get("controlled_attribute_id"))=="1" and (x.get("vote_score") or 0)>=0]
            for r in rr:
                p=r["plant"]
                # Minimal verbatim context, at most 16 words per observation
                # across all target plant mentions. For longer/ambiguous
                # descriptions record cue types, not copied passages.
                text=desc.casefold()
                candidates=[p,p.split()[0][0]+". "+p.split()[1]]
                present=any(x.casefold() in text for x in candidates)
                hostfields=[]
                for f in o.get("ofvs",[]) or []:
                    label=clean(f.get("name") or (f.get("observation_field") or {}).get("name"))
                    if re.search(r"host\s*plant|food\s*plant|plant\s*id|foodplant|hostplant",label,re.I):
                        val=clean(f.get("value"))
                        # Only record whether the field points to the plant
                        # name, taxonomic ID or other label; no raw values.
                        hostfields.append({"field":label,"matches_accepted_name":val.casefold()==p.casefold(),"numeric_taxon_value":val.isdigit()})
                cues={k:bool(re.search(pat,desc,re.I)) for k,pat in {
                    "feeding_or_eating":r"\b(?:feed(?:ing|s)?|eat(?:ing|s)?|chew(?:ing|s)?|devour(?:ing|s)?|consum(?:e|ing|es))\b",
                    "host_word":r"\bhost(?:s|plant)?\b",
                    "on_plant":r"\b(?:found|seen|observed|sitting|resting|on)\b",
                    "other_possible_hosts":r"\b(?:other|native|introduced|known|possible|also|prefer|usually|can|could)\b",
                    "captive_or_garden":r"\b(?:captive|captivity|reared|rearing|garden|bred|raised)\b"}.items()}
                out.append({**r,"source_taxon_name":taxon.get("name"),"source_life_stage_values":ann,
                            "description_contains_plant_name":present,"description_cues":cues,
                            "structured_field_flags":hostfields,"photo_count":len(o.get("photos",[]) or []),
                            "description_word_count":len(desc.split()),"source_response_sha256":hashlib.sha256(data).hexdigest()})
            # One short excerpt only, total <= 16 words per public observation.
            # Prefer the explicitly ambiguous Cayman observation; show enough
            # surrounding text to distinguish general host lists vs use.
            words=desc.split()
            if words:
                needles={x["plant"].split()[0].casefold() for x in rr}
                ix=next((i for i,x in enumerate(words) if x.strip(".,;:()[]").casefold() in needles),None)
                if ix is not None:
                    start=max(0,ix-6); excerpt=" ".join(words[start:start+16])
                    # Omit if obvious personal identifiers or coordinates.
                    if not re.search(r"@|https?://|[+-]?\d{1,3}\.\d{3,}",excerpt):
                        out[-1]["limited_plant_context_excerpt"]=excerpt
        except Exception as e:errors.append({"observation":ident,"error":str(e)})
        time.sleep(.7)
    review={"status":"SOURCE_CONTEXT_SCREEN_NOT_PHOTO_VERIFIED","expected_unique_observations":len(refs),
            "recovered_unique_observations":len({r["example_public_source"] for r in out}),
            "candidate_groups":len(out),"errors":errors,"witnesses":out}
    write_json(OUT/"source_context_review.json",review)
    print("SOURCE_CONTEXT_REVIEW",json.dumps(review,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
