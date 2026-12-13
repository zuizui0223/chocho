#!/usr/bin/env python3
"""Source-only audit for global atmospheric N deposition (Figshare 26778574).

This does not download the raster payload, fit biological models, or imply
that any observed nutrient association is caused by deposition.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path
from urllib.request import Request, urlopen

ARTICLE = 26778574
DOI = "10.6084/m9.figshare.26778574"
API = f"https://api.figshare.com/v2/articles/{ARTICLE}"

def receipt(raw):
    doc = json.loads(raw)
    if doc.get("id") != ARTICLE:
        raise ValueError("Unexpected Figshare article ID")
    doi = str(doc.get("doi", "")).lower()
    if not re.fullmatch(re.escape(DOI) + r"(?:\.v\d+)?", doi):
        raise ValueError("Unexpected DOI: " + doi)
    files = []
    for f in doc.get("files", []):
        if not f.get("id") or not f.get("name") or not f.get("downloadUrl"):
            raise ValueError("Incomplete file metadata")
        files.append({k: f.get(k) for k in ("id", "name", "size", "downloadUrl",
                      "computed_md5", "supplied_md5", "is_link_only")})
    if not files or len({f["id"] for f in files}) != len(files):
        raise ValueError("Empty or duplicated source file manifest")
    return {"status":"SOURCE_METADATA_ONLY_NO_PORT_ANALYSIS",
            "doi":doi, "version":doc.get("version"), "title":doc.get("title"),
            "license":doc.get("license"), "published_date":doc.get("published_date"),
            "metadata_sha256":hashlib.sha256(raw).hexdigest(),
            "description":doc.get("description"), "files":files}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata",type=Path,help="Optional frozen API response for offline replay")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.metadata:
        raw=args.metadata.read_bytes()
    else:
        req=Request(API,headers={"User-Agent":"chocho-N-deposition-source-audit/1.0","Accept":"application/json"})
        with urlopen(req,timeout=90) as response:
            raw=response.read()
    result=receipt(raw)
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/"figshare_article.json").write_bytes(raw)
    (args.out/"source_manifest.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
