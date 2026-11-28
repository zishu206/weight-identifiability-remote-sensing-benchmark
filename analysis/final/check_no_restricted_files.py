#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Portable repository checker for proprietary geospatial data leakage."""
from pathlib import Path
import argparse, sys, zipfile
FORBIDDEN_EXT={".shp",".dbf",".shx",".sbn",".sbx",".mxd",".tfw",".cpg",".lock",".tab",".apr",".dbg"}
FORBIDDEN_TEXT=["E:"+chr(92)+"数据","E:"+"/数据"]
TEXT_EXT={".py",".md",".txt",".json",".csv",".yml",".yaml",".r",".js",".ps1",".log"}
SKIP_DIRS={".git",".venv","venv","__pycache__"}
def scan(root):
    hits=[]
    for p in root.rglob("*"):
        if any(part in SKIP_DIRS for part in p.parts) or not p.is_file(): continue
        if p.suffix.lower() in FORBIDDEN_EXT:
            hits.append((p,"forbidden extension"))
        if p.suffix.lower() in TEXT_EXT:
            text=p.read_text(encoding="utf-8",errors="ignore")
            for s in FORBIDDEN_TEXT:
                if s in text: hits.append((p,"forbidden path reference: "+s))
        if p.suffix.lower()==".docx":
            with zipfile.ZipFile(p) as z:
                text="".join(z.read(n).decode("utf-8","ignore") for n in z.namelist() if n.startswith("word/") and n.endswith(".xml"))
            for s in FORBIDDEN_TEXT:
                if s in text: hits.append((p,"forbidden path reference in docx: "+s))
    return hits
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",default=".",help="repository root to scan")
    args=ap.parse_args(); root=Path(args.root).resolve()
    hits=scan(root)
    for p,reason in hits: print(p.relative_to(root),reason)
    if hits:
        print("Restricted-data check failed:",len(hits),"hit(s)")
        return 1
    print("Restricted-data check passed")
    return 0
if __name__=="__main__": sys.exit(main())
