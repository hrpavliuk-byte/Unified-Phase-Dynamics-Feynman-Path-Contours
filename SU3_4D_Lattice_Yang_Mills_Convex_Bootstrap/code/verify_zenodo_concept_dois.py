#!/usr/bin/env python3
"""
Mandatory Pre-Publication Zenodo Concept DOI Verifier
=====================================================
Scans all public documentation, metadata, and manuscript sources in the repository,
extracts every cited Zenodo DOI (10.5281/zenodo.<id>), queries the official Zenodo
REST API, and verifies:
  1. HTTP 200 resolution for 100% of cited Zenodo DOIs.
  2. conceptrecid == cited_id (strict permanent Concept DOI, never a Version DOI).
  3. Zero references to retired/deleted records (e.g. 24226129).
"""
from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path


RETIRED_IDS = {"24226129"}


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    pattern = re.compile(r"10\.5281/zenodo\.(\d+)")
    found_by_file: dict[str, set[str]] = {}
    all_ids: set[str] = set()

    for p in sorted(root.rglob("*")):
        if p.is_file() and p.suffix.lower() in {".md", ".tex", ".html", ".cff", ".json", ".txt"}:
            txt = p.read_text(encoding="utf-8-sig", errors="ignore")
            ids = set(pattern.findall(txt))
            if ids:
                found_by_file[str(p.relative_to(root))] = ids
                all_ids |= ids

    assert all_ids, "No Zenodo DOIs found in repository!"
    for bad in RETIRED_IDS:
        assert bad not in all_ids, f"Retired/deleted Zenodo ID {bad} detected!"

    print(f"Found {len(all_ids)} unique Zenodo DOIs across {len(found_by_file)} files:")
    for cid in sorted(all_ids):
        url = f"https://zenodo.org/api/records/{cid}"
        req = urllib.request.Request(url, headers={"User-Agent": "ZenodoConceptVerifier/2.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            assert resp.status == 200, f"HTTP {resp.status} for {cid}"
            rec = json.loads(resp.read().decode("utf-8"))
        crec = str(rec.get("conceptrecid", ""))
        latest = str(rec.get("id", ""))
        title = rec.get("metadata", {}).get("title", "")[:70]
        assert crec == cid, f"Version DOI detected! Cited {cid}, conceptrecid={crec}"
        print(f"  [HTTP 200 | CONCEPT OK] 10.5281/zenodo.{cid} -> latest v.{latest} | {title}...")

    print("ALL ZENODO CONCEPT DOI CHECKS PASSED (100% HTTP 200, conceptrecid == cited_id)!")


if __name__ == "__main__":
    main()
