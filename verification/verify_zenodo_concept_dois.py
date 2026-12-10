#!/usr/bin/env python3
"""
Automated Pre-Publication Zenodo Concept DOI Verification Gate
for the Consolidated English Treatise (treatise_en/).

Scans all active .tex files in treatise_en/ (excluding auto-generated numbers_*.tex
and TeX comments), extracts every 10.5281/zenodo.<id> reference, queries the
read-only public Zenodo REST API (https://zenodo.org/api/records/<id>), and
strictly verifies three mandatory gates for every cited DOI:
  1. HTTP 200 OK (rejects 410 GONE deleted records and 404 missing records);
  2. conceptrecid == <id> (rejects Version DOIs; enforces permanent Concept DOIs);
  3. conceptdoi == "10.5281/zenodo.<id>".

Writes a timestamped JSON receipt to code/zenodo_concept_doi_audit.json and
exits with code 0 ONLY if 100% of cited Zenodo DOIs pass all three gates.

Usage:
  python -I -W error::RuntimeWarning verify_zenodo_concept_dois.py
"""

import datetime
import json
import pathlib
import re
import sys
import urllib.error
import urllib.request

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
TREATISE_ROOT = (
    SCRIPT_DIR.parent / "monograph" / "latex_source"
    if (SCRIPT_DIR.parent / "monograph" / "latex_source").exists()
    else SCRIPT_DIR
)
OUT_JSON = SCRIPT_DIR / "zenodo_concept_doi_audit.json"
USER_AGENT = "UPD-Treatise-PrePub-DOI-Gate/1.0"


def collect_zenodo_dois(root: pathlib.Path) -> dict:
    ch_dir = root / "chapters"
    tex_files = sorted(
        list(root.glob("*.tex")) + (list(ch_dir.glob("*.tex")) if ch_dir.exists() else [])
    )
    doi_map: dict[str, list[str]] = {}
    for p in tex_files:
        if p.name.startswith("numbers_"):
            continue
        for ln, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            code = re.sub(r"(?<!\\)%.*$", "", line)
            for m in re.finditer(r"10\.5281/zenodo\.(\d+)", code):
                zid = m.group(1)
                doi_map.setdefault(zid, []).append(f"{p.relative_to(root).as_posix()}:L{ln}")
    return doi_map


def check_zenodo_record(zid: str, timeout: float = 20.0) -> dict:
    url = f"https://zenodo.org/api/records/{zid}"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            status = int(resp.status)
            data = json.loads(resp.read().decode("utf-8"))
            latest_id = str(data.get("id", ""))
            concept_id = str(data.get("conceptrecid", ""))
            concept_doi = str(data.get("conceptdoi", ""))
            latest_doi = str(data.get("doi", ""))
            title = str(data.get("metadata", {}).get("title", ""))
            version = str(data.get("metadata", {}).get("version", ""))
            is_concept = (
                status == 200
                and concept_id == zid
                and concept_doi == f"10.5281/zenodo.{zid}"
            )
            return {
                "cited_id": zid,
                "cited_doi": f"10.5281/zenodo.{zid}",
                "http_status": status,
                "is_concept_doi": is_concept,
                "conceptrecid": concept_id,
                "conceptdoi": concept_doi,
                "resolves_to_latest_id": latest_id,
                "resolves_to_latest_doi": latest_doi,
                "latest_version": version,
                "title": title,
                "verdict": "PASS" if is_concept else "FAIL_NOT_CONCEPT_DOI",
            }
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")[:300]
        return {
            "cited_id": zid,
            "cited_doi": f"10.5281/zenodo.{zid}",
            "http_status": int(exc.code),
            "is_concept_doi": False,
            "error": f"HTTP {exc.code}: {exc.reason}",
            "response_excerpt": body,
            "verdict": "FAIL_HTTP_ERROR",
        }
    except Exception as exc:
        return {
            "cited_id": zid,
            "cited_doi": f"10.5281/zenodo.{zid}",
            "http_status": None,
            "is_concept_doi": False,
            "error": str(exc),
            "verdict": "FAIL_NETWORK_ERROR",
        }


def main() -> int:
    doi_map = collect_zenodo_dois(TREATISE_ROOT)
    results = []
    all_pass = True
    for zid in sorted(doi_map.keys()):
        res = check_zenodo_record(zid)
        res["occurrences"] = doi_map[zid]
        results.append(res)
        if res["verdict"] != "PASS":
            all_pass = False

    report = {
        "checked_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "treatise_root": str(TREATISE_ROOT),
        "total_unique_zenodo_dois": len(results),
        "passed": sum(1 for r in results if r["verdict"] == "PASS"),
        "failed": sum(1 for r in results if r["verdict"] != "PASS"),
        "overall_verdict": "PASS" if (all_pass and len(results) > 0) else "FAIL",
        "records": results,
    }
    OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"Pre-Publication Zenodo Concept DOI Audit: {report['overall_verdict']} ({report['passed']}/{report['total_unique_zenodo_dois']} passed)")
    for r in results:
        if r["verdict"] == "PASS":
            print(f"  [PASS] {r['cited_doi']} -> latest {r['resolves_to_latest_doi']} (v={r['latest_version'] or 'n/a'}) | {r['title'][:70]}")
        else:
            print(f"  [{r['verdict']}] {r['cited_doi']} (HTTP {r['http_status']}) | {r.get('error', '')} | locs={r['occurrences']}")
    print(f"Receipt saved to: {OUT_JSON}")
    return 0 if report["overall_verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
