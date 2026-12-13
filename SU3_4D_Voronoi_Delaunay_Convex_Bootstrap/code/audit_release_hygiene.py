#!/usr/bin/env python3
"""
Release Hygiene & Cryptographic SHA-256 Manifest Audit
======================================================
Verifies that the entire publication tree contains:
  - Zero Cyrillic characters in any text/code/manuscript/metadata file,
  - Zero hardcoded local Windows user paths,
  - Zero __pycache__ artifacts or stray ZIP archives,
  - Writes SHA256SUMS.txt covering all data, manuscript, figure, and code files.
"""
from __future__ import annotations

import hashlib
import re
import shutil
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    # Clean any __pycache__ folders first
    for pc in list(root.rglob("__pycache__")):
        if pc.is_dir():
            shutil.rmtree(pc, ignore_errors=True)

    text_exts = {".py", ".tex", ".html", ".md", ".txt", ".cff", ".json", ""}
    cyr_re = re.compile(r"[\u0400-\u04FF]+")
    local_re = re.compile(r"C:\\\\Users|C:/Users", re.IGNORECASE)

    files = sorted(p for p in root.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
    sums = []
    for p in files:
        rel = p.relative_to(root).as_posix()
        assert not rel.endswith(".zip"), f"Unexpected ZIP inside clean tree: {rel}"
        if p.suffix.lower() in text_exts or p.name in {"LICENSE", "README"}:
            txt = p.read_text(encoding="utf-8-sig", errors="ignore")
            m_cyr = cyr_re.search(txt)
            assert m_cyr is None, f"Cyrillic found in {rel}: {m_cyr.group(0)}"
            if p.name != "audit_release_hygiene.py":
                m_loc = local_re.search(txt)
                assert m_loc is None, f"Hardcoded local path found in {rel}: {m_loc.group(0)}"
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        sums.append(f"{digest}  {rel}")

    (root / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n", encoding="utf-8")
    print(f"HYGIENE AUDIT PASSED: {len(files)} files scanned (0 Cyrillic, 0 local paths, 0 __pycache__). Wrote SHA256SUMS.txt.")


if __name__ == "__main__":
    main()
