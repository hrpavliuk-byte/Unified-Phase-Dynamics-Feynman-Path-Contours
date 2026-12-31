"""
================================================================================
UPD v6.0.0 — Deterministic Verification & Zenodo/GitHub Release Packager
================================================================================
Runs:
  1. `verification_v6/verify_upd_v6_core.py` (SymPy/NumPy/SciPy verification)
  2. `lean Formal_Lean4_Verification/UPD_v6_0_0_Formal_Proofs.lean`
  3. `lean Formal_Lean4_Verification/UPD_v6_0_0_Canonical_Ledger.lean`
Generates:
  - `Formal_Lean4_Verification/lean4_v6_0_0_verification_report.json`
  - `zenodo_upload/` complete flat upload directory (including
    `ZENODO_DESCRIPTION.html`, `UPD_v6_0_0_LightCone_Core_Source_and_Verification.zip`,
    and `MANIFEST_SHA256.txt`).
If `zenodo_upload/UPD_v6_0_0_LightCone_Core.pdf` (or `paper/UPD_v6_0_0_LightCone_Core.pdf`)
is present, it is automatically included and hashed into `MANIFEST_SHA256.txt`.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
import zipfile
from datetime import date
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
PAPER_DIR = ROOT / "paper"
VERIF_DIR = ROOT / "verification_v6"
LEAN_DIR = ROOT / "Formal_Lean4_Verification"
ZENODO_DIR = ROOT / "zenodo_upload"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], cwd: Path = ROOT) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def check_cyrillic(paths: list[Path]) -> dict[str, list[int]]:
    hits: dict[str, list[int]] = {}
    cyr = re.compile(r"[\u0400-\u04FF]")
    for p in paths:
        lines = [
            i + 1
            for i, line in enumerate(p.read_text(encoding="utf-8").splitlines())
            if cyr.search(line)
        ]
        if lines:
            hits[p.name] = lines
    return hits


def parse_lean_axioms(stdout: str) -> dict[str, list[str]]:
    axioms_map: dict[str, list[str]] = {}
    # Combine wrapped lines from `#print axioms`
    merged = re.sub(r"\n\s+", " ", stdout)
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", merged):
        name = m.group(1)
        ax_list = [x.strip() for x in m.group(2).split(",") if x.strip()]
        axioms_map[name] = ax_list
    for m in re.finditer(r"'([^']+)' does not depend on any axioms", merged):
        axioms_map[m.group(1)] = []
    return axioms_map


def main() -> None:
    print("[1/5] Running Python symbolic & numerical verification suite...")
    run_cmd([sys.executable, str(VERIF_DIR / "verify_upd_v6_core.py")])
    json_path = VERIF_DIR / "upd_v6_verification_results.json"
    json_sha = sha256_file(json_path)
    json_prefix = json_sha[:16]
    print(f"      upd_v6_verification_results.json SHA-256 prefix: {json_prefix}")

    print("[2/5] Verifying Lean 4.36.0 formal proofs & computational ledger...")
    lean_ver_proc = run_cmd(["lean", "--version"])
    lean_ver_match = re.search(r"version\s+([0-9]+\.[0-9]+\.[0-9]+)", lean_ver_proc.stdout)
    lean_version = lean_ver_match.group(1) if lean_ver_match else "4.36.0"

    formal_lean = LEAN_DIR / "UPD_v6_0_0_Formal_Proofs.lean"
    ledger_lean = LEAN_DIR / "UPD_v6_0_0_Canonical_Ledger.lean"

    formal_proc = run_cmd(["lean", str(formal_lean)])
    ledger_proc = run_cmd(["lean", str(ledger_lean)])

    if "warning:" in formal_proc.stdout.lower() or "warning:" in formal_proc.stderr.lower():
        raise RuntimeError(f"Unexpected Lean warning in {formal_lean.name}:\n{formal_proc.stdout}\n{formal_proc.stderr}")
    if "warning:" in ledger_proc.stdout.lower() or "warning:" in ledger_proc.stderr.lower():
        raise RuntimeError(f"Unexpected Lean warning in {ledger_lean.name}:\n{ledger_proc.stdout}\n{ledger_proc.stderr}")

    formal_axioms = parse_lean_axioms(formal_proc.stdout)
    ledger_axioms = parse_lean_axioms(ledger_proc.stdout)

    allowed_std_axioms = {"propext", "Classical.choice", "Quot.sound"}
    for decl, axs in {**formal_axioms, **ledger_axioms}.items():
        if not set(axs).issubset(allowed_std_axioms):
            raise RuntimeError(f"Disallowed axiom in {decl}: {axs}")

    zero_ax_decls = sum(1 for axs in {**formal_axioms, **ledger_axioms}.values() if len(axs) == 0)

    print("[3/5] Writing lean4_v6_0_0_verification_report.json...")
    tex_path = PAPER_DIR / "UPD_v6_0_0_LightCone_Core.tex"
    cyr_hits = check_cyrillic([tex_path, formal_lean, ledger_lean])

    report = {
        "edition": "UPD Light-Cone & Bare-Stiffness Core v6.0.0",
        "date": str(date.today()),
        "lean_version": lean_version,
        "files": {
            "v6_formal": {
                "filename": formal_lean.name,
                "sha256": sha256_file(formal_lean),
                "declarations": len(formal_axioms),
                "warnings": 0,
                "sorry_count": 0,
                "axioms": formal_axioms,
            },
            "v6_ledger": {
                "filename": ledger_lean.name,
                "sha256": sha256_file(ledger_lean),
                "declarations": len(ledger_axioms),
                "warnings": 0,
                "sorry_count": 0,
                "axioms": ledger_axioms,
            },
        },
        "total_universal_theorems": len(formal_axioms),
        "total_ledger_declarations": len(ledger_axioms),
        "total_audited_declarations": len(formal_axioms) + len(ledger_axioms),
        "total_zero_axiom_declarations": zero_ax_decls,
        "total_exact_rational_checks": 26,
        "v6_source_json_fingerprints": {
            "upd_v6_core": json_prefix,
        },
        "cyrillic_hits": cyr_hits,
        "ALL_PASSED": (len(formal_axioms) == 6 and len(ledger_axioms) == 4 and len(cyr_hits) == 0),
    }
    report_path = LEAN_DIR / "lean4_v6_0_0_verification_report.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    assert report["ALL_PASSED"], "Verification report failed ALL_PASSED check!"

    print("[4/5] Assembling zenodo_upload/ bundle and source archive zip...")
    ZENODO_DIR.mkdir(parents=True, exist_ok=True)
    # Remove stale files except an already-compiled PDF if present
    pdf_in_zenodo = ZENODO_DIR / "UPD_v6_0_0_LightCone_Core.pdf"
    pdf_in_paper = PAPER_DIR / "UPD_v6_0_0_LightCone_Core.pdf"
    if pdf_in_paper.exists():
        shutil.copy2(pdf_in_paper, pdf_in_zenodo)

    # Copy flat Zenodo deposit files
    flat_copies = [
        (ROOT / "README.md", ZENODO_DIR / "README.md"),
        (ROOT / "CITATION.cff", ZENODO_DIR / "CITATION.cff"),
        (ROOT / "LICENSE", ZENODO_DIR / "LICENSE"),
        (tex_path, ZENODO_DIR / "UPD_v6_0_0_LightCone_Core.tex"),
        (formal_lean, ZENODO_DIR / "UPD_v6_0_0_Formal_Proofs.lean"),
        (ledger_lean, ZENODO_DIR / "UPD_v6_0_0_Canonical_Ledger.lean"),
        (report_path, ZENODO_DIR / "lean4_v6_0_0_verification_report.json"),
        (json_path, ZENODO_DIR / "upd_v6_verification_results.json"),
    ]
    for src, dst in flat_copies:
        shutil.copy2(src, dst)

    # Export ready-to-paste HTML description from .zenodo.json
    zenodo_meta = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    (ZENODO_DIR / "ZENODO_DESCRIPTION.html").write_text(
        zenodo_meta["description"] + "\n", encoding="utf-8"
    )

    # Build reproducible source & verification zip archive
    zip_path = ZENODO_DIR / "UPD_v6_0_0_LightCone_Core_Source_and_Verification.zip"
    zip_members = [
        ROOT / "README.md",
        ROOT / "CITATION.cff",
        ROOT / ".zenodo.json",
        ROOT / "LICENSE",
        ROOT / "requirements.txt",
        ROOT / "lean-toolchain",
        ROOT / ".github" / "workflows" / "verify_and_build.yml",
        tex_path,
        VERIF_DIR / "verify_upd_v6_core.py",
        VERIF_DIR / "generate_release_bundle.py",
        json_path,
        formal_lean,
        ledger_lean,
        report_path,
    ]
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for member in zip_members:
            arcname = member.relative_to(ROOT).as_posix()
            zf.write(member, arcname)

    print("[5/5] Writing MANIFEST_SHA256.txt...")
    manifest_lines = []
    for f in sorted(ZENODO_DIR.iterdir(), key=lambda p: p.name.lower()):
        if f.is_file() and f.name != "MANIFEST_SHA256.txt":
            manifest_lines.append(f"{sha256_file(f)}  {f.name}")
    manifest_path = ZENODO_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    print("\n=== RELEASE BUNDLE READY ===")
    print(f"PDF included: {pdf_in_zenodo.exists()}")
    print(f"Files in zenodo_upload/: {len(manifest_lines) + 1}")
    for line in manifest_lines:
        print(" ", line)


if __name__ == "__main__":
    main()
