#!/usr/bin/env python3
"""Hygiene, math-delimiter, leak, PYC, forbidden-file, and SHA-256 manifest verifier for PC-847."""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is forbidden.\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN_SUFFIXES = {".pdf", ".tex", ".sty", ".cls", ".pyc", ".pyo", ".so", ".o"}
LEAK_PATTERNS = [
    re.compile("/" + "pscratch" + "/"),
    re.compile("/" + "global/homes" + "/"),
    re.compile("answer_" + "keys/"),
    re.compile("gh" + "p_[A-Za-z0-9]{20,}"),
    re.compile("github_" + "pat_[A-Za-z0-9_]{20,}"),
    re.compile("AI" + "za[0-9A-Za-z\\-_]{30,}"),
    re.compile("s" + "k-[A-Za-z0-9]{20,}"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_markdown_math(text: str, name: str) -> list[str]:
    errs = []
    # Strip fenced code blocks and inline code spans before checking math delimiters
    lines = text.splitlines()
    in_fence = False
    clean_lines = []
    for ln in lines:
        if ln.lstrip().startswith("```"):
            if re.match(r"^\s*>\s*```math", ln):
                errs.append(f"{name}: forbidden blockquote math fence")
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if re.match(r"^[ \t]+### ", ln):
            errs.append(f"{name}: nested '### ' header: {ln[:40]!r}")
        if ln.startswith("#### "):
            errs.append(f"{name}: forbidden '#### ' header: {ln[:40]!r}")
        # Remove inline code spans
        s = re.sub(r"`[^`]*`", "", ln)
        clean_lines.append(s)
    body = "\n".join(clean_lines)
    # Count $$ blocks
    dd = len(re.findall(r"(?<!\\)\$\$", body))
    if dd % 2 != 0:
        errs.append(f"{name}: unbalanced $$ count={dd}")
    # Remove $$...$$ and check single $
    no_dd = re.sub(r"(?<!\\)\$\$.*?(?<!\\)\$\$", "", body, flags=re.S)
    sd = len(re.findall(r"(?<!\\)\$", no_dd))
    if sd % 2 != 0:
        errs.append(f"{name}: unbalanced $ count={sd}")
    return errs


def main() -> None:
    write_manifest = "--write-manifest" in sys.argv
    pyc_count = 0
    leak_hits = 0
    forbidden_hits = []
    errors = []

    files = sorted(
        p for p in ROOT.rglob("*")
        if p.is_file() and ".git" not in p.parts
    )
    for p in files:
        if p.suffix in {".pyc", ".pyo"} or "__pycache__" in p.parts:
            pyc_count += 1
        if p.suffix in FORBIDDEN_SUFFIXES:
            forbidden_hits.append(str(p.relative_to(ROOT)))
        # Scan text files for leaks
        if p.suffix in {".py", ".sh", ".md", ".json", ".jsonl", ".cpp", ".h", ".txt"}:
            txt = p.read_text(encoding="utf-8", errors="replace")
            for pat in LEAK_PATTERNS:
                if pat.search(txt):
                    leak_hits += 1
                    errors.append(f"LEAK {pat.pattern!r} in {p.relative_to(ROOT)}")
            if p.suffix == ".md":
                errors.extend(check_markdown_math(txt, str(p.relative_to(ROOT))))

    # Check audit_literature.py has zero hardcoded boolean dict values like '"verified": True'
    audit_src = (ROOT / "scripts" / "audit_literature.py").read_text(encoding="utf-8")
    for bad in ['"verified": True', '"confirmed": True', '"flagged": False', '"flagged": True']:
        if bad in audit_src:
            errors.append(f"Hardcoded boolean in audit_literature.py: {bad}")

    manifest_path = ROOT / "manifest.json"
    if write_manifest:
        entries = {}
        for p in files:
            rel = str(p.relative_to(ROOT))
            if rel == "manifest.json" or "__pycache__" in p.parts or p.suffix in {".pyc", ".pyo"}:
                continue
            entries[rel] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
        manifest_path.write_text(json.dumps({"files": entries, "count": len(entries)}, indent=2, sort_keys=True) + "\n")
        print(f"MANIFEST WRITTEN: {len(entries)} files")
        return

    if not manifest_path.exists():
        errors.append("manifest.json missing")
        manifest_count = 0
    else:
        m = json.loads(manifest_path.read_text(encoding="utf-8"))
        entries = m["files"]
        manifest_count = len(entries)
        present = {
            str(p.relative_to(ROOT)) for p in files
            if str(p.relative_to(ROOT)) != "manifest.json"
        }
        for rel in sorted(present - set(entries.keys())):
            errors.append(f"Untracked file missing from manifest: {rel}")
        for rel, meta in sorted(entries.items()):
            fp = ROOT / rel
            if not fp.exists():
                errors.append(f"Manifest file missing on disk: {rel}")
                continue
            got = sha256_file(fp)
            if got != meta["sha256"]:
                errors.append(f"SHA-256 mismatch for {rel}: got {got[:12]} expected {meta['sha256'][:12]}")

    print(f"PYC_COUNT={pyc_count} LEAK_HITS={leak_hits} MANIFEST_FILES={manifest_count} FORBIDDEN={len(forbidden_hits)}")
    if pyc_count or leak_hits or forbidden_hits or errors:
        for h in forbidden_hits:
            print(f"FORBIDDEN_FILE: {h}", file=sys.stderr)
        for e in errors:
            print(f"HYGIENE_ERR: {e}", file=sys.stderr)
        sys.exit(1)
    print("HYGIENE OK")


if __name__ == "__main__":
    main()
