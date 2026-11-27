"""Generic meta-information reporter for the FINAL SDF outputs of the protocol.

Different vendors embed their metadata under DIFFERENT keywords
(`  <ID>`, `  <Name>`, `  <Catalog_NO>`, <SID>, <CODE>, ...).  Hard-coding
vendor keywords is therefore wrong — instead `sdfmeta` dumps EVERY
`>  <keyword>` data-section line of EVERY SDF block into a single CSV:

    * one row per SDF block (a multi-conformation export is still ONE block);
    * first columns: `source_file` (which final output file), `conformation`
      (if a `SCARdock conformation` keyword is present) — otherwise empty;
    * then ONE COLUMN PER KEYWORD seen anywhere (first-seen order), value =
      the first non-blank line after the keyword header;
    * no vendor keyword is assumed or dropped: whatever the vendor or the
      protocol wrote is reported as-is, so users can retrieve ID/name/
      anything with a plain `csvgrep`/`cut` on their own keywords.

CLI:  scardock sdfmeta --sdf FILE [FILE ...] --out meta.csv
"""
from __future__ import annotations

import csv
import os
import re
import sys
from typing import Dict, List, Tuple

_HDR = re.compile(r"^>\s{1,2}<(.+?)>\s*$")


def blocks_of(sdf_path: str) -> List[str]:
    """Blocks of one (possibly gzipped) SDF; each block stripped of blanks."""
    if sdf_path.endswith(".gz"):
        import gzip
        text = gzip.open(sdf_path, "rt", errors="replace").read()
    else:
        with open(sdf_path, errors="replace") as fh:
            text = fh.read()
    return [b for b in text.split("$$$$") if b.strip()]


def _block_name(block: str) -> str:
    for ln in block.splitlines():
        if ln.strip():
            return ln.strip()
    return ""


def _metadict(block: str) -> Dict[str, str]:
    """keyword -> value for one block (value = first non-blank line after the
    keyword header, the convention used by vendors and by the 2023 pipeline)."""
    lines = block.splitlines()
    out: Dict[str, str] = {}
    for i, ln in enumerate(lines):
        m = _HDR.match(ln.strip())
        if not m:
            continue
        key = m.group(1).strip()
        for nxt in lines[i + 1:]:
            s = nxt.strip()
            if s:
                out[key] = s
                break
    return out


def meta_table(sdf_paths: List[str]) -> Tuple[List[str], List[List[str]]]:
    """Flatten all blocks of all given SDFs into (columns, rows).

    columns = [source_file, conformation] + first-seen keywords.
    (The SDF name-line 'record_name' was dropped: vendors' block names carry
    little retrieval value, and the unique ID is in the ID keyword column.)
    """
    columns: List[str] = ["source_file", "conformation"]
    rows: List[List[str]] = []
    for path in sdf_paths:
        for b in blocks_of(path):
            meta = _metadict(b)
            for k in meta:
                if k not in columns:
                    columns.append(k)
            conf = ""
            for ck in ("SCARdock conformation", "<SCARdock conformation>"):
                if ck in meta:
                    conf = meta.pop(ck)
                    break
            row = [os.path.basename(path), conf]
            for c in columns[2:]:
                row.append(meta.get(c, ""))
            rows.append(row)
    return columns, rows


def write_csv(columns: List[str], rows: List[List[str]], out_path: str) -> int:
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(columns)
        w.writerows(rows)
    return len(rows)


def run_sdfmeta(args) -> int:
    sdf_paths = [p for part in (args.sdf or [])
                 for p in (part if isinstance(part, list) else [part])]
    if not sdf_paths:
        print("error: give at least one --sdf FILE", file=sys.stderr)
        return 2
    if not all(os.path.exists(p) for p in sdf_paths):
        bad = [p for p in sdf_paths if not os.path.exists(p)]
        print(f"error: SDF file(s) not found: {bad}", file=sys.stderr)
        return 2
    out = args.out
    if not out:
        base = os.path.basename(sdf_paths[0]).rsplit(".", 1)[0]
        out = os.path.join(os.path.dirname(sdf_paths[0]) or ".", base + "_meta.csv")
    columns, rows = meta_table(sdf_paths)
    n = write_csv(columns, rows, out)
    print(f"[sdfmeta] {len(sdf_paths)} file(s) -> {n} block(s), "
          f"{len(columns) - 2} distinct keyword column(s)")
    print(f"[sdfmeta] meta table -> {out}")
    return 0
