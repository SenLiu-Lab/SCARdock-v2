"""Vendor / database ID extraction from ligand SDF files.

Each vendor embeds its own compound ID under a DIFFERENT keyword in the SDF
data section. The keyword table is the one used by the 2023 pipeline
(32_get_pdbqt_matched_database_IDs.pl):

    <AdoMetDC_control_ID>   AdoMetDC positive control set
    <IDNUMBER>              SPECS / LifeChemicals
    <DATASOURCE_REGID>      MolPort (also PUBCHEM_EXT_D...)
    <mcule ID>              Mcule
    <Catalog_NO>            MCE
    <Cat>                   SelleckChem
    <ID>                    general
    <idnumber>              Enamine
    <id>                    IBS
    <hit_id>                TargetMol
    <PBID>                  UORSY
    <NSC>                   NCI DTP
    <PUBCHEM_COMPOUND_CID>  PubChem

A per-compound SDF may instead carry the ID on a Molfile `M  SUB` property
line (e.g. `M  SUB MRLC ADE-34025280`).  For multi-compound SDFs the ID
value is the line immediately AFTER the keyword header in THAT block.

Outputs a mapping {block_name: (keyword, vendor_id)} plus a flat
name<TAB>keyword<TAB>vendor_id TSV for downstream filters (conf --vendor-file).
"""
from __future__ import annotations

import os
import re
from typing import Dict, List, Optional, Tuple

VENDOR_KEYWORDS: List[str] = [
    "AdoMetDC_control_ID",
    "IDNUMBER",
    "DATASOURCE_REGID",
    "PUBCHEM_EXT_DATASOURCE_REGID",
    "mcule ID",
    "Catalog_NO",
    "Cat",
    "ID",
    "idnumber",
    "id",
    "hit_id",
    "PBID",
    "NSC",
    "PUBCHEM_COMPOUND_CID",
]

_RE_SUB = re.compile(r"^M\s+SUB\s+([A-Z0-9_ ]+?)\s+(\S+)\s*$", re.I)


def split_sdf_blocks(text: str) -> List[str]:
    return [b for b in text.split("$$$$") if b.strip()]


def canonical_molblock(block: str) -> str:
    """Normalize a vendor SDF block to the layout strict RDKit SDF readers
    require (some vendor libraries do not obey it):

    * CRLF/CR -> LF;
    * no leading/trailing blank lines;
    * canonical header: L1 name, L2 comment (blank ok), L3 blank line,
      L4 the counts line (``NN MM ...``).

    Atom lines, bond lines, M lines and the ``  <keyword>`` data section are
    passed through byte-identical (except line endings), so vendor metadata
    is preserved — only the molblock header is made canonical.
    """
    text = block.replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    while lines and not lines[0].strip():
        lines = lines[1:]
    while lines and not lines[-1].strip():
        lines = lines[:-1]
    if not lines:
        return ""
    m = None
    for i, ln in enumerate(lines[:10]):
        if re.match(r"^\s*\d+\s+\d+(?:\s+|$)", ln):
            m = i
            break
    if m is None:
        return "\n".join(lines)          # not a molblock (data-only block)
    name = lines[0].strip()
    return "\n".join([name, "", ""] + lines[m:])


def _block_name(block: str) -> str:
    for ln in block.splitlines():
        ln = ln.strip()
        if ln:
            return ln
    return ""


def extract_vendor(block: str,
                   prefer_kw: Optional[str] = None) -> Optional[Tuple[str, str]]:
    """Return (keyword, vendor_id) for one SDF block, or None.

    prefer_kw: an explicit keyword (e.g. from `dbprep --id-keyword`) — if it
    is present in this block it wins; otherwise the FIRST keyword section of
    the block is used (2.0.x generic retrieval, vendor-agnostic).
    """
    lines = block.splitlines()
    if prefer_kw:
        pw = prefer_kw.strip().lower()
        for i, ln in enumerate(lines):
            s = ln.strip()
            if s.startswith(">") and "<" in s:
                head = s[s.index("<") + 1:].split(">")[0].strip().lower()
                if head == pw:
                    if i + 1 < len(lines) and lines[i + 1].strip():
                        return (prefer_kw.strip(), lines[i + 1].strip())
                    break   # header present but no value
    # 2.0.x GENERIC RETRIEVAL (vendor-agnostic, NO keyword matching):
    # the FIRST `>  <keyword>` data section of the block is the vendor ID,
    # whatever keyword the vendor used (MCE <ID>, AdoMetDC
    # <AdoMetDC_control_ID>, Specs <IDNUMBER>, ...).  Header parse is a
    # regex robust to any number of spaces between '>' and '<'.
    import re as _re
    _hdr = _re.compile(r"^>\s{1,2}<(.+?)>\s*$")
    for i, ln in enumerate(lines):
        m = _hdr.match(ln.strip())
        if m:
            if i + 1 < len(lines) and lines[i + 1].strip():
                return (m.group(1).strip(), lines[i + 1].strip())
            break   # header present but no value
    # Molfile SUBMITTER line: M  SUB <tag> <id>
    for ln in lines:
        m = _RE_SUB.match(ln.strip())
        if m and m.group(2):
            return (f"M.SUB.{m.group(1).strip()}", m.group(2))
    return None


def vendor_map_from_sdf(sdf_path: str,
                        names: Optional[List[str]] = None) -> Dict[str, Tuple[str, str]]:
    """Read (possibly gzipped) SDF; return {ligand_name: (keyword, vendor_id)}.

    Keys per block i (1-based):
      * the block NAME (first non-empty line) — generic SDFs;
      * `<sdf basename>.<i>`  — the 2023 003-predock naming convention
        (e.g. v5.warheads.11.sdf.101 = 101st block of v5.warheads.11.sdf).
    `names` optionally adds best-effort matches for known ligand names.
    """
    out: Dict[str, Tuple[str, str]] = {}
    if sdf_path.endswith(".gz"):
        import gzip
        text = gzip.open(sdf_path, "rt", errors="replace").read()
    else:
        with open(sdf_path, errors="replace") as fh:
            text = fh.read()
    # 2023 003-predock naming: NAME = <sdf basename incl. .sdf>.<block index>
    base = os.path.basename(sdf_path)
    if base.endswith(".gz"):
        base = base[:-3]
    blocks = split_sdf_blocks(text)
    for idx, b in enumerate(blocks, 1):
        nm = _block_name(b)
        hit = extract_vendor(b)
        if hit:
            if nm:
                out[nm] = hit
            out[f"{base}.{idx}"] = hit
    if names:
        want = [n.strip() for n in names if n and n.strip()]
        for w in want:
            if w in out:
                continue
            # name may be recorded WITHOUT a suffix (e.g. v5.warheads.1.sdf.10164)
            for k, v in out.items():
                if k in w or w in k:
                    out[w] = v
                    break
    return out


def write_vendor_tsv(mapping: Dict[str, Tuple[str, str]], path: str) -> int:
    with open(path, "w") as fh:
        fh.write("name\tkeyword\tvendor_id\n")
        for n in sorted(mapping):
            kw, vid = mapping[n]
            fh.write(f"{n}\t{kw}\t{vid}\n")
    return len(mapping)


def load_vendor_tsv(path: str) -> Dict[str, Tuple[str, str]]:
    out: Dict[str, Tuple[str, str]] = {}
    with open(path, errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#") or ln.startswith("name\t"):
                continue
            parts = ln.split("\t")
            if len(parts) >= 3:
                out[parts[0].strip()] = (parts[1].strip(), parts[2].strip())
            elif len(parts) == 2:
                out[parts[0].strip()] = ("", parts[1].strip())
    return out
