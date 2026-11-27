"""Validate SDF blocks produced by scardock sdfout (single- or multi-conformer).

Layout handled (V2000, multi-conformer):
    name line
    count line (natoms nbonds ... V2000)
    natoms atom lines            <- conformer 1 (with atom names)
    nbond bond lines
    M  CHG/COC/... (optional)
    M  END
    natoms coordinate lines      <- conformer 2 (coordinates only)
    M  END
    ...                          <- conformer 3..N
    > <keyword> data sections (optional, after the last M END)

Checks per block:
  - count line: natoms & nbonds parse, V2000/V3000 present
  - exactly natoms atom lines follow the count line
  - bond section: exactly nbond entries, indices in 1..natoms, no self-bond,
    bond order in {1,2,3,4}
  - every additional conformer set = exactly natoms coordinate lines + M END
  - RDKit MolFromMolBlock round-trip succeeds (catches anything MDL-parsers
    reject, e.g. the PyMOL 'bad bond order' failure); the RDKit conformer
    count must match the counted sets
  - heavy-atom count stable across all records of ONE ligand (same name, e.g.
    its 20 conformer records); in multi-ligand files names may be reused, so a
    mismatch there is reported as WARN, not FAIL

Exit code = number of failing files (capped at 99).
Usage: validate_sdfs.py <sdf_file> [more...]
"""
import re
import sys


def blocks_of(path):
    txt = open(path).read()
    parts = [p for p in re.split(r"^\$\$\$\$", txt, flags=re.M) if p.strip()]
    return parts


def validate_block(block, bi):
    errs = []
    # blank lines between records are legal in SDF and are a split artifact:
    # strip them before line-numbered checks / RDKit (leading blanks shift the
    # count line and make MolFromMolBlock return None)
    block = block.strip("\n")
    lines = block.splitlines()
    count = None
    ci = None
    for i, l in enumerate(lines):
        if re.match(r"^\s*\d+\s+\d+\s+.*V20", l):
            count = [int(x) for x in l.split()[:2]]
            ci = i
            break
    if count is None:
        return ["no V20xx count line"], 0, 0
    nat, nbond = count
    atom = re.compile(r"^\s+-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+")
    coord = re.compile(r"^\s*-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+")
    bond_re = re.compile(r"^\s*\d+\s+\d+\s+\d+")
    is_mend = lambda l: l.strip().startswith("M  END")
    is_data = lambda l: l.lstrip().startswith(">")

    # conformer 1: exactly natoms atom lines right after the count line
    atom_lines = lines[ci + 1: ci + 1 + nat]
    n_ok = sum(1 for l in atom_lines if atom.match(l))
    if n_ok != nat:
        errs.append(f"atom lines {n_ok}/{nat} malformed after count line")

    # bond section: from the end of the atom section to the first M line
    bond_lines = []
    for l in lines[ci + 1 + nat:]:
        if l.strip().startswith("M  "):
            break
        if bond_re.match(l):
            bond_lines.append(l)
    if len(bond_lines) != nbond:
        errs.append(f"bond lines {len(bond_lines)} != count {nbond}")
    for l in bond_lines:
        f = [int(x) for x in re.findall(r"\d+", l[:20])][:3]
        if len(f) < 3:
            errs.append(f"malformed bond line: {l.strip()[:30]}")
            continue
        a, b, o = f
        if not (1 <= a <= nat and 1 <= b <= nat):
            errs.append(f"bond index out of range: {a} {b} (nat={nat})")
        if a == b:
            errs.append(f"self-bond {a}-{b}")
        if o not in (1, 2, 3, 4):
            errs.append(f"bad bond order {o} in line: {l.strip()[:30]}")

    # additional conformer sets after the first 'M  END'
    n_confs = 1
    i = next((j for j in range(ci + 1, len(lines)) if is_mend(lines[j])), None)
    if i is not None:
        i += 1
        while i < len(lines):
            if is_data(lines[i]):
                break  # data section: conformer scanning done
            if not lines[i].strip():
                i += 1
                continue
            if is_mend(lines[i]):
                errs.append("empty conformer set (M END with no coordinates)")
                i += 1
                continue
            # one coordinate set, terminated by M END
            j, ncoord = i, 0
            while j < len(lines) and not is_mend(lines[j]) and not is_data(lines[j]):
                if lines[j].strip():
                    if coord.match(lines[j]):
                        ncoord += 1
                    else:
                        errs.append(f"non-coordinate line in conformer set: {lines[j].strip()[:30]}")
                j += 1
            if j >= len(lines) or not is_mend(lines[j]):
                errs.append(f"conformer set not terminated by M END ({ncoord} coord lines)")
                break
            n_confs += 1
            if ncoord != nat:
                errs.append(f"conformer set has {ncoord} coord lines != {nat}")
            i = j + 1

    # RDKit round-trip (primary MDL-parser check)
    nheavy = 0
    try:
        from rdkit import Chem
        m = Chem.MolFromMolBlock(block)
        if m is None:
            errs.append("RDKit MolFromMolBlock returned None")
        else:
            nheavy = m.GetNumHeavyAtoms()
            if m.GetNumConformers() == 0:
                errs.append("RDKit: no conformer")
            elif m.GetNumConformers() != n_confs:
                errs.append(f"RDKit conformers {m.GetNumConformers()} != counted {n_confs}")
    except ImportError:
        pass
    return errs, nat, nheavy


def main():
    total_bad = 0
    for path in sys.argv[1:]:
        blocks = blocks_of(path)
        file_bad = 0
        name_groups = {}
        for bi, b in enumerate(blocks):
            errs, nat, nh = validate_block(b, bi)
            if nh:
                name = next((l.strip() for l in b.strip("\n").splitlines() if l.strip()), f"block#{bi}")
                name_groups.setdefault(name, set()).add(nh)
            if errs:
                file_bad += 1
                print(f"[FAIL] {path} block#{bi}: " + "; ".join(errs[:4]))
        # heavy-atom stability across records of one ligand (e.g. its 20 conformers).
        # Single-ligand file: a mismatch is real corruption -> FAIL. Multi-ligand
        # file: names can be reused across different ligands -> warn only.
        single_ligand = len(name_groups) == 1
        for name, hs in name_groups.items():
            if len(hs) > 1:
                if single_ligand:
                    file_bad += 1
                    print(f"[FAIL] {path}: heavy-atom count differs across records of {name}: {sorted(hs)}")
                else:
                    print(f"[WARN] {path}: heavy-atom count differs among records named {name}: {sorted(hs)} (multi-ligand file; names may be reused)")
        print(f"[{'FAIL' if file_bad else 'PASS'}] {path}: {len(blocks)} blocks, {len(name_groups)} name(s), heavy={sorted(h for hs in name_groups.values() for h in hs)}")
        total_bad += 1 if file_bad else 0
    print(f"TOTAL: {total_bad}/{len(sys.argv) - 1} files failing")
    sys.exit(min(total_bad, 99))


if __name__ == "__main__":
    main()
