"""Two-stage SCARdock filtering (user-confirmed semantics, 2026-11-06).

Stage 1  (per ligand, PRE-REQUIREMENT): best model score <= kd_limit AND
         best density (score / heavy atoms) <= ad_limit - a coarse screen that
         discards most ligands.
Stage 2  (per selected conformation, STRICTER): among poses whose bonding atom
         is within dist_thr of the ref atom: pose_score <= conf_score_thr AND
         pose density (score / heavy atoms) <= ad_limit - evaluated on the
         conformation itself, not on the best pose.
Threshold help: --score-ref (reference ligand's best score as the stage-2
cutoff) or --final-topn (cap on the number of final outputs, default 100).
"""
from __future__ import annotations

import csv
import os
from dataclasses import dataclass


@dataclass
class FilterRules:
    kd_limit: float = -8.0            # stage 1: best model score (pre-requirement)
    ad_limit: float = -0.28           # affinity density (score / heavy atoms), BOTH stages
    conf_score_thr: float = -8.5      # stage 2: per-CONFORMATION score (stricter)
    dist_thr: float = 3.5             # stage 2: bonding-atom distance (GEOMETRIC, engine-independent); default 3.5 in v0.4.3
    top_N: int = 10                   # top poses inspected in stage 2
    final_topn: int = 20             # cap on number of final outputs (ligands)
    score_ref_name: str = None        # reference ligand name (cutoff source)
    score_ref_value: float = None     # reference ligand's best score
    ref_density_value: float = None   # reference ligand's affinity density (score / heavy)
    # Reference-anchored mode (engine-independent: the cutoffs come from a
    # ligand docked with the SAME engine, so ANY score scale works):
    ref_score_margin: float = 0.0     # +kcal/mol relaxation on score cutoffs (0 = at-least-as-good)
    ref_density_margin: float = 0.0   # +relaxation on density cutoffs

    @classmethod
    def from_dict(cls, d):
        keys = {"kd_limit", "ad_limit", "conf_score_thr", "dist_thr", "top_N",
                "final_topn", "score_ref_name", "score_ref_value",
                "ref_density_value", "ref_score_margin", "ref_density_margin"}
        return cls(**{k: d[k] for k in d if k in keys})

    def effective_kd(self):
        if self.score_ref_value is not None:
            return self.score_ref_value + self.ref_score_margin
        return self.kd_limit

    def effective_ad(self):
        if self.ref_density_value is not None:
            return self.ref_density_value + self.ref_density_margin
        return self.ad_limit

    def effective_conf(self):
        if self.score_ref_value is not None:
            return self.score_ref_value + self.ref_score_margin + (
                self.conf_score_thr - self.kd_limit)
        return self.conf_score_thr


def first_stage(best_score, n_heavy, rules: FilterRules) -> dict:
    kd, ad = rules.effective_kd(), rules.effective_ad()
    adens = best_score / n_heavy if n_heavy else best_score
    passed = best_score <= kd and adens <= ad
    return {"best_score": best_score, "n_heavy": n_heavy,
            "affinity_density": round(adens, 4), "passed": passed,
            "kd_used": kd, "ad_used": ad}


def second_stage(records, rules: FilterRules, n_heavy: int = 0):
    """STRICTER per-conformation stage: a conformation whose bonding atom is
    within dist_thr must ALSO satisfy pose score and density limits.
    dist_thr is GEOMETRIC - independent of the scoring engine."""
    conf_thr, ad = rules.effective_conf(), rules.effective_ad()
    passed = []
    any_passed = False
    for r in records:
        if r["pose"] > rules.top_N:
            continue
        if r["distance"] > rules.dist_thr:          # 1. bonding-atom distance (engine-independent)
            continue
        if r["pose_score"] > conf_thr:              # 2. score of THIS conformation
            continue
        if n_heavy:
            dens = r["pose_score"] / n_heavy
            if dens > ad:                           # 3. density of THIS conformation
                continue
            r["density"] = round(dens, 4)
        passed.append(r)
    if passed:
        any_passed = True
    return passed, any_passed


def apply_final_topn(results: dict, topn: int):
    """Cap the number of final outputs (ligands satisfying all criteria) by
    ranking on their best passing-conformation score. Returns (kept, capped)."""
    if topn <= 0:
        topn = 10 ** 9
    finals = [lid for lid, e in results.items() if e["final_passed"]]
    finals.sort(key=lambda l: min((r["pose_score"] for r in results[l]["passed_records"]),
                                  default=float("inf")))
    kept, capped = finals[:topn], finals[topn:]
    for lid in capped:
        results[lid]["final_passed"] = False
        results[lid]["capped_by_topn"] = True
    return kept, capped


def write_report(path, header_info: dict, rows):
    with open(path, "w") as f:
        f.write("\t".join(header_info["title"]) + "\n\n")
        for info in header_info.get("lines", []):
            f.write(info + "\n")
        f.write("Mol_name\tvendor_ID\tPose_number,Bonding_atom_ID,Pose_score,Bonding_atom_distance (A)\n")
        for r in rows:
            f.write(f"{r['mol']}\t{r.get('vendor', '')}\t"
                    f"{r['pose']},{r['bond_atom_idx']},{r['pose_score']},{r['distance']}\n")


def summarize(results: dict, capped=None, rules=None, kept=None) -> str:
    n = len(results)
    p = sum(1 for v in results.values() if v["stage1_passed"])
    p2 = sum(1 for v in results.values() if v["final_passed"])
    msg = (f"ligands: {n}\n"
           f"stage1 passed (best-score & density pre-requirement): {p}\n"
           f"final passed (per-conformation score + density + bonding-atom distance): {p2}")
    if rules is not None:
        ref = (f" [reference-anchored to {rules.score_ref_name}"
               f"{(' +margin ' + str(rules.ref_score_margin)) if rules.ref_score_margin else ''}]"
               if rules.score_ref_value is not None else "")
        msg += (f"\ncutoffs: stage1 score<={rules.effective_kd()}, density<={rules.effective_ad():g}; "
                f"stage2 score<={rules.effective_conf()}, density<={rules.effective_ad():g}{ref}; "
                f"dist<={rules.dist_thr} A (engine-independent); final_topn={rules.final_topn}")
    if capped:
        msg += f"\ncapped by final_topn: {len(capped)} ligand(s)"
    return msg
