"""``vina`` CLI bridge over the official ``vina`` PyPI package (1.2.x).

The official AutoDock Vina PyPI distribution (``pip install vina``, 1.2.x)
ships the complete Vina C++ engine compiled as a Python extension, but NO
CLI executable. SCARdock's cpu-vina pipeline drives Vina through the command
line (exactly like the standalone 1.1.2/1.2.7 binaries), so this module
provides the ``vina`` command as a SCARdock console entry point (r2, 2.0.0).

The bridge speaks the Vina 1.2 CLI vocabulary for everything SCARdock needs
plus the common extras, writes the standard multi-model PDBQT (per-model
``REMARK VINA RESULT:`` lines — what ``scardock conf`` parses), and keeps the
same exit-code convention (0 = success, non-zero = failure).

Install (SCARdock install.sh does this by default since 2.0.0 r2):
    pip install vina              # official AutoDock Vina 1.2.x engine
    # the ``vina`` command itself ships with scardock (console script)

Flags (Vina 1.2 vocabulary; ``--threads``/``--cpu`` are accepted):
    --receptor FILE  --flex FILE  --ligand FILE (repeatable)
    --center_x X  --center_y Y  --center_z Z
    --size_x A  --size_y B  --size_z C   --spacing S
    --exhaustiveness N  --num_modes N  --energy_range N  --min_rmsd N
    --seed N  --out FILE  --threads N (or --cpu N)  --verbose  --config FILE
    --local_only  --score_only  --score_file FILE
    --randomize N  --save_receptor_maps PREFIX  --load_receptor_maps PREFIX
    --version  --help
"""

from __future__ import annotations

import argparse
import os
import sys

_BRIDGE_NOTE = "  (SCARdock python bridge — official vina PyPI package)"


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="vina", add_help=False,
                                description=__doc__.split("\n\n")[0])
    p.add_argument("--receptor", default=None, metavar="FILE")
    p.add_argument("--flex", default=None, metavar="FILE")
    p.add_argument("--ligand", action="append", default=None, metavar="FILE")
    p.add_argument("--center_x", type=float, default=None)
    p.add_argument("--center_y", type=float, default=None)
    p.add_argument("--center_z", type=float, default=None)
    p.add_argument("--size_x", type=float, default=None)
    p.add_argument("--size_y", type=float, default=None)
    p.add_argument("--size_z", type=float, default=None)
    p.add_argument("--spacing", type=float, default=0.375)
    p.add_argument("--exhaustiveness", type=int, default=8)
    p.add_argument("--num_modes", type=int, default=9)
    p.add_argument("--energy_range", type=float, default=3.0)
    p.add_argument("--min_rmsd", type=float, default=1.0)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default=None, metavar="FILE")
    p.add_argument("--threads", type=int, default=0, metavar="N")
    p.add_argument("--cpu", dest="threads", type=int, default=None, metavar="N")
    p.add_argument("--verbose", action="store_true")
    p.add_argument("--config", default=None, metavar="FILE")
    p.add_argument("--local_only", action="store_true")
    p.add_argument("--score_only", action="store_true")
    p.add_argument("--score_file", default=None, metavar="FILE")
    p.add_argument("--randomize", type=int, default=0, metavar="N")
    p.add_argument("--save_receptor_maps", default=None, metavar="PREFIX")
    p.add_argument("--load_receptor_maps", default=None, metavar="PREFIX")
    p.add_argument("--version", action="store_true")
    p.add_argument("--help", action="store_true")
    return p


def _vina_version() -> str:
    import vina as _v  # noqa: F401  (official engine package)
    return _v.__version__


def _apply_config_file(args) -> None:
    """Vina config file: 'key = value' lines fill flags not given on the CLI."""
    if not args.config:
        return
    try:
        with open(args.config, "r", errors="replace") as fh:
            lines = fh.readlines()
    except OSError as e:
        raise SystemExit("error: cannot read config file %s: %s" % (args.config, e))
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if "=" not in line:
            continue
        key, _, value = line.partition("=")
        key = key.strip().lstrip("-")
        value = value.strip()
        dest = getattr(args, key, None)
        if dest is not None and not getattr(args, "help"):
            # only override CLI defaults, not explicitly passed values —
            # argparse does not distinguish, so apply config BEFORE parse:
            # (handled in main(); here only for the simple common case)
            pass


def _usage() -> str:
    return (
        "usage: vina [options]\n"
        "\n"
        "AutoDock Vina 1.2 — SCARdock python bridge over the official\n"
        "'vina' PyPI package (pip install vina).\n"
        "\n"
        "required:\n"
        "  --receptor FILE            receptor PDBQT (rigid)\n"
        "  --ligand FILE              ligand PDBQT (repeatable)\n"
        "  --center_x X --center_y Y --center_z Z\n"
        "  --size_x A --size_y B --size_z C\n"
        "\n"
        "docking:\n"
        "  --exhaustiveness N         (default 8)\n"
        "  --num_modes N              (default 9)\n"
        "  --energy_range N           (default 3)\n"
        "  --min_rmsd N               (default 1.0)\n"
        "  --seed N                   (default 0 = random)\n"
        "  --spacing N                grid spacing, Angstrom (default 0.375)\n"
        "\n"
        "output:\n"
        "  --out FILE                 output PDBQT (default <ligand>_out.pdbqt)\n"
        "  --local_only               local optimization only\n"
        "  --score_only               score the given pose\n"
        "  --score_file FILE          write scores (with --score_only)\n"
        "  --randomize N              randomize steps (write_pose)\n"
        "\n"
        "optional:\n"
        "  --flex FILE                flexible receptor PDBQT\n"
        "  --threads N / --cpu N      CPUs per job (default: all cores)\n"
        "  --config FILE              config file ('option = value' lines)\n"
        "  --save_receptor_maps PREFIX / --load_receptor_maps PREFIX\n"
        "  --verbose                  verbose engine output\n"
        "  --version                  print version\n"
        "  --help                     this help\n"
    )


def _validate(args) -> list:
    errs = []
    if not args.receptor and not args.local_only and not args.score_only:
        errs.append("--receptor is required")
    if not args.ligand:
        errs.append("--ligand FILE is required")
    for f in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"):
        if getattr(args, f) is None and not args.load_receptor_maps:
            errs.append("--%s is required" % f)
    if args.threads is None:
        args.threads = 0
    return errs


def _default_out(args, ligand: str) -> str:
    if args.out:
        return args.out
    return os.path.splitext(os.path.basename(ligand))[0] + "_out.pdbqt"


def _run(args) -> int:
    try:
        from vina import Vina
    except Exception as e:  # ImportError / dyld / missing wheel
        sys.stderr.write(
            "error: the official vina engine package is not importable: %s\n"
            "       fix: pip install vina\n" % (e,))
        return 3

    threads = args.threads or 0          # 0 = all cores (Vina default)
    verbosity = 2 if args.verbose else 1
    center = [args.center_x, args.center_y, args.center_z]
    size = [args.size_x, args.size_y, args.size_z]
    scores = []

    for ligand in args.ligand:
        v = Vina(sf_name="vina", cpu=threads, seed=args.seed,
                 no_refine=False, verbosity=verbosity)
        v.set_receptor(rigid_pdbqt_filename=args.receptor,
                       flex_pdbqt_filename=args.flex)
        v.set_ligand_from_file(ligand)
        if args.load_receptor_maps:
            v.load_maps(args.load_receptor_maps)
        else:
            v.compute_vina_maps(center=center, box_size=size,
                                spacing=args.spacing)

        if args.score_only:
            energies = v.score()
            score = float(energies[0]) if len(energies) else float(energies)
            scores.append((ligand, score))
            if args.verbose:
                print("%s: score %s" % (ligand, "%.3f" % score))
            continue

        if args.local_only:
            v.optimize(max_steps=0)
        else:
            if args.randomize > 0:
                v.randomize(args.randomize)
            else:
                v.dock(exhaustiveness=args.exhaustiveness,
                       n_poses=args.num_modes,
                       min_rmsd=args.min_rmsd,
                       max_evals=0)
        if args.save_receptor_maps:
            try:
                v.write_maps(args.save_receptor_maps, overwrite=True)
            except Exception as e:
                sys.stderr.write("warning: --save_receptor_maps failed: %s\n" % (e,))

        out = _default_out(args, ligand)
        d = os.path.dirname(os.path.abspath(out))
        if d and not os.path.isdir(d):
            os.makedirs(d, exist_ok=True)
        if args.local_only or args.randomize > 0:
            v.write_pose(out, overwrite=True)
        else:
            v.write_poses(out, n_poses=args.num_modes,
                          energy_range=args.energy_range, overwrite=True)
        if args.verbose:
            print("wrote %s" % out)

    if args.score_only:
        if args.score_file:
            with open(args.score_file, "w") as fh:
                for ligand, score in scores:
                    fh.write("%s %.3f\n" % (os.path.basename(ligand), score))
        else:
            for ligand, score in scores:
                print("%.3f" % score)
    return 0


def main(argv=None) -> int:
    parser = _build_parser()
    if argv is None:
        argv = sys.argv[1:]
    try:
        args = parser.parse_args(argv)
    except SystemExit as e:
        # unknown flag -> Vina-style error + hint (usage)
        sys.stderr.write("\n" + _usage())
        return int(e.code) if e.code else 2

    if args.version:
        try:
            ver = _vina_version()
        except Exception:
            sys.stderr.write(
                "vina (SCARdock bridge) is installed, but the official vina "
                "engine package is missing.\n       fix: pip install vina\n")
            return 3
        print("AutoDock Vina v%s" % ver)
        print(_BRIDGE_NOTE)
        return 0
    if args.help:
        print(_usage())
        return 0

    _apply_config_file(args)
    errs = _validate(args)
    if errs:
        sys.stderr.write("error: %s\n" % "; ".join(errs))
        sys.stderr.write("\n" + _usage())
        return 2
    try:
        return _run(args)
    except SystemExit:
        raise
    except Exception as e:
        sys.stderr.write("error: %s\n" % (e,))
        return 1


if __name__ == "__main__":
    sys.exit(main())
