"""Command line entry point: `te <command>`.

    te doctor                 check GPU, RAPIDS, data location, downloaded studies
    te fetch [name ...]       download pinned inputs; names are sources or projects
                              (default: her2; `te fetch origin` = tissue-of-origin, ~5 GB)
    te her2 build|audit|all   build the one-row-per-tumor HER2 table, then audit it
    te origin audit           tissue of origin: MET500 + TCGA counts -> reports/origin_audit.md
    te origin features        TCGA + MET500 metadata / RNA / DNA tables -> data/processed/origin_*
    te origin liver-genes     liver-gene list for the ablation, TCGA normals only -> configs/
    te origin train           day 7: TCGA-only nested CV -> reports/origin_tcga.md
    te origin fit-final       day 8: fit the frozen recipe on all TCGA -> models/origin/
    te origin write-frozen    day 8: configs/frozen.yaml for the committed code + models
    te origin external        days 9-10: frozen models on MET500 (refuses unless frozen)

Only the stdlib and `accel` are imported at module level: GPU acceleration has to be
switched on before pandas or scikit-learn load.
"""

from __future__ import annotations

import argparse
import os

from tumor_evidence import accel


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="te", description="Is the evidence enough?")
    parser.add_argument(
        "--accel",
        choices=accel.MODES,
        default=os.environ.get("TE_ACCEL", "auto"),
        help="GPU acceleration via RAPIDS (default: $TE_ACCEL or auto)",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("doctor", help="check this machine")
    fetch_p = sub.add_parser("fetch", help="download datasets")
    fetch_p.add_argument(
        "studies", nargs="*", help="source IDs or project names her2/origin (default: her2)"
    )
    fetch_p.add_argument("--force", action="store_true", help="re-download even if present")
    her2_p = sub.add_parser("her2", help="HER2 next-test project")
    her2_p.add_argument("action", choices=["build", "audit", "all", "benchmark"])
    her2_p.add_argument("--cohorts", nargs="*", help="cohort names (default: all)")
    origin_p = sub.add_parser("origin", help="tissue-of-origin project")
    origin_p.add_argument(
        "action",
        choices=["audit", "features", "liver-genes", "train", "fit-final", "write-frozen",
                 "external"],
    )
    args = parser.parse_args(argv)

    status = accel.enable(args.accel)

    if args.command == "doctor":
        from tumor_evidence.doctor import run

        return run(status)
    if args.command == "fetch":
        from tumor_evidence.fetch import fetch

        fetch(args.studies, force=args.force)
        return 0
    if args.command == "her2":
        from tumor_evidence.her2 import audit, build

        if args.action in ("build", "all"):
            build.build(args.cohorts)
        if args.action in ("audit", "all"):
            audit.run()
        if args.action == "benchmark":
            from tumor_evidence.her2 import benchmark

            benchmark.run()
        return 0
    if args.command == "origin":
        import importlib

        module, func = {"audit": ("audit", "run"), "features": ("features", "run"),
                        "liver-genes": ("liver", "run"), "train": ("train", "run"),
                        "fit-final": ("final", "run"), "write-frozen": ("final", "write_frozen"),
                        "external": ("external", "run")}[args.action]
        getattr(importlib.import_module(f"tumor_evidence.origin.{module}"), func)()
        return 0
    parser.error(f"unknown command {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
