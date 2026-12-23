"""Run from the repository root with python main.py."""
import argparse
import json
from pathlib import Path

from chemistry import load_inputs, select_branches, enumerate_analogs
from screening import screen
from predictors import load_models
from fetch_models import REV
from reporting import save_table, progress


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("examples/ligands.csv"))
    parser.add_argument("--library", type=Path, help="Separate SMILES source for branches")
    parser.add_argument("--branches", type=Path, help="Use preselected branches without clustering")
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--cutoff", type=float, default=0.85, help="Butina distance threshold")
    parser.add_argument("--limit", type=int, help="Maximum attempted combinations")
    parser.add_argument("--ra", action="store_true", help="Require local RA model")
    parser.add_argument("--protein", type=Path, help="Single FASTA for local ReBADD-DTA")
    parser.add_argument("--ra-path", type=Path, help="Local RA SavedModel directory")
    args = parser.parse_args()
    if args.ra_path:
        args.ra = True
    if not 0 <= args.cutoff <= 1 or (args.limit is not None and args.limit < 1):
        parser.error("Use a cutoff in [0,1] and a positive limit.")
    if args.library and args.branches:
        parser.error("Choose --library or --branches.")
    for source in (args.input, args.library, args.branches, args.protein):
        if source and source.resolve() in {(args.output / name).resolve()
                                          for name in ("candidates.csv", "branches.csv", "rejected.csv", "run.json")}:
            parser.error("Choose a different --output to preserve your input files.")
    return args


def main():
    args = parse_args()
    print("Filters: QED > 0.5, SA < 4" + (", RA > 0.9" if args.ra else " | RA off") + (" | DTA on" if args.protein else " | DTA off"))
    with progress(None, "Load models", total=int(args.ra) + int(bool(args.protein)),
                  disable=not (args.ra or args.protein)) as bar:
        models = load_models(args.ra, args.protein, args.ra_path, bar)
    if args.protein:
        print(f"ReBADD-SE DTA {REV}")
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "rejected.csv").open("w", newline="", encoding="utf8") as log:
        reject = save_table(log, ["source", "reason"])
        cores, pool = load_inputs(args, reject)
        branches = select_branches(pool, args)
        total = sum(len(branches) ** core.count("*") for _, core in cores)
        attempts = min(total, args.limit or total)
        print(f"{len(cores):,} cores | {len(branches):,} branches | {attempts:,}/{total:,} attempts")
        candidates = enumerate_analogs(cores, branches, reject)
        stats = screen(candidates, attempts, models, args.output)
    summary = dict(seed=args.seed, cutoff=args.cutoff, supplied_branches=bool(args.branches),
                   cores=len(cores), branches=len(branches), combinations=total,
                   ra=("custom" if args.ra_path else REV) if args.ra else None,
                   dta=REV if args.protein else None, **stats)
    (args.output / "run.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
    print(" | ".join(f"{k}: {v:,}" for k, v in stats.items()))
    print(f"Results saved to {args.output.resolve()}")


if __name__ == "__main__":
    main()

