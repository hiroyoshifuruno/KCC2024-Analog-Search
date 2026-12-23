"""Check real inference without screening thresholds."""
import argparse
from pathlib import Path
from math import isclose

from predictors import load_models


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protein", type=Path, required=True)
    parser.add_argument("--ra-path", type=Path)
    args = parser.parse_args()
    ra, dta = load_models(True, args.protein, args.ra_path)
    values = []
    for smiles in ["CCOc1ccc(C(N)=O)cc1", "CC(=O)Oc1ccccc1C(=O)O", "COc1ccccc1"]:
        first = ra(smiles), dta(smiles)
        second = ra(smiles), dta(smiles)
        if not all(isclose(a, b, abs_tol=1e-5) for a, b in zip(first, second)):
            raise RuntimeError("Inconsistent repeat predictions")
        values.append(first)
        print(f"{smiles}  RA={first[0]:.6f}  DTA={first[1]:.6f}")
    if any(max(col) - min(col) < 1e-7 for col in zip(*values)):
        raise RuntimeError("Constant predictions across the test panel")


if __name__ == "__main__":
    main()
