from itertools import islice
from math import isfinite

from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors
from rdkit.Contrib.SA_Score.sascorer import calculateScore

from reporting import progress, save_table


def passes(qed, sa, ra):
    return qed > 0.5 and sa < 4 and (ra is None or ra > 0.9)


def score_candidate(item, ra_model, affinity):
    original, core, smiles, mol = item
    qed, sa = QED.qed(mol), calculateScore(mol)
    if not passes(qed, sa, None):
        return None
    ra = float(ra_model(smiles)) if ra_model else None
    if not passes(qed, sa, ra):
        return None
    ba = affinity(smiles) if affinity else None
    if ba is not None and not isfinite(ba):
        raise ValueError("Non-finite affinity")
    return [original, core, smiles, qed, sa, ra, ba, Descriptors.MolWt(mol),
            Crippen.MolLogP(mol), rdMolDescriptors.CalcTPSA(mol)]


def screen(candidates, attempts, models, output):
    ra_model, affinity = models
    counts = dict(attempted=0, invalid=0, duplicate=0, filtered=0, saved=0)
    with (output / "candidates.csv").open("w", newline="", encoding="utf8") as handle:
        write = save_table(handle, ["original_smiles", "core", "smiles", "qed", "sa",
                                    "ra", "ba", "mw", "clogp", "tpsa"])
        with progress(islice(candidates, attempts), "3/3 Assemble & screen", total=attempts) as bar:
            for item in bar:
                counts["attempted"] += 1
                if item is None:
                    counts["invalid"] += 1
                elif item == "duplicate":
                    counts["duplicate"] += 1
                else:
                    row = score_candidate(item, ra_model, affinity)
                    if row is None:
                        counts["filtered"] += 1
                    else:
                        write(row)
                        counts["saved"] += 1
                bar.set_postfix(saved=counts["saved"], duplicate=counts["duplicate"], refresh=False)
    return counts
