import csv
import random
from itertools import product

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import GetScaffoldForMol
from rdkit.ML.Cluster import Butina

from reporting import progress, save_table


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        return [{k.strip().lower(): v.strip() for k, v in row.items() if k and v}
                for row in reader]


def parse(text):
    mol = Chem.MolFromSmiles(text)
    if not mol or not mol.GetNumAtoms() or "." in text:
        raise ValueError("Expected one valid molecule")
    return mol


def mark(mol, start=1):
    labels = [a for a in mol.GetAtoms() if not a.GetAtomicNum()]
    for i, atom in enumerate(labels, start):
        if atom.GetDegree() != 1 or atom.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
            raise ValueError("Expected terminal single-bond attachment")
        atom.SetAtomMapNum(i)
        atom.SetIsotope(0)
    return len(labels)


def split_ligand(text):
    mol = parse(text)
    if mark(mol):
        raise ValueError("SMILES input already contains wildcards")
    scaffold = GetScaffoldForMol(mol)
    if not scaffold.GetNumAtoms():
        raise ValueError("No ring scaffold")
    inside = set(mol.GetSubstructMatch(scaffold))
    cuts = [b for b in mol.GetBonds()
            if (b.GetBeginAtomIdx() in inside) != (b.GetEndAtomIdx() in inside)]
    if not cuts or any(b.GetBondType() != Chem.BondType.SINGLE for b in cuts):
        raise ValueError("No suitable single-bond cuts")
    parts = Chem.FragmentOnBonds(mol, [b.GetIdx() for b in cuts],
                                 dummyLabels=[(0, 0)] * len(cuts))
    groups = []
    fragments = Chem.GetMolFrags(parts, asMols=True, fragsMolAtomMapping=groups)
    core, branches = None, []
    for fragment, indices in zip(fragments, groups):
        if inside.intersection(indices):
            core = Chem.MolToSmiles(fragment)
        else:
            branches.append(Chem.MolToSmiles(fragment))
    return core, branches


def load_inputs(args, reject):
    cores, pool = {}, set()
    sources = [(args.input, True)]
    if args.library:
        sources.append((args.library, False))
    for path, target in sources:
        data = rows(path)
        for i, row in enumerate(progress(data, "1/3 " + path.name), 2):
            original = row.get("smiles") or row.get("smi", "")
            try:
                if target and row.get("side_chain"):
                    core, pieces = row["side_chain"], []
                else:
                    core, pieces = split_ligand(original)
                if not args.branches and (not target or not args.library):
                    pool.update(pieces)
                if target:
                    if not 1 <= mark(parse(core)) <= 2:
                        raise ValueError("Core must have 1 or 2 sites")
                    cores[original, core] = None
            except (ValueError, RuntimeError) as error:
                reject([f"{path.name}:{i}", str(error)])
    if args.branches:
        for row in rows(args.branches):
            text = row.get("branch") or row.get("after_clu_branch", "")
            mol = parse(text if "*" in text else "*" + text)
            if mark(mol) != 1:
                raise ValueError("Each branch needs one attachment")
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
            pool.add(Chem.MolToSmiles(mol))
    if not cores or not pool:
        raise ValueError("Missing cores or branches. Check CSV headers and rejected.csv.")
    return list(cores), sorted(pool)


def select_branches(pool, args):
    if args.branches:
        chosen = pool
        print("2/3 Using supplied representatives")
    else:
        generator = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
        fps = [generator.GetFingerprint(parse(s)) for s in progress(pool, "2/3 Fingerprints")]
        distances = []
        for i in progress(range(1, len(fps)), "2/3 Tanimoto distances"):
            distances.extend(DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i], returnDistance=True))
        clusters = Butina.ClusterData(distances, len(fps), args.cutoff, isDistData=True)
        rng = random.Random(args.seed)
        chosen = [pool[rng.choice(group)] for group in clusters]
    chosen = sorted(chosen)
    with (args.output / "branches.csv").open("w", newline="", encoding="utf8") as handle:
        write = save_table(handle, ["branch"])
        for text in chosen:
            write([text])
    return chosen


def assemble(core, pieces):
    merged = Chem.Mol(core)
    for site, piece in enumerate(pieces, 1):
        branch = Chem.Mol(piece)
        mark(branch, site)
        merged = Chem.CombineMols(merged, branch)
    mol = Chem.molzip(merged)
    Chem.SanitizeMol(mol)
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise ValueError("Unmatched site")
    return mol


def enumerate_analogs(cores, branches, reject):
    library = [parse(s) for s in branches]
    for original, text in cores:
        core = parse(text)
        sites = mark(core)
        seen = set()
        for pieces in product(library, repeat=sites):
            try:
                mol = assemble(core, pieces)
                smiles = Chem.MolToSmiles(mol)
            except (ValueError, RuntimeError) as error:
                reject([text, str(error)])
                yield None
                continue
            if smiles in seen:
                yield "duplicate"
                continue
            seen.add(smiles)
            yield original, text, smiles, mol
