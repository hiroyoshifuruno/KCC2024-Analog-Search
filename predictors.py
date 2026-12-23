"""CPU inference using an external SavedModel and ReBADD-SE weights."""
from math import isfinite
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parent
RA_PATH = ROOT / "models/rebadd/RA_module/models/DNN_chembl_fcfp_counts/model.tf"


def read_sequence(path):
    lines = path.read_text(encoding="utf-8-sig").strip().splitlines()
    if lines and lines[0].startswith(">"):
        lines = lines[1:]
    seq = "".join(line.strip() for line in lines).upper()
    if len(seq) < 4 or not seq.isascii() or not seq.isalpha():
        raise ValueError("Provide one FASTA sequence")
    return seq


def load_dta(path):
    if not (ROOT / "models/rebadd/BA_module/ckpt/rebadd-dta_merged.pt").is_file():
        raise FileNotFoundError("Run python fetch_models.py before using DTA")
    import torch
    from models.rebadd.BA_module import DTA

    sequence = read_sequence(path)
    torch.set_num_threads(1)
    model = DTA(device=torch.device("cpu"), use_cuda=False)

    def predict(smiles):
        score = float(model(sequence, [smiles], batch_size=1).item())
        if not isfinite(score):
            raise ValueError("Invalid DTA score")
        return score

    return predict


def load_ra(path):
    if not (path / "saved_model.pb").is_file():
        raise FileNotFoundError("Run python fetch_models.py or check --ra-path")
    import tensorflow as tf

    # Older SavedModels contain optimizer slots incompatible with Keras 3.
    # Import only the serving graph and restore its variables.
    graph = tf.Graph()
    session = tf.compat.v1.Session(graph=graph)
    with graph.as_default():
        meta = tf.compat.v1.saved_model.loader.load(session, ["serve"], str(path))
    signature = meta.signature_def["serving_default"]
    (input_info,) = signature.inputs.values()
    (output_info,) = signature.outputs.values()
    features = graph.get_tensor_by_name(input_info.name)
    output = graph.get_tensor_by_name(output_info.name)
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=3, fpSize=2048,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
    )

    def predict(smiles):
        counts = generator.GetCountFingerprintAsNumPy(Chem.MolFromSmiles(smiles))
        batch = counts[None, :].astype(features.dtype.as_numpy_dtype)
        score = float(session.run(output, feed_dict={features: batch}).item())
        if not 0 <= score <= 1:
            raise ValueError("Invalid RA probability")
        return score

    return predict


def load_models(use_ra, protein_path, ra_path=None, bar=None):
    dta = ra = None
    if protein_path:
        if bar is not None:
            bar.set_description("Load DTA")
        dta = load_dta(protein_path)
        if bar is not None:
            bar.update()
    if use_ra:
        if bar is not None:
            bar.set_description("Load RA")
        ra = load_ra(ra_path or RA_PATH)
        if bar is not None:
            bar.update()
    return ra, dta
