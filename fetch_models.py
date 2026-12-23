"""Prepare inference files from the pinned upstream release."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from tqdm import tqdm

ROOT = Path(__file__).resolve().parent
REV = "6434afc4cd3fd7b02bd5743f0950116deed942ac"
URL = f"https://raw.githubusercontent.com/mathcom/ReBADD-SE/{REV}/"


def prepare(source=None):
    manifest = json.loads((ROOT / "assets.json").read_text())
    for name, expected in tqdm(manifest.items(), desc="Model files"):
        path = ROOT / "models" / name
        if source:
            data = (source / name).read_bytes()
        else:
            with urlopen(URL + name, timeout=90) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected contents for {name}")
        if name.endswith("interface.py"):
            # The upstream evaluation imports are unused during prediction.
            text = data.decode().replace("import pandas as pd", "")
            text = text.replace("from utils import get_regression_result", "")
            text = text.replace("from module.", "from .module.")
            text = text.replace("torch.load(filepath)", 'torch.load(filepath, map_location="cpu", weights_only=True)')
            data = text.encode()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)


if __name__ == "__main__":
    prepare()
