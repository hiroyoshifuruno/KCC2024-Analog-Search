# Core–Branch Analog Search

KCC 2024 · 단백질 표적 화합물의 효율적인 부분 재조합을 통한 아날로그 탐색 연구

A modular adaptation of the research notebooks. Tested with Python 3.12. Run from this folder in a fresh environment.

## Quick start

```sh
python -m pip install -r requirements.txt
python main.py
python -m unittest
python main.py --help
```

The included five-row example produces 16 attempts and 10 saved rows under the pinned dependencies. No model download is required.

## Workflows

```sh
python main.py --input dataset.csv --limit 100 --output preview
python main.py --input targets.csv --library library.csv --seed 42 --output run1
python main.py --input targets.csv --branches run1/branches.csv --output run2
python main.py --input KCC_2024_key.csv --branches "after_clu(98)_branch.csv" --output legacy
```

- UTF-8 CSV headers are case insensitive. Use smiles or smi. A side_chain column can provide a core with one or two terminal * atoms. Supply separate branches or a library for pre-cut cores.
- The default branch pool includes all usable fragments from input ligands, including those with more than two sites. Use --library for an independent source. Branch CSV headers are branch or after_clu_branch. Prefer a single explicit * attachment. Bare legacy branches attach at the first atom.
- main.py calls chemistry.py for Murcko splitting, Butina selection and lazy Cartesian enumeration. Morgan radius 3, 2048 bits, Tanimoto distance cutoff 0.85. One random member per cluster is sampled with a fixed seed. Pairwise clustering requires quadratic memory. --limit caps attempts only.
- RDKit molzip joins single bonds using mapped attachment points. Fingerprints retain the dummy atom. These choices and seeded sampling can change the original notebook results. Deduplication is per original/core pair. Original molecules can reappear.
- screening.py computes QED > 0.5 and SA < 4, then optional RA > 0.9 and affinity. reporting.py manages CSV headers and tqdm. The output folder is reused and its run.json and three CSV files are replaced each run. Use a fresh --output to keep older runs.
- branches.csv stores representatives. candidates.csv contains filtered rows with blank ra and ba when disabled. rejected.csv records skipped inputs and assembly errors. Progress totals refer to combinations, not input rows.

## Model-backed screening

Use Python 3.12 in a virtual environment. Put a single target sequence in target.fa and ligand SMILES in ligands.csv. Keep research inputs outside the Git repository.

```sh
python -m pip install -r requirements-models.txt
python fetch_models.py
python verify_models.py --protein ../target.fa
python main.py --input ../ligands.csv --protein ../target.fa --ra --output results
```

The download step runs once. It retrieves 12 files from [ReBADD-SE](https://github.com/mathcom/ReBADD-SE/tree/6434afc4cd3fd7b02bd5743f0950116deed942ac) and verifies each SHA-256 before writing it under models/. Only the downloaded DTA interface is adapted locally. It uses relative imports and CPU weight loading and omits evaluation-only imports. Run the download again to restore those files. Use trusted model files only.

Use --ra-path with a local TensorFlow SavedModel directory to override the downloaded RA model. This implies --ra. The loader restores the serving graph without training optimizer slots. The original feature count representation is retained. TensorFlow 2.18 may log a compatibility warning.

The ba column holds raw ReBADD-DTA predictions for rows that passed all selected filters. No measured affinity, percentage improvement or docking result is inferred. Use run.json to check active models, cutoff, seed and counts. Provide a fresh output folder per run.

## Verification

The CPU test used 270 input rows and a single 400-residue target. With seed 42, 51 eligible original/core pairs and six branches produced 1,776 attempts. Within-pair deduplication removed 555. Fourteen rows passed QED and SA, two passed RA and received DTA scores. The public and locally archived RA models produced identical output CSVs with the same public DTA model. Three control molecules also passed repeat-inference checks. This verifies the software path. The test data, original study population and exact historical checkpoint are distinct issues. The archived DTA checkpoint was empty, so this is not a replication of the KCC results.

## Attribution

- Research basis: KCC 2024 paper named above and the original lab notebooks. The historical scoring script credits Chihyun Park. No private scoring code, research CSV or model is bundled.
- Jonghwan Choi et al., ReBADD-SE, Computers in Biology and Medicine 157 (2023), 106721. The upstream MIT notice is retained in models/LICENSE at download. The authors describe the public DTA checkpoint as an improved version.
- [RAscore](https://github.com/reymond-group/RAscore) for retrosynthetic accessibility and [RDKit](https://github.com/rdkit/rdkit/tree/master/Contrib/SA_Score) for synthetic accessibility. Review upstream terms before redistributing external assets.
