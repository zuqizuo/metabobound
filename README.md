# MetaboBound 0.2.0

**Annotation-robust (partial-identification) pathway inference for untargeted LC–MS metabolomics.**

MetaboBound takes measured features, a fixed set of chemical candidates per feature, and a
pathway family, and reports which pathway associations survive **every** annotation compatible
with the candidate set. It computes attainable statistic lower/upper bounds, conservative
*coherent* randomization p-value envelopes (provably tighter than separate-statistic envelopes),
endpoint witness assignments, and identification-value priorities.

This repository contains the software, tests, the scripts that reproduce the simulation and
real-data analyses, the required input data, and the resulting summary tables. Complete result
tables are archived with the release (see *Data and outputs*).

## Install

```bash
python -m pip install .            # or: pip install -e .
python -m unittest discover -s tests -v
metabobound --help
```

Requires Python ≥3.10, NumPy, SciPy, pandas (and matplotlib for figure scripts).
The exact tested versions are in `requirements-tested.txt` and `pyproject.toml`.

## Use it in Python

```python
from metabobound import IonAssignmentModel, pathway_test

model = IonAssignmentModel(
    {"g1": ["C00025", "C00217"], "g2": ["C00064"]},
    normalize_multiplicity=True,
)
rows, witnesses = pathway_test(
    model, X, labels, pathways,
    permutations=4999, seed=42,
)   # rows: bounds, coherent p-envelopes, Holm; witnesses: endpoint assignments
```

`X` columns must follow `model.groups`. Use `AssignmentModel` for deconvoluted neutral-compound
groups (at most one feature per metabolite) and `IonAssignmentModel` for raw ions (multiple
features may share a metabolite). `model.pin(group, metabolite)` adds a confirmed identity.

## Command line

```bash
metabobound \
  --matrix data/standards_pos/matrix.csv \
  --metadata data/standards_pos/metadata.csv \
  --candidates data/standards_pos/candidates.csv \
  --pathways data/standards_pos/pathways.csv \
  --ion-model --normalize-multiplicity --strata sex \
  --permutations 4999 --out results/my_analysis
```

Outputs: `pathways.csv` (bounds, coherent/separate p-values, Holm), `witnesses.json`,
`identification_priorities.json`, `provenance.json`.

## Reproduce the analyses

```bash
# simulations: main calibration/power, ambiguity + selection-bias extension, stress test
python scripts/benchmark.py            --out results/simulation
python scripts/benchmark_extension.py  --out results/simulation_extension
python scripts/benchmark_stress.py     --out results/simulation_stress
python scripts/directional_check.py    --reps 100 --effect 1.2

# figures (read results/*/summary.json)
python scripts/make_extension_figure.py
python scripts/make_stress_figure.py

# real-data pipelines and comparators (BAUM, metapone, mummichog)
python benchmark/prepare.py
python benchmark/run_real.py            # see benchmark/README.md for exact arguments
python benchmark/run_mummichog.py
Rscript benchmark/run_panel_baselines.R
```

`benchmark/README.md` documents the full end-to-end pipeline.

## Repository layout

```
metabobound/     installable package (core bounds/envelopes, CLI)
tests/           unit and property tests
scripts/         simulation, directional, figure, and checksum scripts
benchmark/       real-data and comparator reproduction drivers (+ README)
data/            frozen inputs used by the analyses (see data/README_DATA.md)
results/         summary tables and simulation summaries (complete outputs in the release archive)
```

## Data and outputs

Public studies: Metabolomics Workbench **ST001849** and **ST001637**, MetaboLights **MTBLS59**.
The mammalian analyses used the processed matrices distributed by the BAUM authors; the apple
analyses used the processed matrices distributed with the BioMark R package. See
`data/README_DATA.md` for provenance and for inputs not redistributed here. Complete result
tables (including full-table BAUM outputs and sampling diagnostics) accompany the archived
release. SHA256 checksums: `MANIFEST.sha256` / `MANIFEST.csv`
(regenerate with `python scripts/make_manifest.py --include-data`).

## License and citation

Code is **BSD-3-Clause** (`LICENSE`). Third-party data/software retain their original terms.
If you use MetaboBound, cite the archived release — see `CITATION.cff`.

- Repository: https://github.com/zuqizuo/metabobound
- Archived DOI: https://doi.org/10.5281/zenodo.24978855

Contact: Zuqi Zuo — zzq234@mail.ustc.edu.cn — ORCID 0009-0001-8260-0805
