# Installation and reproduction

## Requirements

CPython 3.11 or 3.12. No GPU. No external quantum chemistry or molecular dynamics
software is needed for anything documented here.

The shipped results were produced on CPython 3.12.0, win-64, with the versions
pinned in `requirements.lock.txt`.

## Install

From a clean checkout:

```
pip install -e ".[full,dev]"
```

To reproduce the pinned set exactly rather than resolving afresh:

```
pip install -r requirements.lock.txt
pip install -e . --no-deps
```

Conda instead of pip:

```
conda env create -f environment.yml
conda activate zf
```

### Optional dependency groups

| group | adds | needed for |
|---|---|---|
| *(none)* | numpy, scipy, pandas, scikit-learn | `zf coordinate`, `zf observables`, `zf surface` |
| `encoder` | torch | `zf view-b`, `zf robustness`, the encoder tests |
| `geometry` | rdkit | `zf view-a` (shape descriptors need bond perception) |
| `full` | both | everything |
| `dev` | pytest | the test suite |

The coordinate and the observable analysis do not require torch or rdkit; they read
the shipped encoder embeddings and descriptor tables.

## Reproducing the reported results

Each command reads only from `data/` and writes to `results/`.

```
zf coordinate
```

Derives ZF and writes `results/zf_coordinate.csv` and `results/spectrum.json`.
This reproduces `data/coordinate/zf_coordinate.csv` to machine precision. About 2
seconds.

```
zf observables
```

Writes `results/observables.json`: both zero-order correlations with bootstrap
intervals and permutation p-values, the size-controlled partial correlations, the
coordinate's own loading on size, and the comparator scales. About 40 seconds at
the default 10000 resamples.

```
zf surface
```

Regenerates the patch descriptors from the shipped surface points, including
monopole removal for the four charged residues. Reproduces
`data/descriptors/surface_patch.csv` to within 1e-4, the rounding of the shipped
point coordinates. About 25 seconds.

```
zf view-a
```

Rebuilds the full 27-column View A table from the surface points and geometries.
Requires rdkit. About 30 seconds.

```
zf robustness --mode quick
```

Leave-one-out stability: 19 replicates, each refitting the whole chain including
the encoder retrain. Requires torch. About 20 minutes.

```
zf robustness --mode full
```

Adds 50 replicates at 15 of 19 residues. About 80 minutes. This arm produces the
reported subsample statistics, including the worst replicate. The package plots
nothing; this and every other command write numeric results only.

```
zf view-b --seed 1000
```

Retrains the encoder and writes embeddings and the per-epoch loss. About 70
seconds per seed. See the determinism note below.

## The worked example

```
python examples/ala_worked_example/run.py
```

Extracts the isodensity surface from the alanine density and potential cubes,
compares it point by point to `data/surface/Ala.csv.gz`, computes the patch and
potential statistics from it, and compares those to the shipped descriptor tables.
The patch descriptors agree to machine precision.

Alanine is the only residue whose cubes are in the package. Running the same path
for the other eighteen requires the full cube set; see the README.

## Tests

```
pytest
```

Runs 83 tests in about 30 seconds. They cover: the coordinate against the shipped
coordinate; the patch descriptors and potential statistics for all 19 residues
against the shipped tables; the cube-to-descriptor path on alanine; the reported
correlations and comparator ranking; algebraic properties of the fusion; the
encoder checkpoint against the shipped embeddings; and a file-hash integrity check
of `data/`.

The reported stability values are not among them. `pytest -m slow` checks that the
stability code path runs and returns a finite coordinate, but the leave-one-out,
subsample, and seed-sweep values themselves need 19 full refits; they are produced
on demand by `zf robustness` and are not guarded against regression.

```
pytest -m slow
```

Adds two tests, about 70 seconds: the encoder retrain, and a shape-and-finiteness
check on the stability code path. Both retrain the encoder, so neither is
deterministic across platforms and neither is quick enough for the default run.

## Determinism

`zf coordinate` and `zf observables` read the shipped encoder embeddings and then
perform linear algebra and rank statistics only. They are deterministic and
reproduce the shipped values on any platform.

`zf view-b` retrains the encoder. PyTorch does not guarantee bit-identical results
across operating systems, hardware, or BLAS backends, and the contrastive objective
is data-starved at 19 molecules. A retrain therefore reproduces the ordering within
rank-correlation tolerance, not exactly. `tests/test_view_b.py` asserts a rank
correlation of at least 0.75 against the shipped ordering, and no test asserts byte
equality for any retrained quantity.

The encoder is also sensitive to its seed independently of platform. Across 20
seeds the pairwise rank correlation of the resulting coordinate has median 0.937,
and 2 of the 20 collapse to a degenerate embedding in which no dimension varies
across molecules. `ZF.view_b.train` raises `CollapsedEmbedding` in that case rather
than returning an unusable array.

## Continuous integration

The workflow in `.github/workflows/ci.yml` installs the package on Ubuntu and
Windows for Python 3.11 and 3.12, checks that the checkout has LF line endings, and
runs the default test suite. It is a build-and-smoke check: it does not run the
robustness suite or the encoder retrain, and does not reproduce the reported
results. Use the commands above for that.

## Regenerating the upstream data

`docs/methods.md` describes how the cubes and trajectories were produced, with the
parameters needed to regenerate them. Those steps require Gaussian and GROMACS
respectively and are outside what this package can run.
