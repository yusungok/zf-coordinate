# ZF

A fused multiview coordinate for the twenty standard amino acids.

Three descriptor views are computed for each residue — surface electrostatics from
DFT/SMD electronic structure, molecular geometry through a learned equivariant
embedding, and hydration structure from molecular dynamics — and combined by
similarity network fusion. The coordinate ZF is the first non-trivial eigenvector
of the random-walk Laplacian of the fused similarity network.

ZF orders the residues significantly on two water-mediated observables, and more
strongly than any hydrophobicity scale tested. Its ordering is also strongly
associated with molecular size, and at n = 19 the size-controlled association is
not distinguishable from zero.

## Install

```
git clone https://github.com/yusungok/zf-coordinate
cd zf-coordinate
pip install -e ".[full,dev]"
```

`full` adds PyTorch (the geometric encoder) and RDKit (shape descriptors). The
coordinate itself needs neither: `pip install -e .` is enough to derive ZF from
the shipped descriptor tables. A conda path is available instead:

```
conda env create -f environment.yml
conda activate zf
```

`requirements.lock.txt` pins the fully resolved dependency set used to produce the
shipped results (CPython 3.12.0, win-64).

## Reproduce

```
zf coordinate                  # ZF from the shipped descriptors and encoder embeddings
zf observables                 # correlations with both observables, and the size controls
zf surface                     # patch descriptors from the shipped surface points
zf view-a                      # the full 27-column View A table
zf robustness --mode quick     # leave-one-out stability
pytest                         # the reproduction test suite
python examples/ala_worked_example/run.py
```

Results are written to `results/`. Every command reads only from `data/`. The
package plots nothing; every command writes numeric results only.

Approximate runtimes on one CPU core: `coordinate` 2 s, `surface` 25 s,
`observables` 40 s, `pytest` 30 s, `robustness --mode quick` 20 min,
`robustness --mode full` 80 min, `zf view-b` 70 s per seed.

## Reported results

| | n | Spearman rho | 95% CI | permutation p |
|---|---|---|---|---|
| Ice recrystallization inhibition, mean grain size | 18 | +0.608 | [+0.212, +0.838] | 0.0075 |
| CaCO3 nucleation time | 19 | +0.510 | [+0.020, +0.834] | 0.0307 |

Against established scales, on the same residues:

| | ZF | Kyte–Doolittle | Wimley–White | Hopp–Woods | Eisenberg | Volume | SASA |
|---|---|---|---|---|---|---|---|
| ice recrystallization | +0.608 | −0.254 | +0.395 | +0.437 | −0.451 | −0.672 | −0.653 |
| CaCO3 nucleation | +0.510 | −0.196 | +0.343 | +0.381 | −0.227 | −0.417 | −0.288 |

ZF exceeds every hydrophobicity scale on both observables. On ice
recrystallization it does not exceed plain volume or accessible surface area; on
CaCO3 nucleation it is the strongest single predictor in the table.

The coordinate loads strongly on molecular size (rho = −0.891 against accessible
surface area). Controlling for surface area, the ice recrystallization correlation
falls from +0.608 to +0.064 and the CaCO3 correlation from +0.510 to +0.386;
neither retains an interval excluding zero at this sample size. The size-controlled
question is underpowered at n = 19 rather than answered.

The latent dimension is not resolved. No relative eigengap of the fused Laplacian
reaches 0.10 (the leading gaps are 0.058 and 0.055), so the one-dimensional
treatment is a default rather than a determination.

Stability, with every replicate refitting the whole chain including the encoder:
leave-one-out median rho 0.928 (minimum 0.785); 15-of-19 subsampling median 0.889
with a minimum of 0.011; encoder seed sweep median 0.937, with 2 of 20 seeds
collapsing to a degenerate embedding.

## Reproducibility of the coordinate

The primary path is deterministic: `zf coordinate` reads the shipped encoder
embeddings and descriptor tables and performs linear algebra only. It reproduces
`data/coordinate/zf_coordinate.csv` to machine precision on any platform.

Retraining the encoder (`zf view-b`) is not deterministic across platforms. PyTorch
does not guarantee bit-identical results between operating systems or hardware, and
the objective is data-starved at 19 molecules. Retraining reproduces the ordering
within rank-correlation tolerance rather than exactly, and `tests/test_view_b.py`
tests it that way. No byte-level equality is claimed for any retrained quantity.

## What needs external software

| step | requires | shipped instead |
|---|---|---|
| density and ESP cubes | Gaussian | sampled surface points for all 19 residues; full cubes for alanine |
| MD trajectories | GROMACS | the View C descriptor table |

Everything downstream of the shipped surface points, geometries, charges, and
descriptor tables runs with no external code. For alanine the cube-to-descriptor
path can also be checked without Gaussian: the example reproduces the shipped
descriptors from the cubes to machine precision.

## Data not included

| | size | how to obtain |
|---|---|---|
| density and ESP cubes, 19 remaining residues | 205 MB | regenerate with Gaussian per `docs/methods.md` |
| MD trajectories, 20 systems | 36 GB | regenerate with GROMACS per `docs/methods.md` |

`data/MANIFEST.sha256.json` records a hash and size for every shipped data file;
`pytest tests/test_data_integrity.py` checks a checkout against it.

## Scope

The study covers 19 residues. Histidine is excluded, because its protonation state
at physiological pH is ambiguous and a single structure would not represent it.
The cysteine thiolate (Cym) is provided in `data/descriptors/surface_patch_cym_sidecar.csv`
as a sensitivity bound on the minority protonation species; it is never merged into
the 19 and enters no reported result.

## Layout

```
ZF/          the package
data/        descriptors, observables, surface points, geometries, encoder weights
examples/    the alanine cube-to-descriptor example
docs/        data dictionary, installation and reproduction, methods
tests/       reproduction and integrity tests
tools/       manifest generation
```

## Citing

See `CITATION.cff`. The Zenodo DOI is added on deposit.

## License

MIT. See `LICENSE`.
