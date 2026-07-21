# Methods

The computational chain behind the shipped data, in the order it runs. Steps
requiring Gaussian or GROMACS are marked; the package does not run them, and the
data they produce is shipped instead.

## 1. Geometries and electronic structure (Gaussian)

Each residue is treated as the free amino acid in its physiological form: the
zwitterion for the fifteen neutral residues, with the side chain charged for Asp,
Glu, Lys, and Arg.

Geometries were optimized at wB97X-D/6-311++G(d,p) with the SMD continuum solvent
for water, followed by a frequency calculation to confirm a minimum. A single-point
calculation at aug-cc-pVTZ on the optimized geometry, in the same continuum,
produced the electron density and the electrostatic potential. Both were written as
cube files on a shared grid with a 0.166667 Bohr step.

Under SMD the potential in the cube is that of the solute density polarized by the
reaction field, not the reaction-field potential itself.

Population analysis on the same wavefunction produced the CM5, Hirshfeld,
Merz-Kollman, and ChelpG charges in `data/charges/`; Gasteiger charges come from
RDKit topology. No reported descriptor uses them.

Software: Gaussian 16 Rev A.03.

## 2. Surface sampling and View A

The molecular surface is the rho = 0.001 a.u. isodensity contour. Crossings are
located by linear interpolation between adjacent grid points along each axis, and
the potential is interpolated to the same locations. Points within 1.3 times the
covalent radius of any nucleus are discarded, which removes crossings inside the
atomic cores.

For the four charged residues the net-charge monopole is subtracted in atomic units
before any statistic is taken:

    V_reduced(r) = V(r) - q / |r - r0|

with r0 the centre of nuclear charge, sum(Z_i r_i) / sum(Z_i), taken from the cube's
atom block. Without this the surface potential of an ion is dominated by its net
charge and carries almost no shape information. The choice of origin is numerically
immaterial: the alternatives tested agree at rank correlation 0.98 or better. For
the fifteen neutral residues the transform is the identity.

Two descriptor families are computed on the resulting points.

The statistical family follows Politzer and co-workers: extremes, means over the
positive and negative regions, the two regional variances and their sum, the
balance parameter nu, and the mean absolute deviation Pi. These are reported in
kcal/mol.

The patch family segments the surface. Points are split by the sign of the
potential, and each sign is clustered by DBSCAN over the four-dimensional vector
(x/1.5, y/1.5, z/1.5, V) with eps = 1.0 and min_samples = 20, in Angstrom and atomic
units; a sign with fewer than 50 points is not clustered. Patch size is the number
of member points. The descriptors are the patch counts, the Gini coefficient of
patch sizes, the 5-95 percentile contrast, the standard deviation, the bipolarity,
and a weighted heterogeneity index.

The isovalue dependence of the patch family is tabulated in
`data/descriptors/surface_patch_isovalue_sensitivity.csv` at 0.0005, 0.001, and
0.002.

Shape descriptors (asphericity, eccentricity, the two normalized principal moment
ratios, spherocity) are computed by RDKit from the optimized geometry. All five are
ratios and therefore size-intensive.

Accessible surface sampling uses Shrake–Rupley with a 1.4 Angstrom probe and 512
Fibonacci points per atom. The reported quantities are counts of surviving points
split by the polarity of the owning atom, not areas.

View A is these 27 columns.

## 3. Molecular dynamics and View C (GROMACS)

One residue per system, solvated in a 6 nm cubic box of TIP3P water under CHARMM36
(jul2022), roughly 21000 atoms. Energy minimization, then NVT and NPT equilibration,
then 40 ns of production: 2 fs steps, Nose-Hoover thermostat at 298 K with tau 1.0
ps, Parrinello-Rahman barostat at 1 bar with tau 5.0 ps, PME electrostatics with a
1.0 nm real-space cutoff, 1.0 nm van der Waals cutoff with a long-range dispersion term,
LINCS on hydrogen-containing bonds. Frames every 2 ps.

The trajectory is reduced to twelve descriptors: the mean and frame-to-frame
standard deviation of the radius of gyration, accessible surface area, water count
within the analysis cutoff, and hydrogen bond count; the polar surface fraction; and
three features of the solute-water radial distribution function.

The radial distribution function uses the proximal convention. Each water is
assigned to its nearest solute heavy atom and its distance measured to that atom,
rather than pooling all solute-heavy-atom pairs. Pooling mixes near and far atoms of
the same solute, which broadens the first peak and shifts it outward for larger
residues by construction.

Uncertainties on trajectory means account for autocorrelation by block averaging.

Software: GROMACS. One replicate per residue.

## 4. Geometric embedding and View B

Each optimized geometry becomes a graph: nodes carry atomic number and centred
coordinates, edges connect every atom pair within 5.5 Angstrom. Edge counts run 90
to 576 per molecule, 9 to 21.5 per atom.

The encoder is an E(n)-equivariant network, five message-passing layers of width
128, mean pooling, and a projection head to 256 dimensions with L2 normalization.
Messages depend on interatomic distance only, so node features are invariant and
coordinate updates equivariant.

Training is self-supervised. Two augmented copies of each molecule — random
rotation, coordinate noise at sigma 0.02 Angstrom, 10 percent edge dropout — are
encoded and matched by a normalized temperature-scaled cross-entropy loss at
temperature 0.2, with a variance term penalizing embedding dimensions whose spread
across the batch falls below one. 100 epochs, Adam at learning rate 1e-3, weight
decay 1e-4, gradient clipping at 1.0.

With 19 molecules this objective is data-starved and the outcome depends on
initialization. Across 20 seeds the pairwise rank correlation of the resulting
coordinate has median 0.937 and fifth percentile 0.852, and 2 of the 20 collapse
entirely, every embedding dimension falling below the variance floor. Collapsed runs
are counted and excluded rather than replaced.

The geometry source was compared against MMFF-optimized geometries at matched seeds.
The paired rank correlation has median 0.918, which is not smaller than the
seed-to-seed spread of 0.937; the two effects are comparable in magnitude. The
DFT geometry is used.

Production View B is seed 1000 on the DFT geometries.

## 5. Fusion and the coordinate

Views enter as four blocks: A, B, and the two halves of C. Each block is winsorized
at the 1st and 99th percentiles, stripped of near-constant columns, mean-imputed,
and scaled — View A standardized, View B whitened by PCA retaining 95 percent of
variance then standardized, both View C halves robust-scaled on the interquartile
range.

Pairwise affinity is cosine similarity clipped at zero. Fusion follows Wang and
co-workers: each view carries a full status matrix P, normalized so that
off-diagonal entries are W(i,j) / (2 sum_{k != i} W(i,k)) and the diagonal is 1/2,
and a sparse local kernel S restricted to the 7 nearest neighbours and built once.
The diffusion is

    P_v^(t+1) = S_v ((1 / (m - 1)) sum_{u != v} P_u^(t)) S_v^T

iterated until the Frobenius change of the weighted consensus falls below 1e-6,
which happens at iteration 7. View weights are 1.0, 1.0, 0.85, 0.65 for A, B, Cmean,
Cstd.

The coordinate is the first non-trivial eigenvector of the random-walk Laplacian of
the fused network. Its sign is arbitrary and is fixed by requiring positive rank
correlation with the polar fraction of the sampled surface.

## 6. Dimensionality

The number of dimensions to retain was decided by a relative eigengap criterion
fixed before the spectrum was computed: adopt dimension k only if
(lambda_{k+1} - lambda_k) / lambda_{k+1} exceeds 0.10 and the maximizing k is stable
under perturbation.

On the production configuration the leading gaps are 0.058 and 0.055. Neither
reaches the threshold, so no dimension is adopted and the one-dimensional treatment
stands as the criterion's default rather than as a determination. Across encoder
seeds the maximizing k is 2 in 13 of 18 usable runs, but the corresponding gap never
clears the threshold either. The latent dimensionality is unresolved at this sample
size.

## 7. Observables and statistics

Ice recrystallization inhibition is the mean grain size relative to control, from
Warren and co-workers; 18 of the 19 residues have a value. CaCO3 nucleation is the
induction time from Picker and co-workers; all 19 have a value. No sign convention
was imposed beyond what the source tables carry.

Association is measured by Spearman rank correlation. Intervals are 95 percent
percentile bootstrap over residues, and p-values are two-sided permutation tests,
both at 10000 resamples with a recorded seed.

Size is controlled by partial Spearman correlation, computed as the Pearson partial
correlation of the rank-transformed variables, against accessible surface sampling
counts, molecular weight, and heavy-atom count, individually and together. Molecular
weight and heavy-atom count are derived from the shipped geometries.

Comparison scales are Kyte–Doolittle, Wimley–White, Hopp–Woods, Eisenberg, residue
volume, and residue accessible surface area. The Wolfenden scales are excluded
because one of the 19 values is missing.

## 8. Stability

Every stability replicate refits the entire chain, including the encoder retrain, so
the reported spread includes the encoder's own initialization variance rather than
holding it fixed.

Leave-one-out over all 19 residues gives median rank correlation 0.928 against the
full-sample ordering, minimum 0.785. Subsampling to 15 of 19, 50 replicates, gives
median 0.889 with a minimum of 0.011. The encoder seed sweep gives median 0.937 over
18 usable runs of 20.

## Regenerating the upstream data

The cubes require Gaussian and the optimized geometry, which is shipped in
`data/geometries/`. The route is a single-point aug-cc-pVTZ calculation in SMD water
with `cube=(density)` and `cube=(potential)` on a grid with a 0.166667 Bohr step.

The trajectories require GROMACS and the parameters in section 3. The starting
structures are the same residues built with CHARMM36 and TIP3P.

Both sets are large enough that they are not bundled; see the README for sizes.
