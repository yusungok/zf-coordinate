# Data dictionary

Every shipped table and column, with units, source, and definition.

Residue keys are upper-case three-letter codes (`ALA`) in descriptor tables keyed
by `aa_key`, and mixed-case (`Ala`) in tables keyed by `residue` or
`AA_three_letter`. The 19 residues are the standard twenty less histidine.

## Molecular size

Two size quantities are used as controls in the observable analysis, and neither is
stored as a table. Both are derived at run time from the geometries in
`data/geometries/` by `ZF.pipeline.molecular_size`:

- **heavy-atom count**: the number of non-hydrogen atoms in the geometry
- **molecular weight**: the sum of standard atomic masses over every atom in the
  geometry, in g/mol, using H 1.008, C 12.011, N 14.007, O 15.999, S 32.06,
  P 30.974

Both therefore refer to the same structure as the surface, shape, and encoder
descriptors, and either can be checked by reading the XYZ file directly.

The third size control, accessible surface sampling, is the `A_sasa_total` column
and is a point count; see the note immediately below.

## Two units notes that are easy to misread

**Accessible surface area is a point count.** The `A_sasa_*` columns are numbers of
Shrake–Rupley sample points that survive occlusion, not areas in squared Angstrom.
Each atom is sampled with 512 Fibonacci points at its van der Waals radius plus a
1.4 Angstrom probe, and points inside another atom's expanded sphere are dropped.
At fixed sampling density the count is proportional to area and ranks residues
the same way, but it must not be reported as Angstrom squared. The comparator
column `SASA_A2` in `comparator_scales.csv` is a literature area in Angstrom
squared and is a different quantity.

**`Cmean_rdf_integral` is a construction term.** It is one of the eight Cmean
columns from which the coordinate is built, so its correlation with ZF is partly
constructive. Controlling for the other seven Cmean columns, its rank correlation
with ZF falls from +0.756 to +0.305. It cannot be used as independent validation
of the coordinate.

---

## data/coordinate/zf_coordinate.csv

| column | units | definition |
|---|---|---|
| `aa_key` | — | residue key |
| `ZF` | dimensionless | first non-trivial eigenvector of the random-walk Laplacian of the fused network, scaled as returned by the eigensolver. Sign is fixed by requiring positive rank correlation with the polar fraction of the sampled surface, `1 - A_sasa_apolar_ratio`. Only the ordering and relative spacing are meaningful; the absolute scale is not. |

## data/descriptors/descriptors_merged.csv

The fusion input: 27 View A columns, 256 View B columns, 12 View C columns.

### View A, surface electrostatics and shape (prefix `A_`)

Computed on the rho = 0.001 a.u. isodensity surface of the DFT/SMD electron
density. For the four charged residues (Asp, Glu, Lys, Arg) the net-charge
monopole is removed about the centre of nuclear charge before any statistic is
taken; for an ion the raw surface potential is dominated by the net charge and
would otherwise carry almost no shape information.

| column | units | definition |
|---|---|---|
| `A_pol_Vmin`, `A_pol_Vmax` | kcal/mol | extremes of the surface electrostatic potential |
| `A_pol_Vmean` | kcal/mol | mean surface potential |
| `A_pol_Vpos_mean`, `A_pol_Vneg_mean` | kcal/mol | mean over positive and over negative surface points |
| `A_pol_sigma2_pos`, `A_pol_sigma2_neg` | (kcal/mol)² | variance within the positive and negative regions |
| `A_pol_sigma2_tot` | (kcal/mol)² | sum of the two variances |
| `A_pol_Pi` | kcal/mol | mean absolute deviation of the surface potential from its mean; the internal charge separation |
| `A_pol_nu` | dimensionless | balance parameter, sigma2_pos·sigma2_neg / sigma2_tot², maximal at 0.25 when the two regions contribute equally |
| `A_mep_patch_count_pos`, `A_mep_patch_count_neg` | count | number of DBSCAN patches of each potential sign |
| `A_mep_patch_area_gini` | dimensionless | Gini coefficient of patch sizes; 0 when patches are equal, approaching 1 when one dominates |
| `A_mep_patch_contrast` | a.u. | 95th minus 5th percentile of the surface potential |
| `A_mep_sigma` | a.u. | standard deviation of the surface potential |
| `A_mep_bipolarity` | a.u. | \|mean positive potential\| + \|mean negative potential\| |
| `A_mep_patch_hetero_index` | a.u. | 0.5·contrast + 0.3·gini + 0.2·sigma |
| `A_mep_coverage` | fraction | share of surface points with a finite potential; 1.0 for all 19 |
| `A_rd3d_Asphericity` | dimensionless | deviation of the gyration tensor from spherical |
| `A_rd3d_Eccentricity` | dimensionless | eccentricity of the principal moments |
| `A_rd3d_NPR1`, `A_rd3d_NPR2` | dimensionless | normalized principal moment ratios I1/I3 and I2/I3 |
| `A_rd3d_SpherocityIdx` | dimensionless | spherocity index |
| `A_sasa_apolar`, `A_sasa_polar`, `A_sasa_total` | **sample points** | surviving Shrake–Rupley points owned by apolar atoms (C, H, F, Cl, Br, I), by all other atoms, and in total. **Not an area.** |
| `A_sasa_apolar_ratio` | fraction | `A_sasa_apolar / A_sasa_total` |

The patch descriptors are in atomic units and the `A_pol_*` statistics in kcal/mol,
each following the convention of its own literature. Both derive from the same
surface points and the same potential; only the unit differs.

Patch size is the number of surface sample points assigned to a patch. Because the
surface mesh is uniform this is proportional to patch area, but it is a count.

### View B, geometric embedding (prefix `B_`)

`B_e000` to `B_e255`, dimensionless. Output of the equivariant encoder applied to
the DFT-optimized geometry, L2-normalized to the unit sphere, so individual
columns have no standalone interpretation. Produced with seed 1000 from the
checkpoint in `data/view_b/`.

### View C, hydration structure (prefixes `Cmean_`, `Cstd_`)

Reduced from a 40 ns molecular dynamics trajectory of one solvated residue per
system (CHARMM36, TIP3P, 6 nm cubic box, 298 K, 1 bar). `Cmean_` columns are trajectory means; `Cstd_` columns are the standard
deviation across frames of the same quantity, describing fluctuation rather than
magnitude.

| column | units | definition |
|---|---|---|
| `Cmean_rg_mean`, `Cstd_rg_std` | nm | radius of gyration of the solute |
| `Cmean_sasa_mean`, `Cstd_sasa_std` | nm² | solute accessible surface area from the trajectory. This is an area, unlike the `A_sasa_*` counts. |
| `Cmean_cn_mean`, `Cstd_cn_std` | count | water oxygens within the analysis cutoff of the solute. Values run 1638–1700 with a frame-to-frame spread near 900, so this counts waters over a large region and is not a first-shell coordination number. |
| `Cmean_hb_mean`, `Cstd_hb_std` | count | solute–water hydrogen bonds, geometric criterion. Values run 7.5–14.5. |
| `Cmean_sasa_polar_ratio` | fraction | polar share of the trajectory accessible surface area. **Constant at 0.500 across all 19 residues**, so it carries no information and is removed by the near-constant filter before fusion. Retained in the table for completeness only. |
| `Cmean_rdf_peak1_r` | nm | position of the first peak of the proximal solute–water radial distribution function; 0.267–0.288 nm |
| `Cmean_rdf_peak1_height` | dimensionless | height of that peak, normalized as g(r); 2.33–4.78 |
| `Cmean_rdf_integral` | nm | integral of g(r) over the first shell, 0.115–0.178. This is the area under the normalized g(r) curve, not a running coordination number, and is not a water count. **A construction term of ZF; see the note above.** |

The radial distribution function uses the proximal convention: each water is
assigned to its nearest solute heavy atom and the distance is measured to that
atom, rather than pooling all solute-heavy-atom pairs. The proximal form measures
the hydration shell as a shell; the all-pairs form mixes near and far atoms of the
same solute and blurs it.

## data/descriptors/surface_esp_branch_a.csv and surface_esp_branch_c.csv

Potential statistics on the same isodensity surface, differing only in whether the
net-charge monopole is removed.

| column | units | definition |
|---|---|---|
| `residue` | — | mixed-case residue name |
| `charge` | e | net molecular charge |
| `n_surface`, `n` | count | surface sample points |
| `Vmin` … `nu` | as `A_pol_*` above | identical definitions |

`branch_a` is the raw potential. `branch_c` removes the monopole about the centre
of nuclear charge and is what View A uses. For the 15 neutral residues the two
tables are identical by construction.

## data/descriptors/surface_patch.csv

| column | units | definition |
|---|---|---|
| `residue` | — | mixed-case residue name |
| `isovalue` | a.u. | density contour defining the surface; 0.001 throughout |
| `mep_patch_*`, `mep_sigma`, `mep_bipolarity`, `mep_coverage` | as `A_mep_*` above | identical definitions |
| `n_surface_points` | count | surface sample points |

`surface_patch_isovalue_sensitivity.csv` repeats the table at isovalues 0.0005,
0.001, and 0.002, so the dependence on that choice can be inspected.

`surface_patch_cym_sidecar.csv` holds the same columns for the cysteine thiolate.
It is a sensitivity bound on a minority protonation species, is never merged into
the 19, and enters no reported result.

## data/descriptors/view_c_hydration.csv

The 12 View C columns above, keyed by `aa_key`, so the hydration block can be read
on its own without loading the merged table. Column definitions are identical to
the View C section above. The fusion input is `descriptors_merged.csv`.

## data/observables/iri_mean_grain_size.csv

Ice recrystallization inhibition. Larger `MGS_percent` means larger grains, hence
weaker inhibition.

| column | units | definition |
|---|---|---|
| `AA_three_letter`, `AA_one_letter` | — | residue identity |
| `concentration_mM` | mM | assay concentration |
| `MGS_percent` | % of control | mean grain size relative to the buffer control |
| `MGS_SD` | % | reported standard deviation |
| `source_DOI`, `source_figure_or_table` | — | provenance of each value |

## data/observables/caco3_nucleation_time.csv

Calcium carbonate nucleation. Larger `nucleation_time_1e3_s` means slower
nucleation.

| column | units | definition |
|---|---|---|
| `AA_three_letter`, `AA_one_letter` | — | residue identity |
| `concentration_mM`, `pH` | mM, — | assay conditions |
| `nucleation_time_1e3_s` | 10³ s | induction time |
| `time_SD_1e3_s` | 10³ s | reported standard deviation |
| `time_source_type` | — | whether the value is tabulated or read from a figure |
| `time_read_uncertainty_1e3_s` | 10³ s | additional uncertainty for figure-read values |
| `source_DOI`, `source_figure_or_table` | — | provenance |

No sign convention was imposed on either observable beyond what the source tables
carry.

## data/observables/comparator_scales.csv

| column | units | definition |
|---|---|---|
| `KD` | dimensionless | Kyte–Doolittle hydropathy |
| `WW` | kcal/mol | Wimley–White interfacial transfer free energy |
| `HoppWoods` | dimensionless | Hopp–Woods hydrophilicity |
| `Eisenberg` | dimensionless | Eisenberg consensus hydrophobicity |
| `Volume_A3` | Å³ | residue volume |
| `SASA_A2` | Å² | residue accessible surface area, a literature area |
| `Wolfenden_vw`, `Wolfenden_cw` | kcal/mol | vapour-to-water and cyclohexane-to-water transfer free energies. One of 19 values is missing, so these are excluded from the reported comparison. |

## data/surface/*.csv.gz

Sampled isodensity surface, one file per residue. This is the compact form that
makes the electrostatic branch reproducible without the full cubes.

| column | units | definition |
|---|---|---|
| `x_bohr`, `y_bohr`, `z_bohr` | Bohr | surface point, in the frame of the shipped geometry |
| `V_au` | a.u. | raw electrostatic potential, monopole **not** removed |
| `V_kcal_per_mol` | kcal/mol | the same potential converted, 1 a.u. = 627.5095 kcal/mol |

Monopole removal for the four charged residues is applied by the code, not stored;
`ZF.surface.descriptors_for` performs it.

## data/charges/*.csv

| column | units | definition |
|---|---|---|
| `atom_index` | — | zero-based index into the shipped geometry |
| `element` | — | element symbol |
| `cm5`, `hirshfeld`, `mk`, `chelpg`, `gasteiger` | e | partial charges under five population schemes |

Provided for reuse. No reported descriptor is computed from them; the surface
potential comes from the cube, not from a point-charge model.

## data/geometries/*.xyz

DFT-optimized geometry, coordinates in Angstrom, standard XYZ format. These
geometries are the input to View B, the shape descriptors, the surface point
counts, and the centre of nuclear charge used in monopole removal.

## data/view_b/

| file | contents |
|---|---|
| `egnn_checkpoint.pt` | encoder weights, seed 1000 |
| `embeddings.npy` | float array, 19 × 256, rows ordered as `descriptors_merged.csv` |
| `graphs/*.npz` | cached atomic graphs: `z` atomic numbers, `pos` centred coordinates in Angstrom, `edge_index` pairs within 5.5 Angstrom |
| `seeds.json` | production seed and the 20 sweep seeds |

## data/MANIFEST.sha256.json

SHA-256 and byte size for every file under `data/`. `n_files` is the count.
