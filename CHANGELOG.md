# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.9.0] - 2026-12-14

### Added

- Hemes (`HEM`) are coarse-grained instead of dropped. Each gives a neutral Fe(II)
  porphyrin core bead (`HEM`, with Trp's σ, ε and λ) and two titratable propionate
  beads (`HEP`, pKa 4.87, with Glu's σ, ε and λ; `--pka HEP=` overrides it).
  The nearest His within 3.5 Å of a heme Fe becomes `HIF`, as does a second
  His with a bond-length contact on the opposite side. These residues do not
  titrate because the bonded N cannot protonate. In Hb this adds −8 e per
  tetramer at pH 7.4.

### Changed

- Water's relative permittivity now depends on temperature (coulomb's empirical
  `WATER` model, 273–403 K) in the Bjerrum and Debye lengths, instead of a fixed
  78.4. Results at 298 K barely move; the temperature response of titration does:
  λ_B now rises slightly with T, as in water. `water_permittivity` is public.

## [0.8.0] - 2026-12-08

### Added

- `Policy` (`multi`/`single`, parsed from text) and `residue::PkaOverride`
  (`NAME=PKA`) with `PkaOverrides::try_from_iter`, so command-line tools share
  one parser; `ChargeCalc::with_pka_overrides`.

### Removed

- The Faunus topology YAML writer: `format_topology`, `CgSystem::topology`,
  `ForceField::nonbonded_yaml` and `coarse_grain_to_files`. Build input from
  `CgSystem::model` instead; `faunus coarse-grain` writes the Faunus topology.
- `convert --top`, `--model` and `--scale-hydrophobic`, which only fed that YAML.
- `ForceField::range`; the models' range constants remain.

### Changed

- `CgOutput` carries `model` in place of `topology`.
- `forcefield::from_name("none", …)` rejects a hydrophobic scaling, which has no
  pairs to act on.

## [0.7.0] - 2026-12-07

### Added

- `model::CgModel` (`CgSystem::model`): bead kinds and pair rules as data, with
  pair potentials as `interatomic` types, so consumers build their own input
  instead of parsing the topology YAML. Values are unrounded.

### Changed

- `ForceField` gains `kind_params` and `pair_rules`; `format_atom_fields` is gone.
  The topology YAML is unchanged byte for byte.
- Depends on `interatomic` 0.7.

## [0.6.0] - 2026-11-24

### Changed

- Kim-Hummer and Pasquier pairs are cut and shifted at `forcefield::MODEL_RANGE`,
  so every generated pair has a finite range. Pasquier pairs are written as
  `!AshbaughHatch` with λ = 1, since bare `!LennardJones` has no cutoff.
  This changes the physics: wells are shifted and the tail beyond the range is
  gone, so B₂ differs from 0.5.0 output. The 30 Å value is provisional.

## [0.5.0] - 2026-11-07

### Added

- `surface` feature (adds `kdtree`; wasm-safe): `surface::gaussian_surface`
  meshes a Gaussian molecular surface; `potential::SurfacePotential` gives the
  Debye–Hückel potential φ and its titration spread σ_φ, e.g. one probe radius
  off a mesh (`on_mesh`); `coloring` has the diverging and sequential maps.
  Lifted from purrette.
- `assemble_system` builds the shared topology from molecules titrated by the
  caller, e.g. incrementally with `ChargeCalc::start`.

### Changed

- Henderson–Hasselbalch ⟨μ⟩ and ⟨‖Θ‖⟩ average sampled site states, as MC does,
  instead of taking the moments of the mean charges, which are smaller.

## [0.4.0] - 2026-10-12

### Added

- Quadrupole moment ⟨‖Θ‖⟩ (traceless, Buckingham, Frobenius norm, as in
  Faunus) in `Multipole`, with `capacitance()`, `dipole_std()` and
  `quadrupole_std()`.
- Per-bead charge variance (`ChargeResult::charge_variance`) and optional
  charge snapshots (`ChargeCalc::snapshots`) for visualising fluctuations.
- `coarse_grain_bytes` and `atoms_bytes` detect PDB vs mmCIF from content; public `Atom`, `bjerrum_length`, `debye_length`; `VERSION` constant.
- `ChargeCalc::start` returns a seeded, resumable `Titration`, so
  single-threaded callers (wasm) can run MC in chunks with progress.

### Changed

- **Breaking:** dipole and quadrupole are taken about the centre of mass; the
  dipole was previously about the file origin, which is arbitrary for a
  charged molecule.
- **Breaking:** Henderson-Hasselbalch ⟨Z²⟩ and ⟨μ²⟩ now include the
  independent-site fluctuations, so the HH capacitance is no longer zero.
- **Breaking (library):** `ChargeCalculator` and `HendersonHasselbalch` are
  removed; `ChargeCalc` is the single entry point.

### Fixed

- PDB parsing drops water, as mmCIF already did, and both recognise common MD water
  names (SOL, TIP3P, …). Beads were unaffected (water never became beads); this
  only shows in `atoms_bytes`.
- MC titration no longer zeroes fixed charges (e.g. Zn²⁺) in per-bead output,
  net charge and dipole.

## [0.3.0] - 2026-10-12

### Changed

- **Breaking:** default pKa values now follow Thurlkill et al. 2006
  ([doi:10.1110/ps.051840806](https://doi.org/10.1110/ps.051840806)), matching
  Faunus. Previous values were uncited free-amino-acid textbook numbers.
  Changes: ASP 3.65 → 3.67, HIS 6.00 → 6.54, CYS 8.18 → 8.55,
  TYR 10.07 → 9.84, LYS 10.54 → 10.40, ARG 12.48 → 12.0, CTR 3.1 → 3.67
  (GLU 4.25 and NTR 8.0 unchanged). Net charges shift accordingly, mostly
  through His near neutral pH; e.g. BSA (PDB 4F5S) at pH 7 in the ideal limit
  goes from −15.5 to −12.7 e. Pass the old values with `--pka` to reproduce
  earlier results.
- **Breaking (library):** `NTERM_GROUP.res_name` and `CTERM_GROUP.res_name` are
  now `"NTR"` and `"CTR"` (were `"NTERM"` and `"CTERM"`), matching the bead
  types and `--pka` names.
- PQR files get one `REMARK pKa NAME VALUE` line per group, and scan files a
  `# pKa ...` line after the column header, recording the pKa set used.

### Added

- `--pka NAME=PKA` option, repeatable, to override the pKa of any titratable
  group (ASP, GLU, HIS, CYS, TYR, LYS, ARG, NTR, CTR). Names are
  case-insensitive; unknown names, non-finite values and repeats are rejected.
- Library: `residue::PkaOverrides` (validated on every route, including serde),
  the `ChargeCalc::pka_overrides` field and the `ChargeCalc::with_pka` builder.
  Overrides apply to both Henderson-Hasselbalch and MC.

## [0.2.4] - 2026-10-12

### Added

- `coarse_grain_jointly`: coarse-grain several molecules into one shared Faunus
  topology, so pair potentials cover cross-molecule bead pairs. Each molecule is
  still titrated on its own.

[Unreleased]: https://github.com/mlund/cgkitten/compare/v0.9.0...HEAD
[0.9.0]: https://github.com/mlund/cgkitten/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/mlund/cgkitten/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/mlund/cgkitten/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/mlund/cgkitten/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/mlund/cgkitten/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/mlund/cgkitten/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/mlund/cgkitten/compare/v0.2.4...v0.3.0
[0.2.4]: https://github.com/mlund/cgkitten/releases/tag/v0.2.4
