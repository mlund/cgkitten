//! Convert mmCIF protein structures to coarse-grained xyzq representation.
//!
//! Each amino acid residue is represented as a single bead at its center of mass.
//! Titratable side-chains (ASP, GLU, HIS, CYS, TYR, LYS, ARG) generate an
//! additional bead at the charge center. Charges are computed via
//! [`ChargeCalc`], which supports Henderson-Hasselbalch and Monte Carlo titration.
//!
//! ```no_run
//! let cif_data = std::fs::read("structure.cif").unwrap();
//! let beads = cgkitten::coarse_grain(cif_data.as_slice());
//! let result = cgkitten::ChargeCalc::new()
//!     .ph(7.0)
//!     .mc(10000)
//!     .run(&beads);
//! let charged = result.apply(&beads);
//! ```

#![warn(missing_docs)]

/// Crate version, for provenance in files written by dependents.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub(crate) mod charge;

pub use mc::{bjerrum_length, debye_length};
/// An all-atom record, as parsed from PDB or mmCIF.
pub use mmcif::AtomRecord as Atom;
#[cfg(feature = "surface")]
pub mod coloring;
/// Force field model definitions.
pub mod forcefield;

pub(crate) mod mc;
pub(crate) mod mmcif;
/// Format-free bead kinds and pair rules for consumers to convert.
pub mod model;
pub(crate) mod moments;
pub(crate) mod pdb;
#[cfg(feature = "surface")]
pub mod potential;
/// Amino acid residue definitions and constants.
pub mod residue;
#[cfg(feature = "surface")]
pub mod surface;
/// Topology type assignment for coarse-grained beads.
pub mod topology;
#[cfg(test)]
mod topology_snapshots;

use std::collections::{HashMap, HashSet};
use std::fmt::Write as FmtWrite;
use std::io::BufRead;
use std::path::Path;

use log::{debug, info};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use charge::Conditions;
use mmcif::{AtomRecord, DisulfideBond, ParseOptions};
use moments::{Moments, center_of_mass};
use residue::{CTERM_GROUP, NTERM_GROUP, PkaOverrides, TitratableGroup};

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// A coarse-grained bead with position and charge.
#[derive(Clone, Debug)]
pub struct Bead {
    /// X coordinate in Ångströms.
    pub x: f64,
    /// Y coordinate in Ångströms.
    pub y: f64,
    /// Z coordinate in Ångströms.
    pub z: f64,
    /// Partial charge in elementary charge units.
    pub charge: f64,
    /// Mass in Da (sum of constituent atom masses).
    pub mass: f64,
    /// Source residue name (e.g., "ALA", "ZN").
    pub res_name: String,
    /// Chain identifier.
    pub chain_id: String,
    /// Residue sequence number.
    pub res_seq: i32,
    /// Bead classification.
    pub bead_type: BeadType,
}

/// Classification of a coarse-grained bead.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BeadType {
    /// Center-of-mass bead carrying the full residue mass (backbone + sidechain atoms).
    Residue,
    /// Massless virtual bead placed at the titratable charge centre (e.g. Glu OE1/OE2).
    Virtual,
    /// N-terminal group.
    Ntr,
    /// C-terminal group.
    Ctr,
    /// Metal ion.
    Ion,
    /// Single-bead residue that is also titratable (used by SingleBead policy).
    Titratable,
}

impl BeadType {
    /// True for bead types that carry a titratable charge (virtual, N-/C-terminal, titratable).
    pub fn is_titratable(self) -> bool {
        matches!(
            self,
            Self::Virtual | Self::Ntr | Self::Ctr | Self::Titratable
        )
    }
}

impl std::fmt::Display for BeadType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Residue => write!(f, "residue"),
            Self::Virtual => write!(f, "virtual"),
            Self::Ntr => write!(f, "NTR"),
            Self::Ctr => write!(f, "CTR"),
            Self::Ion => write!(f, "ion"),
            Self::Titratable => write!(f, "titratable"),
        }
    }
}

/// Charge calculation builder.
///
/// Configures pH, temperature, ionic strength, and charge method (Henderson-Hasselbalch
/// or Monte Carlo). Use [`run`](ChargeCalc::run) to compute per-bead charges and multipole moments.
///
/// ```ignore
/// // Builder pattern
/// let result = ChargeCalc::new().ph(7.4).mc(10000).run(&beads);
///
/// // Override pKa values (side-chain name, NTR or CTR)
/// let result = ChargeCalc::new().with_pka("HIS", 6.0)?.run(&beads);
///
/// // Direct construction
/// let result = ChargeCalc { ph: 7.4, mc: 10000, ..Default::default() }.run(&beads);
///
/// // Serde (with "serde" feature)
/// let calc: ChargeCalc = serde_json::from_str(r#"{"ph": 7.4, "mc": 10000}"#)?;
/// ```
#[derive(Clone, Debug)]
#[cfg_attr(feature = "serde", derive(serde::Deserialize, serde::Serialize))]
#[cfg_attr(feature = "serde", serde(default))]
pub struct ChargeCalc {
    /// pH for charge calculation (default 7.0).
    pub ph: f64,
    /// Temperature in Kelvin (default 298.15).
    pub temperature: f64,
    /// Ionic strength in mol/L (default 0.1).
    pub ionic_strength: f64,
    /// Monte Carlo sweeps per titratable site (0 = Henderson-Hasselbalch only).
    pub mc: usize,
    /// pKa overrides; unlisted groups use the defaults.
    pub pka_overrides: PkaOverrides,
    /// Charge configurations to keep in [`ChargeResult::snapshots`] (0 = none).
    pub snapshots: usize,
}

impl Default for ChargeCalc {
    fn default() -> Self {
        Self {
            ph: 7.0,
            temperature: 298.15,
            ionic_strength: 0.1,
            mc: 0,
            pka_overrides: PkaOverrides::default(),
            snapshots: 0,
        }
    }
}

impl ChargeCalc {
    /// Create a new charge calculator with default settings (pH 7.0, HH).
    pub fn new() -> Self {
        Self::default()
    }

    /// Set pH.
    pub fn ph(mut self, ph: f64) -> Self {
        self.ph = ph;
        self
    }

    /// Set temperature in Kelvin.
    pub fn temperature(mut self, t: f64) -> Self {
        self.temperature = t;
        self
    }

    /// Set ionic strength in mol/L.
    pub fn ionic_strength(mut self, i: f64) -> Self {
        self.ionic_strength = i;
        self
    }

    /// Set Monte Carlo sweeps (0 = Henderson-Hasselbalch only).
    pub fn mc(mut self, sweeps: usize) -> Self {
        self.mc = sweeps;
        self
    }

    /// Keep this many evenly spaced charge configurations (e.g. for animation).
    pub fn snapshots(mut self, n: usize) -> Self {
        self.snapshots = n;
        self
    }

    /// Override the pKa of a group (side-chain name, NTR or CTR; case-insensitive).
    pub fn with_pka(mut self, name: &str, pka: f64) -> Result<Self, String> {
        self.pka_overrides.insert(name, pka)?;
        Ok(self)
    }

    /// Log physical conditions (pH, T, I, Bjerrum/Debye lengths).
    pub fn log_conditions(&self) {
        let lb = mc::bjerrum_length(self.temperature);
        let ld = mc::debye_length(self.temperature, self.ionic_strength);
        info!(
            "pH={:.2} T={:.1} K I={:.3} M λ_B={:.2} Å λ_D={:.2} Å",
            self.ph, self.temperature, self.ionic_strength, lb, ld,
        );
        info!("pKa: {}", self.pka_overrides);
    }

    /// Compute per-bead charges and multipole moments.
    pub fn run(&self, beads: &[Bead]) -> ChargeResult {
        self.start(beads, rand::random()).finish()
    }

    /// Begin a titration that can be advanced in chunks.
    ///
    /// Lets single-threaded callers (wasm UIs) stay responsive and show progress;
    /// `seed` makes runs reproducible and avoids an OS entropy source.
    pub fn start(&self, beads: &[Bead], seed: u64) -> Titration {
        let conditions = Conditions::from(self);
        let mut rng = StdRng::seed_from_u64(seed);
        let state = if self.mc > 0 {
            let engine = mc::TitrationMC::new(beads, &conditions);
            debug!(
                "MC titration: {} sweeps × {} sites",
                self.mc,
                engine.num_sites()
            );
            let sampler = mc::Sampler::new(engine.num_sites(), self.mc, self.snapshots);
            State::Running(Box::new(McRun {
                engine,
                sampler,
                rng,
                done: 0,
                total: self.mc,
            }))
        } else {
            State::Done(henderson_hasselbalch(
                beads,
                &conditions,
                self.snapshots,
                &mut rng,
            ))
        };
        Titration { state }
    }
}

/// A titration in progress; see [`ChargeCalc::start`].
pub struct Titration {
    state: State,
}

enum State {
    Running(Box<McRun>),
    Done(ChargeResult),
}

struct McRun {
    engine: mc::TitrationMC,
    sampler: mc::Sampler,
    rng: StdRng,
    done: usize,
    total: usize,
}

impl McRun {
    fn result(&self) -> ChargeResult {
        let r = self.engine.result(&self.sampler);
        ChargeResult {
            multipole: Multipole {
                charge: r.mean_charge,
                charge_sq: r.mean_charge_sq,
                dipole: r.mean_dipole,
                dipole_sq: r.mean_dipole_sq,
                quadrupole: r.mean_quadrupole,
                quadrupole_sq: r.mean_quadrupole_sq,
            },
            charges: r.charges,
            charge_variance: r.charge_variance,
            snapshots: r.snapshots,
        }
    }
}

impl Titration {
    /// Run at most `max_sweeps` more sweeps; true once finished.
    pub fn advance(&mut self, max_sweeps: usize) -> bool {
        if let State::Running(run) = &mut self.state {
            let n = max_sweeps.min(run.total - run.done);
            for _ in 0..n {
                run.engine.sweep(&mut run.rng);
                run.engine.sample(&mut run.sampler);
            }
            run.done += n;
            if run.done == run.total {
                self.state = State::Done(run.result());
            }
        }
        matches!(self.state, State::Done(_))
    }

    /// Fraction completed, 0–1.
    pub fn progress(&self) -> f64 {
        match &self.state {
            State::Running(run) => run.done as f64 / run.total as f64,
            State::Done(_) => 1.0,
        }
    }

    /// Complete the remaining sweeps and return the result.
    pub fn finish(mut self) -> ChargeResult {
        self.advance(usize::MAX);
        match self.state {
            State::Done(result) => result,
            // advance(usize::MAX) always completes
            State::Running(run) => run.result(),
        }
    }
}

/// Multipole moments about the centre of mass, with their squares.
///
/// For Henderson-Hasselbalch the sites are independent, so the squared moments
/// are exact ensemble averages; the plain ones average sampled site states.
#[derive(Clone, Debug)]
#[cfg_attr(feature = "serde", derive(serde::Deserialize, serde::Serialize))]
pub struct Multipole {
    /// Net charge ⟨Z⟩.
    pub charge: f64,
    /// ⟨Z²⟩.
    pub charge_sq: f64,
    /// Dipole moment magnitude ⟨μ⟩ in e·Å.
    pub dipole: f64,
    /// ⟨μ²⟩ in (e·Å)².
    pub dipole_sq: f64,
    /// Traceless quadrupole norm ⟨‖Θ‖⟩ in e·Å² (Buckingham, Frobenius norm).
    pub quadrupole: f64,
    /// ⟨‖Θ‖²⟩ in (e·Å²)².
    pub quadrupole_sq: f64,
}

impl Multipole {
    /// Charge capacitance C = ⟨Z²⟩ − ⟨Z⟩², i.e. how readily the net charge responds.
    pub fn capacitance(&self) -> f64 {
        self.charge.mul_add(-self.charge, self.charge_sq).max(0.0)
    }

    /// Standard deviation of the dipole magnitude.
    pub fn dipole_std(&self) -> f64 {
        self.dipole
            .mul_add(-self.dipole, self.dipole_sq)
            .max(0.0)
            .sqrt()
    }

    /// Standard deviation of the quadrupole norm.
    pub fn quadrupole_std(&self) -> f64 {
        self.quadrupole
            .mul_add(-self.quadrupole, self.quadrupole_sq)
            .max(0.0)
            .sqrt()
    }
}

/// Result of a charge calculation.
#[derive(Clone, Debug)]
pub struct ChargeResult {
    /// Multipole moments.
    pub multipole: Multipole,
    /// Per-bead mean charges (same indexing as input beads).
    pub charges: Vec<f64>,
    /// Per-bead charge variance; site capacitances, zero for fixed charges.
    pub charge_variance: Vec<f64>,
    /// Per-bead charge configurations, as requested by [`ChargeCalc::snapshots`].
    pub snapshots: Vec<Vec<f64>>,
}

impl ChargeResult {
    /// Apply computed charges to beads, returning new beads.
    pub fn apply(&self, beads: &[Bead]) -> Vec<Bead> {
        beads
            .iter()
            .enumerate()
            .map(|(i, b)| Bead {
                charge: self.charges[i],
                ..b.clone()
            })
            .collect()
    }
}

/// Configurations drawn per HH titration for ⟨|μ|⟩ and ⟨‖Θ‖⟩, which, unlike their
/// squares, have no closed form for independent sites; the means land within ~3 %
/// of their spread.
const HH_MOMENT_SAMPLES: usize = 1000;

/// A titratable site's two states, for drawing independent configurations.
struct SiteStates {
    bead: usize,
    deprotonated: f64,
    /// Protonated, deprotonated.
    charges: [f64; 2],
}

impl SiteStates {
    fn draw(&self, rng: &mut StdRng) -> f64 {
        self.charges[usize::from(rng.r#gen::<f64>() < self.deprotonated)]
    }
}

/// ⟨|μ|⟩ and ⟨‖Θ‖⟩ over sampled site states. Fixed charges' moments are summed once,
/// so a sample costs O(sites), not O(beads).
fn sampled_moments(
    sites: &[SiteStates],
    charges: &[f64],
    rel: &[[f64; 3]],
    rng: &mut StdRng,
) -> (f64, f64) {
    let mut fixed_charges = charges.to_vec();
    for site in sites {
        fixed_charges[site.bead] = 0.0;
    }
    let fixed = Moments::from_charges(fixed_charges.into_iter().zip(rel));
    let n = HH_MOMENT_SAMPLES as f64;
    let (mut dipole, mut quadrupole) = (0.0, 0.0);
    for _ in 0..HH_MOMENT_SAMPLES {
        let mut m = fixed;
        for site in sites {
            m.add(site.draw(rng), &rel[site.bead]);
        }
        dipole += m.dipole_sq().sqrt() / n;
        quadrupole += m.quadrupole_sq().sqrt() / n;
    }
    (dipole, quadrupole)
}

/// Independent-site titration; snapshots are exact independent draws.
fn henderson_hasselbalch(
    beads: &[Bead],
    conditions: &Conditions,
    num_snapshots: usize,
    rng: &mut StdRng,
) -> ChargeResult {
    let rn = res_name_map(beads);
    let com = center_of_mass(beads);
    let rel: Vec<[f64; 3]> = beads
        .iter()
        .map(|b| [b.x - com[0], b.y - com[1], b.z - com[2]])
        .collect();
    let sites: Vec<(usize, &TitratableGroup)> = beads
        .iter()
        .enumerate()
        .filter_map(|(i, b)| Some((i, titratable_group_for_bead(b, &rn)?)))
        .collect();

    // Non-titratable beads (e.g. metal ions) keep their charges
    let mut charges: Vec<f64> = beads.iter().map(|b| b.charge).collect();
    let mut charge_variance = vec![0.0; beads.len()];
    for &(i, g) in &sites {
        charges[i] = conditions.mean_charge(g);
        charge_variance[i] = conditions.charge_variance(g);
    }

    let mean = Moments::from_charges(charges.iter().copied().zip(&rel));
    // Moments are linear in charge, so independent site variances add.
    let (mut z_var, mut mu_var, mut theta_var) = (0.0, 0.0, 0.0);
    for &(i, ..) in &sites {
        let unit = Moments::from_charges([(1.0, &rel[i])]);
        z_var += charge_variance[i];
        mu_var += charge_variance[i] * unit.dipole_sq();
        theta_var += charge_variance[i] * unit.quadrupole_sq();
    }
    let (mu_sq, theta_sq) = (mean.dipole_sq(), mean.quadrupole_sq());
    // Per site: bead, deprotonated fraction and the two charges, worked out once
    // as every sample draws every site.
    let states: Vec<SiteStates> = sites
        .iter()
        .map(|&(i, g)| SiteStates {
            bead: i,
            deprotonated: conditions.fraction_deprotonated(g),
            charges: [g.charge_protonated, g.charge_deprotonated],
        })
        .collect();
    let (dipole, quadrupole) = sampled_moments(&states, &charges, &rel, rng);

    let snapshots = (0..num_snapshots)
        .map(|_| {
            let mut q = charges.clone();
            for site in &states {
                q[site.bead] = site.draw(rng);
            }
            q
        })
        .collect();

    ChargeResult {
        multipole: Multipole {
            charge: mean.z,
            charge_sq: mean.z.mul_add(mean.z, z_var),
            // Jensen: ⟨|x|⟩ ≤ √⟨x²⟩, exact here; sampling noise mustn't cross it.
            dipole: dipole.min((mu_sq + mu_var).sqrt()),
            dipole_sq: mu_sq + mu_var,
            quadrupole: quadrupole.min((theta_sq + theta_var).sqrt()),
            quadrupole_sq: theta_sq + theta_var,
        },
        charges,
        charge_variance,
        snapshots,
    }
}

// ---------------------------------------------------------------------------
// Coarse-graining trait and implementations
// ---------------------------------------------------------------------------

/// Convert one amino acid residue into beads (backbone/sidechain only, not terminals).
pub trait CoarseGrain {
    /// Convert one amino acid residue into beads.
    fn residue_to_beads(
        &self,
        key: &ResidueKey,
        atoms: &[&AtomRecord],
        is_ss_bonded: bool,
    ) -> Vec<Bead>;
}

/// Create a residue bead at the geometric center of the given atoms.
fn make_residue_bead(
    key: &ResidueKey,
    atoms: &[&AtomRecord],
    res_name: &str,
    bead_type: BeadType,
) -> Option<Bead> {
    let ((cx, cy, cz), mass) = center_and_mass(atoms)?;
    Some(Bead {
        x: cx,
        y: cy,
        z: cz,
        charge: 0.0,
        mass,
        res_name: res_name.to_string(),
        chain_id: key.chain_id.clone(),
        res_seq: key.res_seq,
        bead_type,
    })
}

/// Multi-bead coarse-graining: one backbone bead + optional sidechain bead per titratable residue.
pub struct MultiBead;

impl CoarseGrain for MultiBead {
    fn residue_to_beads(
        &self,
        key: &ResidueKey,
        atoms: &[&AtomRecord],
        is_ss_bonded: bool,
    ) -> Vec<Bead> {
        let Some(first) = atoms.first() else {
            return Vec::new();
        };
        let name = residue::residue_name(&first.res_name, is_ss_bonded);
        let mut beads: Vec<Bead> = make_residue_bead(key, atoms, name, BeadType::Residue)
            .into_iter()
            .collect();

        if let Some(group) = residue::find_titratable_group(name)
            && let Some(bead) = make_titratable_bead(key, atoms, group, BeadType::Virtual)
        {
            beads.push(bead);
        }

        beads
    }
}

/// Single-bead coarse-graining: one bead per residue. Titratable residues get `BeadType::Titratable`.
pub struct SingleBead;

impl CoarseGrain for SingleBead {
    fn residue_to_beads(
        &self,
        key: &ResidueKey,
        atoms: &[&AtomRecord],
        is_ss_bonded: bool,
    ) -> Vec<Bead> {
        let Some(first) = atoms.first() else {
            return Vec::new();
        };
        let name = residue::residue_name(&first.res_name, is_ss_bonded);
        let bead_type = if residue::find_titratable_group(name).is_some() {
            BeadType::Titratable
        } else {
            BeadType::Residue
        };

        make_residue_bead(key, atoms, name, bead_type)
            .into_iter()
            .collect()
    }
}

// ---------------------------------------------------------------------------
// Public functions
// ---------------------------------------------------------------------------

/// Filter beads to keep only the requested chains.
///
/// If `chains` is empty, all beads are returned unchanged.
pub fn filter_chains(beads: Vec<Bead>, chains: &[impl AsRef<str>]) -> Vec<Bead> {
    if chains.is_empty() {
        return beads;
    }
    let kept: Vec<_> = beads
        .into_iter()
        .filter(|b| chains.iter().any(|c| c.as_ref() == b.chain_id))
        .collect();
    info!("Chain filter: {} beads retained", kept.len());
    kept
}

/// Convert mmCIF data to coarse-grained beads using the default multi-bead policy.
///
/// Reads atom records, groups by residue, and creates backbone and titratable
/// side-chain beads. Charges are set to 0.0 for titratable sites; use
/// [`ChargeCalc::run`] to compute charges.
///
/// Metal ions retain their formal charges.
pub fn coarse_grain<R: BufRead>(reader: R) -> Vec<Bead> {
    coarse_grain_with(reader, &MultiBead)
}

/// Convert mmCIF data to coarse-grained beads using the given policy.
pub fn coarse_grain_with<R: BufRead>(reader: R, policy: &dyn CoarseGrain) -> Vec<Bead> {
    let parsed = mmcif::parse_mmcif(reader, &ParseOptions::default());
    debug!(
        "Parsed {} atom records, {} disulfide bonds from _struct_conn",
        parsed.atoms.len(),
        parsed.disulfide_bonds.len(),
    );
    beads_from_parsed(&parsed, policy)
}

/// Convert PDB data to coarse-grained beads using the given policy.
pub fn coarse_grain_pdb_with<R: BufRead>(reader: R, policy: &dyn CoarseGrain) -> Vec<Bead> {
    let parsed = pdb::parse_pdb(reader, &ParseOptions::default());
    debug!(
        "Parsed {} atom records, {} SSBOND disulfide bonds from PDB",
        parsed.atoms.len(),
        parsed.disulfide_bonds.len(),
    );
    beads_from_parsed(&parsed, policy)
}

/// Coarse-grain PDB or mmCIF, detected from content rather than file name.
pub fn coarse_grain_bytes(data: &[u8], policy: &dyn CoarseGrain) -> Vec<Bead> {
    beads_from_parsed(&parse_bytes(data), policy)
}

/// All parsed atoms, for all-atom views. Same parser and filters (first model,
/// first altloc, no hydrogens or water) as coarse-graining, which then keeps only
/// amino acids and metal ions; ligands and nucleic acids appear here but have no bead.
pub fn atoms_bytes(data: &[u8]) -> Vec<Atom> {
    parse_bytes(data).atoms
}

/// One place for format detection and parse options, so atoms and beads can't drift.
fn parse_bytes(data: &[u8]) -> mmcif::ParsedMmcif {
    let options = ParseOptions::default();
    if is_mmcif(data) {
        mmcif::parse_mmcif(data, &options)
    } else {
        pdb::parse_pdb(data, &options)
    }
}

/// mmCIF always opens with a `data_` block; PDB never does.
fn is_mmcif(data: &[u8]) -> bool {
    data.split(|&c| c == b'\n')
        .map(|l| l.trim_ascii())
        .find(|l| !l.is_empty() && !l.starts_with(b"#"))
        .is_some_and(|l| l.starts_with(b"data_"))
}

// Both coarse_grain_with and coarse_grain_pdb_with produce a ParsedMmcif, so the
// downstream bead-building logic is shared here rather than duplicated per format.
fn beads_from_parsed(parsed: &mmcif::ParsedMmcif, policy: &dyn CoarseGrain) -> Vec<Bead> {
    records_to_beads(&parsed.atoms, &parsed.disulfide_bonds, policy)
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

/// Unique residue key for grouping atoms, used in the [`CoarseGrain`] trait.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ResidueKey {
    /// Chain identifier.
    pub chain_id: String,
    /// Residue sequence number.
    pub res_seq: i32,
    /// Insertion code.
    pub i_code: String,
}

/// Convert atom records to coarse-grained beads (geometry only).
fn records_to_beads(
    records: &[AtomRecord],
    disulfide_bonds: &[DisulfideBond],
    policy: &dyn CoarseGrain,
) -> Vec<Bead> {
    // Group atoms by residue
    let mut residue_groups: Vec<(ResidueKey, Vec<&AtomRecord>)> = Vec::new();
    let mut key_to_index: HashMap<ResidueKey, usize> = HashMap::new();

    // Separate metal ions
    let mut metal_beads = Vec::new();

    for record in records {
        if residue::is_metal_ion(record) {
            metal_beads.push(Bead {
                x: record.x,
                y: record.y,
                z: record.z,
                charge: metal_charge(&record.res_name),
                mass: residue::atomic_mass(&record.element),
                res_name: record.res_name.clone(),
                chain_id: record.chain_id.clone(),
                res_seq: record.res_seq,
                bead_type: BeadType::Ion,
            });
            continue;
        }

        if !residue::is_amino_acid(&record.res_name) {
            continue;
        }

        let key = ResidueKey {
            chain_id: record.chain_id.clone(),
            res_seq: record.res_seq,
            i_code: record.i_code.clone(),
        };

        if let Some(&idx) = key_to_index.get(&key) {
            residue_groups[idx].1.push(record);
        } else {
            let idx = residue_groups.len();
            key_to_index.insert(key.clone(), idx);
            residue_groups.push((key, vec![record]));
        }
    }

    debug!(
        "{} residues, {} metal ions",
        residue_groups.len(),
        metal_beads.len()
    );

    let ss_bonded = if disulfide_bonds.is_empty() {
        debug!("No _struct_conn disulfides, using geometric detection");
        find_disulfide_bonds_geometric(&residue_groups)
    } else {
        disulfide_bonds_to_keys(disulfide_bonds)
    };
    if ss_bonded.is_empty() {
        info!("No disulfide bonds detected");
    } else {
        info!("{} disulfide-bonded CYS residues detected", ss_bonded.len());
    }

    let chain_first_last = find_chain_terminals(&residue_groups);

    let mut beads = Vec::new();

    for (key, atoms) in &residue_groups {
        let is_ss_bonded = residue::is_cysteine(&atoms[0].res_name) && ss_bonded.contains(key);

        // Delegate per-residue bead creation to the policy
        beads.extend(policy.residue_to_beads(key, atoms, is_ss_bonded));

        // Terminal beads (shared across all policies)
        if let Some(&(first_idx, last_idx)) = chain_first_last.get(&key.chain_id) {
            let idx = key_to_index[key];
            if idx == first_idx
                && let Some(bead) = make_titratable_bead(key, atoms, &NTERM_GROUP, BeadType::Ntr)
            {
                beads.push(bead);
            }
            if idx == last_idx
                && let Some(bead) = make_titratable_bead(key, atoms, &CTERM_GROUP, BeadType::Ctr)
            {
                beads.push(bead);
            }
        }
    }

    beads.extend(metal_beads);

    let n_titratable = beads.iter().filter(|b| b.bead_type.is_titratable()).count();

    info!(
        "{} residues, {} titratable sites",
        residue_groups.len(),
        n_titratable,
    );

    beads
}

/// Map (chain_id, res_seq) → residue name from backbone/titratable beads.
pub(crate) fn res_name_map(beads: &[Bead]) -> HashMap<(String, i32), String> {
    beads
        .iter()
        .filter(|b| matches!(b.bead_type, BeadType::Residue | BeadType::Titratable))
        .map(|b| ((b.chain_id.clone(), b.res_seq), b.res_name.clone()))
        .collect()
}

/// Look up the titratable group for a bead, if any.
pub(crate) fn titratable_group_for_bead(
    bead: &Bead,
    res_names: &HashMap<(String, i32), String>,
) -> Option<&'static TitratableGroup> {
    match bead.bead_type {
        BeadType::Virtual => res_names
            .get(&(bead.chain_id.clone(), bead.res_seq))
            .and_then(|name| residue::find_titratable_group(name)),
        BeadType::Titratable => residue::find_titratable_group(&bead.res_name),
        BeadType::Ntr => Some(&NTERM_GROUP),
        BeadType::Ctr => Some(&CTERM_GROUP),
        _ => None,
    }
}

/// Compute geometric center (unweighted) and total mass of atoms in a single pass.
/// Uses geometric center rather than mass-weighted center; conventional for CG bead placement.
fn center_and_mass(atoms: &[&AtomRecord]) -> Option<((f64, f64, f64), f64)> {
    if atoms.is_empty() {
        return None;
    }
    let (weighted, mass) = atoms
        .iter()
        .fold(((0.0, 0.0, 0.0), 0.0), |((sx, sy, sz), m), a| {
            let am = residue::atomic_mass(&a.element);
            ((sx + a.x * am, sy + a.y * am, sz + a.z * am), m + am)
        });
    Some((
        (weighted.0 / mass, weighted.1 / mass, weighted.2 / mass),
        mass,
    ))
}

/// Create a titratable bead at the group's charge center (charge = 0.0).
fn make_titratable_bead(
    key: &ResidueKey,
    atoms: &[&AtomRecord],
    group: &TitratableGroup,
    bead_type: BeadType,
) -> Option<Bead> {
    let center_atoms: Vec<&AtomRecord> = atoms
        .iter()
        .filter(|a| group.center_atoms.contains(&a.name.as_str()))
        .copied()
        .collect();
    let ((x, y, z), _mass) = center_and_mass(&center_atoms)?;
    Some(Bead {
        x,
        y,
        z,
        charge: 0.0,
        mass: 0.0, // mass already accounted for in the main residue bead at COM
        // Named by element (O, N, S) to distinguish from backbone beads (which use residue name)
        res_name: group.element.to_string(),
        chain_id: key.chain_id.clone(),
        res_seq: key.res_seq,
        bead_type,
    })
}

/// Convert parsed `_struct_conn` disulfide bonds to a set of residue keys.
fn disulfide_bonds_to_keys(bonds: &[DisulfideBond]) -> HashSet<ResidueKey> {
    bonds
        .iter()
        .flat_map(|bond| {
            [
                ResidueKey {
                    chain_id: bond.chain_id_1.clone(),
                    res_seq: bond.res_seq_1,
                    i_code: String::new(),
                },
                ResidueKey {
                    chain_id: bond.chain_id_2.clone(),
                    res_seq: bond.res_seq_2,
                    i_code: String::new(),
                },
            ]
        })
        .collect()
}

/// Maximum SG-SG distance (Å) to consider a disulfide bond.
/// Typical S-S bond is ~2.05 Å; 2.5 Å allows for crystallographic uncertainty.
const DISULFIDE_CUTOFF: f64 = 2.5;

/// Find CYS residues involved in disulfide bonds by SG-SG proximity.
/// Used as fallback when _struct_conn records are absent from the mmCIF file.
fn find_disulfide_bonds_geometric(
    residue_groups: &[(ResidueKey, Vec<&AtomRecord>)],
) -> HashSet<ResidueKey> {
    let cys_sg: Vec<(&ResidueKey, f64, f64, f64)> = residue_groups
        .iter()
        .filter(|(_, atoms)| residue::is_cysteine(&atoms[0].res_name))
        .filter_map(|(key, atoms)| {
            atoms
                .iter()
                .find(|a| a.name == "SG")
                .map(|sg| (key, sg.x, sg.y, sg.z))
        })
        .collect();

    let mut ss_bonded = HashSet::new();
    for i in 0..cys_sg.len() {
        for j in (i + 1)..cys_sg.len() {
            let dx = cys_sg[i].1 - cys_sg[j].1;
            let dy = cys_sg[i].2 - cys_sg[j].2;
            let dz = cys_sg[i].3 - cys_sg[j].3;
            let dist = dz.mul_add(dz, dx.mul_add(dx, dy * dy)).sqrt();
            if dist < DISULFIDE_CUTOFF {
                ss_bonded.insert(cys_sg[i].0.clone());
                ss_bonded.insert(cys_sg[j].0.clone());
            }
        }
    }
    ss_bonded
}

/// Find first and last residue index for each chain.
fn find_chain_terminals(
    residue_groups: &[(ResidueKey, Vec<&AtomRecord>)],
) -> HashMap<String, (usize, usize)> {
    let mut terminals: HashMap<String, (usize, usize)> = HashMap::new();
    for (idx, (key, _)) in residue_groups.iter().enumerate() {
        terminals
            .entry(key.chain_id.clone())
            .and_modify(|(_, last)| *last = idx)
            .or_insert((idx, idx));
    }
    terminals
}

/// Common formal charges for metal ions.
fn metal_charge(res_name: &str) -> f64 {
    match res_name {
        "ZN" | "MG" | "CA" | "MN" | "CU" | "CO" | "NI" | "CD" => 2.0,
        "FE" => 3.0, // Fe3+ more common in proteins
        "NA" | "K" => 1.0,
        _ => 0.0,
    }
}

// ---------------------------------------------------------------------------
// Public formatters
// ---------------------------------------------------------------------------

/// Format beads as plain XYZ string (name x y z).
/// Fails if `names` isn't one-to-one with `beads`.
pub fn format_xyz(beads: &[Bead], names: &[String], comment: &str) -> Result<String, String> {
    check_names_match(beads, names)?;
    let mut out = String::new();
    writeln!(out, "{}", beads.len()).expect("writing to String is infallible");
    writeln!(out, "{comment}").expect("writing to String is infallible");
    for (b, name) in beads.iter().zip(names) {
        writeln!(out, "{:<5} {:>10.4} {:>10.4} {:>10.4}", name, b.x, b.y, b.z)
            .expect("writing to String is infallible");
    }
    Ok(out)
}

/// Per-bead names must pair up with beads, e.g. from `Topology::bead_names`.
pub fn check_names_match(beads: &[Bead], names: &[String]) -> Result<(), String> {
    if beads.len() == names.len() {
        Ok(())
    } else {
        Err(format!(
            "{} beads but {} names; names must be one per bead",
            beads.len(),
            names.len()
        ))
    }
}

/// Format topology as YAML with unique atom types and optional force field parameters.
pub fn format_topology(
    topo: &topology::Topology,
    ff: Option<&dyn forcefield::ForceField>,
    multi_bead: bool,
) -> String {
    let label = if multi_bead { "multi" } else { "single" };
    let mut out = format!("# model: {label}\natoms:\n");
    let kinds = model::kinds_of(topo, ff);
    for (k, _) in &kinds {
        let sc_comment = if multi_bead && k.bead_type == BeadType::Virtual {
            " # virtual titratable site"
        } else {
            ""
        };
        let mut ff_fields = String::new();
        for (key, value) in [
            ("σ: ", k.sigma),
            ("ε: ", k.epsilon),
            ("hydrophobicity: !Lambda ", k.lambda),
        ] {
            if let Some(v) = value {
                write!(ff_fields, ", {key}{v}").expect("writing to String is infallible");
            }
        }
        writeln!(
            out,
            "  - {{charge: {:.4}, mass: {:.2}, name: {}{}}}{}",
            k.charge, k.mass, k.name, ff_fields, sc_comment,
        )
        .expect("writing to String is infallible");
    }

    if let Some(f) = ff {
        let ff_types: Vec<_> = kinds
            .iter()
            .filter_map(|(k, p)| Some((k.name.as_str(), k.charge, (*p)?)))
            .collect();
        out.push_str(&f.nonbonded_yaml(&ff_types));
    }

    out
}

/// XYZ and topology YAML for one coarse-grained molecule.
pub struct CgOutput {
    /// Bead coordinates in XYZ format.
    pub xyz: String,
    /// Faunus topology YAML with force-field parameters.
    pub topology: String,
}

/// Several coarse-grained molecules sharing one topology.
pub struct CgSystem {
    /// Bead coordinates in XYZ format, one per input.
    pub xyz: Vec<String>,
    /// Faunus topology YAML covering the bead types of all inputs.
    pub topology: String,
    /// Bead kinds and pair rules of all inputs; names match the XYZ.
    pub model: model::CgModel,
}

/// Run the full coarse-graining pipeline in memory.
///
/// Detects PDB vs mmCIF from `is_pdb`, coarse-grains with the given policy and
/// computes charges via MC titration.
#[allow(clippy::too_many_arguments)]
pub fn coarse_grain_to_strings(
    reader: impl BufRead,
    is_pdb: bool,
    charge_calc: &ChargeCalc,
    model: &str,
    policy: &dyn CoarseGrain,
    merge_tolerance: f64,
    scaling: forcefield::HydrophobicScaling,
    chains: &[impl AsRef<str>],
) -> Result<CgOutput, String> {
    let mut system = coarse_grain_jointly(
        [(reader, is_pdb)],
        charge_calc,
        model,
        policy,
        merge_tolerance,
        scaling,
        chains,
    )?;
    Ok(CgOutput {
        xyz: system.xyz.remove(0),
        topology: system.topology,
    })
}

/// [`coarse_grain_to_strings`] for several molecules at once.
///
/// Pair potentials are written only for bead types in the topology, so molecules
/// meant to interact must share one; separate topologies would leave cross pairs
/// unparameterised. Each molecule is titrated on its own.
#[allow(clippy::too_many_arguments)]
pub fn coarse_grain_jointly<R: BufRead>(
    inputs: impl IntoIterator<Item = (R, bool)>,
    charge_calc: &ChargeCalc,
    model: &str,
    policy: &dyn CoarseGrain,
    merge_tolerance: f64,
    scaling: forcefield::HydrophobicScaling,
    chains: &[impl AsRef<str>],
) -> Result<CgSystem, String> {
    let ff = forcefield::from_name(model, scaling)?;
    charge_calc.log_conditions();
    let molecules: Vec<Vec<Bead>> = inputs
        .into_iter()
        .map(|(reader, is_pdb)| {
            let beads = if is_pdb {
                coarse_grain_pdb_with(reader, policy)
            } else {
                coarse_grain_with(reader, policy)
            };
            let beads = filter_chains(beads, chains);
            charge_calc.run(&beads).apply(&beads)
        })
        .collect();
    assemble_system(&molecules, ff.as_deref(), merge_tolerance)
}

/// Titrated molecules → one shared topology, as [`coarse_grain_jointly`] ends.
///
/// For callers that titrate themselves, e.g. incrementally with [`ChargeCalc::start`].
/// Beads whose charges differ by less than `merge_tolerance` share an atom kind.
pub fn assemble_system(
    molecules: &[Vec<Bead>],
    ff: Option<&dyn forcefield::ForceField>,
    merge_tolerance: f64,
) -> Result<CgSystem, String> {
    let all = molecules.concat();
    let topo = topology::Topology::new(&all, merge_tolerance);
    let multi_bead = all.iter().any(|b| b.bead_type == BeadType::Virtual);

    let mut names = topo.bead_names();
    let xyz = molecules
        .iter()
        .map(|beads| {
            let (own, rest) = names.split_at(beads.len());
            names = rest;
            format_xyz(beads, own, "generated by cgkitten")
        })
        .collect::<Result<_, _>>()?;

    Ok(CgSystem {
        xyz,
        topology: format_topology(&topo, ff, multi_bead),
        model: model::CgModel::from_topology(&topo, ff)?,
    })
}

/// [`coarse_grain_to_strings`], written to `xyz_path` and `topology_path`.
#[allow(clippy::too_many_arguments)]
pub fn coarse_grain_to_files(
    reader: impl BufRead,
    is_pdb: bool,
    charge_calc: &ChargeCalc,
    model: &str,
    policy: &dyn CoarseGrain,
    merge_tolerance: f64,
    scaling: forcefield::HydrophobicScaling,
    chains: &[impl AsRef<str>],
    xyz_path: impl AsRef<Path>,
    topology_path: impl AsRef<Path>,
) -> Result<(), String> {
    let out = coarse_grain_to_strings(
        reader,
        is_pdb,
        charge_calc,
        model,
        policy,
        merge_tolerance,
        scaling,
        chains,
    )?;
    for (path, content) in [
        (xyz_path.as_ref(), &out.xyz),
        (topology_path.as_ref(), &out.topology),
    ] {
        std::fs::write(path, content)
            .map_err(|e| format!("Failed to write {}: {e}", path.display()))?;
        info!("Wrote {}", path.display());
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    const TEST_CIF: &str = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N ALA A 1 0.000 0.000 0.000 N . 1
ATOM 2 CA ALA A 1 1.458 0.000 0.000 C . 1
ATOM 3 C ALA A 1 2.400 -1.100 0.000 C . 1
ATOM 4 O ALA A 1 2.200 -2.300 0.000 O . 1
ATOM 5 CB ALA A 1 2.000 1.000 0.000 C . 1
ATOM 6 N GLU A 2 3.600 -0.500 0.000 N . 1
ATOM 7 CA GLU A 2 4.900 -1.100 0.000 C . 1
ATOM 8 C GLU A 2 5.800 -2.200 0.000 C . 1
ATOM 9 O GLU A 2 5.600 -3.400 0.000 O . 1
ATOM 10 OXT GLU A 2 6.800 -1.800 0.500 O . 1
ATOM 11 CB GLU A 2 5.500 -0.500 1.200 C . 1
ATOM 12 CG GLU A 2 6.800 -1.000 1.800 C . 1
ATOM 13 CD GLU A 2 7.200 -0.200 3.000 C . 1
ATOM 14 OE1 GLU A 2 6.500 0.700 3.400 O . 1
ATOM 15 OE2 GLU A 2 8.200 -0.500 3.700 O . 1
HETATM 99 ZN ZN A 100 5.000 5.000 5.000 ZN . 1
"#;

    #[test]
    fn coarse_grain_basic() {
        let beads = coarse_grain(TEST_CIF.as_bytes());

        // ALA backbone + NTR + GLU backbone + CTR + GLU sidechain + ZN ion = 6 beads
        assert_eq!(beads.len(), 6, "beads: {beads:#?}");

        // ALA backbone has zero charge
        let ala = &beads[0];
        assert_eq!(ala.res_name, "ALA");
        assert_eq!(ala.bead_type, BeadType::Residue);
        assert!(ala.charge.abs() < 1e-10);

        // GLU sidechain bead exists, named by element
        let glu_sc = beads
            .iter()
            .find(|b| b.bead_type == BeadType::Virtual && b.res_seq == 2)
            .unwrap();
        assert_eq!(glu_sc.res_name, "O");

        // ZN ion has formal charge
        let zn = beads.iter().find(|b| b.res_name == "ZN").unwrap();
        assert_eq!(zn.bead_type, BeadType::Ion);
        assert!((zn.charge - 2.0).abs() < 1e-10);
    }

    #[test]
    fn charge_calc_hh() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let result = ChargeCalc::new().run(&beads);
        let charged = result.apply(&beads);

        // GLU sidechain should have negative charge at pH 7
        let glu_sc = charged
            .iter()
            .find(|b| b.bead_type == BeadType::Virtual && b.res_seq == 2)
            .unwrap();
        assert!(
            glu_sc.charge < -0.9,
            "GLU sidechain charge at pH 7: {}",
            glu_sc.charge
        );

        // NTR bead positive at pH 7
        let ntr = charged
            .iter()
            .find(|b| b.bead_type == BeadType::Ntr)
            .unwrap();
        assert!(ntr.charge > 0.9, "NTR charge at pH 7: {}", ntr.charge);

        // CTR bead negative at pH 7
        let ctr = charged
            .iter()
            .find(|b| b.bead_type == BeadType::Ctr)
            .unwrap();
        assert!(ctr.charge < -0.9, "CTR charge at pH 7: {}", ctr.charge);

        // Backbone beads should have zero charge
        assert!(
            charged
                .iter()
                .filter(|b| b.bead_type == BeadType::Residue)
                .all(|b| b.charge.abs() < 1e-10),
            "backbone beads should have zero charge"
        );
    }

    #[test]
    fn pka_builder_validates() {
        // Rules are tested on PkaOverrides; this checks the builder forwards them
        let calc = ChargeCalc::new().with_pka("ctr", 3.1).unwrap();
        assert!(calc.pka_overrides.to_string().ends_with("CTR=3.10"));
        assert!(ChargeCalc::new().with_pka("FOO", 4.0).is_err());
    }

    #[test]
    fn pka_override_changes_charge() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let ctr_charge = |calc: ChargeCalc| {
            let charges = calc.run(&beads).apply(&beads);
            charges
                .iter()
                .find(|b| b.bead_type == BeadType::Ctr)
                .unwrap()
                .charge
        };
        let default = ctr_charge(ChargeCalc::new());
        let shifted = ctr_charge(ChargeCalc::new().with_pka("CTR", 7.0).unwrap());
        assert!(default < -0.99, "CTR default: {default}");
        assert!((shifted + 0.5).abs() < 1e-10, "CTR at pKa=pH: {shifted}");
    }

    #[test]
    fn terminal_beads_created() {
        let beads = coarse_grain(TEST_CIF.as_bytes());

        let ntr = beads.iter().find(|b| b.bead_type == BeadType::Ntr).unwrap();
        assert_eq!(ntr.res_seq, 1);

        let ctr = beads.iter().find(|b| b.bead_type == BeadType::Ctr).unwrap();
        assert_eq!(ctr.res_seq, 2);
    }

    #[test]
    fn sidechain_bead_has_zero_mass() {
        // The charged sidechain bead must have mass 0.0 — its atoms are already
        // counted in the main residue bead placed at the COM.
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let sc_beads: Vec<_> = beads
            .iter()
            .filter(|b| b.bead_type == BeadType::Virtual)
            .collect();
        assert!(!sc_beads.is_empty(), "expected at least one sidechain bead");
        for b in &sc_beads {
            assert_eq!(
                b.mass, 0.0,
                "sidechain bead {}:{} has non-zero mass {}",
                b.chain_id, b.res_seq, b.mass
            );
        }
    }

    #[test]
    fn backbone_bead_at_com() {
        // ALA has atoms of different elements (N, C, O) so geometric center != COM.
        // This test would fail if center_and_mass used unweighted averaging.
        // Expected COM computed from TEST_CIF atom coordinates and IUPAC masses.
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let ala = beads
            .iter()
            .find(|b| b.bead_type == BeadType::Residue && b.res_seq == 1)
            .unwrap();
        assert!((ala.x - 1.598423).abs() < 1e-4, "ALA COM x: {}", ala.x);
        assert!((ala.y - (-0.575399)).abs() < 1e-4, "ALA COM y: {}", ala.y);
        assert!(ala.z.abs() < 1e-10, "ALA COM z: {}", ala.z);
    }

    #[test]
    fn sidechain_bead_position() {
        // GLU sidechain center atoms (OE1, OE2) are both oxygen — same mass —
        // so geometric center and COM coincide. This test checks the position
        // but does NOT verify mass-weighting; see backbone_bead_at_com for that.
        let beads = coarse_grain(TEST_CIF.as_bytes());

        let glu_sc = beads
            .iter()
            .find(|b| b.bead_type == BeadType::Virtual && b.res_seq == 2)
            .unwrap();
        assert!((glu_sc.x - 7.35).abs() < 0.01, "GLU SC x: {}", glu_sc.x);
        assert!((glu_sc.y - 0.1).abs() < 0.01, "GLU SC y: {}", glu_sc.y);
        assert!((glu_sc.z - 3.55).abs() < 0.01, "GLU SC z: {}", glu_sc.z);
    }

    #[test]
    fn water_and_nonprotein_removed() {
        let cif = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 CA ALA A 1 1.0 2.0 3.0 C . 1
HETATM 2 O HOH B 1 4.0 5.0 6.0 O . 1
HETATM 3 C1 LIG C 1 7.0 8.0 9.0 C . 1
"#;
        let beads = coarse_grain(cif.as_bytes());
        assert_eq!(beads.len(), 1);
        assert_eq!(beads[0].res_name, "ALA");
    }

    #[test]
    fn struct_conn_disulfide_suppresses_titration() {
        let cif = r#"
data_test
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_seq_id
disulf1 disulf A 5 A 20
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N CYS A 5 0.000 0.000 0.000 N . 1
ATOM 2 CA CYS A 5 1.458 0.000 0.000 C . 1
ATOM 3 SG CYS A 5 3.500 1.500 0.000 S . 1
ATOM 4 N CYS A 20 50.000 50.000 50.000 N . 1
ATOM 5 CA CYS A 20 51.458 50.000 50.000 C . 1
ATOM 6 SG CYS A 20 53.500 51.500 50.000 S . 1
"#;
        let beads = coarse_grain(cif.as_bytes());
        assert_eq!(beads.len(), 3, "beads: {beads:#?}");
        assert!(!beads.iter().any(|b| b.bead_type == BeadType::Virtual));
    }

    #[test]
    fn disulfide_bonded_cys_not_titrated() {
        let cif = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N CYS A 5 0.000 0.000 0.000 N . 1
ATOM 2 CA CYS A 5 1.458 0.000 0.000 C . 1
ATOM 3 CB CYS A 5 2.000 1.200 0.000 C . 1
ATOM 4 SG CYS A 5 3.500 1.500 0.000 S . 1
ATOM 5 N CYS A 20 5.000 0.000 0.000 N . 1
ATOM 6 CA CYS A 20 6.458 0.000 0.000 C . 1
ATOM 7 CB CYS A 20 7.000 1.200 0.000 C . 1
ATOM 8 SG CYS A 20 5.500 1.500 0.000 S . 1
"#;
        let beads = coarse_grain(cif.as_bytes());
        assert_eq!(beads.len(), 3, "beads: {beads:#?}");
        assert!(!beads.iter().any(|b| b.bead_type == BeadType::Virtual));
        let cys = |b: &&Bead| b.bead_type == BeadType::Residue;
        assert!(beads.iter().filter(cys).all(|b| b.res_name == "CYX"));

        let beads = coarse_grain_with(cif.as_bytes(), &SingleBead);
        assert!(beads.iter().all(|b| b.bead_type != BeadType::Titratable));
        assert!(beads.iter().filter(cys).all(|b| b.res_name == "CYX"));
    }

    #[test]
    fn input_cyx_kept_and_not_titrated() {
        // Partner absent (e.g. other chain filtered out): trust the input label.
        let cif = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N CYX A 5 0.000 0.000 0.000 N . 1
ATOM 2 CA CYX A 5 1.458 0.000 0.000 C . 1
ATOM 3 CB CYX A 5 2.000 1.200 0.000 C . 1
ATOM 4 SG CYX A 5 3.500 1.500 0.000 S . 1
"#;
        let beads = coarse_grain_with(cif.as_bytes(), &SingleBead);
        let cyx: Vec<_> = beads.iter().filter(|b| b.res_name == "CYX").collect();
        assert_eq!(cyx.len(), 1, "beads: {beads:#?}");
        assert_eq!(cyx[0].bead_type, BeadType::Residue);
    }

    #[test]
    fn empty_residue_gives_no_beads() {
        let key = ResidueKey {
            chain_id: "A".into(),
            res_seq: 1,
            i_code: String::new(),
        };
        assert!(MultiBead.residue_to_beads(&key, &[], false).is_empty());
        assert!(SingleBead.residue_to_beads(&key, &[], false).is_empty());
    }

    #[test]
    fn format_xyz_rejects_name_mismatch() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        assert!(format_xyz(&beads, &[], "").is_err());
    }

    #[test]
    fn free_cys_titrates() {
        let cif = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N CYS A 5 0.000 0.000 0.000 N . 1
ATOM 2 CA CYS A 5 1.458 0.000 0.000 C . 1
ATOM 3 CB CYS A 5 2.000 1.200 0.000 C . 1
ATOM 4 SG CYS A 5 3.500 1.500 0.000 S . 1
"#;
        let beads = coarse_grain(cif.as_bytes());
        assert_eq!(beads.len(), 3, "beads: {beads:#?}");
        assert!(beads.iter().any(|b| b.bead_type == BeadType::Virtual));
        assert!(!beads.iter().any(|b| b.res_name == "CYX"));
    }

    #[test]
    fn terminal_with_titratable_sidechain() {
        let cif = r#"
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.type_symbol
_atom_site.label_alt_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N LYS A 1 0.000 0.000 0.000 N . 1
ATOM 2 CA LYS A 1 1.458 0.000 0.000 C . 1
ATOM 3 C LYS A 1 2.400 -1.100 0.000 C . 1
ATOM 4 O LYS A 1 2.200 -2.300 0.000 O . 1
ATOM 5 CB LYS A 1 2.000 1.200 0.000 C . 1
ATOM 6 CG LYS A 1 3.500 1.500 0.000 C . 1
ATOM 7 CD LYS A 1 5.000 1.200 0.000 C . 1
ATOM 8 CE LYS A 1 6.500 1.500 0.000 C . 1
ATOM 9 NZ LYS A 1 8.000 1.200 0.000 N . 1
ATOM 10 N ALA A 2 3.600 -0.500 0.000 N . 1
ATOM 11 CA ALA A 2 4.900 -1.100 0.000 C . 1
ATOM 12 C ALA A 2 5.800 -2.200 0.000 C . 1
ATOM 13 O ALA A 2 5.600 -3.400 0.000 O . 1
ATOM 14 OXT ALA A 2 6.800 -1.800 0.500 O . 1
"#;
        let beads = coarse_grain(cif.as_bytes());

        // LYS backbone + NTR(N) + sidechain(N at NZ) + ALA backbone + CTR(O) = 5
        assert_eq!(beads.len(), 5, "beads: {beads:#?}");

        let lys_beads: Vec<_> = beads.iter().filter(|b| b.res_seq == 1).collect();
        assert_eq!(
            lys_beads.len(),
            3,
            "LYS should have 3 beads: {lys_beads:#?}"
        );
        assert!(lys_beads.iter().any(|b| b.bead_type == BeadType::Residue));
        assert!(lys_beads.iter().any(|b| b.bead_type == BeadType::Ntr));
        assert!(lys_beads.iter().any(|b| b.bead_type == BeadType::Virtual));

        // NTR bead at N atom position
        let ntr = lys_beads
            .iter()
            .find(|b| b.bead_type == BeadType::Ntr)
            .unwrap();
        assert_eq!(ntr.res_name, "N");
        assert!((ntr.x - 0.0).abs() < 0.01);

        // Sidechain bead at NZ position
        let sc = lys_beads
            .iter()
            .find(|b| b.bead_type == BeadType::Virtual)
            .unwrap();
        assert_eq!(sc.res_name, "N");
        assert!((sc.x - 8.0).abs() < 0.01);
    }

    #[test]
    fn multipole_moments() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let result = ChargeCalc::new().run(&beads);

        // Independent sites: capacitance is the sum of site variances
        let m = &result.multipole;
        let site_sum: f64 = result.charge_variance.iter().sum();
        assert!((m.capacitance() - site_sum).abs() < 1e-10);
        assert!(m.dipole_sq >= m.dipole * m.dipole);
        assert!(m.quadrupole_sq >= m.quadrupole * m.quadrupole);
    }

    #[test]
    fn atoms_are_read_from_either_format_without_water() {
        let pdb = "\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C
HETATM    3  O   HOH A 101       5.000   5.000   5.000  1.00  0.00           O
END
";
        let atoms = atoms_bytes(pdb.as_bytes());
        assert_eq!(atoms.len(), 2);
        assert_eq!(atoms[1].name, "CA");
        assert_eq!((atoms[1].chain_id.as_str(), atoms[1].res_seq), ("A", 1));
        assert!(!atoms_bytes(TEST_CIF.as_bytes()).is_empty());
    }

    #[test]
    fn detects_format_from_content() {
        let cif = coarse_grain_bytes(TEST_CIF.as_bytes(), &MultiBead);
        assert_eq!(cif.len(), coarse_grain(TEST_CIF.as_bytes()).len());
        assert!(!is_mmcif(b"HEADER    PROTEIN\nATOM      1  N   ALA A   1"));
        assert!(is_mmcif(b"# comment\n\ndata_1ABC\n"));
    }

    #[test]
    fn mc_keeps_fixed_ion_charges() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let result = ChargeCalc::new().mc(200).run(&beads);
        let zn = beads.iter().position(|b| b.res_name == "ZN").unwrap();
        assert_eq!(result.charges[zn], 2.0);
        assert_eq!(result.charge_variance[zn], 0.0);
        let sum: f64 = result.charges.iter().sum();
        assert!((result.multipole.charge - sum).abs() < 1e-9);
    }

    #[test]
    fn moments_do_not_depend_on_frame() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let shifted: Vec<Bead> = beads
            .iter()
            .map(|b| Bead {
                x: b.x + 100.0,
                y: b.y - 50.0,
                ..b.clone()
            })
            .collect();
        for calc in [ChargeCalc::new(), ChargeCalc::new().mc(500)] {
            let a = calc.start(&beads, 1).finish().multipole;
            let b = calc.start(&shifted, 1).finish().multipole;
            assert!((a.dipole - b.dipole).abs() < 1e-8);
            assert!((a.quadrupole - b.quadrupole).abs() < 1e-8);
        }
    }

    #[test]
    fn chunked_titration_matches_single_run() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let calc = ChargeCalc::new().mc(1000).snapshots(4);
        let whole = calc.start(&beads, 7).finish();
        let mut chunked = calc.start(&beads, 7);
        let mut steps = 0;
        while !chunked.advance(77) {
            steps += 1;
            assert!(chunked.progress() < 1.0);
        }
        assert!(steps > 1);
        let chunked = chunked.finish();
        assert_eq!(whole.charges, chunked.charges);
        assert_eq!(whole.multipole.quadrupole, chunked.multipole.quadrupole);
        assert_eq!(chunked.snapshots.len(), 4);
        assert!(chunked.snapshots.iter().all(|s| s.len() == beads.len()));
    }

    /// |μ(⟨q⟩)| < ⟨|μ|⟩ < √⟨μ²⟩ (Jensen, strict as sites fluctuate): HH's ⟨μ⟩
    /// averages configurations, as MC's does, rather than taking the mean charges.
    #[test]
    fn hh_dipole_averages_configurations() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let result = ChargeCalc::new().ph(7.0).start(&beads, 1).finish();
        let mass: f64 = beads.iter().map(|b| b.mass).sum();
        let com = [0, 1, 2].map(|k| {
            beads
                .iter()
                .map(|b| b.mass * [b.x, b.y, b.z][k])
                .sum::<f64>()
                / mass
        });
        let of_mean = [0, 1, 2]
            .map(|k| {
                (beads.iter().zip(&result.charges))
                    .map(|(b, q)| q * ([b.x, b.y, b.z][k] - com[k]))
                    .sum::<f64>()
            })
            .iter()
            .map(|c| c * c)
            .sum::<f64>()
            .sqrt();
        let m = &result.multipole;
        assert!(
            m.dipole > of_mean * 1.0001,
            "⟨|μ|⟩ {} vs |μ(⟨q⟩)| {of_mean}",
            m.dipole
        );
        assert!(m.dipole < m.dipole_sq.sqrt());
        assert!(m.quadrupole < m.quadrupole_sq.sqrt());
    }

    #[test]
    fn hh_snapshots_are_discrete_states() {
        let beads = coarse_grain(TEST_CIF.as_bytes());
        let result = ChargeCalc::new()
            .ph(4.0)
            .snapshots(8)
            .start(&beads, 3)
            .finish();
        assert_eq!(result.snapshots.len(), 8);
        for snap in &result.snapshots {
            assert!(snap.iter().all(|q| (q - q.round()).abs() < 1e-12));
        }
    }
}
