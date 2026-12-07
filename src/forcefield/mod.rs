//! Force field models for coarse-grained beads.
//!
//! Each model implements the `ForceField` trait to provide per-residue parameters and
//! pair rules as data; [`crate::model`] carries them to consumers.

mod calvados3;
mod kimhummer;
mod pasquier;

use crate::model::{MixedDefault, PairPotential};
use crate::{BeadType, residue};
pub use calvados3::Calvados3;
use interatomic::Cutoff as _;
pub use kimhummer::KimHummer;
pub use pasquier::Pasquier;

/// Interaction range (Å) of the Kim–Hummer and Pasquier pair potentials; zero beyond.
/// A finite range lets consumers spline and cull pairs without a cutoff of their own.
/// Provisional: the published models are untruncated, and B₂ still drifts past 30 Å.
pub const MODEL_RANGE: f64 = 30.0;

/// Per-bead force field parameters.
#[derive(Clone, Copy)]
pub struct BeadParams {
    /// Residue mass (Da). 0.0 for site beads whose mass is carried by the backbone bead.
    pub mass: f64,
    /// Lennard-Jones diameter σ (Å).
    pub sigma: f64,
    /// Lennard-Jones well depth ε (kJ/mol).
    pub epsilon: f64,
    /// Hydrophobicity parameter λ (Ashbaugh-Hatch). Zero for non-AH models.
    pub lambda: f64,
    /// Residue the parameters came from; `None` for sites. Pair lookups use this,
    /// since type names may be variants (CYX) or charge clusters (TYR1).
    pub residue: Option<&'static str>,
}

impl BeadParams {
    fn is_hydrophobic(&self) -> bool {
        self.residue
            .is_some_and(|r| residue::HYDROPHOBIC_RESIDUES.contains(&r))
    }
}

/// σ, ε and λ a model assigns per kind, as inputs to mixing; `None` where it has none.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct KindParams {
    /// Diameter σ (Å).
    pub sigma: Option<f64>,
    /// Well depth ε (kJ/mol).
    pub epsilon: Option<f64>,
    /// Ashbaugh–Hatch hydrophobicity λ.
    pub lambda: Option<f64>,
}

/// Mixed default and explicit pairs, by index into the kinds given to
/// [`ForceField::pair_rules`].
pub type PairRules = (Option<MixedDefault>, Vec<((usize, usize), PairPotential)>);

/// A force field model provides parameters for coarse-grained beads and their pair rules.
pub trait ForceField {
    /// Look up parameters for a bead by standard residue name and type.
    fn params(&self, res_name: &str, bead_type: BeadType) -> Option<BeadParams>;

    /// Per-kind parameters that mixing reads.
    fn kind_params(&self, params: &BeadParams) -> KindParams;

    /// Pair rules for kinds with the given parameters; indices refer to `kinds`.
    fn pair_rules(&self, kinds: &[BeadParams]) -> PairRules;

    /// Complete `\nsystem:\n  energy:\n    - !Nonbonded\n...` YAML block.
    /// `types` provides (name, charge, params) for each atom type in the system.
    fn nonbonded_yaml(&self, types: &[(&str, f64, BeadParams)]) -> String;

    /// Interaction range (Å) of every emitted short-range pair; zero beyond.
    fn range(&self) -> f64;
}

/// Every unordered pair `i ≤ j` of `kinds` with the potential `pair` gives it.
fn all_pairs(
    kinds: &[BeadParams],
    pair: impl Fn(&BeadParams, &BeadParams) -> PairPotential,
) -> Vec<((usize, usize), PairPotential)> {
    let mut pairs = Vec::with_capacity(kinds.len() * (kinds.len() + 1) / 2);
    for (i, a) in kinds.iter().enumerate() {
        for (j, b) in kinds.iter().enumerate().skip(i) {
            pairs.push(((i, j), pair(a, b)));
        }
    }
    pairs
}

/// A model's own constants always form a valid potential.
fn valid(potential: Result<PairPotential, String>) -> PairPotential {
    potential.expect("model ranges are positive constants")
}

/// Pair sections split by charge: neutral pairs under `replace:` skip a redundant
/// Coulomb(0×0); charged pairs under `append:` inherit Coulomb from the input's default.
fn charge_split_pairs_yaml(
    types: &[(&str, f64, BeadParams)],
    pairs: &[((usize, usize), PairPotential)],
) -> String {
    let mut replace = String::new();
    let mut append = String::new();
    for ((i, j), potential) in pairs {
        let (na, qa, _) = types[*i];
        let (nb, qb, _) = types[*j];
        let (tag, fields, range) = match potential {
            PairPotential::AshbaughHatch(p) => (
                "AshbaughHatch",
                format!(
                    "sigma: {}, epsilon: {:.4}, lambda: {:?}",
                    p.lennard_jones().sigma(),
                    p.lennard_jones().epsilon(),
                    p.lambda()
                ),
                p.cutoff(),
            ),
            PairPotential::KimHummer(p) => (
                "KimHummer",
                format!("sigma: {}, epsilon: {:.4}", p.sigma(), p.epsilon()),
                p.cutoff(),
            ),
        };
        let section = if qa.abs() < f64::EPSILON && qb.abs() < f64::EPSILON {
            &mut replace
        } else {
            &mut append
        };
        section.push_str(&format!(
            "        [{na}, {nb}]:\n          - !{tag} {{{fields}, cutoff: {range}}}\n"
        ));
    }
    let mut yaml = "\nsystem:\n  energy:\n    - !Nonbonded\n".to_string();
    for (name, body) in [("replace", replace), ("append", append)] {
        if !body.is_empty() {
            yaml.push_str(&format!("      {name}:\n{body}"));
        }
    }
    yaml
}

/// Parameters of each type, in order, for [`ForceField::pair_rules`].
fn params_of(types: &[(&str, f64, BeadParams)]) -> Vec<BeadParams> {
    types.iter().map(|&(_, _, p)| p).collect()
}

/// Hydrophobic scaling policy for nonbonded pair overrides.
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub enum HydrophobicScaling {
    /// No scaling applied.
    #[default]
    NoScale,
    /// Scale the λ (hydrophobicity) parameter by the given factor.
    ScaleLambda(f64),
    /// Scale the ε (well depth) parameter by the given factor.
    ScaleEpsilon(f64),
}

impl std::str::FromStr for HydrophobicScaling {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if let Some(rest) = s.strip_prefix("lambda:") {
            return rest
                .parse::<f64>()
                .map(Self::ScaleLambda)
                .map_err(|e| format!("bad lambda value: {e}"));
        }
        if let Some(rest) = s.strip_prefix("epsilon:") {
            return rest
                .parse::<f64>()
                .map(Self::ScaleEpsilon)
                .map_err(|e| format!("bad epsilon value: {e}"));
        }
        Err(format!("expected 'lambda:<f>' or 'epsilon:<f>'; got '{s}'"))
    }
}

impl std::fmt::Display for HydrophobicScaling {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            HydrophobicScaling::NoScale => f.write_str("none"),
            HydrophobicScaling::ScaleLambda(c) => write!(f, "lambda×{c}"),
            HydrophobicScaling::ScaleEpsilon(c) => write!(f, "epsilon×{c}"),
        }
    }
}

/// Create a force field model by name.
///
/// `scaling` is passed to models that support hydrophobic pair scaling.
/// Returns `Err` if the scaling is incompatible with the model.
/// Returns `Ok(None)` for unknown names (use `"none"` to explicitly opt out).
pub fn from_name(
    name: &str,
    scaling: HydrophobicScaling,
) -> Result<Option<Box<dyn ForceField>>, String> {
    match name {
        "calvados3" => Ok(Some(Box::new(Calvados3::new(scaling)))),
        "kimhummer" | "kh" => {
            if matches!(scaling, HydrophobicScaling::ScaleLambda(_)) {
                return Err(
                    "lambda scaling is not supported for Kim-Hummer (use epsilon:<factor>)"
                        .to_string(),
                );
            }
            Ok(Some(Box::new(KimHummer::new(scaling))))
        }
        "pasquier" => {
            if matches!(scaling, HydrophobicScaling::ScaleLambda(_)) {
                return Err(
                    "lambda scaling is not supported for Pasquier (use epsilon:<factor>)"
                        .to_string(),
                );
            }
            Ok(Some(Box::new(Pasquier::new(scaling))))
        }
        "none" => Ok(None),
        _ => Err(format!(
            "unknown force field model: '{name}' (available: calvados3, kimhummer/kh, pasquier, none)"
        )),
    }
}
