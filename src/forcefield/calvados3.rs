//! Calvados 3 coarse-grained amino acid model.
//!
//! Parameters from <https://doi.org/10.1093/database/baz024>.

use super::{BeadParams, ForceField, HydrophobicScaling, KindParams, PairRules, params_of, valid};
use crate::BeadType;
use crate::model::{MixedDefault, PairPotential};
use interatomic::CombinationRule;

/// Calvados 3 force field with optional hydrophobic pair scaling.
pub struct Calvados3 {
    scaling: HydrophobicScaling,
}

impl Calvados3 {
    /// Create with the given hydrophobic pair scaling policy.
    pub fn new(scaling: HydrophobicScaling) -> Self {
        Self { scaling }
    }
}

/// Published Ashbaugh-Hatch range (Å).
const RANGE: f64 = 20.0;

// Masses are free amino acid mass minus one water (18.02 Da) per peptide bond.
const RESIDUES: &[(&str, f64, f64, f64, f64)] = &[
    ("ALA", 71.07, 0.3377244362031627, 5.04, 0.8368),
    ("ARG", 156.19, 0.7407902764839954, 6.56, 0.8368),
    ("ASN", 114.10, 0.3706962163690402, 5.68, 0.8368),
    ("ASP", 115.09, 0.092587557536158, 5.58, 0.8368),
    ("CYS", 103.14, 0.5922529084601322, 5.48, 0.8368),
    ("GLN", 128.13, 0.3143449791669133, 6.02, 0.8368),
    ("GLU", 129.11, 0.000249590539426, 5.92, 0.8368),
    ("GLY", 57.05, 0.7538308115197386, 4.50, 0.8368),
    ("HIS", 137.14, 0.4087176216525476, 6.08, 0.8368),
    ("ILE", 113.16, 0.5130398874425708, 6.18, 0.8368),
    ("LEU", 113.16, 0.5548615312993875, 6.18, 0.8368),
    ("LYS", 128.17, 0.1380602542039267, 6.36, 0.8368),
    ("MET", 131.20, 0.5170874160398543, 6.18, 0.8368),
    ("PHE", 147.18, 0.8906449355499866, 6.36, 0.8368),
    ("PRO", 97.12, 0.3469777523519372, 5.56, 0.8368),
    ("SER", 87.08, 0.4473142572693176, 5.18, 0.8368),
    ("THR", 101.11, 0.2672387936544146, 5.62, 0.8368),
    ("TRP", 186.22, 1.033450123574512, 6.78, 0.8368),
    ("TYR", 163.18, 0.950628687301107, 6.46, 0.8368),
    ("VAL", 99.13, 0.2936174211771383, 5.86, 0.8368),
];

/// Virtual/terminal beads: point charges with no hydrophobic interaction.
/// λ=0 so AH reduces to pure repulsion; mass=0 because the residue bead carries it.
const SITE: BeadParams = BeadParams {
    mass: 0.0,
    sigma: 2.0,
    epsilon: 0.8368,
    lambda: 0.0,
    residue: None,
};

impl ForceField for Calvados3 {
    fn params(&self, res_name: &str, bead_type: BeadType) -> Option<BeadParams> {
        match bead_type {
            BeadType::Residue | BeadType::Titratable => RESIDUES
                .iter()
                .find(|(name, _, _, _, _)| *name == res_name)
                .map(|(name, mass, lambda, sigma, epsilon)| BeadParams {
                    mass: *mass,
                    sigma: *sigma,
                    epsilon: *epsilon,
                    lambda: *lambda,
                    residue: Some(name),
                }),
            BeadType::Ion | BeadType::Virtual | BeadType::Ntr | BeadType::Ctr => Some(SITE),
        }
    }

    fn kind_params(&self, p: &BeadParams) -> KindParams {
        KindParams {
            sigma: Some(p.sigma),
            epsilon: Some(p.epsilon),
            lambda: Some(p.lambda),
        }
    }

    fn pair_rules(&self, kinds: &[BeadParams]) -> PairRules {
        let default = MixedDefault::AshbaughHatch {
            mixing: CombinationRule::Arithmetic,
            cutoff: RANGE,
        };
        let pairs = hydrophobic_pairs(kinds, &self.scaling)
            .into_iter()
            .map(|(ij, sigma, epsilon, lambda)| {
                let potential = PairPotential::ashbaugh_hatch(sigma, epsilon, lambda, RANGE);
                (ij, valid(potential))
            })
            .collect();
        (Some(default), pairs)
    }

    fn nonbonded_yaml(&self, types: &[(&str, f64, BeadParams)]) -> String {
        let mut yaml = format!(
            "\nsystem:\n  energy:\n    - !Nonbonded\n      \
            # A Coulomb term is automatically added\n      \
            default:\n        - !AshbaughHatch {{mixing: arithmetic, cutoff: {RANGE}}}\n"
        );

        // Hydrophobic residues are all neutral, so `replace:` is safe —
        // no Coulomb interaction to inherit from default.
        let pairs = hydrophobic_pairs(&params_of(types), &self.scaling);
        if !pairs.is_empty() {
            yaml.push_str("      replace:\n");
        }
        for ((i, j), sigma, epsilon, lambda) in pairs {
            let (na, nb) = (types[i].0, types[j].0);
            yaml.push_str(&format!(
                "        [{na}, {nb}]:\n          \
                 - !AshbaughHatch {{σ: {sigma:.4}, ε: {epsilon:.4}, λ: {lambda:.4}, cutoff: {RANGE}}}\n"
            ));
        }
        yaml
    }

    fn range(&self) -> f64 {
        RANGE
    }
}

/// Scaled hydrophobic pairs `i ≤ j` (indices into `kinds`) with Lorentz–Berthelot
/// mixing, as (pair, σ, ε, λ).
fn hydrophobic_pairs(
    kinds: &[BeadParams],
    scaling: &HydrophobicScaling,
) -> Vec<((usize, usize), f64, f64, f64)> {
    let (lambda_scale, epsilon_scale) = match *scaling {
        HydrophobicScaling::NoScale => return Vec::new(),
        HydrophobicScaling::ScaleLambda(c) => (c, 1.0),
        HydrophobicScaling::ScaleEpsilon(c) => (1.0, c),
    };
    let hp: Vec<_> = kinds
        .iter()
        .enumerate()
        .filter(|(_, p)| p.is_hydrophobic())
        .collect();

    let mut pairs = Vec::new();
    for (n, &(i, pa)) in hp.iter().enumerate() {
        for &(j, pb) in &hp[n..] {
            let sigma = (pa.sigma + pb.sigma) / 2.0;
            let epsilon = (pa.epsilon * pb.epsilon).sqrt() * epsilon_scale;
            let lambda = (pa.lambda + pb.lambda) / 2.0 * lambda_scale;
            pairs.push(((i, j), sigma, epsilon, lambda));
        }
    }
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_types<'a>(names: &[&'a str]) -> Vec<(&'a str, f64, BeadParams)> {
        names
            .iter()
            .filter_map(|name| {
                RESIDUES.iter().find(|(n, _, _, _, _)| n == name).map(
                    |(n, mass, lambda, sigma, epsilon)| {
                        (
                            *name,
                            0.0,
                            BeadParams {
                                mass: *mass,
                                sigma: *sigma,
                                epsilon: *epsilon,
                                lambda: *lambda,
                                residue: Some(n),
                            },
                        )
                    },
                )
            })
            .collect()
    }

    #[test]
    fn lorentz_berthelot_mixing() {
        let types = make_types(&["ALA", "VAL"]);
        let pairs = hydrophobic_pairs(&params_of(&types), &HydrophobicScaling::ScaleLambda(1.0));
        assert_eq!(pairs.len(), 3); // ALA-ALA, ALA-VAL, VAL-VAL

        let (_, sigma, epsilon, lambda) = &pairs[1]; // ALA-VAL
        assert!((sigma - 5.45).abs() < 1e-10);
        assert!((epsilon - 0.8368).abs() < 1e-4);
        assert!((lambda - 0.31565).abs() < 1e-4);
    }

    #[test]
    fn scale_lambda() {
        let types = make_types(&["PHE"]);
        let pairs = hydrophobic_pairs(&params_of(&types), &HydrophobicScaling::ScaleLambda(1.2));
        assert_eq!(pairs.len(), 1);
        assert!((pairs[0].3 - 0.8906449355499866 * 1.2).abs() < 1e-10);
    }

    #[test]
    fn scale_epsilon() {
        let types = make_types(&["TRP"]);
        let pairs = hydrophobic_pairs(&params_of(&types), &HydrophobicScaling::ScaleEpsilon(0.8));
        assert_eq!(pairs.len(), 1);
        assert!((pairs[0].2 - 0.8368 * 0.8).abs() < 1e-10);
    }

    #[test]
    fn filters_non_hydrophobic() {
        let types = make_types(&["ALA", "GLU"]);
        let pairs = hydrophobic_pairs(&params_of(&types), &HydrophobicScaling::ScaleLambda(1.0));
        assert_eq!(pairs.len(), 1); // only ALA-ALA
    }
}
