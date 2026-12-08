//! Pasquier LJ model with uniform hydrophobic interaction.
//!
//! - Pasquier et al. (2023), <https://doi.org/10.1016/j.jcis.2022.08.054>
//! - Sigma values from Kim & Hummer, <https://doi.org/10.1016/j.jmb.2007.11.063>
//!
//! LJ with two ε classes (Table 3, last row: open conformation):
//! hydrophobic–hydrophobic ε_hh = 0.485 kT, all other ε = 0.005 kT.
//!
//! Note: σ values are taken from Kim & Hummer rather than the original
//! Pasquier model.

use super::{
    BeadParams, ForceField, HydrophobicScaling, KindParams, MODEL_RANGE, PairRules, all_pairs,
    valid,
};
use crate::BeadType;
use crate::model::PairPotential;

const R_KJ_PER_MOL: f64 = 8.314462618e-3;
const T_REF: f64 = 298.15;
const KT_TO_KJ_MOL: f64 = R_KJ_PER_MOL * T_REF;

/// ε for hydrophobic–hydrophobic pairs (kT at 298.15 K).
const EPSILON_HH_KT: f64 = 0.485;
/// ε for all other pairs (kT at 298.15 K).
const EPSILON_OTHER_KT: f64 = 0.005;

/// Pasquier LJ force field with optional hydrophobic epsilon scaling.
pub struct Pasquier {
    scaling: HydrophobicScaling,
}

impl Pasquier {
    /// Create with the given hydrophobic epsilon scaling policy.
    pub fn new(scaling: HydrophobicScaling) -> Self {
        Self { scaling }
    }
}

// Reuse KH sigma and mass values: (name, mass_da, sigma_ii)
const RESIDUES: &[(&str, f64, f64)] = &[
    ("ALA", 71.07, 5.0),
    ("ARG", 156.19, 6.7),
    ("ASN", 114.10, 5.7),
    ("ASP", 115.09, 5.6),
    ("CYS", 103.14, 5.5),
    ("GLN", 128.13, 6.0),
    ("GLU", 129.11, 5.9),
    ("GLY", 57.05, 4.5),
    ("HIS", 137.14, 6.1),
    ("ILE", 113.16, 6.2),
    ("LEU", 113.16, 6.2),
    ("LYS", 128.17, 6.4),
    ("MET", 131.20, 6.2),
    ("PHE", 147.18, 6.4),
    ("PRO", 97.12, 5.6),
    ("SER", 87.08, 5.2),
    ("THR", 101.11, 5.6),
    ("TRP", 186.22, 6.8),
    ("TYR", 163.18, 6.5),
    ("VAL", 99.13, 5.9),
];

/// Virtual/terminal site beads — weak LJ to avoid dominating at short range.
const SITE: BeadParams = BeadParams {
    mass: 0.0,
    sigma: 2.0,
    epsilon: EPSILON_OTHER_KT * KT_TO_KJ_MOL,
    lambda: 0.0,
    residue: None,
};

impl ForceField for Pasquier {
    fn params(&self, res_name: &str, bead_type: BeadType) -> Option<BeadParams> {
        match bead_type {
            BeadType::Residue | BeadType::Titratable => RESIDUES
                .iter()
                .find(|(name, _, _)| *name == res_name)
                .map(|(name, mass, sigma)| BeadParams {
                    mass: *mass,
                    sigma: *sigma,
                    epsilon: 0.0,
                    lambda: 0.0,
                    residue: Some(name),
                }),
            BeadType::Ion | BeadType::Virtual | BeadType::Ntr | BeadType::Ctr => Some(SITE),
        }
    }

    fn kind_params(&self, p: &BeadParams) -> KindParams {
        KindParams {
            sigma: Some(p.sigma),
            ..KindParams::default()
        }
    }

    fn pair_rules(&self, kinds: &[BeadParams]) -> PairRules {
        let pairs = all_pairs(kinds, |pa, pb| {
            let is_hh = pa.is_hydrophobic() && pb.is_hydrophobic();
            let mut epsilon_kt = if is_hh {
                EPSILON_HH_KT
            } else {
                EPSILON_OTHER_KT
            };
            if let HydrophobicScaling::ScaleEpsilon(c) = &self.scaling
                && is_hh
            {
                epsilon_kt *= c;
            }
            // Bare LJ has no range; AH with λ = 1 is LJ cut and shifted.
            valid(PairPotential::ashbaugh_hatch(
                (pa.sigma + pb.sigma) / 2.0,
                epsilon_kt * KT_TO_KJ_MOL,
                1.0,
                MODEL_RANGE,
            ))
        });
        (None, pairs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use interatomic::Cutoff as _;

    #[test]
    fn residue_lookup() {
        let ff = Pasquier::new(HydrophobicScaling::NoScale);
        let p = ff.params("ALA", BeadType::Residue).unwrap();
        assert!((p.sigma - 5.0).abs() < 1e-10);
        assert!((p.mass - 71.07).abs() < 1e-10);
    }

    /// ε of the pair rule for kinds `pair`; every Pasquier pair is LJ (λ = 1) with the model range.
    fn epsilon(ff: &Pasquier, kinds: &[BeadParams], pair: (usize, usize)) -> f64 {
        let (_, pairs) = ff.pair_rules(kinds);
        match pairs.iter().find(|(p, _)| *p == pair) {
            Some((_, PairPotential::AshbaughHatch(p))) => {
                assert_eq!((p.lambda(), p.cutoff()), (1.0, MODEL_RANGE));
                p.lennard_jones().epsilon()
            }
            other => panic!("{pair:?}: {other:?}"),
        }
    }

    fn residues(ff: &Pasquier, names: &[&str]) -> Vec<BeadParams> {
        names
            .iter()
            .map(|n| ff.params(n, BeadType::Residue).unwrap())
            .collect()
    }

    fn assert_close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
    }

    #[test]
    fn hydrophobic_pair_epsilon() {
        let ff = Pasquier::new(HydrophobicScaling::NoScale);
        let kinds = residues(&ff, &["ALA", "VAL"]);
        assert_close(epsilon(&ff, &kinds, (0, 1)), EPSILON_HH_KT * KT_TO_KJ_MOL);
    }

    #[test]
    fn clustered_hydrophobic_kind_still_hydrophobic() {
        // A titratable TYR cluster (kind TYR1, ...) keeps its residue's hydrophobicity.
        let ff = Pasquier::new(HydrophobicScaling::NoScale);
        let tyr = [ff.params("TYR", BeadType::Titratable).unwrap()];
        assert_close(epsilon(&ff, &tyr, (0, 0)), EPSILON_HH_KT * KT_TO_KJ_MOL);
    }

    #[test]
    fn non_hydrophobic_pair_epsilon() {
        let ff = Pasquier::new(HydrophobicScaling::NoScale);
        let kinds = residues(&ff, &["ALA", "GLU"]);
        assert_close(
            epsilon(&ff, &kinds, (0, 1)),
            EPSILON_OTHER_KT * KT_TO_KJ_MOL,
        );
    }

    #[test]
    fn epsilon_scaling() {
        let ff = Pasquier::new(HydrophobicScaling::ScaleEpsilon(0.5));
        let kinds = residues(&ff, &["ALA"]);
        assert_close(
            epsilon(&ff, &kinds, (0, 0)),
            EPSILON_HH_KT * 0.5 * KT_TO_KJ_MOL,
        );
    }
}
