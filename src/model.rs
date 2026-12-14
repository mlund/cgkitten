//! Format-free description of a coarse-grained system: bead kinds and their pair rules.
//!
//! Consumers (faunus, duello) convert this into their own types, so cgkitten needs no
//! knowledge of any input format. Values are as computed, not rounded for printing.

use crate::forcefield::{BeadParams, ForceField, PairRules};
use crate::topology::Topology;
use crate::{BeadType, cofactor, residue};
use interatomic::twobody::{AshbaughHatch, KimHummer, LennardJones};
use interatomic::{CombinationRule, Cutoff as _};

/// One atom kind shared by all beads with equal name and (within tolerance) charge.
///
/// σ, ε and λ are per-kind inputs to mixing; `None` where the force field leaves
/// them pair-specific, or for kinds it doesn't know.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct BeadKind {
    /// Unique kind name, e.g. "ALA", "TYR1".
    pub name: String,
    /// Mean charge (e).
    pub charge: f64,
    /// Mass (Da).
    pub mass: f64,
    /// Bead classification.
    pub bead_type: BeadType,
    /// Diameter σ (Å).
    pub sigma: Option<f64>,
    /// Well depth ε (kJ/mol).
    pub epsilon: Option<f64>,
    /// Ashbaugh–Hatch hydrophobicity λ.
    pub lambda: Option<f64>,
}

/// Explicit potential for one pair, in interatomic's own types; every one has a finite range.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PairPotential {
    /// Lennard-Jones with attraction scaled by λ; λ = 1 is plain LJ, cut and shifted.
    AshbaughHatch(AshbaughHatch),
    /// Kim–Hummer; ε < 0 attractive LJ, ε > 0 repulsive.
    KimHummer(KimHummer),
}

impl PairPotential {
    /// Ashbaugh–Hatch with ε in kJ/mol and σ, `range` in Å.
    ///
    /// # Errors
    /// If `range` is not finite and positive.
    pub fn ashbaugh_hatch(
        sigma: f64,
        epsilon: f64,
        lambda: f64,
        range: f64,
    ) -> Result<Self, String> {
        if !(range.is_finite() && range > 0.0) {
            return Err(format!("cutoff must be finite and positive; got {range}"));
        }
        let lj = LennardJones::new(epsilon, sigma);
        Ok(Self::AshbaughHatch(AshbaughHatch::new(lj, lambda, range)))
    }

    /// Kim–Hummer with ε in kJ/mol and σ, `range` in Å; shifted to zero at `range`.
    ///
    /// # Errors
    /// If `range` is not finite and positive.
    pub fn kim_hummer(sigma: f64, epsilon: f64, range: f64) -> Result<Self, String> {
        KimHummer::new(epsilon, sigma)
            .with_cutoff(range)
            .map(Self::KimHummer)
            .map_err(|e| e.to_string())
    }

    /// Range (Å) beyond which the potential is zero.
    pub fn cutoff(&self) -> f64 {
        match self {
            Self::AshbaughHatch(p) => p.cutoff(),
            Self::KimHummer(p) => p.cutoff(),
        }
    }
}

/// Potential for every pair without an override, mixed from per-kind parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum MixedDefault {
    /// Ashbaugh–Hatch from each kind's σ, ε and λ.
    AshbaughHatch {
        /// Combination rule for σ and ε; λ is averaged.
        mixing: CombinationRule,
        /// Interaction range (Å).
        cutoff: f64,
    },
}

/// A potential for one unordered pair of kinds, replacing the mixed default.
#[derive(Clone, Debug, PartialEq)]
pub struct PairOverride {
    kinds: (usize, usize),
    potential: PairPotential,
}

impl PairOverride {
    /// Indices into [`CgModel::kinds`], with `lo <= hi`.
    pub fn kinds(&self) -> (usize, usize) {
        self.kinds
    }

    /// The pair's potential.
    pub fn potential(&self) -> &PairPotential {
        &self.potential
    }
}

/// Pair rules: an optional mixed default plus explicit per-pair potentials.
///
/// A pair with neither has no short-range interaction.
#[derive(Clone, Debug, PartialEq)]
pub struct PairModel {
    default: Option<MixedDefault>,
    overrides: Vec<PairOverride>,
}

impl PairModel {
    /// Mixed default, if any.
    pub fn mixed(&self) -> Option<&MixedDefault> {
        self.default.as_ref()
    }

    /// Explicit pairs; each unordered pair at most once, in row order `lo ≤ hi`.
    pub fn overrides(&self) -> &[PairOverride] {
        &self.overrides
    }
}

/// Bead kinds and, when a force field was given, their pair rules.
#[derive(Clone, Debug, PartialEq)]
pub struct CgModel {
    kinds: Vec<BeadKind>,
    pairs: Option<PairModel>,
}

impl CgModel {
    /// Kinds of `topology` with what `ff` assigns them; no pair rules without `ff`.
    ///
    /// # Errors
    /// If the force field's pair rules repeat a pair (a model bug).
    pub fn from_topology(topology: &Topology, ff: Option<&dyn ForceField>) -> Result<Self, String> {
        let entries = kinds_of(topology, ff);
        let pairs = ff.map(|ff| {
            // Kinds the force field doesn't know get no pair potentials.
            let (known, params): (Vec<usize>, Vec<BeadParams>) = entries
                .iter()
                .enumerate()
                .filter_map(|(i, (_, p))| Some((i, (*p)?)))
                .unzip();
            let (mixed, overrides) = ff.pair_rules(&params);
            let overrides = overrides
                .into_iter()
                .map(|((i, j), potential)| ((known[i], known[j]), potential))
                .collect();
            (mixed, overrides)
        });
        Self::from_parts(entries.into_iter().map(|(k, _)| k).collect(), pairs)
    }

    /// Pair overrides are given by kind index in any order; they're normalized to
    /// `lo ≤ hi` and sorted.
    ///
    /// # Errors
    /// If an index is out of range or an unordered pair appears twice.
    fn from_parts(kinds: Vec<BeadKind>, pairs: Option<PairRules>) -> Result<Self, String> {
        let pairs = pairs
            .map(|(mixed, overrides)| {
                let mut overrides = overrides
                    .into_iter()
                    .map(|((i, j), potential)| {
                        if i.max(j) >= kinds.len() {
                            return Err(format!(
                                "pair ({i}, {j}) out of range for {} kinds",
                                kinds.len()
                            ));
                        }
                        Ok(PairOverride {
                            kinds: (i.min(j), i.max(j)),
                            potential,
                        })
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                overrides.sort_by_key(|o| o.kinds);
                if let Some(w) = overrides.windows(2).find(|w| w[0].kinds == w[1].kinds) {
                    let (i, j) = w[0].kinds;
                    return Err(format!(
                        "pair [{}, {}] given twice",
                        kinds[i].name, kinds[j].name
                    ));
                }
                Ok(PairModel {
                    default: mixed,
                    overrides,
                })
            })
            .transpose()?;
        Ok(Self { kinds, pairs })
    }

    /// Kinds in topology order; pair indices refer to this slice.
    pub fn kinds(&self) -> &[BeadKind] {
        &self.kinds
    }

    /// Pair rules; `None` when no force field was chosen.
    pub fn pairs(&self) -> Option<&PairModel> {
        self.pairs.as_ref()
    }

    /// Names of an override's kinds.
    pub fn names(&self, pair: &PairOverride) -> (&str, &str) {
        let (i, j) = pair.kinds;
        (&self.kinds[i].name, &self.kinds[j].name)
    }
}

/// Each topology kind with its force-field parameters, if the model knows it.
fn kinds_of(
    topology: &Topology,
    ff: Option<&dyn ForceField>,
) -> Vec<(BeadKind, Option<BeadParams>)> {
    topology
        .types()
        .map(|t| {
            let analog = cofactor::analog(t.res_name);
            let lookup = analog.unwrap_or_else(|| residue::parent_residue(t.res_name));
            let params = ff.and_then(|f| f.params(lookup, t.bead_type));
            let known = ff.zip(params).map(|(f, p)| f.kind_params(&p));
            let kind = BeadKind {
                name: t.name.to_string(),
                charge: t.charge,
                // Sites have no model mass, and cofactors only borrow their analog's σ, ε, λ.
                mass: match params {
                    Some(p) if p.mass > 0.0 && analog.is_none() => p.mass,
                    _ => t.mass,
                },
                bead_type: t.bead_type,
                sigma: known.and_then(|k| k.sigma),
                epsilon: known.and_then(|k| k.epsilon),
                lambda: known.and_then(|k| k.lambda),
            };
            (kind, params)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kind(name: &str) -> BeadKind {
        BeadKind {
            name: name.into(),
            charge: 0.0,
            mass: 1.0,
            bead_type: BeadType::Residue,
            sigma: Some(1.0),
            epsilon: None,
            lambda: None,
        }
    }

    fn kh() -> PairPotential {
        PairPotential::kim_hummer(1.0, -0.1, 30.0).unwrap()
    }

    // Invariant I4: every pair potential has a finite positive range.
    #[test]
    fn cutoff_rejects_non_finite() {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(PairPotential::kim_hummer(1.0, 1.0, bad).is_err(), "{bad}");
            assert!(
                PairPotential::ashbaugh_hatch(1.0, 1.0, 0.5, bad).is_err(),
                "{bad}"
            );
        }
    }

    // Invariant I3: an override names an existing unordered pair, at most once.
    #[test]
    fn override_pairs_are_unique_and_in_range() {
        let kinds = || vec![kind("A"), kind("B")];
        let model =
            CgModel::from_parts(kinds(), Some((None, vec![((1, 0), kh()), ((0, 0), kh())])))
                .unwrap();
        let got: Vec<_> = model
            .pairs()
            .unwrap()
            .overrides()
            .iter()
            .map(|o| o.kinds())
            .collect();
        assert_eq!(got, [(0, 0), (0, 1)]);

        let err = CgModel::from_parts(kinds(), Some((None, vec![((0, 1), kh()), ((1, 0), kh())])));
        assert!(err.unwrap_err().contains("[A, B] given twice"));
        assert!(CgModel::from_parts(kinds(), Some((None, vec![((0, 2), kh())]))).is_err());
    }
}
