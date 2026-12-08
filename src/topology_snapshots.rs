//! Pins the typed model, at full precision, so a change to any force field's
//! parameters or pair rules shows up as a diff.
//! Regenerate with `CGKITTEN_REGENERATE=1 cargo test topology_snapshots`.

use crate::forcefield::{self, HydrophobicScaling};
use crate::{Bead, BeadType, assemble_system};

/// Covers neutral and charged pairs, hydrophobic pairs, sites, an ion, a fractional
/// charge cluster and a residue no force field knows.
fn beads(virtual_sites: bool) -> Vec<Bead> {
    let mut specs = vec![
        ("ALA", BeadType::Ntr, 0.62),
        ("ALA", BeadType::Residue, 0.0),
        ("LEU", BeadType::Residue, 0.0),
        ("PHE", BeadType::Residue, 0.0),
        ("LYS", BeadType::Titratable, 0.97),
        ("TYR", BeadType::Titratable, -0.12),
        ("GLU", BeadType::Titratable, -0.93),
        ("UNK", BeadType::Residue, 0.0),
        ("GLY", BeadType::Ctr, -0.88),
        ("ZN", BeadType::Ion, 2.0),
    ];
    if virtual_sites {
        specs.push(("ASP", BeadType::Residue, 0.0));
        specs.push(("ASP", BeadType::Virtual, -0.97));
    }
    specs
        .into_iter()
        .enumerate()
        .map(|(i, (res_name, bead_type, charge))| Bead {
            x: i as f64,
            y: 0.0,
            z: 0.0,
            charge,
            mass: 50.0 + i as f64,
            res_name: res_name.to_string(),
            chain_id: "A".to_string(),
            res_seq: i as i32 + 1,
            bead_type,
        })
        .collect()
}

const CASES: &[(&str, &str, &str, bool)] = &[
    ("none", "none", "none", false),
    ("calvados3", "calvados3", "none", false),
    ("calvados3_lambda", "calvados3", "lambda:1.2", false),
    ("calvados3_epsilon_multi", "calvados3", "epsilon:0.8", true),
    ("kimhummer", "kh", "none", false),
    ("kimhummer_epsilon_multi", "kh", "epsilon:0.9", true),
    ("pasquier", "pasquier", "none", false),
    ("pasquier_epsilon", "pasquier", "epsilon:1.1", false),
];

pub(crate) fn scaling(s: &str) -> HydrophobicScaling {
    if s == "none" {
        HydrophobicScaling::NoScale
    } else {
        s.parse().unwrap()
    }
}

#[test]
fn model_matches_snapshot() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src/snapshots");
    let regenerate = std::env::var_os("CGKITTEN_REGENERATE").is_some();
    for &(case, model, scale, virtual_sites) in CASES {
        let ff = forcefield::from_name(model, scaling(scale)).unwrap();
        let system = assemble_system(&[beads(virtual_sites)], ff.as_deref(), 0.05).unwrap();
        let path = dir.join(format!("{case}.txt"));
        let model = format!("{:#?}\n", system.model);
        if regenerate {
            std::fs::write(&path, &model).unwrap();
            continue;
        }
        let expected =
            std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        assert_eq!(model, expected, "{case}");
    }
}

#[test]
fn model_pairs_cover_known_kinds_only() {
    let ff = forcefield::from_name("kh", HydrophobicScaling::NoScale).unwrap();
    let system = assemble_system(&[beads(false)], ff.as_deref(), 0.05).unwrap();
    let model = &system.model;
    let unk = model.kinds().iter().position(|k| k.name == "UNK").unwrap();
    assert_eq!(model.kinds()[unk].sigma, None);
    let pairs = model.pairs().unwrap();
    assert!(pairs.mixed().is_none());
    let known = model.kinds().len() - 1;
    assert_eq!(pairs.overrides().len(), known * (known + 1) / 2);
    assert!(
        pairs
            .overrides()
            .iter()
            .all(|o| o.kinds().0 != unk && o.kinds().1 != unk)
    );
}

#[test]
fn model_keeps_full_precision() {
    let ff = forcefield::from_name("calvados3", scaling("lambda:1.2")).unwrap();
    let system = assemble_system(&[beads(false)], ff.as_deref(), 0.05).unwrap();
    let model = &system.model;
    let pairs = model.pairs().unwrap();
    assert!(pairs.mixed().is_some());
    let phe_phe = pairs
        .overrides()
        .iter()
        .find(|o| model.names(o) == ("PHE", "PHE"))
        .unwrap();
    let crate::model::PairPotential::AshbaughHatch(ah) = phe_phe.potential() else {
        panic!("CALVADOS overrides are Ashbaugh–Hatch");
    };
    assert_eq!(ah.lambda(), 0.8906449355499866 * 1.2);
}

#[test]
fn no_force_field_gives_no_pair_rules() {
    let system = assemble_system(&[beads(true)], None, 0.05).unwrap();
    assert!(system.model.pairs().is_none());
    assert!(system.model.kinds().iter().all(|k| k.sigma.is_none()));
}

// Invariant I4: every pair a model emits has a finite positive range.
#[test]
fn pair_cutoffs_are_finite() {
    for &(case, model, scale, virtual_sites) in CASES {
        let ff = forcefield::from_name(model, scaling(scale)).unwrap();
        let system = assemble_system(&[beads(virtual_sites)], ff.as_deref(), 0.05).unwrap();
        let Some(pairs) = system.model.pairs() else {
            continue;
        };
        for o in pairs.overrides() {
            let rc = o.potential().cutoff();
            assert!(rc.is_finite() && rc > 0.0, "{case}: {rc}");
        }
    }
}
