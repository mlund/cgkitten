//! Heme (HEM): neutral Fe(II)-porphyrin core, two titratable propionates, and the
//! Fe-bound His that cannot protonate. Other ligands still get no beads.

use crate::mmcif::AtomRecord;
use crate::residue::HEME_PROPIONATE;
use crate::residue::{HIF, is_histidine};
use crate::{Bead, BeadType, ResidueKey, center_and_mass};
use std::collections::{HashMap, HashSet};

const HEME: &str = "HEM";

/// Propionate atoms per ring, carboxylate oxygens last. The rest of the heme
/// (porphyrin, Fe, methyl, vinyl) is the core.
const PROPIONATES_A: [&str; 5] = ["CAA", "CBA", "CGA", "O1A", "O2A"];
const PROPIONATES_D: [&str; 5] = ["CAD", "CBD", "CGD", "O1D", "O2D"];

/// Residue whose force-field parameters a cofactor bead borrows, as no model has its own:
/// the heme core as Trp (flat aromatic ring), a propionate as Glu (alkyl carboxylate).
/// Masses stay the bead's.
pub(crate) fn analog(res_name: &str) -> Option<&'static str> {
    match res_name {
        HEME => Some("TRP"),
        name if name == HEME_PROPIONATE.res_name => Some("GLU"),
        _ => None,
    }
}

/// Fe–N(His) is ~2.1 Å when bonded and ≥ 4 Å for the distal His; the slack absorbs
/// side chains superposed from apo models.
const FE_LIGAND_CUTOFF: f64 = 3.5;
/// A second His needs a bond-length contact on the opposite side of the iron.
const SECOND_FE_LIGAND_CUTOFF: f64 = 2.8;

/// Heme beads, and the His residues that ligate a heme Fe.
pub(crate) struct Hemes {
    pub beads: Vec<Bead>,
    /// Must be coarse-grained as non-titratable [`HIF`]: a bonded Nε cannot protonate.
    pub fe_ligands: HashSet<ResidueKey>,
}

/// Beads for every heme in `records`, plus the His residues bound to its Fe.
pub(crate) fn heme(records: &[AtomRecord]) -> Hemes {
    let fe_ligands = records
        .iter()
        .filter(|r| r.res_name == HEME && r.name == "FE")
        .flat_map(|fe| axial_histidines(records, fe))
        .collect();
    Hemes {
        beads: heme_beads(records),
        fe_ligands,
    }
}

/// His relabelled so that coarse-graining keeps it neutral.
pub(crate) fn as_fe_ligand(atoms: &[&AtomRecord]) -> Vec<AtomRecord> {
    atoms
        .iter()
        .map(|a| AtomRecord {
            res_name: HIF.to_string(),
            ..(*a).clone()
        })
        .collect()
}

/// His residues with imidazole nitrogens at the two axial positions.
fn axial_histidines(records: &[AtomRecord], fe: &AtomRecord) -> Vec<ResidueKey> {
    let candidates: Vec<_> = records
        .iter()
        .filter(|a| is_histidine(&a.res_name) && matches!(a.name.as_str(), "NE2" | "ND1"))
        .filter_map(|a| {
            let displacement = [a.x - fe.x, a.y - fe.y, a.z - fe.z];
            let distance = displacement.iter().map(|x| x * x).sum::<f64>().sqrt();
            (distance < FE_LIGAND_CUTOFF).then_some((distance, displacement, a))
        })
        .collect();
    let Some((first_distance, axis, first)) = candidates.iter().min_by(|a, b| a.0.total_cmp(&b.0))
    else {
        return Vec::new();
    };
    let key = |a: &AtomRecord| ResidueKey {
        chain_id: a.chain_id.clone(),
        res_seq: a.res_seq,
        i_code: a.i_code.clone(),
    };
    let first = key(first);
    let second = candidates
        .iter()
        .filter(|(r, displacement, a)| {
            let dot = axis
                .iter()
                .zip(displacement)
                .map(|(x, y)| x * y)
                .sum::<f64>();
            // Require an Fe-centred angle greater than 120 degrees.
            *r < SECOND_FE_LIGAND_CUTOFF && dot < -0.5 * first_distance * r && key(a) != first
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, _, a)| key(a));
    std::iter::once(first).chain(second).collect()
}

fn heme_beads(records: &[AtomRecord]) -> Vec<Bead> {
    let mut hemes: HashMap<ResidueKey, Vec<&AtomRecord>> = HashMap::new();
    for r in records.iter().filter(|r| r.res_name == HEME) {
        let key = ResidueKey {
            chain_id: r.chain_id.clone(),
            res_seq: r.res_seq,
            i_code: r.i_code.clone(),
        };
        hemes.entry(key).or_default().push(r);
    }
    let mut keys: Vec<_> = hemes.keys().cloned().collect();
    keys.sort_by(|a, b| (&a.chain_id, a.res_seq).cmp(&(&b.chain_id, b.res_seq)));
    keys.iter()
        .filter_map(|key| {
            let core: Vec<_> = hemes[key]
                .iter()
                .filter(|a| !PROPIONATES_A.contains(&a.name.as_str()))
                .filter(|a| !PROPIONATES_D.contains(&a.name.as_str()))
                .copied()
                .collect();
            // Fe(II) cancels the porphyrin dianion: the core is neutral.
            let ((x, y, z), mass) = center_and_mass(&core)?;
            let bead = |(x, y, z), mass, res_name: &str, bead_type| Bead {
                x,
                y,
                z,
                charge: 0.0,
                mass,
                res_name: res_name.to_string(),
                chain_id: key.chain_id.clone(),
                res_seq: key.res_seq,
                bead_type,
            };
            let mut beads = vec![bead((x, y, z), mass, HEME, BeadType::Residue)];
            for ring in [PROPIONATES_A, PROPIONATES_D] {
                beads.extend(propionate(&hemes[key], ring).map(|(centre, mass)| {
                    bead(centre, mass, HEME_PROPIONATE.res_name, BeadType::Titratable)
                }));
            }
            Some(beads)
        })
        .flatten()
        .collect()
}

/// Charge centre (carboxylate oxygens) and mass of one propionate.
fn propionate(heme: &[&AtomRecord], ring: [&str; 5]) -> Option<((f64, f64, f64), f64)> {
    let pick = |names: &[&str]| -> Vec<&AtomRecord> {
        heme.iter()
            .filter(|a| names.contains(&a.name.as_str()))
            .copied()
            .collect()
    };
    let (centre, _) = center_and_mass(&pick(&ring[3..]))?;
    let (_, mass) = center_and_mass(&pick(&ring))?;
    Some((centre, mass))
}

#[cfg(test)]
mod tests {
    use crate::{Bead, BeadType, SingleBead, coarse_grain_bytes};

    /// 2DN2 chain A: heme 142 with distal His58 (NE2–Fe 4.5 Å) and proximal His87 (2.2 Å).
    const SITE: &str = r#"
ATOM      1  N   HIS A  58      25.949  14.750  18.326  1.00 17.29           N
ATOM      2  CA  HIS A  58      24.986  15.294  19.265  1.00 16.26           C
ATOM      3  C   HIS A  58      25.688  15.613  20.577  1.00 16.91           C
ATOM      4  O   HIS A  58      25.376  16.661  21.187  1.00 17.51           O
ATOM      5  CB  HIS A  58      23.832  14.281  19.433  1.00 18.74           C
ATOM      6  CG  HIS A  58      22.771  14.943  20.240  1.00 17.89           C
ATOM      7  ND1 HIS A  58      22.139  16.088  19.765  1.00 21.88           N
ATOM      8  CD2 HIS A  58      22.233  14.659  21.453  1.00 20.67           C
ATOM      9  CE1 HIS A  58      21.256  16.436  20.710  1.00 21.95           C
ATOM     10  NE2 HIS A  58      21.292  15.608  21.729  1.00 21.13           N
ATOM     11  N   HIS A  87      13.405  23.087  22.418  1.00 16.40           N
ATOM     12  CA  HIS A  87      12.880  21.990  23.261  1.00 16.52           C
ATOM     13  C   HIS A  87      11.398  22.133  23.594  1.00 14.63           C
ATOM     14  O   HIS A  87      10.651  21.146  23.644  1.00 17.68           O
ATOM     15  CB  HIS A  87      13.747  21.892  24.567  1.00 15.72           C
ATOM     16  CG  HIS A  87      15.101  21.307  24.235  1.00 15.46           C
ATOM     17  ND1 HIS A  87      16.119  22.045  23.683  1.00 15.58           N
ATOM     18  CD2 HIS A  87      15.592  20.057  24.352  1.00 14.35           C
ATOM     19  CE1 HIS A  87      17.170  21.273  23.488  1.00 16.03           C
ATOM     20  NE2 HIS A  87      16.918  20.040  23.871  1.00 15.43           N
HETATM   21  CHA HEM A 142      18.707  18.625  20.324  1.00 15.73           C
HETATM   22  CHB HEM A 142      21.068  20.709  24.059  1.00 14.93           C
HETATM   23  CHC HEM A 142      18.615  17.792  27.130  1.00 15.05           C
HETATM   24  CHD HEM A 142      16.651  15.437  23.299  1.00 14.47           C
HETATM   25  C1A HEM A 142      19.528  19.476  20.920  1.00 14.71           C
HETATM   26  C2A HEM A 142      20.473  20.435  20.476  1.00 18.30           C
HETATM   27  C3A HEM A 142      21.194  21.040  21.525  1.00 16.98           C
HETATM   28  C4A HEM A 142      20.669  20.362  22.742  1.00 16.13           C
HETATM   29  CMA HEM A 142      22.327  21.897  21.456  1.00 20.74           C
HETATM   30  CAA HEM A 142      20.814  20.567  18.952  1.00 23.18           C
HETATM   31  CBA HEM A 142      20.013  21.844  18.651  1.00 32.25           C
HETATM   32  CGA HEM A 142      20.180  21.992  17.010  1.00 41.51           C
HETATM   33  O1A HEM A 142      20.887  21.103  16.307  1.00 48.98           O
HETATM   34  O2A HEM A 142      19.169  22.949  16.383  1.00 47.21           O
HETATM   35  C1B HEM A 142      20.619  20.108  25.232  1.00 14.74           C
HETATM   36  C2B HEM A 142      21.149  20.382  26.522  1.00 15.34           C
HETATM   37  C3B HEM A 142      20.377  19.611  27.450  1.00 15.41           C
HETATM   38  C4B HEM A 142      19.458  18.720  26.715  1.00 15.13           C
HETATM   39  CMB HEM A 142      22.144  21.441  26.901  1.00 17.13           C
HETATM   40  CAB HEM A 142      20.386  19.547  28.928  1.00 18.45           C
HETATM   41  CBB HEM A 142      21.729  19.697  29.667  1.00 28.12           C
HETATM   42  C1C HEM A 142      17.847  16.873  26.419  1.00 12.95           C
HETATM   43  C2C HEM A 142      17.205  15.695  26.887  1.00 12.79           C
HETATM   44  C3C HEM A 142      16.691  15.005  25.790  1.00 13.39           C
HETATM   45  C4C HEM A 142      16.967  15.814  24.616  1.00 14.06           C
HETATM   46  CMC HEM A 142      17.131  15.365  28.311  1.00 18.39           C
HETATM   47  CAC HEM A 142      16.024  13.670  25.792  1.00 14.40           C
HETATM   48  CBC HEM A 142      16.266  12.651  26.663  1.00 16.29           C
HETATM   49  C1D HEM A 142      16.978  16.134  22.134  1.00 13.91           C
HETATM   50  C2D HEM A 142      16.669  15.705  20.786  1.00 14.26           C
HETATM   51  C3D HEM A 142      17.284  16.528  19.926  1.00 14.11           C
HETATM   52  C4D HEM A 142      17.965  17.536  20.738  1.00 15.72           C
HETATM   53  CMD HEM A 142      15.907  14.524  20.471  1.00 18.28           C
HETATM   54  CAD HEM A 142      17.257  16.605  18.455  1.00 15.89           C
HETATM   55  CBD HEM A 142      18.380  15.703  18.033  1.00 21.48           C
HETATM   56  CGD HEM A 142      18.457  15.705  16.488  1.00 24.97           C
HETATM   57  O1D HEM A 142      19.523  15.985  16.039  1.00 27.96           O
HETATM   58  O2D HEM A 142      17.673  15.220  15.870  1.00 25.50           O
HETATM   59  NA  HEM A 142      19.690  19.456  22.388  1.00 14.99           N
HETATM   60  NB  HEM A 142      19.617  19.087  25.332  1.00 14.57           N
HETATM   61  NC  HEM A 142      17.723  16.927  25.030  1.00 13.38           N
HETATM   62  ND  HEM A 142      17.788  17.263  22.119  1.00 13.46           N
HETATM   63 FE   HEM A 142      18.409  18.436  23.715  1.00 14.12          FE
"#;
    fn fe() -> [f64; 3] {
        let line = SITE
            .lines()
            .find(|l| l.get(12..16) == Some("FE  "))
            .unwrap();
        let f = |a: usize, b: usize| line[a..b].trim().parse::<f64>().unwrap();
        [f(30, 38), f(38, 46), f(46, 54)]
    }

    fn dist(b: &Bead, p: [f64; 3]) -> f64 {
        ((b.x - p[0]).powi(2) + (b.y - p[1]).powi(2) + (b.z - p[2]).powi(2)).sqrt()
    }

    #[test]
    fn heme_core_is_one_neutral_bead_at_the_iron() {
        let beads = coarse_grain_bytes(SITE.as_bytes(), &SingleBead);
        let core: Vec<_> = beads.iter().filter(|b| b.res_name == "HEM").collect();
        assert_eq!(core.len(), 1, "{beads:#?}");
        assert_eq!(core[0].bead_type, BeadType::Residue);
        assert_eq!(core[0].charge, 0.0);
        // Deoxy Fe sits ~0.5 Å out of the ring plane; vinyl/methyl asymmetry adds a little.
        assert!(
            dist(core[0], fe()) < 1.0,
            "core {:.2} Å from Fe",
            dist(core[0], fe())
        );
    }

    fn atom(name: &str) -> [f64; 3] {
        let line = SITE
            .lines()
            .find(|l| l.starts_with("HETATM") && l[12..16].trim() == name)
            .unwrap();
        let f = |a: usize, b: usize| line[a..b].trim().parse::<f64>().unwrap();
        [f(30, 38), f(38, 46), f(46, 54)]
    }

    fn midpoint(a: &str, b: &str) -> [f64; 3] {
        let (p, q) = (atom(a), atom(b));
        [
            (p[0] + q[0]) / 2.0,
            (p[1] + q[1]) / 2.0,
            (p[2] + q[2]) / 2.0,
        ]
    }

    #[test]
    fn each_propionate_is_a_titratable_site_on_its_carboxylate() {
        let beads = coarse_grain_bytes(SITE.as_bytes(), &SingleBead);
        let sites: Vec<_> = beads.iter().filter(|b| b.res_name == "HEP").collect();
        assert_eq!(sites.len(), 2, "{beads:#?}");
        assert!(sites.iter().all(|b| b.bead_type == BeadType::Titratable));
        for centre in [midpoint("O1A", "O2A"), midpoint("O1D", "O2D")] {
            let nearest = sites
                .iter()
                .map(|b| dist(b, centre))
                .fold(f64::MAX, f64::min);
            assert!(nearest < 0.01, "no HEP bead at {centre:?}");
        }
    }

    fn heme_charge(calc: crate::ChargeCalc) -> f64 {
        let beads = coarse_grain_bytes(SITE.as_bytes(), &SingleBead);
        let q = calc.run(&beads).charges;
        beads
            .iter()
            .zip(q)
            .filter(|(b, _)| b.res_name.starts_with("HE"))
            .map(|(_, q)| q)
            .sum()
    }

    #[test]
    fn heme_carries_two_negative_charges_at_physiological_ph() {
        use crate::ChargeCalc;
        // Two carboxylates, pKa 4.87: fully ionised at 7.4, ~1.3% each at pH 3.
        assert!((heme_charge(ChargeCalc::new().ph(7.4)) + 2.0).abs() < 0.01);
        assert!((heme_charge(ChargeCalc::new().ph(3.0)) + 0.027).abs() < 0.002);
        let half = ChargeCalc::new().ph(7.4).with_pka("hep", 7.4).unwrap();
        assert!((heme_charge(half) + 1.0).abs() < 1e-9);
    }

    #[test]
    fn iron_bound_histidine_does_not_titrate() {
        let beads = coarse_grain_bytes(SITE.as_bytes(), &SingleBead);
        let his = |seq| {
            beads
                .iter()
                .find(|b| b.res_seq == seq && b.chain_id == "A")
                .unwrap()
        };
        assert_eq!(his(87).res_name, "HIF");
        assert!(!his(87).bead_type.is_titratable());
        assert_eq!(
            his(58).res_name,
            "HIS",
            "distal His is 4.5 Å away and stays free"
        );
        assert!(his(58).bead_type.is_titratable());
    }

    #[test]
    fn both_axial_histidines_stay_neutral() {
        let iron = fe();
        let proximal = [16.918, 20.040, 23.871];
        let [x, y, z] = std::array::from_fn(|i| 2.0 * iron[i] - proximal[i]);
        let site = SITE.replace(
            "  21.292  15.608  21.729",
            &format!("{x:8.3}{y:8.3}{z:8.3}"),
        );
        let beads = coarse_grain_bytes(site.as_bytes(), &SingleBead);
        assert_eq!(beads.iter().filter(|b| b.res_name == "HIF").count(), 2);
    }

    #[test]
    fn heme_with_same_sequence_number_does_not_change_protein_titration() {
        let site = SITE.replace("HEM A 142 ", "HEM A  58A");
        let beads = coarse_grain_bytes(site.as_bytes(), &crate::MultiBead);
        let his = beads
            .iter()
            .position(|b| b.res_seq == 58 && b.bead_type == BeadType::Virtual)
            .unwrap();
        assert_eq!(beads.iter().filter(|b| b.res_name == "HEP").count(), 2);
        assert!(crate::ChargeCalc::new().ph(3.0).run(&beads).charges[his] > 0.99);
    }

    #[test]
    fn incomplete_propionate_keeps_its_own_model_mass() {
        use crate::topology::Topology;
        let site = SITE
            .lines()
            .filter(|line| !line.contains(" O1A HEM"))
            .collect::<Vec<_>>()
            .join("\n");
        let beads = coarse_grain_bytes(site.as_bytes(), &SingleBead);
        let topology = Topology::new(&beads, 1e-6);
        for (bead, name) in beads.iter().zip(topology.bead_names()) {
            if bead.res_name == "HEP" {
                let kind = topology.types().find(|kind| kind.name == name).unwrap();
                assert_eq!(bead.mass, kind.mass);
            }
        }
        assert_eq!(
            topology
                .types()
                .filter(|kind| kind.res_name == "HEP")
                .count(),
            2
        );
    }

    #[test]
    fn multi_bead_policy_gives_the_same_heme_and_no_site_on_bound_histidine() {
        let beads = coarse_grain_bytes(SITE.as_bytes(), &crate::MultiBead);
        let count = |name| beads.iter().filter(|b| b.res_name == name).count();
        assert_eq!((count("HEM"), count("HEP")), (1, 2));
        let sites = |seq| {
            beads
                .iter()
                .filter(|b| b.res_seq == seq && b.bead_type == BeadType::Virtual)
                .count()
        };
        assert_eq!(sites(87), 0, "bound His has no titratable side-chain site");
        assert_eq!(sites(58), 1);
    }

    #[test]
    fn every_model_parameterises_heme_beads() {
        use crate::forcefield::{HydrophobicScaling, from_name};
        use crate::{model::CgModel, topology::Topology};
        let beads = coarse_grain_bytes(SITE.as_bytes(), &SingleBead);
        let topology = Topology::new(&beads, 1e-6);
        for name in ["calvados3", "kimhummer", "pasquier"] {
            let ff = from_name(name, HydrophobicScaling::NoScale)
                .unwrap()
                .unwrap();
            let model = CgModel::from_topology(&topology, Some(ff.as_ref())).unwrap();
            for kind in ["HEM", "HEP", "HIF"] {
                let k = model
                    .kinds()
                    .iter()
                    .find(|k| k.name.starts_with(kind))
                    .unwrap();
                assert!(k.sigma.is_some(), "{name}: {kind} has no σ");
            }
            // 28 C + 4 N + Fe, heavy atoms only, as for amino-acid beads from structure.
            let core = model.kinds().iter().find(|k| k.name == "HEM").unwrap();
            assert!(
                (core.mass - 448.2).abs() < 1.0,
                "{name}: HEM mass {}",
                core.mass
            );
        }
    }
}
