//! Amino acid definitions and titratable side-chain groups.
//!
//! Each amino acid is reduced to a single backbone bead at the center of mass.
//! Titratable residues get an additional side-chain bead placed at the charge center.

use std::collections::BTreeMap;

use crate::mmcif::AtomRecord;

/// The 20 standard amino acid three-letter codes.
pub const STANDARD_RESIDUES: &[&str] = &[
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
];

/// Hydrophobic amino acid residues used for pair scaling.
///
/// Based on the Calvados 3 model convention where these residues have
/// significant hydrophobic character (λ > ~0.3). CYS is excluded because
/// it is treated as titratable; GLY is excluded despite high λ because
/// its small size makes hydrophobic pairing physically insignificant.
pub const HYDROPHOBIC_RESIDUES: &[&str] = &[
    "ALA", "ILE", "LEU", "MET", "PHE", "PRO", "TRP", "TYR", "VAL",
];

/// Water, dropped by both parsers: crystallographic names and common MD force-field ones.
pub fn is_water(res_name: &str) -> bool {
    matches!(
        res_name,
        "HOH" | "WAT" | "DOD" | "H2O" | "SOL" | "TIP" | "TIP3" | "TIP3P" | "TIP4" | "TIP4P" | "SPC"
    )
}

/// Returns true if residue name is a standard amino acid or a known variant (CYX).
pub fn is_amino_acid(res_name: &str) -> bool {
    STANDARD_RESIDUES.contains(&parent_residue(res_name))
}

/// Known metal ions to keep as individual beads.
const METAL_IONS: &[&str] = &[
    "ZN", "FE", "MG", "CA", "MN", "CU", "CO", "NI", "CD", "NA", "K",
];

/// Returns true if the record is a coordinated metal ion.
pub fn is_metal_ion(record: &AtomRecord) -> bool {
    // Metal ions are typically HETATM with residue name == element symbol
    record.record_name == "HETATM" && METAL_IONS.contains(&record.res_name.as_str())
}

/// Atomic mass in Da from element symbol.
pub fn atomic_mass(element: &str) -> f64 {
    match element {
        "H" => 1.008,
        "C" => 12.011,
        "N" => 14.007,
        "O" => 15.999,
        "S" => 32.06,
        "SE" => 78.971,
        "P" => 30.974,
        // Both uppercase (mmCIF) and mixed case (PDB-style) element symbols
        "FE" | "Fe" => 55.845,
        "ZN" | "Zn" => 65.38,
        "MG" | "Mg" => 24.305,
        "CA" | "Ca" => 40.078,
        "MN" | "Mn" => 54.938,
        "CU" | "Cu" => 63.546,
        "CO" | "Co" => 58.933,
        "NI" | "Ni" => 58.693,
        "CD" | "Cd" => 112.414,
        "NA" | "Na" => 22.990,
        "K" => 39.098,
        _ => {
            log::warn!("Unknown element '{element}', using mass 0.0");
            0.0
        }
    }
}

/// A titratable group definition.
#[derive(Clone, Debug)]
pub struct TitratableGroup {
    /// Residue name (e.g., "ASP", "GLU", "HIS", "LYS", "ARG", "CYS", "TYR").
    pub res_name: &'static str,
    /// pKa value for Henderson-Hasselbalch calculation.
    pub pka: f64,
    /// Net charge of the protonated form.
    pub charge_protonated: f64,
    /// Net charge of the deprotonated form.
    pub charge_deprotonated: f64,
    /// Atom names that define the charge center (averaged for bead position).
    pub center_atoms: &'static [&'static str],
    /// Element symbol for the bead name (e.g., "O", "N", "S").
    pub element: &'static str,
}

/// Standard titratable groups. Default pKa values are from blocked Ala pentapeptides
/// (Thurlkill et al. 2006, doi:10.1110/ps.051840806), i.e. groups in an unfolded chain,
/// matching Faunus. Arg was not measured there; 12.0 is the conventional value.
pub static TITRATABLE_GROUPS: &[TitratableGroup] = &[
    TitratableGroup {
        res_name: "ASP",
        pka: 3.67,
        charge_protonated: 0.0,
        charge_deprotonated: -1.0,
        center_atoms: &["OD1", "OD2"],
        element: "O",
    },
    TitratableGroup {
        res_name: "GLU",
        pka: 4.25,
        charge_protonated: 0.0,
        charge_deprotonated: -1.0,
        center_atoms: &["OE1", "OE2"],
        element: "O",
    },
    TitratableGroup {
        res_name: "HIS",
        pka: 6.54,
        charge_protonated: 1.0,
        charge_deprotonated: 0.0,
        center_atoms: &["ND1", "NE2"],
        element: "N",
    },
    TitratableGroup {
        res_name: "CYS",
        pka: 8.55,
        charge_protonated: 0.0,
        charge_deprotonated: -1.0,
        center_atoms: &["SG"],
        element: "S",
    },
    TitratableGroup {
        res_name: "TYR",
        pka: 9.84,
        charge_protonated: 0.0,
        charge_deprotonated: -1.0,
        center_atoms: &["OH"],
        element: "O",
    },
    TitratableGroup {
        res_name: "LYS",
        pka: 10.40,
        charge_protonated: 1.0,
        charge_deprotonated: 0.0,
        center_atoms: &["NZ"],
        element: "N",
    },
    TitratableGroup {
        res_name: "ARG",
        pka: 12.0,
        charge_protonated: 1.0,
        charge_deprotonated: 0.0,
        center_atoms: &["NH1", "NH2"],
        element: "N",
    },
];

/// N-terminal group.
pub static NTERM_GROUP: TitratableGroup = TitratableGroup {
    res_name: "NTR",
    pka: 8.0,
    charge_protonated: 1.0,
    charge_deprotonated: 0.0,
    center_atoms: &["N"],
    element: "N",
};

/// C-terminal group.
pub static CTERM_GROUP: TitratableGroup = TitratableGroup {
    res_name: "CTR",
    pka: 3.67,
    charge_protonated: 0.0,
    charge_deprotonated: -1.0,
    center_atoms: &["OXT", "O"],
    element: "O",
};

/// Heme propionate. pKa of propionic acid in water (4.87); not in Thurlkill's table.
/// Centre atoms are those of the A ring; the D-ring site is placed alongside it.
pub static HEME_PROPIONATE: TitratableGroup = TitratableGroup {
    res_name: "HEP",
    pka: 4.87,
    charge_protonated: 0.0,
    charge_deprotonated: -1.0,
    center_atoms: &["O1A", "O2A"],
    element: "O",
};

/// Look up the titratable group for a residue or cofactor site, if any.
pub fn find_titratable_group(res_name: &str) -> Option<&'static TitratableGroup> {
    TITRATABLE_GROUPS
        .iter()
        .chain([&HEME_PROPIONATE])
        .find(|g| g.res_name == res_name)
}

/// All titratable groups: side chains, heme propionate, NTR and CTR.
fn all_groups() -> impl Iterator<Item = &'static TitratableGroup> {
    TITRATABLE_GROUPS
        .iter()
        .chain([&HEME_PROPIONATE, &NTERM_GROUP, &CTERM_GROUP])
}

/// Names accepted as pKa override keys: side chains, HEP, NTR and CTR.
fn titratable_names() -> impl Iterator<Item = &'static str> {
    all_groups().map(|g| g.res_name)
}

/// Validated pKa overrides. Keys are upper-cased and checked on every route
/// in (builder, serde, CLI), so lookups never miss on a typo or case mismatch.
#[derive(Clone, Debug, Default, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Deserialize, serde::Serialize),
    serde(try_from = "BTreeMap<String, f64>", into = "BTreeMap<String, f64>")
)]
pub struct PkaOverrides(BTreeMap<String, f64>);

impl PkaOverrides {
    /// Add an override (case-insensitive name). Rejects unknown names,
    /// non-finite values, and repeats, which would otherwise drop a value silently.
    pub fn insert(&mut self, name: &str, pka: f64) -> Result<(), String> {
        let name = name.trim().to_ascii_uppercase();
        if !titratable_names().any(|n| n == name) {
            let valid: Vec<_> = titratable_names().collect();
            return Err(format!(
                "unknown titratable group '{name}' (valid: {})",
                valid.join(", ")
            ));
        }
        if !pka.is_finite() {
            return Err(format!("pKa for {name} must be finite, got {pka}"));
        }
        if self.0.contains_key(&name) {
            return Err(format!("pKa for {name} given more than once"));
        }
        self.0.insert(name, pka);
        Ok(())
    }

    /// True if no overrides are set.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// pKa for `group`: the override if set, else the default.
    pub fn effective(&self, group: &TitratableGroup) -> f64 {
        self.0.get(group.res_name).copied().unwrap_or(group.pka)
    }

    /// Effective pKa of every group, for recording in output headers.
    pub fn table(&self) -> impl Iterator<Item = (&'static str, f64)> + '_ {
        all_groups().map(|g| (g.res_name, self.effective(g)))
    }
}

/// One `NAME=PKA` override as written on a command line; validated when collected
/// with [`PkaOverrides::try_from_iter`].
#[derive(Clone, Debug, PartialEq)]
pub struct PkaOverride {
    name: String,
    pka: f64,
}

impl std::str::FromStr for PkaOverride {
    type Err = String;
    fn from_str(arg: &str) -> Result<Self, String> {
        let (name, value) = arg
            .split_once('=')
            .ok_or_else(|| format!("expected NAME=PKA, got '{arg}'"))?;
        let pka = value
            .trim()
            .parse()
            .map_err(|_| format!("invalid pKa value '{value}'"))?;
        Ok(Self {
            name: name.to_string(),
            pka,
        })
    }
}

impl PkaOverrides {
    /// Collects overrides, rejecting what [`PkaOverrides::insert`] rejects.
    ///
    /// # Errors
    /// On an unknown group, a non-finite pKa or a group given twice.
    pub fn try_from_iter(overrides: impl IntoIterator<Item = PkaOverride>) -> Result<Self, String> {
        let mut all = Self::default();
        for PkaOverride { name, pka } in overrides {
            all.insert(&name, pka)?;
        }
        Ok(all)
    }
}

impl TryFrom<BTreeMap<String, f64>> for PkaOverrides {
    type Error = String;
    fn try_from(map: BTreeMap<String, f64>) -> Result<Self, String> {
        let mut overrides = Self::default();
        for (name, pka) in map {
            overrides.insert(&name, pka)?;
        }
        Ok(overrides)
    }
}

impl From<PkaOverrides> for BTreeMap<String, f64> {
    fn from(overrides: PkaOverrides) -> Self {
        overrides.0
    }
}

/// Full effective table ("ASP=3.67 GLU=4.25 ..."), so logs and headers show
/// every value used, not only the overrides.
impl std::fmt::Display for PkaOverrides {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let pairs: Vec<_> = self.table().map(|(n, p)| format!("{n}={p:.2}")).collect();
        write!(f, "{}", pairs.join(" "))
    }
}

const CYS: &str = "CYS";

/// SS-bonded cysteine (Amber convention). Kept distinct because it's not
/// titratable and must not share a type name with free CYS.
const CYX: &str = "CYX";

const HIS: &str = "HIS";

/// His bonded to a heme Fe. Kept distinct, like CYX, because it is not titratable.
pub const HIF: &str = "HIF";

/// Amber/CHARMM protonation-state labels. Charges are recomputed by titration,
/// so the input's protonation state is dropped and the parent name is used.
const PROTONATION_VARIANTS: &[(&str, &str)] = &[
    ("HID", "HIS"),
    ("HIE", "HIS"),
    ("HIP", "HIS"),
    ("HSD", "HIS"),
    ("HSE", "HIS"),
    ("HSP", "HIS"),
    ("ASH", "ASP"),
    ("GLH", "GLU"),
    ("LYN", "LYS"),
    ("ARN", "ARG"),
    ("TYM", "TYR"),
    ("CYM", CYS),
];

/// Standard residue a variant label stands for (CYX, HIF, HIE, ... → parent).
pub fn parent_residue(res_name: &str) -> &str {
    match res_name {
        CYX => return CYS,
        HIF => return HIS,
        _ => {}
    }
    PROTONATION_VARIANTS
        .iter()
        .find(|(v, _)| *v == res_name)
        .map_or(res_name, |(_, parent)| parent)
}

/// Bead residue name: protonation variants collapse to the parent; SS-bonded
/// cysteines (detected or input-labelled) become CYX.
pub fn residue_name(res_name: &str, is_ss_bonded: bool) -> &str {
    match parent_residue(res_name) {
        CYS if is_ss_bonded || res_name == CYX => CYX,
        HIS if res_name == HIF => HIF,
        parent => parent,
    }
}

/// Histidine under any label, for metal-ligand detection.
pub fn is_histidine(res_name: &str) -> bool {
    parent_residue(res_name) == HIS
}

/// Cysteine under any label, for disulfide detection.
pub fn is_cysteine(res_name: &str) -> bool {
    parent_residue(res_name) == CYS
}

#[cfg(test)]
mod tests {
    use super::*;

    // Malformed text fails at parse; names and repeats fail on collection.
    #[test]
    fn pka_overrides_parse_then_validate() {
        let parse = |args: &[&str]| -> Result<PkaOverrides, String> {
            let parsed = args
                .iter()
                .map(|a| a.parse())
                .collect::<Result<Vec<_>, _>>()?;
            PkaOverrides::try_from_iter(parsed)
        };
        let ok = parse(&[" his =6.3", "CTR=3.1"]).unwrap();
        assert_eq!(
            ok.effective(all_groups().find(|g| g.res_name == "HIS").unwrap()),
            6.3
        );
        assert!(parse(&["HIS"]).is_err());
        assert!(parse(&["HIS=abc"]).is_err());
        assert!(parse(&["XYZ=1"]).is_err());
        assert!(parse(&["HIS=6", "his=7"]).is_err());
    }

    #[test]
    fn standard_residues_recognized() {
        assert!(is_amino_acid("ALA"));
        assert!(is_amino_acid("GLU"));
        assert!(!is_amino_acid("HOH"));
        assert!(!is_amino_acid("ZN"));
    }

    #[test]
    fn titratable_groups_found() {
        assert!(find_titratable_group("ASP").is_some());
        assert!(find_titratable_group("GLU").is_some());
        assert!(find_titratable_group("HIS").is_some());
        assert!(find_titratable_group("LYS").is_some());
        assert!(find_titratable_group("ARG").is_some());
        assert!(find_titratable_group("CYS").is_some());
        assert!(find_titratable_group("TYR").is_some());
        assert!(find_titratable_group("ALA").is_none());
    }

    #[test]
    fn default_pka_is_thurlkill() {
        let expected = [
            ("ASP", 3.67),
            ("GLU", 4.25),
            ("HIS", 6.54),
            ("CYS", 8.55),
            ("TYR", 9.84),
            ("LYS", 10.40),
            ("ARG", 12.0),
        ];
        for (name, pka) in expected {
            assert_eq!(find_titratable_group(name).unwrap().pka, pka, "{name}");
        }
        assert_eq!(NTERM_GROUP.pka, 8.0);
        assert_eq!(CTERM_GROUP.pka, 3.67);
        assert_eq!(HEME_PROPIONATE.pka, 4.87);
        assert_eq!(titratable_names().count(), 10);
    }

    #[test]
    fn pka_overrides_validate() {
        let mut o = PkaOverrides::default();
        o.insert("his", 6.0).unwrap();
        assert_eq!(o.effective(find_titratable_group("HIS").unwrap()), 6.0);
        assert_eq!(o.effective(&CTERM_GROUP), CTERM_GROUP.pka);
        assert!(o.to_string().contains("HIS=6.00 "));
        assert!(o.insert("HIS", 7.0).is_err(), "repeat");
        assert!(o.insert("FOO", 4.0).is_err());
        assert!(o.insert("CTR", f64::NAN).is_err());
        assert_eq!(o.table().count(), 10);
        // Map route (serde) normalises case and rejects bad keys
        let ok = PkaOverrides::try_from(BTreeMap::from([("ctr".to_string(), 3.1)])).unwrap();
        assert_eq!(ok.effective(&CTERM_GROUP), 3.1);
        assert!(PkaOverrides::try_from(BTreeMap::from([("CTRM".to_string(), 3.1)])).is_err());
        let dup = BTreeMap::from([("his".to_string(), 6.0), ("HIS".to_string(), 7.0)]);
        assert!(PkaOverrides::try_from(dup).is_err());
    }

    #[test]
    fn ss_bonded_cys_is_cyx() {
        assert_eq!(residue_name("CYS", true), "CYX");
        assert_eq!(residue_name("CYS", false), "CYS");
        assert_eq!(residue_name("ALA", true), "ALA");
        assert_eq!(parent_residue(residue_name("CYS", true)), "CYS");
        assert_eq!(parent_residue("ALA"), "ALA");
        assert!(find_titratable_group("CYX").is_none());
    }

    #[test]
    fn input_cyx_is_cysteine() {
        assert!(is_amino_acid("CYX"));
        assert!(is_cysteine("CYX"));
        assert!(is_cysteine("CYS"));
        // Already-labelled CYX stays CYX, so it never titrates.
        assert_eq!(residue_name("CYX", false), "CYX");
    }

    #[test]
    fn protonation_variants_collapse_to_parent() {
        for (variant, parent) in PROTONATION_VARIANTS {
            assert!(is_amino_acid(variant), "{variant}");
            assert_eq!(residue_name(variant, false), *parent);
            assert!(find_titratable_group(residue_name(variant, false)).is_some());
        }
        assert_eq!(residue_name("CYM", true), "CYX");
    }

    #[test]
    fn metal_ions_detected() {
        let zn = AtomRecord {
            record_name: "HETATM".into(),
            name: "ZN".into(),
            alt_loc: String::new(),
            res_name: "ZN".into(),
            chain_id: "A".into(),
            res_seq: 100,
            i_code: String::new(),
            x: 0.0,
            y: 0.0,
            z: 0.0,
            element: "ZN".into(),
        };
        assert!(is_metal_ion(&zn));
    }
}
