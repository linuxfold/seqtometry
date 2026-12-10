use super::Signature;
use serde::Serialize;
use std::{collections::HashMap, sync::LazyLock};

// Bind the published cutoff to the same provenance and ordered markers used during fitting.
const SIGNATURE_SOURCE: &str = "T-cell programs · Human · Cytokine polarization · Cano-Gamez et al. 2020 · doi:10.1038/s41467-020-15543-y · Data 5 · published proteogenomic signature";

#[derive(Serialize)]
pub struct HeldOutRecovery {
    pub tp: usize,
    pub fp: usize,
    #[serde(rename = "fn")]
    pub missed: usize,
    pub tn: usize,
    pub precision: Option<f64>,
    pub recall: Option<f64>,
}

impl HeldOutRecovery {
    fn from_counts(tp: &str, fp: &str, missed: &str, tn: &str) -> Self {
        let tp: usize = tp.parse().unwrap();
        let fp: usize = fp.parse().unwrap();
        let missed: usize = missed.parse().unwrap();
        let tn = tn.parse().unwrap();
        Self {
            tp,
            fp,
            missed,
            tn,
            precision: (tp + fp > 0).then(|| tp as f64 / (tp + fp) as f64),
            recall: (tp + missed > 0).then(|| tp as f64 / (tp + missed) as f64),
        }
    }
}

#[derive(Serialize)]
pub struct GateCalibration {
    pub target: &'static str,
    pub source: &'static str,
    pub cohort: &'static str,
    pub donors: usize,
    pub profiles: usize,
    pub positives: usize,
    pub threshold: f64,
    pub bulk_threshold: f64,
    pub fold_thresholds: Vec<f64>,
    pub bulk: HeldOutRecovery,
    pub single_cell: HeldOutRecovery,
    pub assay_note: &'static str,
}

pub fn t_cell_calibration(set: &Signature) -> Option<&'static GateCalibration> {
    static RULES: LazyLock<HashMap<&str, (&str, GateCalibration)>> = LazyLock::new(|| {
        include_str!("../assets/calibrated-gates.tsv")
            .lines()
            .skip(1)
            .map(|row| {
                let fields: Vec<_> = row.split('\t').collect();
                let [target, signature, genes, source, donors, profiles, positives, threshold, bulk_threshold, fold_thresholds, bulk_tp, bulk_fp, bulk_fn, bulk_tn, sc_tp, sc_fp, sc_fn, sc_tn] =
                    fields[..] else { panic!("Invalid calibrated gate asset") };
                let (cohort, assay_note) = match source {
                    "E-MTAB-10026" => ("Healthy blood CD4 subsets",
                        "Reference labels primarily use surface proteins. The Th17/Th22 split also uses CCR10 RNA."),
                    "GSE266541" => ("Day-14 induced versus expanded blood Treg cultures",
                        "Only two donors contributed. The calibrated gates selected nearly all held-out cells. The cultures differed in both starting cells and medium."),
                    _ => panic!("Unknown calibration cohort {source}"),
                };
                let calibration = GateCalibration {
                    target, source, cohort, assay_note,
                    donors: donors.parse().unwrap(),
                    profiles: profiles.parse().unwrap(),
                    positives: positives.parse().unwrap(),
                    threshold: threshold.parse().unwrap(),
                    bulk_threshold: bulk_threshold.parse().unwrap(),
                    fold_thresholds: fold_thresholds.split(',').map(|v| v.parse().unwrap()).collect(),
                    bulk: HeldOutRecovery::from_counts(bulk_tp, bulk_fp, bulk_fn, bulk_tn),
                    single_cell: HeldOutRecovery::from_counts(sc_tp, sc_fp, sc_fn, sc_tn),
                };
                (signature, (genes, calibration))
            })
            .collect()
    });
    let (genes, rule) = RULES.get(set.name.as_str())?;
    (set.source == SIGNATURE_SOURCE && genes.split(',').eq(set.genes.iter().map(String::as_str)))
        .then_some(rule)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::t_cell_programs;

    #[test]
    fn donor_cutoffs_bind_to_four_exact_published_definitions() {
        let programs = t_cell_programs().collect::<Vec<_>>();
        let calibrated = programs
            .iter()
            .filter_map(|s| t_cell_calibration(s).map(|r| (s, r)))
            .collect::<Vec<_>>();
        assert_eq!(calibrated.len(), 4);
        for (set, rule) in calibrated {
            assert!(rule.fold_thresholds.len() >= 2 && rule.fold_thresholds.len() <= rule.donors);
            assert!((0.0..1.0).contains(&rule.threshold));
            for result in [&rule.bulk, &rule.single_cell] {
                assert_eq!(result.tp + result.missed, rule.positives);
                assert_eq!(
                    result.tp + result.fp + result.missed + result.tn,
                    rule.profiles
                );
            }
            let mut changed = set.clone();
            changed.source = "Imported".into();
            assert!(t_cell_calibration(&changed).is_none());
            changed = set.clone();
            changed.genes.reverse();
            assert!(t_cell_calibration(&changed).is_none());
        }
    }
}
