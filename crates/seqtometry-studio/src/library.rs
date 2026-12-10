use crate::{
    input::{Matrix, extension, read_text},
    score::Population,
};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use std::{
    collections::{HashMap, HashSet},
    path::Path,
    sync::LazyLock,
};

#[derive(Clone, Serialize, Deserialize, Debug, Eq, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Signature {
    pub name: String,
    pub genes: Vec<String>,
    pub source: String,
}

impl Signature {
    pub fn accepts_species(&self, species: &str) -> bool {
        let catalog_species = if self.source.starts_with("Seqtometry PBMC") {
            Some("Human")
        } else {
            self.source
                .strip_prefix("PanglaoDB · ")
                .or_else(|| self.source.strip_prefix("Cross-study consensus · "))
                .or_else(|| self.source.strip_prefix("T-cell programs · "))
                .and_then(|s| s.split(" · ").next())
        };
        species == "All" || catalog_species.is_none_or(|s| s == species)
    }
}

pub fn species_from_symbols(matrix: &Matrix) -> &'static str {
    let anchors = ["CD3D", "ACTB", "GAPDH", "PTPRC", "MALAT1", "RPLP0"];
    let mut human = HashSet::new();
    let mut mouse = HashSet::new();
    for gene in &matrix.genes {
        let uppercase = gene.to_ascii_uppercase();
        if anchors.contains(&uppercase.as_str()) {
            if *gene == uppercase {
                human.insert(uppercase);
            } else {
                mouse.insert(uppercase);
            }
        }
    }
    match (human.len(), mouse.len()) {
        (2.., 0) => "Human",
        (0, 2..) => "Mouse",
        _ => "All",
    }
}

const CONSENSUS: &str = include_str!("../assets/consensus.tsv");
// Frozen records identify historical definitions embedded in saved projects.
const ARCHIVED_CONSENSUS: &str = include_str!("../assets/archived-consensus.tsv");
const PANGLAO_ATLAS: &str = include_str!("../assets/panglao.tsv");
const T_CELL_PROGRAMS: &str = include_str!("../assets/t-cell-programs.tsv");

fn t_cell_programs() -> impl Iterator<Item = Signature> {
    T_CELL_PROGRAMS.lines().skip(1).map(|line| {
        let mut fields = line.split('\t');
        let name = fields.next().unwrap();
        let category = fields.next().unwrap();
        let source = fields.next().unwrap();
        Signature {
            name: name.to_owned(),
            genes: fields
                .next()
                .unwrap()
                .split(',')
                .map(str::to_owned)
                .collect(),
            source: format!("T-cell programs · Human · {category} · {source}"),
        }
    })
}

#[derive(Serialize)]
pub struct TCellGateRecovery {
    pub assay_note: &'static str,
    pub threshold: f64,
    pub true_positives: usize,
    pub false_positives: usize,
    pub false_negatives: usize,
    pub true_negatives: usize,
}

#[derive(Serialize)]
pub struct TCellEvidence {
    pub study: &'static str,
    pub target: &'static str,
    pub profiles: usize,
    pub positives: usize,
    pub average_precision: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gate_recovery: Option<TCellGateRecovery>,
}

pub fn t_cell_evidence(set: &Signature) -> &[TCellEvidence] {
    static TESTED: LazyLock<HashMap<String, (Signature, Vec<TCellEvidence>)>> =
        LazyLock::new(|| {
            let mut programs: HashMap<_, _> = t_cell_programs()
                .map(|s| (s.name.clone(), (s, Vec::new())))
                .collect();
            for line in include_str!("../assets/t-cell-evidence.tsv")
                .lines()
                .skip(1)
            {
                let mut f = line.split('\t');
                let name = f.next().unwrap();
                let mut record = TCellEvidence {
                    study: f.next().unwrap(),
                    target: f.next().unwrap(),
                    profiles: f.next().unwrap().parse().unwrap(),
                    positives: f.next().unwrap().parse().unwrap(),
                    average_precision: f.next().unwrap().parse().unwrap(),
                    gate_recovery: None,
                };
                let genes = f.next_back().unwrap();
                if let Some(threshold) = f.next().filter(|v| !v.is_empty()) {
                    record.gate_recovery = Some(TCellGateRecovery {
                        threshold: threshold.parse().unwrap(),
                        true_positives: f.next().unwrap().parse().unwrap(),
                        false_positives: f.next().unwrap().parse().unwrap(),
                        false_negatives: f.next().unwrap().parse().unwrap(),
                        true_negatives: f.next().unwrap().parse().unwrap(),
                        assay_note: f.next().unwrap_or_default(),
                    });
                }
                if let Some((signature, tests)) = programs.get_mut(name)
                    && genes
                        .split(',')
                        .eq(signature.genes.iter().map(String::as_str))
                {
                    tests.push(record);
                }
            }
            programs
        });
    if let Some((definition, records)) = TESTED.get(&set.name)
        && definition == set
    {
        return records;
    }
    &[]
}

fn consensus_source(species: &str, label: &str, studies: &str) -> String {
    static TISSUES: LazyLock<HashMap<(&str, &str), &str>> = LazyLock::new(|| {
        PANGLAO_ATLAS
            .lines()
            .map(|line| {
                let mut fields = line.split('\t');
                let species = if fields.next().unwrap() == "Hs" {
                    "Human"
                } else {
                    "Mouse"
                };
                ((species, fields.next().unwrap()), fields.next().unwrap())
            })
            .collect()
    });
    let tissue = TISSUES
        .get(&(species, label))
        .copied()
        .unwrap_or("Cross-study references");
    format!("Cross-study consensus · {species} · {tissue} · {studies}")
}

#[derive(Serialize)]
pub struct CrossStudyValidation {
    pub evaluated_studies: usize,
    pub median_average_precision: f64,
    pub median_baseline_average_precision: f64,
    pub comparator: &'static str,
    pub worst_paired_gain: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub external_comparison: Option<&'static ExternalComparison>,
}

#[derive(Deserialize, Serialize)]
pub struct ExternalComparison {
    pub candidate: String,
    pub candidate_model_sha256: String,
    pub cohorts: Vec<ExternalCohort>,
}

#[derive(Deserialize, Serialize)]
pub struct ExternalCohort {
    pub study: String,
    pub positives: usize,
    pub cells: usize,
    pub shipped_average_precision: f64,
    pub atlas_average_precision: f64,
    pub candidate_average_precision: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

fn external_comparison(set: &Signature) -> Option<&'static ExternalComparison> {
    #[derive(Deserialize)]
    struct Record {
        definition: Signature,
        comparison: ExternalComparison,
    }
    static RECORD: LazyLock<Record> = LazyLock::new(|| {
        serde_json::from_str(include_str!("../assets/human-pp-external.json"))
            .expect("valid bundled human PP external comparison")
    });
    (&RECORD.definition == set).then_some(&RECORD.comparison)
}

pub fn cross_study_validation(set: &Signature) -> Option<CrossStudyValidation> {
    if !set.source.starts_with("Cross-study consensus · ") {
        return None;
    }
    let (species, name) = set.name.split_once(" · ")?;
    for line in CONSENSUS
        .lines()
        .skip(1)
        .chain(ARCHIVED_CONSENSUS.lines().skip(1))
    {
        let mut fields = line.split('\t');
        let (sp, label, studies, genes) = (
            fields.next()?,
            fields.next()?,
            fields.next()?,
            fields.next()?,
        );
        if sp == species
            && label == name
            && set.source == consensus_source(sp, label, studies)
            && genes.split(',').count() == set.genes.len()
            && genes
                .split(',')
                .zip(&set.genes)
                .all(|(a, b)| a == b || (sp == "Mouse" && a.eq_ignore_ascii_case(b)))
        {
            return Some(CrossStudyValidation {
                evaluated_studies: fields.next()?.parse().ok()?,
                median_average_precision: fields.next()?.parse().ok()?,
                median_baseline_average_precision: fields.next()?.parse().ok()?,
                worst_paired_gain: fields.next()?.parse().ok()?,
                comparator: fields.next()?,
                external_comparison: external_comparison(set),
            });
        }
    }
    None
}

struct Catalog {
    current: Vec<Signature>,
    previous: Vec<Signature>,
}

impl Catalog {
    fn new(matrix: &Matrix, consensus: &str) -> Self {
        let mut promotions = HashMap::new();
        for (ordinal, line) in consensus.lines().skip(1).enumerate() {
            let mut f = line.split('\t');
            let (species, name, studies, genes) = (
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
            );
            promotions.insert((species, name), (ordinal, studies, genes));
        }
        let mut out = Self {
            current: vec![],
            previous: vec![],
        };
        for line in include_str!("../assets/pbmc.tsv").lines().skip(1) {
            let (name, genes) = line.split_once('\t').unwrap();
            out.current.push(Signature {
                name: format!("PBMC · {name}"),
                genes: genes.split(',').map(str::to_owned).collect(),
                source: "Seqtometry PBMC vignette · human".into(),
            });
        }
        let mut casing: HashMap<String, Vec<&str>> = HashMap::new();
        for g in &matrix.genes {
            let xs = casing.entry(g.to_ascii_uppercase()).or_default();
            if !xs.contains(&g.as_str()) {
                xs.push(g);
            }
        }
        let symbols = |species: &str, genes: &str| {
            genes
                .split(',')
                .map(|gene| {
                    // Only an unambiguous mouse input symbol can override the
                    // published spelling. Human and ambiguous symbols remain exact.
                    if species == "Mouse"
                        && let Some(xs) = casing.get(&gene.to_ascii_uppercase())
                        && let [resolved] = xs.as_slice()
                    {
                        return (*resolved).to_owned();
                    }
                    gene.to_owned()
                })
                .collect()
        };
        for line in PANGLAO_ATLAS.lines() {
            let mut f = line.split('\t');
            let (species, name, tissue, genes) = (
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
            );
            let species = if species == "Hs" { "Human" } else { "Mouse" };
            let mut set = Signature {
                name: format!("{species} · {name}"),
                genes: symbols(species, genes),
                source: format!("PanglaoDB · {species} · {tissue}"),
            };
            if let Some((_, studies, new_genes)) = promotions.remove(&(species, name)) {
                out.previous.push(set.clone());
                set.genes = symbols(species, new_genes);
                set.source = consensus_source(species, name, studies);
            }
            out.current.push(set);
        }
        // New types follow all established indices, in the published bank order.
        let mut additions: Vec<_> = promotions.into_iter().collect();
        additions.sort_unstable_by_key(|(_, (ordinal, _, _))| *ordinal);
        for ((species, name), (_, studies, genes)) in additions {
            out.current.push(Signature {
                name: format!("{species} · {name}"),
                genes: symbols(species, genes),
                source: consensus_source(species, name, studies),
            });
        }
        for line in ARCHIVED_CONSENSUS.lines().skip(1) {
            let mut fields = line.split('\t');
            let (species, name, studies, genes) = (
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
                fields.next().unwrap(),
            );
            out.previous.push(Signature {
                name: format!("{species} · {name}"),
                source: consensus_source(species, name, studies),
                genes: symbols(species, genes),
            });
        }
        out.current.extend(t_cell_programs());
        out
    }

    fn matches(&self, sets: &[Signature]) -> Vec<usize> {
        let mut versions: HashMap<&str, Vec<&Signature>> = HashMap::new();
        for built_in in self.current.iter().chain(&self.previous) {
            versions.entry(&built_in.name).or_default().push(built_in);
        }
        sets.iter()
            .enumerate()
            .filter(|(_, set)| {
                versions
                    .get(set.name.as_str())
                    .is_some_and(|known| known.contains(set))
            })
            .map(|(i, _)| i)
            .collect()
    }
}

pub fn library(matrix: &Matrix) -> Vec<Signature> {
    Catalog::new(matrix, CONSENSUS).current
}

/// Original indices of unmodified shipped signatures, including superseded
/// PanglaoDB and archived consensus definitions embedded in earlier projects.
pub fn built_in_matches(matrix: &Matrix, sets: &[Signature]) -> Vec<usize> {
    Catalog::new(matrix, CONSENSUS).matches(sets)
}

/// Resolve the original matrix-specific atlas markers for an exact promoted
/// definition. A separate name keeps the comparison axis out of catalog-only suggestions.
pub(crate) fn atlas_reference(matrix: &Matrix, set: &Signature) -> Result<Signature> {
    ensure!(
        cross_study_validation(set).is_some_and(|v| v.comparator == "panglaodb"),
        "Choose a validated signature with a PanglaoDB comparator"
    );
    let catalog = Catalog::new(matrix, CONSENSUS);
    let mut versions = catalog.current.iter().chain(&catalog.previous);
    ensure!(
        versions.clone().any(|s| s == set),
        "The selected signature differs from the published markers for this matrix"
    );
    let mut reference = versions
        .find(|s| s.name == set.name && s.source.starts_with("PanglaoDB · "))
        .context("No original atlas definition for this signature")?
        .clone();
    reference.name = format!("PanglaoDB reference · {}", set.name);
    Ok(reference)
}

pub fn read_sets(path: &Path) -> Result<Vec<Signature>> {
    let ext = extension(path);
    ensure!(
        ext == "gmt" || ext == "tsv",
        "Choose a GMT or signature TSV"
    );
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .flexible(true)
        .from_reader(read_text(path)?);
    let mut sets = Vec::new();
    let mut names = HashSet::new();
    for (i, r) in reader.records().enumerate() {
        let r = r?;
        let name = r.get(0).context("Missing signature name")?.trim();
        if ext == "tsv" && i == 0 && name.eq_ignore_ascii_case("name") {
            continue;
        }
        let genes = if ext == "gmt" {
            r.iter().skip(2).collect::<Vec<_>>()
        } else {
            ensure!(
                r.len() == 2,
                "Expected two TSV columns: name and comma-separated genes"
            );
            r[1].split(',').map(str::trim).collect()
        };
        let mut seen = HashSet::new();
        let genes: Vec<String> = genes
            .into_iter()
            // A GMT column is a literal gene identifier. Keep its spelling across
            // exports and R comparisons, including padding present in source atlases.
            .filter(|g| !g.trim().is_empty() && seen.insert(*g))
            .map(str::to_owned)
            .collect();
        ensure!(
            !name.is_empty() && !genes.is_empty() && names.insert(name.to_owned()),
            "Empty or duplicate signature at line {}",
            i + 1
        );
        sets.push(Signature {
            name: name.into(),
            genes,
            source: if ext == "gmt" {
                r[1].to_owned()
            } else {
                "Imported TSV".into()
            },
        });
    }
    if sets.is_empty() {
        bail!("Empty signature library");
    }
    Ok(sets)
}

#[path = "gate_calibration.rs"]
mod gate_calibration;
pub use gate_calibration::t_cell_calibration;

#[path = "ranking.rs"]
mod ranking;
pub use ranking::{Suggestion, suggest_for_species};

/// Rank all species for callers without a species selection.
pub fn suggest(sets: &[Signature], p: &Population, matrix: &Matrix) -> Vec<Suggestion> {
    suggest_for_species(sets, p, matrix, "All")
}

pub fn suggested_axes(
    sets: &[Signature],
    ranked: &[Suggestion],
    pop: &Population,
    species: &str,
) -> Option<[usize; 2]> {
    let mut candidates = ranked
        .iter()
        .filter(|r| sets[r.id].accepts_species(species));
    let x = candidates.next()?.id;
    let first: HashSet<_> = sets[x]
        .genes
        .iter()
        .filter(|g| pop.contains_gene(g))
        .collect();
    let mut y = x;
    let mut best = 0.;
    for r in candidates {
        let shared = sets[r.id]
            .genes
            .iter()
            .filter(|g| first.contains(g))
            .collect::<HashSet<_>>()
            .len();
        let union = first.len() + r.matched - shared;
        let difference = 1. - shared as f64 / union as f64;
        // Downweight redundant axes using Jaccard similarity on variable markers.
        let score = r.rank * difference;
        if score > best {
            best = score;
            y = r.id;
        }
    }
    Some([x, y])
}

#[cfg(test)]
mod catalog_tests {
    use super::*;
    use crate::{
        project::{Gate, Project, Region},
        score::Population,
    };
    use tempfile::tempdir;

    const EXAMPLE: &str = "species\tcell_type\tstudies\tgenes\nMouse\tMacrophages\tstudy-a,study-b\tCd68,Amb,Onlymouse\nHuman\tMacrophages\tstudy-c,study-d\tCD68,ONLYMOUSE\nMouse\tNovel type\tstudy-a,study-b\tCd68\n";

    fn matrix() -> Matrix {
        Matrix {
            name: "Example".into(),
            sparse_input: false,
            genes: ["CD68", "AMB", "aMb", "Onlymouse", "Actb"]
                .map(str::to_owned)
                .to_vec(),
            ids: ["one", "two", "three"].map(str::to_owned).to_vec(),
            cells: vec![
                vec![(0, 3.), (3, 1.)],
                vec![(1, 2.), (3, 4.)],
                vec![(0, 1.), (1, 4.), (4, 7.)],
            ],
        }
    }

    #[test]
    fn human_t_cell_bank_preserves_definitions_and_exposes_only_matching_evidence() {
        let m = matrix();
        let programs = t_cell_programs().collect::<Vec<_>>();
        assert_eq!(programs.len(), 32);
        assert!(library(&m).ends_with(&programs));
        let mut names = HashSet::new();
        for s in &programs {
            assert!(names.insert(&s.name));
            assert!(s.accepts_species("Human") && !s.accepts_species("Mouse"));
            assert!(s.genes.len() >= 3);
            assert_eq!(s.genes.iter().collect::<HashSet<_>>().len(), s.genes.len());
            assert!(cross_study_validation(s).is_none());
            assert!(
                !t_cell_evidence(s).is_empty(),
                "Missing external evidence for {}",
                s.name
            );
            for e in t_cell_evidence(s) {
                assert!(e.positives > 0 && e.positives < e.profiles);
                assert!((0.0..=1.0).contains(&e.average_precision));
                if let Some(gate) = &e.gate_recovery {
                    assert!(!gate.assay_note.is_empty());
                    assert!((0.0..=1.0).contains(&gate.threshold));
                    assert_eq!(gate.true_positives + gate.false_negatives, e.positives);
                    assert_eq!(
                        gate.false_positives + gate.true_negatives,
                        e.profiles - e.positives
                    );
                }
            }
        }
        let tested = programs
            .iter()
            .find(|s| s.name.ends_with("CD4 sorted Th17"))
            .unwrap();
        assert!(
            t_cell_evidence(tested)
                .iter()
                .any(|e| e.study.contains("Monaco"))
        );
        let mut copy = tested.clone();
        copy.genes.reverse();
        assert!(t_cell_evidence(&copy).is_empty());
        copy = tested.clone();
        copy.source = "Custom".into();
        assert!(t_cell_evidence(&copy).is_empty());
    }

    #[test]
    fn upgrades_in_place_and_preserves_published_mouse_and_human_symbol_rules() {
        let m = matrix();
        let old = Catalog::new(&m, "");
        let new = Catalog::new(&m, EXAMPLE);
        assert_eq!(new.current.len(), old.current.len() + 1);
        for (a, b) in old
            .current
            .iter()
            .zip(&new.current)
            .take_while(|(s, _)| !s.source.starts_with("T-cell programs · "))
        {
            assert_eq!(a.name, b.name);
            if !a.name.ends_with(" · Macrophages") {
                assert_eq!(a, b);
            }
        }
        let mouse = new
            .current
            .iter()
            .find(|s| s.name == "Mouse · Macrophages")
            .unwrap();
        assert_eq!(mouse.genes, ["CD68", "Amb", "Onlymouse"]); // two case variants of AMB
        assert!(
            mouse.source.contains("study-a,study-b")
                && mouse.accepts_species("Mouse")
                && !mouse.accepts_species("Human")
        );
        let human = new
            .current
            .iter()
            .find(|s| s.name == "Human · Macrophages")
            .unwrap();
        assert_eq!(human.genes, ["CD68", "ONLYMOUSE"]);
        assert!(human.accepts_species("Human") && !human.accepts_species("Mouse"));
        let novel = new
            .current
            .iter()
            .find(|s| s.name == "Mouse · Novel type")
            .unwrap();
        assert_eq!(novel.name, "Mouse · Novel type");
        assert_eq!(new.matches(&[novel.clone()]), [0]);
        let mut edited = mouse.clone();
        edited.genes.reverse();
        let mut relabeled = mouse.clone();
        relabeled.source = "Custom".into();
        let mut alias = mouse.clone();
        alias.name = "Discovery · Mouse · Macrophages".into();
        assert_eq!(new.matches(&[edited, mouse.clone(), relabeled, alias]), [1]);
    }

    #[test]
    fn reopening_a_legacy_project_keeps_saved_scores_signatures_and_gate_axes() {
        let mut project = Project::new(matrix());
        project.sets = Catalog::new(&project.matrix, "").current;
        let id = project
            .sets
            .iter()
            .position(|s| s.name == "Mouse · Macrophages")
            .unwrap();
        let legacy = project.sets[id].clone();
        project.set_axes_for(None, [id, id]);
        project.gates.push(Gate {
            name: "saved gate".into(),
            parent: None,
            x: id,
            y: id,
            region: Region::Interval([0., 1.]),
            rows: vec![0, 2],
        });
        let scores = |p: &Project| {
            Population::new(&p.matrix, p.rows(None)).scores_many(&[&p.sets[id].genes], false)
        };
        let original = scores(&project);
        let d = tempdir().unwrap();
        let path = d.path().join("old.seqstudio");
        project.save(&path).unwrap();
        let saved = Project::open(&path).unwrap();
        assert_eq!(saved.sets[id], legacy);
        assert_eq!(scores(&saved), original);
        assert_eq!(saved.axes_for(None), Some([id, id]));
        assert_eq!(saved.gates[0].rows, [0, 2]);
        let upgraded = Catalog::new(&saved.matrix, EXAMPLE);
        assert_ne!(upgraded.current[id], legacy);
        assert_eq!(
            upgraded.matches(&saved.sets),
            (0..saved.sets.len()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn archived_pp_definition_retains_exact_recognition_after_replacement_or_reversion() {
        let m = matrix();
        let name = "Human · Gamma (PP) cells";
        let archived = Catalog::new(&m, ARCHIVED_CONSENSUS)
            .current
            .into_iter()
            .find(|s| s.name == name)
            .unwrap();
        assert_eq!(
            archived.source,
            "Cross-study consensus · Human · Pancreas · baron,muraro,segerstolpe,xin"
        );
        assert_eq!(archived.genes.len(), 30);
        let mut forged_source = archived.clone();
        forged_source.source = forged_source.source.replace("Pancreas", "Imported");
        let mut reordered = archived.clone();
        reordered.genes.swap(0, 1);
        let mut renamed = archived.clone();
        renamed.name = "User copy · Gamma (PP) cells".into();
        for current_bank in [
            "",
            "species\tcell_type\tstudies\tgenes\nHuman\tGamma (PP) cells\tnew-study\tOTHER,GENES\n",
        ] {
            let catalog = Catalog::new(&m, current_bank);
            let current = catalog.current.iter().find(|s| s.name == name).unwrap();
            assert_ne!(*current, archived);
            assert_eq!(
                catalog.matches(&[
                    current.clone(),
                    archived.clone(),
                    forged_source.clone(),
                    reordered.clone(),
                    renamed.clone()
                ]),
                [0, 1]
            );
        }
        let evidence = cross_study_validation(&archived).unwrap();
        assert_eq!(evidence.evaluated_studies, 4);
        assert_eq!(evidence.median_average_precision, 0.9866746405218831);
        assert_eq!(
            evidence.median_baseline_average_precision,
            0.9552825781031921
        );
        let external = evidence.external_comparison.unwrap();
        assert_eq!(external.candidate, "recurrent24plus8");
        assert_eq!(
            external.candidate_model_sha256,
            "28c522c65966b357082ce0c01f1564ca23a36cc320def05f9b19adcab7a78fab"
        );
        assert_eq!(
            external
                .cohorts
                .iter()
                .map(|c| (c.study.as_str(), c.positives, c.cells))
                .collect::<Vec<_>>(),
            [
                ("Wang", 18, 457),
                ("Tritschler", 121, 26_474),
                ("Tosti adult", 75, 79_367),
                ("van Gurp (enriched)", 4_082, 15_082)
            ]
        );
        let wang = &external.cohorts[0];
        assert!((wang.atlas_average_precision - 0.8954235660376012).abs() < 1e-15);
        assert!((wang.candidate_average_precision - 0.8178313654964842).abs() < 1e-15);
        assert!((wang.shipped_average_precision - 0.8191216647034502).abs() < 1e-15);
        let mut different_genes = archived.clone();
        different_genes.genes[0] = "INS".into();
        for edited in [forged_source, reordered, renamed, different_genes] {
            assert!(external_comparison(&edited).is_none());
            assert!(cross_study_validation(&edited).is_none());
        }
    }

    #[test]
    fn shipped_bank_has_valid_unique_names_studies_and_genes() {
        let current = library(&matrix());
        let tested_pp = Catalog::new(&matrix(), ARCHIVED_CONSENSUS)
            .current
            .into_iter()
            .find(|s| s.name == "Human · Gamma (PP) cells")
            .unwrap();
        let mut records = CONSENSUS.lines();
        assert_eq!(
            records.next(),
            Some(
                "species\tcell_type\tstudies\tgenes\tevaluated_studies\tmedian_ap\tmedian_baseline_ap\tworst_paired_gain\tcomparator"
            )
        );
        let mut names = HashSet::new();
        for line in records {
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(fields.len(), 9);
            assert!(matches!(fields[8], "panglaodb" | "prevalence"));
            let name = format!("{} · {}", fields[0], fields[1]);
            let published = current.iter().find(|s| s.name == name).unwrap();
            let evidence = cross_study_validation(published).unwrap();
            let serialized = serde_json::to_value(&evidence).unwrap();
            assert_eq!(
                serialized.get("external_comparison").is_some(),
                published == &tested_pp
            );
            assert!(evidence.evaluated_studies >= 2);
            assert_eq!(evidence.comparator, fields[8]);
            assert!((0.0..=1.0).contains(&evidence.median_average_precision));
            assert!((0.0..=1.0).contains(&evidence.median_baseline_average_precision));
            assert!(
                matches!(fields[0], "Mouse" | "Human")
                    && !fields[1].is_empty()
                    && names.insert((fields[0], fields[1]))
            );
            for field in &fields[2..4] {
                let mut seen = HashSet::new();
                assert!(
                    field
                        .split(',')
                        .all(|s| !s.is_empty() && s.trim() == s && seen.insert(s))
                );
            }
        }
    }
}
