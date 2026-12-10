use super::{
    input::{self, Matrix},
    library::{self, Signature},
    project::{Gate, Project, Region, export_set},
    score::{Population, markers},
};
use seqtometry_graphics::gate::PlotPoint;
use std::{fs, sync::Arc};
use tempfile::tempdir;

fn matrix() -> Matrix {
    Matrix {
        name: "Reference".into(),
        sparse_input: false,
        genes: ["a", "b", "c", "d", "e"].map(str::to_owned).into(),
        ids: ["c,1", "c2", "c3"].map(str::to_owned).into(),
        cells: vec![
            vec![(0, 1.), (1, 2.), (3, 4.), (4, 5.)],
            vec![(0, 8.), (1, 7.), (2, 9.), (4, 2.)],
            vec![(0, 3.), (1, 4.), (2, 2.), (4, 1.)],
        ],
    }
}
fn set(name: &str, genes: &[&str]) -> Signature {
    Signature {
        name: name.into(),
        genes: genes.iter().map(|g| g.to_string()).collect(),
        source: "test".into(),
    }
}
#[test]
fn gmt_roundtrip_preserves_exact_score_membership() {
    let tmp = tempdir().unwrap();
    let path = tmp.path().join("members.gmt");
    let original = set("markers", &["a", "c "]);
    export_set(&path, &original).unwrap();
    let imported = library::read_sets(&path).unwrap().remove(0);
    assert_eq!(imported.genes, original.genes);
    let matrix = Arc::new(matrix());
    let population = Population::new(&matrix, vec![0, 1, 2]);
    let scores = population.scores_many(&[&imported.genes, &original.genes], false);
    assert_eq!(scores[0], scores[1]);

    let tsv = tmp.path().join("human-list.tsv");
    fs::write(&tsv, "markers\ta, c \n").unwrap();
    assert_eq!(library::read_sets(&tsv).unwrap()[0].genes, ["a", "c"]);
}

#[test]
fn r_example_and_streaming_agree_including_undefined_sets() {
    let m = Arc::new(matrix());
    let sets = [
        set("Sig", &["a", "c"]),
        set("absent", &["NOHIT"]),
        set("all", &["a", "b", "c", "d", "e"]),
    ];
    let genes: Vec<_> = sets.iter().map(|s| s.genes.as_slice()).collect();
    for budget in [0, usize::MAX] {
        let p = Population::with_budget(&m, vec![0, 1, 2], budget);
        let scored = p.scores_many(&genes, true);
        assert_eq!(&scored[0][..2], &[0., 1.]);
        assert!((scored[0][2] - 0.5).abs() <= f64::EPSILON);
        assert!(scored[1..].iter().flatten().all(|v| v.is_nan()));
        let raw = p.scores_many(&genes, false);
        assert_eq!(raw[1], [-1.; 3]);
        assert_eq!(raw[2], [1.; 3]);
    }
}

#[cfg(any(target_os = "linux", all(target_os = "windows", target_env = "gnu")))]
#[test]
fn dense_gene_moments_match_matrixstats_for_tied_zeros() {
    let mut m = matrix();
    m.cells = vec![vec![], vec![], vec![(0, 1.)]];
    let population = Population::new(&Arc::new(m), vec![0, 1, 2]);
    // matrixStats::rowMeans2 and rowSds(center = mean) for c(0, 0, 1).
    assert_eq!(population.means[0], 0.33333333333333337);
    assert_eq!(population.sds[0], 0.5773502691896258);
}

#[cfg(all(target_os = "windows", target_env = "gnu", target_arch = "x86_64"))]
#[test]
fn windows_dense_scoring_restores_the_rayon_workers_x87_precision() {
    fn control_word() -> u16 {
        let mut word = 0u16;
        unsafe {
            std::arch::asm!("fnstcw word ptr [{p}]", p = in(reg) &raw mut word,
                            options(nostack, preserves_flags));
        }
        word
    }

    fn set_control_word(word: u16) {
        unsafe {
            std::arch::asm!("fldcw word ptr [{p}]", p = in(reg) &raw const word,
                            options(nostack, preserves_flags));
        }
    }

    struct RestoreControlWord(u16);
    impl Drop for RestoreControlWord {
        fn drop(&mut self) {
            set_control_word(self.0);
        }
    }

    let caller_word = control_word();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    let original = pool.install(|| {
        let original = control_word();
        let _restore_on_exit = RestoreControlWord(original);
        // Emulate a standalone Windows worker with 53-bit precision and round-to-nearest.
        let standalone_word = (original & !0x0f00) | 0x0200;
        set_control_word(standalone_word);
        let mut m = matrix();
        m.cells = vec![vec![], vec![], vec![(0, 5.)]];
        let population = Population::new(&Arc::new(m), vec![0, 1, 2]);
        // For c(0, 0, 5), using 53 bits throughout would round this SD one ULP higher.
        assert_eq!(population.sds[0], 2.8867513459481287);
        assert_eq!(control_word(), standalone_word);
        original
    });
    assert_eq!(pool.install(control_word), original);
    assert_eq!(control_word(), caller_word);
}

#[cfg(any(target_os = "linux", all(target_os = "windows", target_env = "gnu")))]
#[test]
fn sparse_gene_moments_match_sparsematrixstats_for_implicit_zeros() {
    let mut m = matrix();
    m.sparse_input = true;
    m.ids.extend(["c4".to_owned(), "c5".to_owned()]);
    m.cells = vec![vec![], vec![], vec![], vec![(0, 1.)], vec![(0, 1.)]];
    let population = Population::new(&Arc::new(m), vec![0, 1, 2, 3, 4]);
    assert_eq!(population.means[0], 0.4);
    assert_eq!(population.sds[0], 0.5477225575051662);
}

#[test]
fn nested_gates_export_only_original_barcodes_and_reopen_with_reusable_signatures() {
    let tmp = tempdir().unwrap();
    let mut p = Project::new(matrix());
    p.insert_sets(vec![set("X", &["a", "c"]), set("Y", &["e", "b"])])
        .unwrap();
    let x = p.sets.len() - 2;
    let y = x + 1;
    let pop = Population::new(&p.matrix, p.rows(None));
    let cols = pop.scores_many(&[&p.sets[x].genes, &p.sets[y].genes], true);
    let region = Region::Interval([0.25, 1.]);
    let selected = region.members(&pop.rows, &cols[0], &cols[1]).unwrap();
    assert_eq!(selected, [1, 2]);
    let mark = markers(&p.matrix, &pop.rows, &selected, 2);
    assert_eq!(mark[0].0, "b");
    assert!(
        mark.iter()
            .all(|(gene, effect)| gene != "d" && *effect > 0.)
    );
    p.gates.push(Gate {
        name: "high X".into(),
        x,
        y,
        rows: selected.clone(),
        region,
        parent: None,
    });
    let child = Population::new(&p.matrix, p.rows(Some(0)));
    let scores = child.scores_many(&[&p.sets[x].genes], true);
    assert_eq!(scores[0].len(), 2);
    let region = Region::Interval([0.5, 1.]);
    let nested = region.members(&child.rows, &scores[0], &scores[0]).unwrap();
    assert_eq!(nested.len(), 1);
    p.gates.push(Gate {
        name: "nested".into(),
        region,
        parent: Some(0),
        x,
        y: x,
        rows: nested.clone(),
    });
    p.selected = Some(1);
    p.axes = Some([x, y]);
    let new = Signature {
        name: "Gate enriched".into(),
        source: "high X vs remaining cells".into(),
        genes: mark.into_iter().map(|m| m.0).collect(),
    };
    let gmt = tmp.path().join("saved.gmt");
    export_set(&gmt, &new).unwrap();
    let sets = library::read_sets(&gmt).unwrap();
    assert_eq!(sets[0].genes, new.genes);
    p.insert_sets(sets).unwrap();
    let project = tmp.path().join("saved.seqstudio");
    p.save(&project).unwrap();
    let reopened = Project::open(&project).unwrap();
    assert_eq!(reopened.rows(reopened.selected), nested);
    assert_eq!(reopened.matrix.cells, p.matrix.cells);
    assert_eq!(reopened.axes, p.axes);
    assert_eq!(reopened.sets.last().unwrap().genes, new.genes);
    let file = tmp.path().join("cells.csv");
    reopened.export_members(&file, &nested, &[]).unwrap();
    let mut csv = csv::Reader::from_path(file).unwrap();
    assert_eq!(
        csv.records().next().unwrap().unwrap().get(0),
        Some(p.matrix.ids[nested[0]].as_str())
    );
}

#[test]
fn fcs_and_linked_workspaces_are_rejected_by_all_document_loaders() {
    let tmp = tempdir().unwrap();
    for name in [
        "x.bin",
        "x.csv",
        "x.tsv",
        "x.seqstudio",
        "x.gmt",
    ] {
        let f = tmp.path().join(name);
        fs::write(&f, b"FCS3.1    \x00,CD3D\nbar,1\n").unwrap();
        assert!(Project::open(&f).is_err(), "{name}");
        assert!(library::read_sets(&f).is_err(), "{name}");
    }
    let p = Project::new(matrix());
    let mut doc = serde_json::to_value(p).unwrap();
    doc["samples"] = serde_json::json!([{"kind":"external","urlPath":"external.tsv"}]);
    assert!(serde_json::from_value::<Project>(doc).is_err());
    let f = tmp.path().join("numeric.csv");
    fs::write(&f, "cell_id,a,b\n001,1,2\n002,3,4\n").unwrap();
    assert_eq!(input::load(&f).unwrap().ids, ["001", "002"]);
    fs::write(&f, "cell_id,a,b\n001,1,2\n002,bad,4\n").unwrap();
    assert!(input::load(&f).is_err());
}

#[test]
fn coordinate_matrix_handles_gzip_feature_types_and_duplicate_coordinates() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;
    let tmp = tempdir().unwrap();
    for (name, body) in [
        (
            "features.tsv",
            "a\tA\tGene Expression\nadt\tCD4\tAntibody Capture\nb\tB\tGene Expression\n",
        ),
        ("barcodes.tsv", "c1\nc2\n"),
        (
            "matrix.mtx",
            "%%MatrixMarket matrix coordinate integer general\n3 2 5\n1 1 2\n2 1 20\n1 1 3\n3 2 8\n3 1 1\n",
        ),
    ] {
        let mut out = GzEncoder::new(
            fs::File::create(tmp.path().join(format!("{name}.gz"))).unwrap(),
            Compression::fast(),
        );
        out.write_all(body.as_bytes()).unwrap();
        out.finish().unwrap();
    }
    let m = input::load(tmp.path()).unwrap();
    assert_eq!(m.genes, ["A", "B"]);
    assert_eq!(m.cells, vec![vec![(0, 5.), (1, 1.)], vec![(1, 8.)]]);
    assert!(m.sparse_input);
}

#[test]
fn geometry_and_recommendations_use_only_the_selected_cells() {
    let rows = [1, 3, 5];
    let x = [0., 0.5, 1.];
    let y = [0., 0.5, 1.];
    for r in [
        Region::Box([0.1, 0.9, 0.1, 0.9]),
        Region::Ellipse([0.1, 0.9, 0.1, 0.9]),
        Region::Polygon(vec![
            PlotPoint::new(0.5, 0.1),
            PlotPoint::new(0.9, 0.9),
            PlotPoint::new(0.1, 0.9),
        ]),
    ] {
        assert_eq!(r.members(&rows, &x, &y).unwrap(), [3]);
    }
    let m = Arc::new(matrix());
    let p = Population::new(&m, vec![0, 1, 2]);
    let sets = vec![set("signal", &["a", "c"]), set("absent", &["missing"])];
    let suggestions = library::suggest(&sets, &p, &m);
    assert_eq!(suggestions.len(), 1);
    assert_eq!(suggestions[0].matched, 2);
    assert!(markers(&m, &p.rows, &p.rows, 10).is_empty());
}

#[test]
fn suggested_axes_respect_species_and_distinct_variable_markers() {
    let m = Arc::new(matrix());
    let pop = Population::new(&m, vec![0, 1, 2]);
    let mut sets = vec![
        set("Mouse reference", &["b", "c"]),
        set("Top human", &["a", "b"]),
        set("Redundant human", &["b", "a", "absent"]),
        set("Second human", &["c", "d"]),
    ];
    for (id, set) in sets.iter_mut().enumerate() {
        let species = if id == 0 { "Mouse" } else { "Human" };
        set.source = format!("PanglaoDB · {species} · Pancreas");
    }
    let ranked: Vec<_> = [1., 0.9, 0.85, 0.8]
        .into_iter()
        .enumerate()
        .map(|(id, rank)| library::Suggestion {
            id,
            rank,
            matched: 2,
            support: 0.3,
            coherence: 0.2,
            ..Default::default()
        })
        .collect();
    assert_eq!(
        library::suggested_axes(&sets, &ranked, &pop, "Human"),
        Some([1, 3])
    );
    assert_eq!(
        library::suggested_axes(&sets, &ranked, &pop, "Mouse"),
        Some([0, 0])
    );
    assert_eq!(library::suggested_axes(&sets, &[], &pop, "Human"), None);
}

#[test]
fn vignette_gate_excludes_values_on_either_upper_boundary() {
    let gate = Region::BelowBoth([0.5, 0.5]);
    let below = f64::from_bits(0.5f64.to_bits() - 1);
    let members = gate
        .members(
            &[11, 12, 13, 14, 15],
            &[0.5, below, below, 0., f64::NAN],
            &[below, 0.5, below, 0., 0.],
        )
        .unwrap();
    assert_eq!(members, [13, 14]);
}

#[test]
fn prepared_project_keeps_qc_barcodes_and_per_population_axes() {
    let tmp = tempdir().unwrap();
    let folder = tmp.path();
    fs::write(folder.join("barcodes.tsv"), "a\nb\nc\nd\n").unwrap();
    fs::write(folder.join("genes.tsv"), "g1\tA\ng2\tB\ng3\tMT-C\n").unwrap();
    fs::write(folder.join("matrix.mtx"), "%%MatrixMarket matrix coordinate integer general\n3 4 7\n1 1 4\n1 2 2\n1 3 1\n2 2 2\n2 3 3\n2 4 1\n3 4 10\n").unwrap();
    let options = super::preprocess::Options {
        magic: false,
        qc: false,
        ..Default::default()
    };
    let mut p = super::workflow::prepare_counts(folder, &options).unwrap();
    p.gates.push(Gate {
        name: "Gate".into(),
        parent: None,
        x: 0,
        y: 1,
        region: Region::BelowBoth([0.5, 0.5]),
        rows: vec![0, 1],
    });
    p.set_axes_for(None, [0, 1]);
    p.set_axes_for(Some(0), [3, 2]);
    let path = folder.join("prepared.seqstudio");
    p.save(&path).unwrap();
    let saved = Project::open(&path).unwrap();
    assert_eq!(saved.axes_for(None), Some([0, 1]));
    assert_eq!(saved.axes_for(Some(0)), Some([3, 2]));
    let report = saved.preparation.as_ref().unwrap();
    assert_eq!(report.input_cells, 4);
    assert_eq!(report.retained_cells, 4);
    let export = folder.join("qc.csv");
    super::workflow::write_qc(report, &export).unwrap();
    let csv = fs::read_to_string(export).unwrap();
    assert!(
        csv.lines()
            .next()
            .unwrap()
            .contains("mitochondrial_percent")
    );
    assert_eq!(csv.lines().count(), 5);
}
