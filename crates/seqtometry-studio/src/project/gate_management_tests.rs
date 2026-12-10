use super::*;

fn tree() -> Project {
    let mut p = Project::new(Matrix {
        name: "Example".into(),
        sparse_input: false,
        genes: vec!["G".into()],
        ids: ["a", "b", "c", "d"].map(str::to_owned).into(),
        cells: vec![vec![(0, 1.)]; 4],
    });
    for (name, parent, rows) in [
        ("A", None, vec![0, 1, 2, 3]),
        ("B", Some(0), vec![0, 2, 3]),
        ("C", Some(0), vec![1, 2]),
        ("D", None, vec![0, 3]),
        ("E", Some(1), vec![2, 3]),
        ("F", Some(2), vec![2]),
        ("G", Some(4), vec![3]),
        ("H", Some(3), vec![0]),
        ("I", Some(1), vec![0]),
    ] {
        let id = p.gates.len();
        p.gates.push(Gate {
            name: name.into(),
            parent,
            x: id + 1,
            y: id + 2,
            region: Region::Box([0., 1., 0., 1.]),
            rows,
        });
        p.set_axes_for(Some(id), [id + 2, id + 1]);
    }
    p.set_axes_for(None, [3, 4]);
    p
}

#[test]
fn renames_are_scoped_to_siblings_and_invalid_changes_are_atomic() {
    let mut p = tree();
    let ids = p.rows(Some(2));
    p.rename_gate(2, "   H   ").unwrap();
    assert_eq!(p.gates[2].name, "H");
    assert_eq!(p.gates[5].parent, Some(2));
    assert_eq!(p.gates[2].rows, ids);
    p.rename_gate(2, "H").unwrap();
    for invalid in [
        "",
        "  ",
        "root",
        " active ",
        "B",
        " B ",
        "tab\tname",
        "line\nbreak",
    ] {
        assert!(p.rename_gate(2, invalid).is_err(), "accepted {invalid:?}");
        assert_eq!(p.gates[2].name, "H");
    }
    let before = serde_json::to_vec(&p).unwrap();
    assert!(p.rename_gate(99, "new").is_err());
    assert!(p.delete_gate_branch(99).is_err());
    assert_eq!(serde_json::to_vec(&p).unwrap(), before);
}

#[test]
fn deleting_interleaved_branch_preserves_every_surviving_gate_after_reopen() {
    let mut p = tree();
    p.selected = Some(6);
    assert_eq!(p.gate_branch_size(1).unwrap(), 4);
    assert_eq!(p.delete_gate_branch(1).unwrap(), Some(0));
    assert_eq!(p.axes, Some([2, 1]));
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("pruned.seqstudio");
    p.save(&path).unwrap();
    let p = Project::open(&path).unwrap();
    assert_eq!(p.selected, Some(0));
    assert_eq!(p.axes_for(None), Some([3, 4]));
    let expected = [
        (0, "A", None, vec![0, 1, 2, 3]),
        (2, "C", Some(0), vec![1, 2]),
        (3, "D", None, vec![0, 3]),
        (5, "F", Some(1), vec![2]),
        (7, "H", Some(2), vec![0]),
    ];
    assert_eq!(p.gates.len(), expected.len());
    assert_eq!(p.population_axes.len(), p.gates.len() + 1);
    for (i, (old, name, parent, rows)) in expected.into_iter().enumerate() {
        let gate = &p.gates[i];
        assert_eq!(gate.name, name);
        assert_eq!(gate.parent, parent);
        assert_eq!(gate.rows, rows);
        assert_eq!([gate.x, gate.y], [old + 1, old + 2]);
        assert_eq!(p.axes_for(Some(i)), Some([old + 2, old + 1]));
    }
}

#[test]
fn leaf_and_root_removal_preserve_unrelated_selection_and_restore_parent_axes() {
    let mut p = tree();
    p.selected = Some(7);
    p.set_axes_for(Some(7), [1, 5]);
    assert_eq!(p.delete_gate_branch(0).unwrap(), Some(1));
    assert_eq!(p.gates[1].name, "H");
    assert_eq!(p.gates[1].parent, Some(0));
    assert_eq!(p.axes, Some([1, 5]));
    assert_eq!(p.gate_branch_size(1).unwrap(), 1);
    // Legacy projects may only have stored the currently active axes.
    p.population_axes.clear();
    let axes = [p.gates[1].x, p.gates[1].y];
    assert_eq!(p.delete_gate_branch(1).unwrap(), Some(0));
    assert_eq!(p.axes, Some(axes));
    assert_eq!(p.axes_for(Some(0)), Some(axes));
    let root_axes = [p.gates[0].x, p.gates[0].y];
    assert_eq!(p.delete_gate_branch(0).unwrap(), None);
    assert_eq!(p.axes, Some(root_axes));
    assert_eq!(p.axes_for(None), Some(root_axes));
    assert!(p.gates.is_empty());
}

#[test]
fn optional_3d_view_roundtrips_independently_of_gate_axes_and_membership() {
    let mut p = tree();
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("populations.seqstudio");
    p.selected = Some(2);
    p.set_axes_for(p.selected, [5, 4]);
    let gates = serde_json::to_value(&p.gates).unwrap();

    // Version 1 projects created before the 3D viewer have no view_3d field.
    assert!(serde_json::to_value(&p).unwrap().get("view_3d").is_none());
    p.save(&path).unwrap();
    p = Project::open(&path).unwrap();
    assert_eq!(p.view_3d, None);
    for active in [true, false] {
        let view = SignatureView3D {
            axes: [2, 0, 1],
            active,
        };
        p.view_3d = Some(view);
        p.save(&path).unwrap();
        p = Project::open(&path).unwrap();
        assert_eq!(p.view_3d, Some(view));
        assert_eq!(p.axes, Some([5, 4]));
        assert_eq!(p.selected, Some(2));
        assert_eq!(p.axes_for(p.selected), Some([5, 4]));
        assert_eq!(p.axes_for(None), Some([3, 4]));
        assert_eq!(serde_json::to_value(&p.gates).unwrap(), gates);
    }

    for axis in 0..3 {
        let mut axes = [2, 0, 1];
        axes[axis] = p.sets.len();
        p.view_3d = Some(SignatureView3D {
            axes,
            active: false,
        });
        assert!(p.validate().unwrap_err().to_string().contains("3D view"));
    }
}

#[test]
fn invalid_volume_geometry_or_z_axis_is_rejected_at_open() {
    let mut p = tree();
    let valid = PrismGate {
        z: 0,
        right: [0., 1., 0.],
        up: [0., 0., 1.],
        footprint: vec![[0., 0.], [0.5, 0.], [0., 0.5]],
        depth: None,
    };
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("invalid-volume.seqstudio");
    for prism in [
        PrismGate {
            z: p.sets.len(),
            ..valid.clone()
        },
        PrismGate {
            depth: Some([0.2, 0.1]),
            ..valid
        },
    ] {
        p.gates[1].region = Region::Volume(prism);
        p.save(&path).unwrap();
        assert!(Project::open(&path).is_err());
    }
}
