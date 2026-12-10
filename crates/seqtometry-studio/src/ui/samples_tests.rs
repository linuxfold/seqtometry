use super::*;
use std::{path::Path, time::Instant};

// Give the two project files distinct barcode namespaces and different signature axes.
fn saved_sample(path: &Path, root_axes: [usize; 2], gate_axes: [usize; 2]) -> Vec<String> {
    let sample = path.file_stem().unwrap().to_str().unwrap();
    let mut matrix = demo();
    matrix.name = sample.into();
    matrix.ids.truncate(32);
    matrix.cells.truncate(32);
    for id in &mut matrix.ids {
        *id = format!("{sample}-{id}");
    }
    let mut p = Project::new(matrix);
    p.sets = [("T cell", "CD3D"), ("B cell", "CD79A"), ("NK cell", "NKG7")]
        .iter()
        .map(|(name, gene)| Signature {
            name: name.to_string(),
            genes: vec![gene.to_string()],
            source: "Fixture".into(),
        })
        .collect();
    let pop = Population::new(&p.matrix, p.rows(None));
    let x = pop
        .scores_many(&[&p.sets[root_axes[0]].genes], true)
        .pop()
        .unwrap();
    let region = Region::Interval([0.6, 1.0]);
    let rows = region.members(&pop.rows, &x, &x).unwrap();
    assert!(!rows.is_empty() && rows.len() < pop.rows.len());
    let cells = rows.iter().map(|&i| p.matrix.ids[i].clone()).collect();
    p.gates.push(Gate {
        name: "Positive".into(),
        parent: None,
        x: root_axes[0],
        y: root_axes[0],
        region,
        rows,
    });
    p.set_axes_for(None, root_axes);
    p.set_axes_for(Some(0), gate_axes);
    p.save(path).unwrap();
    cells
}

pub(super) fn finish_job(studio: &mut Studio) {
    let deadline = Instant::now() + Duration::from_secs(15);
    while studio.job.is_some() {
        studio.poll();
        assert!(
            Instant::now() < deadline,
            "Timed out while loading the sample"
        );
        std::thread::yield_now();
    }
}

fn active_cells(studio: &Studio) -> Vec<String> {
    let project = studio.project.as_ref().unwrap();
    studio
        .view
        .as_ref()
        .unwrap()
        .pop
        .rows
        .iter()
        .map(|&r| project.matrix.ids[r].clone())
        .collect()
}

#[test]
fn opening_switching_and_closing_samples_preserves_their_own_gates_and_axes() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("Donor A.seqstudio");
    let b = dir.path().join("Donor B.seqstudio");
    let a_cells = saved_sample(&a, [0, 1], [1, 2]);
    let b_cells = saved_sample(&b, [2, 0], [0, 2]);
    let ctx = egui::Context::default();
    let mut s = Studio::with_context(&ctx, vec![a.clone(), b.clone()], None);
    finish_job(&mut s);
    let a_id = s.active_sample_id();
    assert_eq!(s.axes, [0, 1]);
    s.select_sample_population(a_id, Some(0), &ctx);
    finish_job(&mut s);
    assert_eq!(active_cells(&s), a_cells);
    assert_eq!(s.axes, [1, 2]);
    s.next_input(&ctx);
    finish_job(&mut s);
    let b_id = s.active_sample_id();
    assert_ne!(a_id, b_id);
    assert_eq!(s.axes, [2, 0]);
    assert_eq!(
        s.workspace_samples()
            .iter()
            .map(|s| (s.2, s.3))
            .collect::<Vec<_>>(),
        vec![("Donor A", true), ("Donor B", false)]
    );
    s.select_sample_population(b_id, Some(0), &ctx);
    finish_job(&mut s);
    assert_eq!(active_cells(&s), b_cells);
    assert_eq!(s.axes, [0, 2]);

    // A on disk still points at the root; opening its file must recover the live selection.
    assert_eq!(Project::open(&a).unwrap().selected, None);
    s.open_input(dir.path().join(".").join("Donor A.seqstudio"), &ctx);
    assert!(s.job.is_none());
    assert_eq!(s.workspace_samples().len(), 2);
    assert_eq!(s.active_sample_id(), a_id);
    assert_eq!(active_cells(&s), a_cells);
    assert_eq!(s.axes, [1, 2]);
    assert!(s.save(false).unwrap());
    assert_eq!(s.unsaved_count(), 1);
    s.request(Request::CloseSample, &ctx);
    assert_eq!(s.active_sample_id(), b_id);
    assert_eq!(s.workspace_samples().len(), 1);
    assert_eq!(active_cells(&s), b_cells);
    assert!(s.save(false).unwrap());
    s.request(Request::CloseSample, &ctx);
    assert!(s.workspace_samples().is_empty());

    for (path, cells, expected_axes) in [(a, a_cells, [1, 2]), (b, b_cells, [0, 2])] {
        s.open_input(path, &ctx);
        finish_job(&mut s);
        assert_eq!(s.project.as_ref().unwrap().selected, Some(0));
        assert_eq!(s.axes, expected_axes);
        assert_eq!(active_cells(&s), cells);
        assert!(!s.dirty);
    }
}

// Exercise the actual dialog buttons without opening an OS file picker.
pub(super) fn click_dialog(studio: &mut Studio, ctx: &egui::Context, button: &str) {
    let mut frame = |events| {
        ctx.run(
            egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(800., 600.),
                )),
                events,
                ..Default::default()
            },
            |ctx| studio.dialogs(ctx),
        )
    };
    frame(vec![]);
    let drawn = frame(vec![]);
    let pos = drawn
        .shapes
        .iter()
        .find_map(|s| match &s.shape {
            egui::Shape::Text(t) if t.galley.text() == button => {
                Some(t.visual_bounding_rect().center())
            }
            _ => None,
        })
        .unwrap_or_else(|| panic!("No visible {button} button"));
    frame(vec![
        egui::Event::PointerMoved(pos),
        egui::Event::PointerButton {
            pos,
            button: egui::PointerButton::Primary,
            pressed: true,
            modifiers: egui::Modifiers::NONE,
        },
    ]);
    frame(vec![egui::Event::PointerButton {
        pos,
        button: egui::PointerButton::Primary,
        pressed: false,
        modifiers: egui::Modifiers::NONE,
    }]);
}

#[test]
fn quit_catches_a_parked_unsaved_sample_and_save_all_writes_every_project() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("A.seqstudio");
    let b = dir.path().join("B.seqstudio");
    saved_sample(&a, [0, 1], [1, 2]);
    saved_sample(&b, [2, 0], [0, 2]);
    let ctx = egui::Context::default();
    let mut s = Studio::with_context(&ctx, vec![a.clone(), b.clone()], None);
    finish_job(&mut s);
    s.select_sample_population(s.active_sample_id(), Some(0), &ctx);
    finish_job(&mut s);
    s.next_input(&ctx);
    finish_job(&mut s);
    assert!(!s.dirty);
    assert_eq!(s.unsaved_count(), 1);
    s.request(Request::Close, &ctx);
    assert!(matches!(s.pending, Some(Request::Close)));
    click_dialog(&mut s, &ctx, "Cancel");
    assert!(!s.closing && s.pending.is_none());
    assert_eq!(s.workspace_samples().len(), 2);
    assert_eq!(Project::open(&a).unwrap().selected, None);

    s.select_sample_population(s.active_sample_id(), Some(0), &ctx);
    finish_job(&mut s);
    s.request(Request::CloseSample, &ctx);
    click_dialog(&mut s, &ctx, "Cancel");
    assert_eq!(s.unsaved_count(), 2);
    s.request(Request::Close, &ctx);
    click_dialog(&mut s, &ctx, "Save all…");
    assert!(s.closing && s.pending.is_none());
    assert_eq!(s.unsaved_count(), 0);
    for path in [a, b] {
        assert_eq!(Project::open(&path).unwrap().selected, Some(0));
    }
}

fn workspace_frame(
    studio: &mut Studio,
    ctx: &egui::Context,
    events: Vec<egui::Event>,
) -> egui::FullOutput {
    use eframe::App;
    ctx.run(
        egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1320., 850.),
            )),
            events,
            ..Default::default()
        },
        |ctx| studio.update(ctx, &mut eframe::Frame::_new_kittest()),
    )
}

fn click_workspace(studio: &mut Studio, ctx: &egui::Context, pos: egui::Pos2) {
    for pressed in [true, false] {
        workspace_frame(
            studio,
            ctx,
            vec![
                egui::Event::PointerMoved(pos),
                egui::Event::PointerButton {
                    pos,
                    button: egui::PointerButton::Primary,
                    pressed,
                    modifiers: egui::Modifiers::NONE,
                },
            ],
        );
    }
}

fn wait_for_plot(
    studio: &mut Studio,
    ctx: &egui::Context,
    ready: impl Fn(&Studio) -> bool,
) -> egui::FullOutput {
    let deadline = Instant::now() + Duration::from_secs(5);
    loop {
        let drawn = workspace_frame(studio, ctx, vec![]);
        if ready(studio) {
            return drawn;
        }
        assert!(Instant::now() < deadline, "Timed out waiting for the graph");
        std::thread::yield_now();
    }
}

fn visible_label(
    drawn: &egui::FullOutput,
    label: &str,
    near: impl Fn(egui::Pos2) -> bool,
) -> egui::Pos2 {
    drawn
        .shapes
        .iter()
        .find_map(|s| match &s.shape {
            egui::Shape::Text(t) if t.galley.text() == label && t.angle == 0. => {
                let pos = t.visual_bounding_rect().center();
                near(pos).then_some(pos)
            }
            _ => None,
        })
        .unwrap_or_else(|| panic!("No {label} label at the expected position"))
}

#[test]
fn graph_y_selector_changes_only_y_from_histogram_and_biaxial_plots() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Donor.seqstudio");
    saved_sample(&path, [0, 0], [1, 2]);
    let ctx = egui::Context::default();
    let mut studio = Studio::with_context(&ctx, vec![path.clone()], None);
    finish_job(&mut studio);
    let original_members = studio.project.as_ref().unwrap().gates[0].rows.clone();
    // A leaked click on the canvas would immediately start this single-click gate in 2D.
    studio.plot.tool = crate::plot::Tool::BelowBoth;
    for (label, item, y) in [
        ("Cell count", "NK cell", 2),
        ("NK cell", "Cell count (histogram)", 0),
        ("Cell count", "B cell", 1),
    ] {
        let drawn = wait_for_plot(&mut studio, &ctx, |s| s.plot.bounds.is_some());
        let bounds = studio.plot.bounds.unwrap();
        // Use the displayed vertical label, independently of the axis widget's hit-test rectangle.
        let axis_pos = drawn
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text() == label && t.angle.abs() > 1.5 => Some(
                    t.pos
                        + egui::emath::Rot2::from_angle(t.angle) * t.galley.rect.center().to_vec2(),
                ),
                _ => None,
            })
            .unwrap_or_else(|| panic!("Missing vertical {label} selector on the graph"));
        assert!(bounds.contains(axis_pos));
        assert!(axis_pos.x < bounds.left() + bounds.width() * 0.15);
        assert!((axis_pos.y - bounds.center().y).abs() < bounds.height() * 0.15);
        click_workspace(&mut studio, &ctx, axis_pos);
        workspace_frame(&mut studio, &ctx, vec![]);
        let menu = workspace_frame(&mut studio, &ctx, vec![]);
        let option_pos = visible_label(&menu, item, |pos| {
            // The popup appears beside the graph label, within reach of the click.
            (pos.y - axis_pos.y).abs() < 190. && (pos.x - axis_pos.x).abs() < 230.
        });
        click_workspace(&mut studio, &ctx, option_pos);
        assert_eq!(studio.axes, [0, y]);
        assert_eq!(studio.plot.mode.is_one_dimensional(), y == 0);
        assert!(studio.dirty);
        assert!(studio.gate_region.is_none());
        assert_eq!(studio.project.as_ref().unwrap().gates.len(), 1);
        assert_eq!(
            studio.project.as_ref().unwrap().gates[0].rows,
            original_members
        );
    }

    assert!(studio.save(false).unwrap());
    let reopened = Project::open(&path).unwrap();
    assert_eq!(reopened.axes_for(None), Some([0, 1]));
    assert_eq!(reopened.gates[0].rows, original_members);
}

#[test]
fn toggling_3d_and_picking_z_preserves_nested_gate_and_2d_axes() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Donor.seqstudio");
    saved_sample(&path, [0, 1], [1, 2]);
    let mut project = Project::open(&path).unwrap();
    project
        .insert_sets(vec![Signature {
            name: "Myeloid".into(),
            genes: vec!["LYZ".into()],
            source: "Fixture".into(),
        }])
        .unwrap();
    let mut child = project.gates[0].clone();
    child.name = "Nested".into();
    child.parent = Some(0);
    child.rows = child.rows.into_iter().step_by(2).collect();
    let child_rows = child.rows.clone();
    project.gates.push(child);
    project.set_axes_for(Some(1), [2, 1]);
    project.save(&path).unwrap();

    let ctx = egui::Context::default();
    let mut studio = Studio::with_context(&ctx, vec![path.clone()], None);
    let initial = wait_for_plot(&mut studio, &ctx, |s| s.plot.bounds.is_some());
    click_workspace(&mut studio, &ctx, visible_label(&initial, "3D", |_| true));
    let graph = wait_for_plot(&mut studio, &ctx, |s| s.bounds_3d.is_some());
    assert_eq!(studio.displayed_plot_bounds(), studio.bounds_3d);
    let project = studio.project.as_ref().unwrap();
    let initial_3d = project.view_3d.unwrap();
    assert!(initial_3d.active);
    let next_z = (0..project.sets.len())
        .find(|i| !initial_3d.axes.contains(i))
        .unwrap();
    let new_name = project.sets[next_z].name.clone();
    let z = visible_label(&graph, "Z", |p| p.y < studio.bounds_3d.unwrap().top());
    let button = visible_label(&graph, &project.sets[initial_3d.axes[2]].name, |pos| {
        pos.x > z.x && (pos.y - z.y).abs() < 7.
    });
    click_workspace(&mut studio, &ctx, button);
    workspace_frame(&mut studio, &ctx, vec![]);
    let menu = workspace_frame(&mut studio, &ctx, vec![]);
    let option = visible_label(&menu, &new_name, |p| p.y > z.y + 10. && p.y < z.y + 200.);
    click_workspace(&mut studio, &ctx, option);
    let graph = wait_for_plot(&mut studio, &ctx, |s| s.bounds_3d.is_some());
    let mut expected = initial_3d.axes;
    expected[2] = next_z;
    assert_eq!(
        studio.project.as_ref().unwrap().view_3d.unwrap().axes,
        expected
    );
    assert_eq!(studio.axes, [0, 1]);
    let child = visible_label(&graph, "Nested", |pos| pos.x < 280.);
    click_workspace(&mut studio, &ctx, child);
    let nested = wait_for_plot(&mut studio, &ctx, |s| {
        s.project.as_ref().is_some_and(|p| p.selected == Some(1))
            && s.bounds_3d.is_some()
            && s.view.as_ref().is_some_and(|v| v.pop.rows == child_rows)
    });
    click_workspace(&mut studio, &ctx, visible_label(&nested, "2D", |_| true));
    wait_for_plot(&mut studio, &ctx, |s| {
        s.bounds_3d.is_none() && s.plot.bounds.is_some()
    });
    assert_eq!(studio.displayed_plot_bounds(), studio.plot.bounds);
    assert_eq!(studio.axes, [2, 1]);
    assert!(studio.gate_region.is_none());
    assert!(studio.save(false).unwrap());
    let reopened = Project::open(&path).unwrap();
    assert_eq!(reopened.view_3d.unwrap().axes, expected);
    assert!(!reopened.view_3d.unwrap().active);
    assert_eq!(reopened.axes_for(None), Some([0, 1]));
    assert_eq!(reopened.axes_for(Some(1)), Some([2, 1]));
    assert_eq!(reopened.gates.len(), 2);
    assert_eq!(reopened.rows(reopened.selected), child_rows);
}

#[test]
fn drawn_volume_saves_every_parent_cell_inside_the_gate_and_reopens_from_the_tree() {
    use egui::{Event, Key, Modifiers, PointerButton, Pos2};

    // One spatially coincident group is larger than the display reservoir. Interleaved
    // minority rows make the original parent row IDs independently checkable after saving.
    const N: usize = 12_480;
    let majority: Vec<_> = (0..N).filter(|r| r % 100 != 0).collect();
    let all: Vec<_> = (0..N).collect();
    let genes: Vec<_> = ["A", "B", "C", "D"].into_iter().map(String::from).collect();
    let mut project = Project::new(Matrix {
        name: "Two clusters".into(),
        sparse_input: true,
        genes: genes.clone(),
        ids: (0..N).map(|r| format!("cell-{r}")).collect(),
        cells: (0..N)
            .map(|r| {
                if r % 100 == 0 {
                    vec![(1, 4.), (3, 4.)]
                } else {
                    vec![(0, 4.), (2, 4.)]
                }
            })
            .collect(),
    });
    project.sets = genes[..3]
        .iter()
        .map(|g| Signature {
            name: format!("Score {g}"),
            genes: vec![g.clone()],
            source: "Fixture".into(),
        })
        .collect();
    project.gates.push(Gate {
        name: "Scored".into(),
        x: 0,
        y: 0,
        parent: None,
        rows: all.clone(),
        region: Region::Interval([0., 1.]),
    });
    project.selected = Some(0);
    project.set_axes_for(Some(0), [0, 1]);
    project.view_3d = Some(SignatureView3D {
        axes: [2, 0, 1],
        active: true,
    });
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("Clusters.seqstudio");
    project.save(&path).unwrap();
    let ctx = egui::Context::default();
    let mut studio = Studio::with_context(&ctx, vec![path.clone()], None);
    let draw = wait_for_plot(&mut studio, &ctx, |s| s.bounds_3d.is_some());
    click_workspace(
        &mut studio,
        &ctx,
        visible_label(&draw, "Rectangle", |_| true),
    );

    // Locate the majority group on the rendered cloud, just as a user would.
    let draw = workspace_frame(&mut studio, &ctx, vec![]);
    let mut points = draw
        .shapes
        .iter()
        .find_map(|shape| match &shape.shape {
            egui::Shape::Mesh(m) if m.vertices.len() == 12_000 * 6 => Some(
                m.vertices
                    .chunks_exact(6)
                    .map(|hex| hex[0].pos.lerp(hex[3].pos, 0.5))
                    .collect::<Vec<_>>(),
            ),
            _ => None,
        })
        .expect("Visible 12,000-cell reservoir");
    points.sort_unstable_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    let center = points[points.len() / 2];
    let delta = egui::vec2(8., 8.);
    let pointer = |pos: Pos2, pressed| Event::PointerButton {
        pos,
        button: PointerButton::Primary,
        pressed,
        modifiers: Modifiers::NONE,
    };
    workspace_frame(
        &mut studio,
        &ctx,
        vec![
            Event::PointerMoved(center - delta),
            pointer(center - delta, true),
        ],
    );
    workspace_frame(&mut studio, &ctx, vec![Event::PointerMoved(center + delta)]);
    workspace_frame(&mut studio, &ctx, vec![pointer(center + delta, false)]);
    let draw = workspace_frame(&mut studio, &ctx, vec![]);
    assert!(matches!(studio.gate_region, Some(Region::Volume(_))));
    let field = visible_label(&draw, "Population 2", |_| true);
    click_workspace(&mut studio, &ctx, field);
    let command = Modifiers {
        command: true,
        ..Modifiers::NONE
    };
    let draw = workspace_frame(
        &mut studio,
        &ctx,
        vec![
            Event::Key {
                key: Key::A,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: command,
            },
            Event::Text("Majority".into()),
        ],
    );
    assert_eq!(studio.gate_name, "Majority");
    click_workspace(
        &mut studio,
        &ctx,
        visible_label(&draw, "Save gate", |_| true),
    );
    assert!(studio.gate_region.is_none());
    let project = studio.project.as_ref().unwrap();
    assert_eq!(project.gates.len(), 2);
    let volume = &project.gates[1];
    let Region::Volume(prism) = &volume.region else {
        panic!("Expected 3D gate")
    };
    assert_eq!([volume.x, volume.y, prism.z], [2, 0, 1]);
    assert_eq!(volume.parent, Some(0));
    assert_eq!(volume.rows, majority);

    let tree = workspace_frame(&mut studio, &ctx, vec![]);
    let row = visible_label(&tree, "Majority", |p| p.x < 280.);
    visible_label(&tree, &majority.len().to_string(), |p| {
        p.x > row.x && p.x < 280. && (p.y - row.y).abs() < 2.
    });
    click_workspace(&mut studio, &ctx, row);
    finish_job(&mut studio);
    assert_eq!(studio.view.as_ref().unwrap().pop.rows, majority);
    assert!(studio.save(false).unwrap());

    let reopened = Project::open(&path).unwrap();
    assert_eq!(reopened.selected, Some(1));
    assert_eq!(reopened.rows(Some(1)), majority);
    let volume = &reopened.gates[1];
    let Region::Volume(prism) = &volume.region else {
        panic!("Missing saved 3D gate")
    };
    assert_eq!(volume.name, "Majority");
    let parent = Population::new(&reopened.matrix, reopened.rows(volume.parent));
    let score_sets = [volume.x, volume.y, prism.z].map(|i| reopened.sets[i].genes.as_slice());
    let scores = parent.scores_many(&score_sets, true);
    assert_eq!(
        prism
            .members(&parent.rows, [&scores[0], &scores[1], &scores[2]])
            .unwrap(),
        majority
    );
    assert_eq!(reopened.gates[0].name, "Scored");
    assert_eq!(reopened.gates[0].rows, all);
    assert!(matches!(
        reopened.gates[0].region,
        Region::Interval([0., 1.])
    ));
    assert_eq!(reopened.axes_for(Some(0)), Some([0, 1]));
}
