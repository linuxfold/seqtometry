use super::*;
use egui::{Event, Key, Modifiers, PointerButton};

struct Graph {
    ctx: egui::Context,
    plot: Plot3D,
    cloud: Cloud,
    axes: [usize; 3],
    parent: Option<usize>,
    saved: Option<PrismGate>,
    shapes: Vec<egui::epaint::ClippedShape>,
}

impl Graph {
    fn new() -> Self {
        let mut graph = Self {
            ctx: Default::default(),
            plot: Default::default(),
            cloud: Cloud::new([&[0.5], &[0.5], &[0.5]]),
            axes: [0, 1, 2],
            parent: None,
            saved: None,
            shapes: vec![],
        };
        graph.frame(vec![]);
        graph
    }

    fn frame(&mut self, events: Vec<Event>) -> Option<PrismGate> {
        let mut gate = None;
        self.shapes = self
            .ctx
            .run(
                egui::RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, egui::vec2(670., 550.))),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        let outline: Vec<_> =
                            self.saved.iter().map(|g| ("Test volume", g)).collect();
                        gate = self
                            .plot
                            .show(
                                ui,
                                &self.cloud,
                                ["A", "B", "C"],
                                self.axes,
                                self.parent,
                                &outline,
                                None,
                            )
                            .1;
                    });
                },
            )
            .shapes;
        gate
    }

    fn button(&mut self, caption: &str) {
        let pos = self
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text() == caption => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .unwrap_or_else(|| panic!("Missing {caption}"));
        self.click(pos);
        self.frame(vec![]);
    }

    fn press(&mut self, pos: Pos2, pressed: bool) -> Option<PrismGate> {
        self.frame(vec![
            Event::PointerMoved(pos),
            Event::PointerButton {
                pos,
                button: PointerButton::Primary,
                pressed,
                modifiers: Modifiers::NONE,
            },
        ])
    }

    fn click(&mut self, pos: Pos2) -> Option<PrismGate> {
        self.press(pos, true);
        self.press(pos, false)
    }

    fn canvas(&self) -> Rect {
        self.shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Rect(r) if r.fill == Color32::from_rgb(248, 251, 251) => Some(r.rect),
                _ => None,
            })
            .expect("3D canvas background")
    }

    fn key(&mut self, key: Key) -> Option<PrismGate> {
        let event = |pressed| Event::Key {
            key,
            physical_key: Some(key),
            pressed,
            repeat: false,
            modifiers: Modifiers::NONE,
        };
        let gate = self.frame(vec![event(true)]);
        self.frame(vec![event(false)]);
        gate
    }

    fn walls(&self) -> Vec<Vec<Pos2>> {
        self.shapes
            .iter()
            .filter_map(|s| match &s.shape {
                egui::Shape::Path(path) if path.closed && path.stroke.width == 1.5 => {
                    Some(path.points.clone())
                }
                _ => None,
            })
            .collect()
    }
}

#[test]
fn rectangle_gesture_records_visible_depth_and_saved_walls_follow_orbit() {
    let mut graph = Graph::new();
    graph.button("Rectangle");
    graph.button("Limit depth");
    let center = graph.canvas().center();
    let a = center - egui::vec2(30., 25.);
    let b = center + egui::vec2(30., 25.);
    let yaw = graph.plot.camera.yaw;
    graph.press(a, true);
    graph.frame(vec![Event::PointerMoved(b)]);
    let gate = graph
        .press(b, false)
        .expect("release completes the rectangle");
    assert_eq!(graph.plot.camera.yaw, yaw);
    assert_eq!(gate.z, 2);
    assert_eq!(gate.footprint.len(), 4);
    assert!(gate.contains([0.5; 3]));
    let [far, near] = gate.depth.expect("depth restriction");
    for d in [far - 0.02, near + 0.02] {
        let point = gate.unproject([0., 0., d]);
        assert!(point.iter().all(|v| (0.0..=1.0).contains(v)));
        assert!(!gate.contains(point));
    }
    graph.saved = Some(gate.clone());
    graph.button("Orbit");
    let before = graph.walls();
    assert!(!before.is_empty());
    let center = graph.canvas().center();
    graph.press(center, true);
    let end = center + egui::vec2(85., 15.);
    graph.frame(vec![Event::PointerMoved(end)]);
    graph.press(end, false);
    assert_ne!(graph.plot.camera.yaw, yaw);
    assert_ne!(graph.walls(), before);
    assert!(
        graph
            .shapes
            .iter()
            .any(|s| matches!(&s.shape,egui::Shape::Text(t) if t.galley.text()=="Test volume"))
    );
    assert_eq!(graph.saved.as_ref(), Some(&gate));
}

#[test]
fn polygon_closes_on_first_vertex_and_cancels_on_escape_or_context_changes() {
    let mut graph = Graph::new();
    graph.button("Polygon");
    let c = graph.canvas().center();
    let vertices = [
        c + egui::vec2(-30., -30.),
        c + egui::vec2(30., -30.),
        c + egui::vec2(0., 40.),
    ];
    for point in vertices {
        assert!(graph.click(point).is_none());
    }
    let gate = graph.click(vertices[0]).expect("close on first vertex");
    assert!(gate.contains([0.5; 3]));
    assert_eq!(gate.footprint.len(), 3);
    assert!(gate.depth.is_none());
    for change in 0..4 {
        graph.click(vertices[0]);
        graph.click(vertices[1]);
        match change {
            0 => {
                graph.key(Key::Escape);
            }
            1 => {
                graph.parent = Some(3);
                graph.frame(vec![]);
            }
            2 => {
                graph.axes = [1, 0, 3];
                graph.frame(vec![]);
            }
            _ => graph.button("Reset view"),
        }
        graph.click(vertices[2]);
        assert!(
            graph.key(Key::Enter).is_none(),
            "stale vertices after change {change}"
        );
        graph.key(Key::Escape);
    }
}
