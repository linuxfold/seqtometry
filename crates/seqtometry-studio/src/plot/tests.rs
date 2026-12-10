use super::*;

const XS: [f64; 6] = [0.16, 0.48, 0.88, 0.43, 0.91, 0.30];
const YS: [f64; 6] = [0.16, 0.52, 0.87, 0.88, 0.43, 0.52];
const ROWS: [usize; 6] = [2, 3, 5, 7, 11, 13];

struct Canvas {
    ctx: egui::Context,
    plot: Plot,
    time: f64,
    data_rect: Rect,
    scores: [&'static [f64]; 2],
}

impl Canvas {
    fn new(tool: Tool) -> Self {
        let mut canvas = Self {
            ctx: egui::Context::default(),
            plot: Plot {
                tool,
                ..Default::default()
            },
            time: 0.,
            data_rect: Rect::NOTHING,
            scores: [&XS, &YS],
        };
        canvas.frame(vec![]);
        canvas
    }

    fn frame(&mut self, events: Vec<egui::Event>) -> Option<Region> {
        self.time += 0.04;
        let input = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::splat(650.))),
            time: Some(self.time),
            events,
            ..Default::default()
        };
        let mut selected = None;
        let _ = self.ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                selected = self.plot.show(
                    ui,
                    self.scores[0],
                    self.scores[1],
                    ["T cell", "B cell"],
                    &[],
                );
                self.data_rect = ctx
                    .read_response(ui.id().with("signature-canvas"))
                    .unwrap()
                    .rect;
            });
        });
        selected
    }

    fn pos(&self, x: f32, y: f32) -> Pos2 {
        Pos2::new(
            self.data_rect.left() + (x + 0.075) / 1.15 * self.data_rect.width(),
            self.data_rect.top() + (1.075 - y) / 1.15 * self.data_rect.height(),
        )
    }

    fn pointer(&mut self, pos: Pos2, pressed: bool) -> Option<Region> {
        self.frame(vec![
            egui::Event::PointerMoved(pos),
            egui::Event::PointerButton {
                pos,
                button: egui::PointerButton::Primary,
                pressed,
                modifiers: egui::Modifiers::NONE,
            },
        ])
    }

    fn drag(&mut self, start: Pos2, end: Pos2) -> Region {
        self.pointer(start, true);
        self.frame(vec![egui::Event::PointerMoved(end)]);
        self.pointer(end, false)
            .expect("mouse release completes the gate")
    }

    fn click(&mut self, pos: Pos2) -> Option<Region> {
        self.pointer(pos, true);
        self.pointer(pos, false)
    }

    fn key(&mut self, key: egui::Key) -> Option<Region> {
        self.frame(vec![egui::Event::Key {
            key,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        }])
    }
}

#[test]
fn native_drag_tools_select_the_cells_under_each_shape() {
    for (tool, expected) in [
        (Tool::Box, vec![2, 3, 13]),
        (Tool::Ellipse, vec![3, 13]),
        (Tool::Range, vec![2, 3, 7, 13]),
    ] {
        let mut c = Canvas::new(tool);
        let region = c.drag(c.pos(0.70, 0.72), c.pos(0.15, 0.15));
        assert_eq!(region.members(&ROWS, &XS, &YS).unwrap(), expected);
    }

    let mut c = Canvas::new(Tool::BelowBoth);
    let region = c.click(c.pos(0.5, 0.75)).unwrap();
    assert_eq!(region.members(&ROWS, &XS, &YS).unwrap(), [2, 3, 13]);

    c.plot.suggested_dimensions([1, 1]);
    c.frame(vec![]);
    let range = c.drag(c.pos(0.25, 0.5), c.pos(0.75, 0.5));
    assert!(matches!(range, Region::Interval(_)));
    assert_eq!(range.members(&ROWS, &XS, &YS).unwrap(), [3, 7, 13]);
}

#[test]
fn polygon_closes_at_first_vertex_enter_or_double_click_and_cancels_cleanly() {
    for finish in ["first", "enter", "double-click"] {
        let mut c = Canvas::new(Tool::Polygon);
        for (x, y) in [(0.10, 0.10), (0.80, 0.10), (0.42, 0.80)] {
            c.time += 0.6;
            let point = c.pos(x, y);
            assert!(c.click(point).is_none());
        }
        let region = match finish {
            "first" => c.click(c.pos(0.10, 0.10)),
            "enter" => c.key(egui::Key::Enter),
            _ => c.click(c.pos(0.42, 0.80)),
        }
        .expect("The third vertex completes a triangle");
        assert!(matches!(&region, Region::Polygon(p) if p.len() == 3));
        assert_eq!(region.members(&ROWS, &XS, &YS).unwrap(), [2, 3, 13]);
        assert!(c.plot.points.is_empty());
    }
    let mut c = Canvas::new(Tool::Polygon);
    c.click(c.pos(0.10, 0.10));
    c.click(c.pos(0.80, 0.10));
    c.key(egui::Key::Escape);
    assert!(c.plot.points.is_empty());
    c.click(c.pos(0.40, 0.80));
    assert_eq!(c.plot.points.len(), 1);
    c.plot.suggested_dimensions([3, 5]);
    assert!(c.plot.points.is_empty());
    assert!(c.plot.bounds.is_none());
}

#[test]
fn axis_caption_clicks_request_the_matching_chooser_without_drawing() {
    let mut c = Canvas::new(Tool::Polygon);
    for histogram in [false, true] {
        if histogram {
            c.plot.suggested_dimensions([0, 0]);
            c.frame(vec![]);
        }
        let bounds = c.plot.bounds.unwrap();
        let [x, y] = c
            .plot
            .axis_controls
            .as_ref()
            .unwrap()
            .each_ref()
            .map(|r| r.rect);
        assert!(bounds.contains_rect(x) && bounds.contains_rect(y));
        assert!(y.right() < c.data_rect.left() && y.height() > y.width());
        assert_eq!(y.center().y, c.data_rect.center().y);
        assert!(x.top() > c.data_rect.bottom() && x.width() > x.height());
        assert_eq!(x.center().x, c.data_rect.center().x);
        for (axis, pos) in [
            (0, x.center()),
            (1, y.center()),
            (1, y.center_top() + Vec2::new(0., 5.)),
        ] {
            assert!(c.click(pos).is_none());
            let controls = c.plot.axis_controls.as_ref().unwrap();
            assert!(controls[axis].clicked());
            assert!(!controls[1 - axis].clicked());
        }
        assert!(c.plot.points.is_empty());
    }
}

#[test]
fn long_signature_names_fit_their_axis_controls_in_a_narrow_plot() {
    let ctx = egui::Context::default();
    let mut plot = Plot::default();
    let labels = [
        "T cell · memory phenotype · response to TCR and CD28 stimulation",
        "T cell · regulatory T cell · cytokine response after stimulation",
    ];
    let output = ctx.run(
        egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(250., 300.))),
            ..Default::default()
        },
        |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                plot.show(ui, &XS, &YS, labels, &[]);
            });
        },
    );
    let controls = plot.axis_controls.unwrap();
    for (axis, name) in labels.iter().enumerate() {
        let text = output
            .shapes
            .iter()
            .find_map(|shape| match &shape.shape {
                egui::Shape::Text(t) if t.galley.text() == *name => Some(t),
                _ => None,
            })
            .unwrap();
        assert!(text.galley.elided);
        let width = text.galley.size().x;
        let height = text.galley.size().y;
        let end = if axis == 0 {
            assert_eq!(text.angle, 0.);
            text.pos + Vec2::new(width, height)
        } else {
            assert_eq!(text.angle, -std::f32::consts::FRAC_PI_2);
            text.pos + Vec2::new(height, -width)
        };
        assert!(
            controls[axis]
                .rect
                .contains_rect(Rect::from_two_pos(text.pos, end))
        );
    }
}

#[test]
fn undefined_or_disjoint_scores_keep_axis_buttons_and_disable_drawing() {
    let mut c = Canvas::new(Tool::BelowBoth);
    for histogram in [false, true] {
        c.scores = if histogram {
            [&[f64::NAN], &[f64::NAN]]
        } else {
            [&[0.8, f64::NAN], &[f64::NAN, 0.4]]
        };
        c.plot
            .suggested_dimensions(if histogram { [0, 0] } else { [0, 1] });
        c.frame(vec![]);
        assert!(!c.plot.has_finite);
        assert!(c.plot.yr.0 < c.plot.yr.1);
        let [x, y] = c
            .plot
            .axis_controls
            .as_ref()
            .unwrap()
            .each_ref()
            .map(|r| r.rect.center());
        for (axis, p) in [x, y].into_iter().enumerate() {
            assert!(c.click(p).is_none());
            assert!(c.plot.axis_controls.as_ref().unwrap()[axis].clicked());
        }
        assert!(c.click(c.data_rect.center()).is_none());
        let end = c.pos(0.6, 0.6);
        c.pointer(c.pos(0.3, 0.3), true);
        c.frame(vec![egui::Event::PointerMoved(end)]);
        assert!(c.pointer(end, false).is_none());
    }
}
