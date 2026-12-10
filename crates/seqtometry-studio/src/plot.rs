use crate::project::Region;
use eframe::egui::{self, Color32, Pos2, Rect, Sense, Stroke, Vec2};
use seqtometry_graphics::{
    gate::PlotPoint,
    histogram::{Plot2DMode, render_plot_2d_full},
};

#[derive(Clone, Copy, PartialEq)]
pub enum Tool {
    Box,
    Ellipse,
    Polygon,
    Range,
    BelowBoth,
}

impl Tool {
    fn label(self) -> &'static str {
        match self {
            Self::Box => "Rectangle",
            Self::Ellipse => "Ellipse",
            Self::Polygon => "Polygon",
            Self::Range => "X range",
            Self::BelowBoth => "Below both",
        }
    }

    fn instruction(self) -> &'static str {
        match self {
            Self::Box => "Drag between opposite corners of the rectangle.",
            Self::Ellipse => "Drag to enclose cells in an ellipse.",
            Self::Polygon => {
                "Click vertices. Click the first vertex, double-click, or press Enter to close. Esc cancels."
            }
            Self::Range => "Drag across the X axis to select a score interval.",
            Self::BelowBoth => {
                "Click the upper-right corner to select cells with both scores below the cutoffs."
            }
        }
    }
}
pub struct Plot {
    pub bounds: Option<Rect>,
    pub data_rect: Option<Rect>,
    pub axis_controls: Option<[egui::Response; 2]>,
    pub mode: Plot2DMode,
    pub tool: Tool,
    texture: Option<egui::TextureHandle>,
    has_finite: bool,
    yr: (f32, f32),
    start: Option<Pos2>,
    points: Vec<PlotPoint>,
}
impl Default for Plot {
    fn default() -> Self {
        Self {
            bounds: None,
            data_rect: None,
            axis_controls: None,
            mode: Plot2DMode::Contour,
            tool: Tool::Box,
            texture: None,
            has_finite: false,
            yr: (0., 1.),
            start: None,
            points: vec![],
        }
    }
}
const INK: Color32 = Color32::from_rgb(7, 112, 103);

/// A graph axis is itself a button. The Y caption reads from bottom to top, with
/// the chevron at the end pointing toward its menu inside the graph.
fn axis_control(
    ui: &egui::Ui,
    axis: usize,
    center: Pos2,
    max_length: f32,
    caption: &str,
) -> egui::Response {
    let vertical = axis == 1;
    let axis_name = if vertical { "Y" } else { "X" };
    let ink = Color32::from_rgb(38, 64, 66);
    let mut job = egui::text::LayoutJob::simple_singleline(
        caption.to_owned(),
        egui::FontId::proportional(13.),
        ink,
    );
    job.wrap.max_width = max_length - 28.;
    job.wrap.max_rows = 1;
    let painter = ui.painter();
    let galley = painter.layout_job(job);
    let label = galley.size();
    let length = (label.x + 28.).clamp(78., max_length);
    let size = if vertical {
        Vec2::new(25., length)
    } else {
        Vec2::new(length, 25.)
    };
    let rect = Rect::from_center_size(center, size);
    let response = ui
        .interact(
            rect,
            ui.id().with(("plot-axis-caption", axis)),
            Sense::click(),
        )
        .on_hover_cursor(egui::CursorIcon::PointingHand)
        .on_hover_text(format!("Choose {axis_name} axis · {caption}"));
    response.widget_info(|| {
        egui::WidgetInfo::labeled(
            egui::WidgetType::ComboBox,
            true,
            format!("Choose {axis_name} axis: {caption}"),
        )
    });
    let active = response.hovered() || response.has_focus();
    let (fill, stroke) = if active {
        (Color32::from_rgb(228, 242, 239), INK)
    } else {
        (
            Color32::from_rgb(246, 249, 249),
            Color32::from_rgb(197, 210, 210),
        )
    };
    painter.rect(
        rect,
        4.,
        fill,
        Stroke::new(1.0_f32, stroke),
        egui::StrokeKind::Inside,
    );
    // Lay out both controls along the axis and rotate the entire Y label, including its arrow.
    let position = |along: f32, across: f32| {
        center
            + if vertical {
                Vec2::new(across, -along)
            } else {
                Vec2::new(along, across)
            }
    };
    let origin = position(-label.x * 0.5 - 6., -label.y * 0.5);
    let angle = if vertical {
        -std::f32::consts::FRAC_PI_2
    } else {
        0.
    };
    painter.add(egui::epaint::TextShape::new(origin, galley, ink).with_angle(angle));
    let arrow = length * 0.5 - 9.;
    painter.add(egui::Shape::line(
        vec![
            position(arrow - 3., -1.5),
            position(arrow, 1.5),
            position(arrow + 3., -1.5),
        ],
        Stroke::new(1.25_f32, ink),
    ));
    response
}

impl Plot {
    pub fn suggested_dimensions(&mut self, axes: [usize; 2]) {
        if axes[0] == axes[1] {
            self.mode = Plot2DMode::Histogram;
        } else if self.mode.is_one_dimensional() {
            self.mode = Plot2DMode::Contour;
        }
        self.reset();
    }

    pub fn reset(&mut self) {
        self.texture = None;
        self.axis_controls = None;
        self.bounds = None;
        self.data_rect = None;
        self.start = None;
        self.points.clear();
    }
    fn active_tool(&self) -> Tool {
        if self.mode.is_one_dimensional() {
            Tool::Range
        } else {
            self.tool
        }
    }

    pub fn instruction(&self) -> &'static str {
        self.active_tool().instruction()
    }

    pub fn toolbar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 4.;
            ui.label("Plot");
            egui::ComboBox::from_id_salt("plot-mode")
                .selected_text(self.mode.label())
                .width(94.)
                .show_ui(ui, |ui| {
                    for mode in [
                        Plot2DMode::Density,
                        Plot2DMode::Contour,
                        Plot2DMode::Dot,
                        Plot2DMode::Pseudocolor,
                        Plot2DMode::Histogram,
                    ] {
                        if ui
                            .selectable_value(&mut self.mode, mode, mode.label())
                            .changed()
                        {
                            self.reset();
                        }
                    }
                });
            ui.separator();
            ui.label("Gate");
            for tool in [
                Tool::Box,
                Tool::Ellipse,
                Tool::Polygon,
                Tool::Range,
                Tool::BelowBoth,
            ] {
                let allowed = !self.mode.is_one_dimensional() || tool == Tool::Range;
                let button = egui::SelectableLabel::new(self.active_tool() == tool, tool.label());
                if ui
                    .add_enabled(allowed, button)
                    .on_hover_text(tool.instruction())
                    .on_disabled_hover_text("Choose a two-dimensional plot to use this gate.")
                    .clicked()
                    && self.tool != tool
                {
                    self.tool = tool;
                    self.start = None;
                    self.points.clear();
                }
            }
        });
    }
    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        x: &[f64],
        y: &[f64],
        labels: [&str; 2],
        outlines: &[(&str, &Region)],
    ) -> Option<Region> {
        let histogram = self.mode.is_one_dimensional();
        let xrange = (-0.075f32, 1.075f32);
        if self.texture.is_none() {
            let pairs = x
                .iter()
                .zip(y)
                .filter(|(a, b)| a.is_finite() && (histogram || b.is_finite()));
            let (xs, ys): (Vec<f32>, Vec<f32>) = pairs.map(|(a, b)| (*a as f32, *b as f32)).unzip();
            self.has_finite = !xs.is_empty();
            let image = if self.has_finite {
                let im = render_plot_2d_full(
                    self.mode,
                    &xs,
                    &ys,
                    xrange,
                    xrange,
                    400,
                );
                self.yr = if histogram { im.y_range } else { xrange };
                egui::ColorImage::from_rgba_unmultiplied([im.width, im.height], &im.rgba)
            } else {
                self.yr = if histogram { (0., 1.) } else { xrange };
                egui::ColorImage::new([1, 1], Color32::WHITE)
            };
            self.texture = Some(ui.ctx().load_texture(
                "signature-gate-plot",
                image,
                egui::TextureOptions::LINEAR,
            ));
        }
        let font = egui::FontId::proportional(12.);
        let ticks = [0., 0.25, 0.5, 0.75, 1.].map(|v| {
            let y = if histogram {
                (v * f64::from(self.yr.1))
                    .round()
                    .min(f64::from(self.yr.1).floor())
            } else {
                v
            };
            let text = if histogram {
                format!("{y:.0}")
            } else {
                format!("{y:.2}")
            };
            let label = ui
                .painter()
                .layout_no_wrap(text, font.clone(), Color32::DARK_GRAY);
            (v, y, label)
        });
        let tick_width = ticks
            .iter()
            .map(|(_, _, label)| label.size().x)
            .fold(0., f32::max);
        let left = tick_width.ceil() + 40.;
        let side = (ui.available_width() - left - 12.)
            .min(ui.available_height() - 63.)
            .clamp(100., 780.);
        let (_, outer) = ui.allocate_space(Vec2::new(side + left + 12., side + 63.));
        self.bounds = Some(outer);
        let rect = Rect::from_min_size(outer.min + Vec2::new(left, 10.), Vec2::splat(side));
        self.data_rect = Some(rect);
        let r = ui.interact(
            rect,
            ui.id().with("signature-canvas"),
            Sense::click_and_drag(),
        );
        let p = ui.painter();
        p.image(
            self.texture.as_ref().unwrap().id(),
            rect,
            Rect::from_min_max(Pos2::ZERO, Pos2::new(1., 1.)),
            Color32::WHITE,
        );
        p.rect_stroke(
            rect,
            0.,
            Stroke::new(1.0f32, Color32::GRAY),
            egui::StrokeKind::Outside,
        );
        let coord = |pos: Pos2| {
            PlotPoint::new(
                xrange.0 + ((pos.x - rect.left()) / side).clamp(0., 1.) * (xrange.1 - xrange.0),
                self.yr.0
                    + ((rect.bottom() - pos.y) / side).clamp(0., 1.) * (self.yr.1 - self.yr.0),
            )
        };
        let pixel = |a: f64, b: f64| {
            Pos2::new(
                rect.left() + (a as f32 - xrange.0) / (xrange.1 - xrange.0) * side,
                rect.bottom() - (b as f32 - self.yr.0) / (self.yr.1 - self.yr.0) * side,
            )
        };
        let mut last_y = None;
        for (v, y, tick) in ticks {
            let px = pixel(v, 0.).x;
            p.text(
                Pos2::new(px, rect.bottom() + 4.),
                egui::Align2::CENTER_TOP,
                format!("{v:.2}"),
                font.clone(),
                Color32::DARK_GRAY,
            );
            if last_y == Some(y) {
                continue;
            }
            last_y = Some(y);
            let right_center = Pos2::new(rect.left() - 4., pixel(0., y).y);
            let origin = right_center - Vec2::new(tick.size().x, tick.size().y * 0.5);
            p.galley(origin, tick, Color32::DARK_GRAY);
        }
        self.axis_controls = Some([
            axis_control(
                ui,
                0,
                rect.center_bottom() + Vec2::new(0., 36.),
                side,
                labels[0],
            ),
            axis_control(
                ui,
                1,
                Pos2::new(outer.left() + 15., rect.center().y),
                side,
                if histogram { "Cell count" } else { labels[1] },
            ),
        ]);
        if !self.has_finite {
            let message = if histogram {
                "No cells have a score on this axis. Choose another signature."
            } else {
                "No cells have scores on both axes. Choose another signature."
            };
            let color = Color32::from_rgb(75, 93, 101);
            let text = p.layout(
                message.to_owned(),
                egui::FontId::proportional(13.),
                color,
                rect.width() - 16.,
            );
            let origin = rect.center() - text.size() * 0.5;
            p.galley(origin, text, color);
            return None;
        }
        let stroke = Stroke::new(2.0f32, INK);
        for &(name, region) in outlines {
            let label = match region {
                Region::BelowBoth([x, y]) if !histogram => {
                    let corner = pixel(*x, *y);
                    p.line_segment([pixel(0., *y), corner], stroke);
                    p.line_segment([corner, pixel(*x, 0.)], stroke);
                    corner
                }
                Region::Box(b) | Region::Ellipse(b) if !histogram => {
                    let a = Rect::from_two_pos(pixel(b[0], b[2]), pixel(b[1], b[3]));
                    if matches!(region, Region::Ellipse(_)) {
                        p.add(egui::epaint::EllipseShape::stroke(
                            a.center(),
                            a.size() * 0.5,
                            stroke,
                        ));
                    } else {
                        p.rect_stroke(a, 0., stroke, egui::StrokeKind::Inside);
                    }
                    a.center_top()
                }
                Region::Interval(b) => {
                    for &v in b {
                        let px = pixel(v, 0.).x;
                        p.vline(px, rect.y_range(), stroke);
                    }
                    Pos2::new(pixel((b[0] + b[1]) * 0.5, 0.).x, rect.top())
                }
                Region::Polygon(pts) if !histogram => {
                    let vertices: Vec<_> =
                        pts.iter().map(|q| pixel(q.x as f64, q.y as f64)).collect();
                    let bounds = Rect::from_points(&vertices);
                    p.add(egui::Shape::closed_line(vertices, stroke));
                    bounds.center_top()
                }
                _ => continue,
            };
            let mut job = egui::text::LayoutJob::simple_singleline(
                name.to_owned(),
                egui::FontId::proportional(11.),
                INK,
            );
            job.wrap.max_width = (rect.width() - 16.).min(180.);
            job.wrap.max_rows = 1;
            let galley = p.layout_job(job);
            let size = galley.size() + Vec2::new(8., 3.);
            let left = (label.x - size.x * 0.5).clamp(rect.left() + 1., rect.right() - size.x - 1.);
            let top = (label.y + 2.).clamp(rect.top() + 1., rect.bottom() - size.y - 1.);
            let badge = Rect::from_min_size(Pos2::new(left, top), size);
            p.rect_filled(badge, 3., Color32::from_white_alpha(228));
            p.galley(badge.min + Vec2::new(4., 1.5), galley, INK);
        }
        let tool = self.active_tool();
        let cursor = r.hover_pos().map(|p| rect.clamp(p));
        r.clone().on_hover_cursor(egui::CursorIcon::Crosshair);
        let keyboard = !ui.ctx().wants_keyboard_input();
        if keyboard && ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.start = None;
            self.points.clear();
            return None;
        }

        if tool == Tool::BelowBoth {
            if let Some(pos) = cursor {
                p.line_segment([Pos2::new(rect.left(), pos.y), pos], stroke);
                p.line_segment([pos, Pos2::new(pos.x, rect.bottom())], stroke);
            }
            if r.clicked()
                && let Some(pos) = r.interact_pointer_pos()
            {
                let q = coord(pos);
                return Some(Region::BelowBoth([f64::from(q.x), f64::from(q.y)]));
            }
        } else if tool == Tool::Polygon {
            if keyboard && ui.input(|i| i.key_pressed(egui::Key::Backspace)) {
                self.points.pop();
            }
            let mut finish = keyboard && ui.input(|i| i.key_pressed(egui::Key::Enter));
            if r.clicked()
                && let Some(pos) = r.interact_pointer_pos()
            {
                let at = |q: &PlotPoint| pixel(f64::from(q.x), f64::from(q.y));
                let last_distance = self.points.last().map(|q| at(q).distance(pos));
                // egui detects double-clicks by time. Require the same vertex so quick
                // clicks on different parts of the graph still add vertices.
                if self.points.len() >= 3
                    && (at(&self.points[0]).distance(pos) <= 7.
                        || (r.double_clicked() && last_distance.is_some_and(|d| d <= 7.)))
                {
                    finish = true;
                } else if last_distance.is_none_or(|d| d > 2.) {
                    self.points.push(coord(pos));
                }
            }
            if finish && self.points.len() >= 3 {
                return Some(Region::Polygon(std::mem::take(&mut self.points)));
            }
            let vertices: Vec<_> = self
                .points
                .iter()
                .map(|q| pixel(q.x as f64, q.y as f64))
                .collect();
            for pair in vertices.windows(2) {
                p.line_segment([pair[0], pair[1]], stroke);
            }
            if let (Some(last), Some(cursor)) = (vertices.last(), cursor) {
                p.line_segment([*last, cursor], Stroke::new(1.0_f32, INK));
            }
            for (i, pos) in vertices.into_iter().enumerate() {
                p.circle_filled(pos, 2.5, INK);
                if i == 0 {
                    p.circle_stroke(pos, 5., Stroke::new(1.0_f32, INK));
                }
            }
        } else {
            if r.drag_started_by(egui::PointerButton::Primary) {
                self.start = ui
                    .input(|i| i.pointer.press_origin())
                    .map(|pos| rect.clamp(pos));
            }
            if let (Some(start), Some(end)) = (self.start, r.interact_pointer_pos()) {
                let a = Rect::from_two_pos(start, rect.clamp(end));
                if tool == Tool::Range {
                    let band = Rect::from_min_max(
                        Pos2::new(a.left(), rect.top()),
                        Pos2::new(a.right(), rect.bottom()),
                    );
                    p.rect_filled(band, 0., INK.gamma_multiply(0.09));
                    p.vline(a.left(), rect.y_range(), stroke);
                    p.vline(a.right(), rect.y_range(), stroke);
                } else if tool == Tool::Ellipse {
                    p.add(egui::epaint::EllipseShape::stroke(
                        a.center(),
                        a.size() * 0.5,
                        stroke,
                    ));
                } else {
                    p.rect_stroke(a, 0., stroke, egui::StrokeKind::Inside);
                }
                if r.drag_stopped_by(egui::PointerButton::Primary) {
                    self.start = None;
                    if a.width() < 3. || (tool != Tool::Range && a.height() < 3.) {
                        return None;
                    }
                    let l = coord(a.left_bottom());
                    let h = coord(a.right_top());
                    let b = [l.x as f64, h.x as f64, l.y as f64, h.y as f64];
                    return Some(match tool {
                        Tool::Range => Region::Interval([b[0], b[1]]),
                        Tool::Ellipse => Region::Ellipse(b),
                        _ => Region::Box(b),
                    });
                }
            }
            if r.drag_stopped_by(egui::PointerButton::Primary) {
                self.start = None;
            }
        }
        None
    }
}

#[cfg(test)]
mod tests;
