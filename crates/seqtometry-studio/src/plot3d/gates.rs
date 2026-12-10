use super::Projection;
use crate::project::PrismGate;
use eframe::egui::{self, Align2, Color32, FontId, Painter, Pos2, Rect, Stroke};

const INK: Color32 = Color32::from_rgb(124, 51, 116);

#[derive(Clone, Copy, Default, PartialEq)]
enum Tool {
    #[default]
    Orbit,
    Rectangle,
    Polygon,
}

#[derive(Default)]
pub(super) struct GateTools {
    tool: Tool,
    polygon: Vec<[f64; 2]>,
    start: Option<[f64; 2]>,
    // Fractional positions between the far and near corners of the score cube.
    depth_fraction: Option<[f64; 2]>,
    error: Option<String>,
}

impl GateTools {
    pub(super) fn cancel(&mut self) {
        self.start = None;
        self.polygon.clear();
        self.error = None;
    }

    pub(super) fn orbiting(&self) -> bool {
        self.tool == Tool::Orbit
    }

    pub(super) fn toolbar(&mut self, ui: &mut egui::Ui) -> bool {
        let mut reset = false;
        ui.horizontal_wrapped(|ui| {
            for (tool, label) in [
                (Tool::Orbit, "Orbit"),
                (Tool::Rectangle, "Rectangle"),
                (Tool::Polygon, "Polygon"),
            ] {
                if ui.selectable_value(&mut self.tool, tool, label).changed() {
                    self.cancel();
                }
            }
            if ui.small_button("Reset view").clicked() {
                self.cancel();
                reset = true;
            }
            if !self.orbiting() {
                let mut limited = self.depth_fraction.is_some();
                if ui.checkbox(&mut limited, "Limit depth").changed() {
                    self.depth_fraction = limited.then_some([0.25, 0.75]);
                }
            }
        });
        if !self.orbiting()
            && let Some([far, near]) = &mut self.depth_fraction
        {
            ui.horizontal_wrapped(|ui| {
                ui.label("Depth from back to front");
                ui.add(
                    egui::DragValue::new(far)
                        .range(0.0..=(*near - 0.01))
                        .speed(0.01)
                        .fixed_decimals(2)
                        .prefix("Far "),
                );
                ui.add(
                    egui::DragValue::new(near)
                        .range((*far + 0.01)..=1.0)
                        .speed(0.01)
                        .fixed_decimals(2)
                        .prefix("Near "),
                );
            });
        }
        if let Some(message) = &self.error {
            ui.colored_label(ui.visuals().error_fg_color, message);
        }
        ui.weak(match self.tool {
            Tool::Orbit => "Drag to rotate · Scroll or pinch to zoom",
            Tool::Rectangle => "Drag opposite corners to gate the visible depth. Esc cancels.",
            Tool::Polygon => {
                "Click vertices, then the first vertex or Enter to finish. Backspace undoes. Esc cancels."
            }
        });
        reset
    }

    pub(super) fn depth(&self, projection: &Projection) -> Option<[f64; 2]> {
        if self.orbiting() {
            return None;
        }
        let extent = 0.5 * projection.depth.iter().map(|v| v.abs()).sum::<f64>();
        self.depth_fraction
            .map(|range| range.map(|t| (2.0 * t - 1.0) * extent))
    }

    pub(super) fn gesture(
        &mut self,
        ui: &egui::Ui,
        response: &egui::Response,
        p: &Painter,
        projection: &Projection,
        z: usize,
    ) -> Option<PrismGate> {
        if self.orbiting() {
            return None;
        }
        let keyboard = !ui.ctx().wants_keyboard_input();
        if keyboard && ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.cancel();
            return None;
        }
        let canvas = response.rect;
        let coord = |pos: Pos2| {
            let v = (canvas.clamp(pos) - projection.center) / projection.scale;
            [f64::from(v.x), -f64::from(v.y)]
        };
        let pixel = |[x, y]: [f64; 2]| {
            projection.center + egui::vec2(x as f32, -y as f32) * projection.scale
        };
        let stroke = Stroke::new(2.0_f32, INK);
        let pointer = response.interact_pointer_pos();
        let footprint = if self.tool == Tool::Rectangle {
            if response.drag_started_by(egui::PointerButton::Primary) {
                self.start = ui.input(|i| i.pointer.press_origin()).map(coord);
            }
            let start = self.start?;
            let stopped = response.drag_stopped_by(egui::PointerButton::Primary);
            if stopped {
                self.start = None;
            }
            let rect = Rect::from_two_pos(pixel(start), canvas.clamp(pointer?));
            p.rect_filled(rect, 0., INK.gamma_multiply(0.1));
            p.rect_stroke(rect, 0., stroke, egui::StrokeKind::Inside);
            if !stopped || rect.width() < 3. || rect.height() < 3. {
                return None;
            }
            [
                rect.left_bottom(),
                rect.right_bottom(),
                rect.right_top(),
                rect.left_top(),
            ]
            .map(coord)
            .to_vec()
        } else {
            if keyboard && ui.input(|i| i.key_pressed(egui::Key::Backspace)) {
                self.polygon.pop();
                self.error = None;
            }
            let mut finish = keyboard && ui.input(|i| i.key_pressed(egui::Key::Enter));
            if response.clicked_by(egui::PointerButton::Primary)
                && let Some(pos) = pointer
            {
                let last = self.polygon.last().map(|q| pixel(*q).distance(pos));
                if self.polygon.len() >= 3
                    && (pixel(self.polygon[0]).distance(pos) <= 7.
                        || (response.double_clicked() && last.is_some_and(|d| d <= 7.)))
                {
                    finish = true;
                } else if last.is_none_or(|d| d > 2.) {
                    self.polygon.push(coord(pos));
                    self.error = None;
                }
            }
            let vertices: Vec<_> = self.polygon.iter().copied().map(pixel).collect();
            p.add(egui::Shape::line(vertices.clone(), stroke));
            for &pos in &vertices {
                p.circle_filled(pos, 2.5, INK);
            }
            if let Some(first) = vertices.first() {
                p.circle_stroke(*first, 5., stroke);
            }
            if let (Some(last), Some(next)) = (vertices.last(), response.hover_pos()) {
                p.line_segment([*last, next], Stroke::new(1.0_f32, INK));
            }
            if !finish || self.polygon.len() < 3 {
                return None;
            }
            std::mem::take(&mut self.polygon)
        };
        let gate = PrismGate {
            z,
            right: projection.right,
            up: projection.up,
            footprint,
            depth: self.depth(projection),
        };
        if let Err(error) = gate.validate() {
            self.error = Some(error.to_string());
            if self.tool == Tool::Polygon {
                self.polygon = gate.footprint;
            }
            None
        } else {
            self.error = None;
            Some(gate)
        }
    }
}

// Intersect each rectangular wall with the scored [0,1] cube so a through-depth gate
// ends at the actual data domain, including when viewed edge-on after orbiting.
fn clip_wall(mut wall: Vec<[f64; 3]>) -> Vec<[f64; 3]> {
    for axis in 0..3 {
        for bound in [0., 1.] {
            let Some(mut prev) = wall.last().copied() else {
                return wall;
            };
            let inside = |v: f64| if bound == 0. { v >= bound } else { v <= bound };
            let mut clipped = Vec::new();
            for next in wall {
                if inside(prev[axis]) != inside(next[axis]) {
                    let t = (bound - prev[axis]) / (next[axis] - prev[axis]);
                    clipped.push(std::array::from_fn(|i| prev[i] + t * (next[i] - prev[i])));
                }
                if inside(next[axis]) {
                    clipped.push(next);
                }
                prev = next;
            }
            wall = clipped;
        }
    }
    wall
}

pub(super) fn draw_outline(
    p: &Painter,
    screen: &impl Fn([f32; 3]) -> Pos2,
    name: &str,
    gate: &PrismGate,
) {
    // 0.5*sqrt(3) bounds the centered cube along every unit viewing direction.
    let [far, near] = gate.depth.unwrap_or([-0.867, 0.867]);
    let corner = |[x, y]: [f64; 2], d| gate.unproject([x, y, d]);
    let mut bounds = Rect::NOTHING;
    let mut draw_face = |vertices| {
        let face: Vec<_> = clip_wall(vertices)
            .into_iter()
            .map(|q| screen(q.map(|v| v as f32)))
            .collect();
        if face.len() >= 3 {
            bounds = bounds.union(Rect::from_points(&face));
            p.add(egui::Shape::closed_line(face, Stroke::new(1.5_f32, INK)));
        }
    };
    for (&a, &b) in gate
        .footprint
        .iter()
        .zip(gate.footprint.iter().cycle().skip(1))
    {
        draw_face(vec![
            corner(a, far),
            corner(a, near),
            corner(b, near),
            corner(b, far),
        ]);
    }
    if gate.depth.is_some() {
        for depth in [far, near] {
            draw_face(gate.footprint.iter().map(|&q| corner(q, depth)).collect());
        }
    }
    if bounds == Rect::NOTHING {
        // A footprint that encloses the entire cube (or misses it) has no wall inside the cube.
        // Keep the drawn outline visible at the middle of its depth range in that case.
        let ring: Vec<_> = gate
            .footprint
            .iter()
            .map(|&q| screen(corner(q, (far + near) * 0.5).map(|v| v as f32)))
            .collect();
        bounds = Rect::from_points(&ring);
        p.add(egui::Shape::closed_line(ring, Stroke::new(1.5_f32, INK)));
    }
    let visible = bounds.intersect(p.clip_rect());
    if visible.is_positive() {
        p.text(
            visible.center_top(),
            Align2::CENTER_BOTTOM,
            name,
            FontId::proportional(12.),
            INK,
        );
    }
}
