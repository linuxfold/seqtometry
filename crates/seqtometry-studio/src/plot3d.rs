mod gates;

use crate::{project::PrismGate, transition::Morph};
use eframe::egui::{
    self, Align2, Color32, FontId, Painter, Pos2, Rect, RichText, Sense, Stroke, Vec2,
};
use gates::GateTools;
use seqtometry_graphics::synthetic::SplitMix64;

const MAX_POINTS: usize = 12_000;
const AXES: [&str; 3] = ["X", "Y", "Z"];
const AXIS_COLORS: [Color32; 3] = [
    Color32::from_rgb(150, 73, 12),
    Color32::from_rgb(9, 112, 100),
    Color32::from_rgb(104, 73, 150),
];

#[derive(Debug, Clone, Copy, PartialEq)]
struct Cell {
    row: usize,
    scores: [f32; 3],
}

pub(super) struct Cloud {
    points: Vec<Cell>,
    finite: usize,
    total: usize,
}

impl Cloud {
    pub(super) fn new(scores: [&[f64]; 3]) -> Self {
        Self::from_scores(scores, MAX_POINTS)
    }

    fn from_scores([xs, ys, zs]: [&[f64]; 3], limit: usize) -> Self {
        let mut points = Vec::with_capacity(xs.len().min(limit));
        let mut finite = 0;
        let mut rng = SplitMix64::new(1);
        for (row, ((&x, &y), &z)) in xs.iter().zip(ys).zip(zs).enumerate() {
            if !(x.is_finite() && y.is_finite() && z.is_finite()) {
                continue;
            }
            finite += 1;
            let point = Cell {
                row,
                scores: [x as f32, y as f32, z as f32],
            };
            if points.len() < limit {
                points.push(point);
            } else {
                // Reservoir sampling across the whole population avoids favoring early barcodes.
                let index = (rng.next_u64() % finite as u64) as usize;
                if index < limit {
                    points[index] = point;
                }
            }
        }
        Self {
            points,
            finite,
            total: xs.len(),
        }
    }
}

struct Camera {
    yaw: f32,
    pitch: f32,
    zoom: f32,
    offset: Vec2,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            yaw: 0.60,
            pitch: 0.42,
            zoom: 1.0,
            offset: Vec2::ZERO,
        }
    }
}

impl Camera {
    fn rotate(&mut self, delta: Vec2) {
        self.yaw = (self.yaw - delta.x * 0.008).rem_euclid(std::f32::consts::TAU);
        self.pitch = (self.pitch + delta.y * 0.008).clamp(-1.46, 1.46);
    }

    fn zoom_at(&mut self, factor: f32, pointer: Pos2, center: Pos2) {
        let next = (self.zoom * factor).clamp(0.4, 8.0);
        let relative = pointer - center;
        self.offset = relative + (self.offset - relative) * (next / self.zoom);
        self.zoom = next;
    }

    fn projection(&self, canvas: Rect) -> Projection {
        let (sin_yaw, cos_yaw) = f64::from(self.yaw).sin_cos();
        let (sin_pitch, cos_pitch) = f64::from(self.pitch).sin_cos();
        Projection {
            right: [cos_yaw, -sin_yaw, 0.0],
            up: [sin_yaw * sin_pitch, cos_yaw * sin_pitch, cos_pitch],
            depth: [-sin_yaw * cos_pitch, -cos_yaw * cos_pitch, sin_pitch],
            center: canvas.center() + self.offset,
            scale: (canvas.width().min(canvas.height()) - 48.0).max(1.0) / 1.74 * self.zoom,
        }
    }
}

struct Projection {
    center: Pos2,
    scale: f32,
    right: [f64; 3],
    up: [f64; 3],
    depth: [f64; 3],
}

impl Projection {
    fn project(&self, point: [f32; 3]) -> (Pos2, f32) {
        let [x, y, z] = point.map(|v| f64::from(v) - 0.5);
        let dot = |[a, b, c]: [f64; 3]| (x * a + y * b + z * c) as f32;
        (
            self.center + Vec2::new(dot(self.right), -dot(self.up)) * self.scale,
            dot(self.depth),
        )
    }
}

pub(super) struct FlatTransition<'a> {
    pub(super) morph: Morph,
    pub(super) flat_data: Rect,
    pub(super) flat_scores: Option<[&'a [f64]; 2]>,
}

#[derive(Default)]
pub struct Plot3D {
    camera: Camera,
    gates: GateTools,
    population_axes: Option<(Option<usize>, [usize; 3])>,
}

impl Plot3D {
    pub(super) fn cancel_draft(&mut self) {
        self.gates.cancel();
    }

    pub(super) fn show(
        &mut self,
        ui: &mut egui::Ui,
        cloud: &Cloud,
        labels: [&str; 3],
        axes: [usize; 3],
        parent: Option<usize>,
        outlines: &[(&str, &PrismGate)],
        transition: Option<FlatTransition<'_>>,
    ) -> (Rect, Option<PrismGate>) {
        if self.population_axes != Some((parent, axes)) {
            self.cancel_draft();
            self.population_axes = Some((parent, axes));
        }
        if transition.is_some() {
            self.cancel_draft();
        }
        ui.scope(|ui| {
            if let Some(t) = &transition {
                ui.multiply_opacity(t.morph.volume_opacity());
                ui.disable();
            }
            self.draw(ui, cloud, labels, axes[2], outlines, transition.as_ref())
        })
        .inner
    }

    fn draw(
        &mut self,
        ui: &mut egui::Ui,
        cloud: &Cloud,
        labels: [&str; 3],
        z: usize,
        outlines: &[(&str, &PrismGate)],
        transition: Option<&FlatTransition<'_>>,
    ) -> (Rect, Option<PrismGate>) {
        let total = cloud.total;
        if self.gates.toolbar(ui) {
            self.camera = Camera::default();
        }
        let legend_height =
            4.0 * (ui.text_style_height(&egui::TextStyle::Body) + ui.spacing().item_spacing.y);
        let size = Vec2::new(
            ui.available_width(),
            (ui.available_height() - legend_height - 4.0).max(100.0),
        );
        let (canvas, response) = ui.allocate_exact_size(size, Sense::click_and_drag());
        if self.gates.orbiting() && transition.is_none() {
            if response.dragged_by(egui::PointerButton::Primary) {
                self.camera.rotate(response.drag_delta());
            }
            if let Some(pointer) = response.hover_pos() {
                let factor = ui.input(|i| i.zoom_delta() * (i.smooth_scroll_delta.y * 0.004).exp());
                if factor != 1.0 {
                    self.camera.zoom_at(factor, pointer, canvas.center());
                }
            }
        }
        let cursor = if !self.gates.orbiting() {
            egui::CursorIcon::Crosshair
        } else if response.dragged() {
            egui::CursorIcon::Grabbing
        } else {
            egui::CursorIcon::Grab
        };
        let response = response.on_hover_cursor(cursor);
        let mut p = ui.painter_at(canvas);
        p.set_fade_to_color(None);
        p.rect_filled(canvas, 3.0, Color32::from_rgb(248, 251, 251));
        let projection = self.camera.projection(canvas);
        let morph = transition.map(|t| {
            t.morph.projection(
                t.flat_data,
                canvas,
                self.camera.yaw,
                self.camera.pitch,
                self.camera.zoom,
                self.camera.offset,
            )
        });
        let screen = |point| {
            morph
                .as_ref()
                .map_or_else(|| projection.project(point).0, |m| m.project(point, None).0)
        };
        let mut grid_painter = p.clone();
        if let Some(t) = transition {
            grid_painter.multiply_opacity(t.morph.wall_opacity());
        }
        draw_grid(&grid_painter, &screen);
        let depth_range = self.gates.depth(&projection);
        let mut in_slice = 0;
        draw_cells(&p, &cloud.points, |cell| {
            if let Some([far, near]) = depth_range {
                let d = f64::from(projection.project(cell.scores).1);
                if !(far..=near).contains(&d) {
                    return None;
                }
                in_slice += 1;
            }
            let (pos, depth) = if let Some(m) = &morph {
                let flat_xy = transition.and_then(|t| t.flat_scores).and_then(|scores| {
                    let x = *scores[0].get(cell.row)?;
                    let y = *scores[1].get(cell.row)?;
                    (x.is_finite() && y.is_finite()).then_some([x as f32, y as f32])
                });
                m.project_cell(cell.scores, flat_xy, cell.row)
            } else {
                projection.project(cell.scores)
            };
            Some((pos, depth))
        });
        draw_axis_titles(&p, &screen, projection.center);
        for &(name, gate) in outlines {
            gates::draw_outline(&p, &screen, name, gate);
        }
        let gate = if transition.is_none() && cloud.finite > 0 {
            self.gates.gesture(ui, &response, &p, &projection, z)
        } else {
            None
        };
        if cloud.finite == 0 {
            p.text(
                canvas.center(),
                Align2::CENTER_CENTER,
                "No cells have finite scores on all three axes.",
                FontId::proportional(14.0),
                Color32::from_gray(50),
            );
        }
        let counts = if depth_range.is_some() {
            format!(
                "{in_slice} of {} displayed cells in depth slice · {} scored cells",
                cloud.points.len(),
                cloud.finite
            )
        } else if cloud.finite != cloud.points.len() {
            format!(
                "{} of {} scored cells shown · {} total",
                cloud.points.len(),
                cloud.finite,
                total
            )
        } else if cloud.finite != total {
            format!(
                "{} of {} cells have scores on all three axes",
                cloud.finite, total
            )
        } else {
            format!("{} cells", cloud.finite)
        };
        ui.label(counts);
        let mut bounds = canvas;
        for axis in 0..3 {
            let row = ui.horizontal(|ui| {
                ui.label(RichText::new(AXES[axis]).strong().color(AXIS_COLORS[axis]));
                ui.add(egui::Label::new(labels[axis]).truncate())
                    .on_hover_text(labels[axis]);
            });
            bounds = bounds.union(row.response.rect);
        }
        (bounds, gate)
    }
}

fn draw_grid(p: &Painter, screen: &impl Fn([f32; 3]) -> Pos2) {
    let floor = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    p.add(egui::Shape::convex_polygon(
        floor.map(screen).to_vec(),
        Color32::from_rgb(232, 239, 240),
        Stroke::NONE,
    ));
    let grid = Stroke::new(0.8_f32, Color32::from_rgb(192, 208, 210));
    for t in [0.25, 0.5, 0.75] {
        p.line_segment([screen([t, 0., 0.]), screen([t, 1., 0.])], grid);
        p.line_segment([screen([0., t, 0.]), screen([1., t, 0.])], grid);
    }
    let edge = Stroke::new(0.9_f32, Color32::from_rgb(166, 185, 188));
    for corner in 0..8 {
        let start = [
            (corner & 1) as f32,
            ((corner >> 1) & 1) as f32,
            ((corner >> 2) & 1) as f32,
        ];
        for axis in 0..3 {
            if start[axis] == 0.0 {
                let mut end = start;
                end[axis] = 1.0;
                let stroke = if corner == 0 {
                    Stroke::new(1.65_f32, AXIS_COLORS[axis])
                } else {
                    edge
                };
                p.line_segment([screen(start), screen(end)], stroke);
            }
        }
    }
}

fn draw_cells(p: &Painter, points: &[Cell], project: impl FnMut(&Cell) -> Option<(Pos2, f32)>) {
    let mut visible: Vec<_> = points
        .iter()
        .filter_map(project)
        .filter(|(pos, _)| p.clip_rect().expand(3.0).contains(*pos))
        .collect();
    visible.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let mut mesh = egui::Mesh::default();
    mesh.reserve_vertices(visible.len() * 6);
    mesh.reserve_triangles(visible.len() * 4);
    // One indexed mesh for the entire cloud keeps drawing overhead bounded while orbiting.
    const HEX: [Vec2; 6] = [
        Vec2::new(1., 0.),
        Vec2::new(0.5, 0.866),
        Vec2::new(-0.5, 0.866),
        Vec2::new(-1., 0.),
        Vec2::new(-0.5, -0.866),
        Vec2::new(0.5, -0.866),
    ];
    let base_radius = if points.len() > 2500 { 1.65 } else { 2.25 };
    for (pos, depth) in visible {
        let near = (depth / 1.74 + 0.5).clamp(0.0, 1.0);
        let radius = base_radius * (0.85 + 0.4 * near);
        let color = Color32::from_rgba_unmultiplied(8, 87, 112, (80.0 + 132.0 * near) as u8);
        let offset = mesh.vertices.len() as u32;
        for direction in HEX {
            mesh.colored_vertex(pos + direction * radius, color);
        }
        for i in 1..5 {
            mesh.add_triangle(offset, offset + i, offset + i + 1);
        }
    }
    p.add(egui::Shape::mesh(mesh));
}

fn draw_axis_titles(p: &Painter, screen: &impl Fn([f32; 3]) -> Pos2, center: Pos2) {
    let origin = screen([0.; 3]);
    let font = FontId::proportional(12.0);
    p.text(
        origin + Vec2::new(0.0, 4.0),
        Align2::CENTER_TOP,
        "0",
        font.clone(),
        Color32::DARK_GRAY,
    );
    let mut ticks = Vec::with_capacity(3);
    for axis in 0..3 {
        let mut unit = [0.; 3];
        unit[axis] = 1.0;
        let endpoint = screen(unit);
        let line = endpoint - origin;
        if line.length() > 72.0 {
            let middle = origin + line * 0.5;
            let mut normal = line.rot90().normalized();
            if normal.dot(middle - center) < 0.0 {
                normal = -normal;
            }
            p.line_segment(
                [middle, middle + 4.0 * normal],
                Stroke::new(1.0_f32, AXIS_COLORS[axis]),
            );
            let label_pos = middle + 14.0 * normal;
            let tick_rect = Rect::from_center_size(label_pos, Vec2::new(21.0, 15.0));
            if ticks.iter().all(|r: &Rect| !r.intersects(tick_rect)) {
                p.text(
                    label_pos,
                    Align2::CENTER_CENTER,
                    "0.5",
                    FontId::proportional(10.5),
                    AXIS_COLORS[axis],
                );
                ticks.push(tick_rect);
            }
        }
        let direction = (endpoint - center).normalized();
        p.text(
            endpoint + 15.0 * direction,
            Align2::CENTER_CENTER,
            format!("{}  1", AXES[axis]),
            font.clone(),
            AXIS_COLORS[axis],
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finite_triplets_share_the_same_cell_and_reservoir_is_reproducible() {
        let xs = [f64::NAN, 0.1, 0.2, 0.3, 0.4, 0.5];
        let ys = [0., f64::INFINITY, 0.7, 0.3, 0.6, 0.5];
        let zs = [0., 0.1, 0.2, f64::NEG_INFINITY, 0.8, 0.5];
        let scores = [&xs[..], &ys[..], &zs[..]];
        let cloud = Cloud::new(scores);
        assert_eq!(cloud.finite, 3);
        assert_eq!(cloud.total, 6);
        assert_eq!(
            cloud.points.iter().map(|p| p.scores).collect::<Vec<_>>(),
            [[0.2, 0.7, 0.2], [0.4, 0.6, 0.8], [0.5, 0.5, 0.5]]
        );
        assert_eq!(
            cloud.points.iter().map(|p| p.row).collect::<Vec<_>>(),
            [2, 4, 5]
        );
        let limited = Cloud::from_scores(scores, 2);
        assert_eq!(limited.finite, 3);
        assert_eq!(limited.points.len(), 2);
        assert!(limited.points.iter().all(|p| cloud.points.contains(p)));
        assert_eq!(limited.points, Cloud::from_scores(scores, 2).points);
    }

    #[test]
    fn zoom_stays_on_cursor_and_orbit_reveals_the_third_coordinate() {
        let mut camera = Camera::default();
        let canvas = Rect::from_min_size(Pos2::new(45., 60.), Vec2::new(600., 400.));
        let point = [0.11, 0.72, 0.88];
        let anchor = camera.projection(canvas).project(point).0;
        camera.zoom_at(2.0, anchor, canvas.center());
        let projected = camera.projection(canvas).project(point).0;
        assert!(projected.distance(anchor) < 0.001);
        assert_ne!(
            projected,
            camera
                .projection(canvas)
                .project([point[0], point[1], 0.2])
                .0
        );
        camera.rotate(Vec2::new(42.0, -50.0));
        let rotated = camera.projection(canvas).project(point);
        assert!(rotated.0.distance(projected) > 1.0);
        assert!(rotated.1.is_finite());
        camera.zoom_at(1000.0, anchor, canvas.center());
        assert_eq!(camera.zoom, 8.0);
        camera.zoom_at(0.0001, anchor, canvas.center());
        assert_eq!(camera.zoom, 0.4);
    }

    #[test]
    fn pointer_drag_and_pinch_affect_the_canvas_only() {
        use egui::{Event, Modifiers, PointerButton, RawInput};
        let ctx = egui::Context::default();
        let screen = Rect::from_min_size(Pos2::ZERO, Vec2::new(620., 480.));
        let mut plot = Plot3D::default();
        let cloud = Cloud::new([&[0.1, 0.5], &[0.8, 0.2], &[0.5, 1.0]]);
        let mut frame = |events| {
            let _ = ctx.run(
                RawInput {
                    screen_rect: Some(screen),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        plot.show(
                            ui,
                            &cloud,
                            ["Panel A", "Panel B", "Panel C"],
                            [0, 1, 2],
                            None,
                            &[],
                            None,
                        );
                    });
                },
            );
            (plot.camera.yaw, plot.camera.zoom)
        };
        let (initial_yaw, initial_zoom) = frame(vec![]);
        let point = Pos2::new(230., 190.);
        let (yaw, zoom) = frame(vec![Event::PointerMoved(point), Event::Zoom(1.5)]);
        assert_eq!(yaw, initial_yaw);
        assert!(zoom > initial_zoom);
        let press = |pos, pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Modifiers::NONE,
        };
        frame(vec![press(point, true)]);
        let moved = point + Vec2::new(41., 20.);
        let (yaw, _) = frame(vec![Event::PointerMoved(moved)]);
        assert_ne!(yaw, initial_yaw);
        frame(vec![press(moved, false)]);
        let (_, unchanged) = frame(vec![
            Event::PointerMoved(Pos2::new(610., 477.)),
            Event::Zoom(1.5),
        ]);
        assert_eq!(unchanged, zoom);
    }
}

#[cfg(test)]
mod gesture_tests;
