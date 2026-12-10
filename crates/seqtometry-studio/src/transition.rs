use eframe::egui::{Context, Pos2, Rect, Vec2};
use glam::{Mat3, Quat, Vec3};

/// An animated orbit between the flat score plot and the saved orthographic camera.
#[derive(Default)]
pub(crate) struct Flatland {
    last: Option<Morph>,
    last_time: Option<f64>,
}

impl Flatland {
    pub(crate) fn will_animate(&self, to_3d: bool) -> bool {
        self.last.is_some_and(|m| m.progress != endpoint(to_3d))
    }

    pub(crate) fn frame(&mut self, ctx: &Context, to_3d: bool, ready: bool) -> Morph {
        let (now, dt) = ctx.input(|i| (i.time, i.stable_dt));
        // A second layout pass can share the same input frame.
        let dt = if self.last_time.replace(now) == Some(now) {
            0.0
        } else {
            dt.clamp(0.0, 0.1)
        };
        let frame = self.advance(to_3d, ready, ctx.style().animation_time > 0.0, dt);
        if ready && frame.is_between() {
            ctx.request_repaint();
        }
        frame
    }

    fn advance(&mut self, to_3d: bool, ready: bool, animate: bool, dt: f32) -> Morph {
        let target = endpoint(to_3d);
        let frame = self.last.get_or_insert(Morph {
            progress: target,
            target,
            expanding: to_3d,
        });
        if !frame.is_between() {
            frame.expanding = to_3d;
        }
        frame.target = target;
        if !animate {
            frame.progress = target;
        } else if ready {
            frame.progress = if to_3d {
                (frame.progress + dt / 0.98).min(1.0)
            } else {
                (frame.progress - dt / 0.72).max(0.0)
            };
        }
        *frame
    }
}

fn endpoint(to_3d: bool) -> f32 {
    if to_3d { 1.0 } else { 0.0 }
}

fn smootherstep(start: f32, end: f32, x: f32) -> f32 {
    let t = ((x - start) / (end - start)).clamp(0.0, 1.0);
    (t * t * t * (t * (6.0 * t - 15.0) + 10.0)).clamp(0.0, 1.0)
}

#[derive(Clone, Copy)]
pub(crate) struct Morph {
    progress: f32,
    target: f32,
    // Retain the liftoff/collapse profile on reversal until we next reach an endpoint.
    expanding: bool,
}

impl Morph {
    pub(crate) fn is_between(self) -> bool {
        self.progress != self.target
    }

    pub(crate) fn flat_opacity(self) -> f32 {
        1.0 - smootherstep(0.02, 0.40, self.progress)
    }

    pub(crate) fn volume_opacity(self) -> f32 {
        smootherstep(0.0, 0.32, self.progress)
    }

    pub(crate) fn wall_opacity(self) -> f32 {
        smootherstep(0.03, 0.54, self.progress)
    }

    pub(crate) fn projection(
        self,
        flat_data: Rect,
        volume_canvas: Rect,
        yaw: f32,
        pitch: f32,
        zoom: f32,
        offset: Vec2,
    ) -> MorphProjection {
        let orbit = smootherstep(0.0, 0.88, self.progress);
        let (sy, cy) = yaw.sin_cos();
        let (sp, cp) = pitch.sin_cos();
        let camera = Quat::from_mat3(&Mat3::from_cols(
            Vec3::new(cy, -sy, 0.0),
            Vec3::new(sy * sp, cy * sp, cp),
            Vec3::new(-sy * cp, -cy * cp, sp),
        ));
        // Bank slightly on the way off the plane and settle into the saved orientation.
        let arc = if orbit < 1.0 {
            (std::f32::consts::PI * orbit).sin()
        } else {
            0.0
        };
        let orientation = Quat::IDENTITY.slerp(camera, orbit)
            * Quat::from_rotation_z(0.22 * arc)
            * Quat::from_rotation_y(0.12 * arc);
        let volume_scale =
            (volume_canvas.width().min(volume_canvas.height()) - 48.0).max(1.0) * zoom / 1.74;
        // The 2D raster uses [-0.075, 1.075] on each quantitative score axis.
        let flat_scale = flat_data.size() / 1.15;
        let scale = flat_scale + (Vec2::splat(volume_scale) - flat_scale) * orbit;
        let center = flat_data
            .center()
            .lerp(volume_canvas.center() + offset, orbit);
        let lift = if self.expanding {
            smootherstep(0.10, 0.92, self.progress)
        } else {
            smootherstep(0.05, 0.84, self.progress)
        };
        MorphProjection {
            world_to_camera: orientation.conjugate(),
            center,
            scale: scale / (1.0 - 0.08 * arc),
            orbit,
            lift,
            expanding: self.expanding,
        }
    }
}

pub(crate) struct MorphProjection {
    world_to_camera: Quat,
    center: Pos2,
    scale: Vec2,
    orbit: f32,
    lift: f32,
    expanding: bool,
}

impl MorphProjection {
    /// Grid points follow the extruding shell. XY is optional because grid and volume axes agree.
    pub(crate) fn project(&self, volume: [f32; 3], flat_xy: Option<[f32; 2]>) -> (Pos2, f32) {
        self.project_lifted(volume, flat_xy, self.lift)
    }

    /// Sampled cells use their source row's flat coordinates, even if the two views use
    /// different signatures. Cells without a position in the flat plot fade in with the cloud.
    pub(crate) fn project_cell(
        &self,
        volume: [f32; 3],
        flat_xy: Option<[f32; 2]>,
        source: usize,
    ) -> (Pos2, f32) {
        let lift = if self.lift <= 0.0 || self.lift >= 1.0 {
            self.lift
        } else {
            let [x, y, z] = volume;
            let radial = ((2.0 * x - 1.0).hypot(2.0 * y - 1.0) * 0.24).min(0.30);
            // A stable jitter staggers equal-depth cells without changing when the trip reverses.
            let jitter = ((source as u32).wrapping_mul(2_654_435_769) >> 16) as f32 / 65536.0;
            let t = (self.lift * 1.50 - radial - 0.12 * z.clamp(0.0, 1.0) - 0.08 * jitter)
                .clamp(0.0, 1.0);
            if self.expanding {
                let inv = 1.0 - t;
                1.0 - 2.35 * inv.powi(3) + 1.35 * inv.powi(2)
            } else {
                t * t * (3.0 - 2.0 * t)
            }
        };
        self.project_lifted(volume, flat_xy, lift)
    }

    fn project_lifted(
        &self,
        [x, y, z]: [f32; 3],
        flat_xy: Option<[f32; 2]>,
        lift: f32,
    ) -> (Pos2, f32) {
        let [fx, fy] = flat_xy
            .filter(|p| p.iter().all(|v| v.is_finite()))
            .unwrap_or([x, y]);
        let world = Vec3::new(
            fx + (x - fx) * self.orbit,
            fy + (y - fy) * self.orbit,
            z * lift,
        );
        let p = self.world_to_camera * (world - Vec3::splat(0.5));
        (self.center + Vec2::new(p.x, -p.y) * self.scale, p.z)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat() -> Rect {
        Rect::from_min_size(Pos2::new(103.5, 42.0), Vec2::splat(414.0))
    }

    fn canvas() -> Rect {
        Rect::from_min_size(Pos2::new(49.0, 73.0), Vec2::new(610.0, 390.0))
    }

    fn projection(m: Morph) -> MorphProjection {
        m.projection(flat(), canvas(), 5.58, -0.46, 1.7, Vec2::new(31.0, -12.0))
    }

    #[test]
    fn projection_matches_both_native_views_with_different_score_axes() {
        let mut state = Flatland::default();
        let volume = [0.07, 0.85, 0.68];
        let flat_xy = Some([0.95, 0.24]);
        let start = state.advance(false, true, true, 0.0);
        let (screen, _) = projection(start).project_cell(volume, flat_xy, 29);
        let expected = Pos2::new(
            flat().left() + (0.95 + 0.075) * flat().width() / 1.15,
            flat().bottom() - (0.24 + 0.075) * flat().height() / 1.15,
        );
        assert!(screen.distance(expected) < 0.001);
        let end = state.advance(true, true, true, 1.0);
        let (screen, depth) = projection(end).project_cell(volume, flat_xy, 29);
        let (sy, cy) = 5.58_f32.sin_cos();
        let (sp, cp) = (-0.46_f32).sin_cos();
        let [x, y, z] = volume.map(|v| v - 0.5);
        let right = x * cy - y * sy;
        let up = (x * sy + y * cy) * sp + z * cp;
        let expected = canvas().center()
            + Vec2::new(31.0, -12.0)
            + Vec2::new(right, -up) * ((390.0 - 48.0) * 1.7 / 1.74);
        assert!(screen.distance(expected) < 0.001);
        assert!((depth - (-(x * sy + y * cy) * cp + z * sp)).abs() < 0.00001);
        assert_eq!(
            (
                start.flat_opacity(),
                start.volume_opacity(),
                start.wall_opacity()
            ),
            (1., 0., 0.)
        );
        assert_eq!(
            (end.flat_opacity(), end.volume_opacity(), end.wall_opacity()),
            (0., 1., 1.)
        );
    }

    #[test]
    fn reversing_an_unfinished_trip_retraces_positions_and_opacity() {
        let point = [0.2, 0.3, 0.93];
        let appearance = |m: Morph| {
            (
                projection(m).project_cell(point, Some([0.73, 0.82]), 410),
                m.flat_opacity(),
                m.volume_opacity(),
            )
        };
        for from_3d in [false, true] {
            let mut state = Flatland::default();
            state.advance(from_3d, true, true, 0.0);
            let middle = state.advance(!from_3d, true, true, 0.35);
            assert!(middle.is_between());
            assert_eq!(middle.expanding, !from_3d);
            for target in [from_3d, !from_3d, from_3d] {
                assert_eq!(
                    appearance(middle),
                    appearance(state.advance(target, true, true, 0.0))
                );
            }
            let away = state.advance(from_3d, true, true, if from_3d { 0.098 } else { 0.072 });
            assert!(appearance(away).0.0.distance(appearance(middle).0.0) > 1.0);
            let back = state.advance(!from_3d, true, true, if from_3d { 0.072 } else { 0.098 });
            assert!(appearance(back).0.0.distance(appearance(middle).0.0) < 0.001);
            assert!(!state.advance(!from_3d, true, true, 1.0).is_between());
        }
    }

    #[test]
    fn pending_scores_hold_position_and_disabled_motion_snaps() {
        let mut state = Flatland::default();
        assert!(!state.will_animate(true));
        assert_eq!(state.advance(true, false, true, 0.0).progress, 1.0);
        assert!(state.will_animate(false));
        assert_eq!(state.advance(false, false, true, 0.45).progress, 1.0);
        let traveling = state.advance(false, true, true, 0.3);
        assert!(traveling.is_between());
        assert_eq!(
            state.advance(false, false, true, 0.1).progress,
            traveling.progress
        );
        assert_eq!(state.advance(false, false, false, 0.1).progress, 0.0);
        assert!(!state.will_animate(false));
    }

    #[test]
    fn cells_lift_off_their_shared_plane_and_missing_flat_scores_remain_finite() {
        let mut state = Flatland::default();
        let start = state.advance(false, true, true, 0.0);
        let low = [0.42, 0.39, 0.0];
        let high = [0.42, 0.39, 1.0];
        let projected = |m: Morph, p| projection(m).project_cell(p, None, 2).0;
        assert_eq!(projected(start, low), projected(start, high));
        let mid = state.advance(true, true, true, 0.51);
        assert!(projected(mid, low).distance(projected(mid, high)) > 10.0);
        let frame = projection(mid);
        assert_eq!(
            frame.project(high, Some([f32::NAN, 0.7])),
            frame.project(high, None)
        );
        assert_ne!(frame.project(high, None), frame.project_cell(high, None, 2));
    }
}
