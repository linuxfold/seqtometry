use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

/// A polygon extruded along the viewing direction in scaled signature-score space.
/// The parent gate record carries X and Y. Screen pixels, zoom and pan are never stored.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PrismGate {
    pub z: usize,
    pub right: [f64; 3],
    pub up: [f64; 3],
    pub footprint: Vec<[f64; 2]>,
    /// Signed distances from the center of the score cube along right × up.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub depth: Option<[f64; 2]>,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

type Point = [f64; 2];

fn turn(a: Point, b: Point, p: Point) -> f64 {
    (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
}

fn between(a: Point, b: Point, p: Point) -> bool {
    (0..2).all(|i| p[i] >= a[i].min(b[i]) && p[i] <= a[i].max(b[i]))
}

fn intersect(a: Point, b: Point, c: Point, d: Point) -> bool {
    let (s, t) = (turn(a, b, c), turn(a, b, d));
    let (u, v) = (turn(c, d, a), turn(c, d, b));
    let opposite = |x: f64, y: f64| (x < 0. && y > 0.) || (x > 0. && y < 0.);
    (opposite(s, t) && opposite(u, v))
        || (s == 0. && between(a, b, c))
        || (t == 0. && between(a, b, d))
        || (u == 0. && between(c, d, a))
        || (v == 0. && between(c, d, b))
}

impl PrismGate {
    /// Accept either an open vertex list or a list closed by repeating its first vertex.
    fn ring(&self) -> &[Point] {
        let p = &self.footprint;
        if p.len() >= 2 && p.first() == p.last() {
            &p[..p.len() - 1]
        } else {
            p
        }
    }

    pub fn validate(&self) -> Result<()> {
        // The desktop camera can supply basis vectors computed at display precision.
        ensure!(
            (dot(self.right, self.right) - 1.).abs() < 1e-6
                && (dot(self.up, self.up) - 1.).abs() < 1e-6
                && dot(self.right, self.up).abs() < 1e-6,
            "3D gate right and up must be orthonormal vectors"
        );
        ensure!(
            self.depth
                .is_none_or(|[near, far]| near.is_finite() && far.is_finite() && near < far),
            "3D gate depth needs two finite, increasing bounds"
        );
        let p = self.ring();
        let n = p.len();
        ensure!(
            n >= 3 && p.iter().flatten().all(|v| v.is_finite()),
            "Draw a 3D gate with at least three finite vertices"
        );
        let mut twice_area = 0.;
        for i in 0..n {
            let next = (i + 1) % n;
            let (a, b) = (p[i], p[next]);
            ensure!(a != b, "3D gate contains a repeated vertex");
            twice_area += turn(p[0], a, b);
            for j in i + 2..n {
                if i == 0 && j == n - 1 {
                    continue;
                }
                ensure!(
                    !intersect(a, b, p[j], p[(j + 1) % n]),
                    "3D gate outline must not cross itself"
                );
            }
        }
        ensure!(
            twice_area.is_finite() && twice_area != 0.,
            "Draw a 3D gate with nonzero area"
        );
        Ok(())
    }

    fn normal(&self) -> [f64; 3] {
        let [a, b, c] = self.right;
        let [d, e, f] = self.up;
        [b * f - c * e, c * d - a * f, a * e - b * d]
    }

    pub fn project(&self, scores: [f64; 3]) -> [f64; 3] {
        let centered = scores.map(|s| s - 0.5);
        [
            dot(centered, self.right),
            dot(centered, self.up),
            dot(centered, self.normal()),
        ]
    }

    pub fn unproject(&self, [u, v, depth]: [f64; 3]) -> [f64; 3] {
        let normal = self.normal();
        std::array::from_fn(|i| 0.5 + u * self.right[i] + v * self.up[i] + depth * normal[i])
    }

    /// Includes points on the outline and either depth boundary.
    pub fn contains(&self, scores: [f64; 3]) -> bool {
        if !scores.iter().all(|s| s.is_finite()) {
            return false;
        }
        let [x, y, depth] = self.project(scores);
        if self
            .depth
            .is_some_and(|[min, max]| depth < min || depth > max)
        {
            return false;
        }
        let ring = self.ring();
        let Some(mut a) = ring.last().copied() else {
            return false;
        };
        let mut inside = false;
        for &b in ring {
            let side = turn(a, b, [x, y]);
            if side == 0. && between(a, b, [x, y]) {
                return true;
            }
            if (a[1] > y) != (b[1] > y) && (side > 0.) == (b[1] > a[1]) {
                inside = !inside;
            }
            a = b;
        }
        inside
    }

    /// Evaluate every parent's score triplet, retaining original row IDs and their order.
    pub fn members(&self, rows: &[usize], [xs, ys, zs]: [&[f64]; 3]) -> Result<Vec<usize>> {
        self.validate()?;
        ensure!(
            [xs.len(), ys.len(), zs.len()]
                .iter()
                .all(|&len| len == rows.len()),
            "3D scores do not match the selected population"
        );
        Ok(rows
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(i, row)| self.contains([xs[i], ys[i], zs[i]]).then_some(row))
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> PrismGate {
        PrismGate {
            z: 3,
            right: [1., 0., 0.],
            up: [0., 1., 0.],
            footprint: vec![[-0.25, -0.25], [0.25, -0.25], [0.25, 0.25], [-0.25, 0.25]],
            depth: Some([-0.125, 0.125]),
        }
    }

    #[test]
    fn prism_evaluates_the_whole_parent_and_preserves_original_row_order() {
        // A much larger population than the displayed point reservoir.
        let rows: Vec<_> = (0..35_000).rev().collect();
        let mut xs = vec![0.25; rows.len()];
        let mut ys = vec![0.75; rows.len()];
        let mut zs = vec![0.625; rows.len()];
        xs[2] = f64::NAN;
        ys[5] = f64::INFINITY;
        zs[7] = f64::NEG_INFINITY;
        zs[14_456] = 0.374;
        zs[14_457] = 0.375;
        let expected: Vec<_> = rows
            .iter()
            .enumerate()
            .filter(|(i, _)| ![2, 5, 7, 14_456].contains(i))
            .map(|(_, &row)| row)
            .collect();
        let s = square();
        assert_eq!(s.members(&rows, [&xs, &ys, &zs]).unwrap(), expected);
        assert!(s.members(&rows, [&xs[..5], &ys, &zs]).is_err());
        assert!(
            crate::project::Region::Volume(s)
                .members(&rows, &xs, &ys)
                .is_err()
        );
    }

    #[test]
    fn concave_outline_uses_its_original_view_and_optional_depth() {
        let mut s = square();
        let (sin, cos) = 0.6f64.sin_cos();
        s.right = [cos, -sin, 0.];
        s.up = [0., 0., 1.];
        s.footprint = vec![
            [-0.25, -0.25],
            [0.25, -0.25],
            [0.25, 0.],
            [0., 0.],
            [0., 0.25],
            [-0.25, 0.25],
        ];
        s.validate().unwrap();
        let p = s.unproject([-0.1, 0.1, 0.]);
        assert!(s.contains(p));
        assert!(!s.contains(s.unproject([0.1, 0.1, 0.])));
        assert!(!s.contains(s.unproject([-0.1, 0.1, 0.2])));
        s.depth = None;
        assert!(s.contains(s.unproject([-0.1, 0.1, 0.2])));
        let measured = s.project(p);
        assert!(
            measured
                .into_iter()
                .zip([-0.1, 0.1, 0.])
                .all(|(a, b)| (a - b).abs() < 1e-12)
        );
        s.footprint.reverse();
        s.footprint.push(s.footprint[0]);
        s.validate().unwrap();
        assert!(s.contains(p));
    }

    #[test]
    fn rejects_invalid_depth_bases_and_outlines() {
        for bounds in [[0., 0.], [1., -1.], [f64::NEG_INFINITY, 1.]] {
            assert!(
                PrismGate {
                    depth: Some(bounds),
                    ..square()
                }
                .validate()
                .is_err()
            );
        }
        for up in [[2., 0., 0.], [1., 0., 0.], [f64::NAN, 0., 1.]] {
            assert!(PrismGate { up, ..square() }.validate().is_err());
        }
        for footprint in [
            vec![[0., 0.], [1., 1.], [2., 2.]],
            vec![[0., 0.], [1., 1.], [1., 1.], [0., 1.]],
            vec![[0., 0.], [1., 1.], [0., 1.], [0.75, 0.]],
            vec![[0., 0.], [f64::NAN, 1.], [0., 1.]],
        ] {
            assert!(
                PrismGate {
                    footprint,
                    ..square()
                }
                .validate()
                .is_err()
            );
        }
    }
}
