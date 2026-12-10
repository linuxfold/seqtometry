use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlotPoint {
    pub x: f32,
    pub y: f32,
}

impl PlotPoint {
    pub const fn new(x: f32, y: f32) -> Self {
        Self { x, y }
    }
}

/// The continuous gate geometries used for 2D signature plots.
pub enum PolygonGate {
    Polygon(Vec<PlotPoint>),
    Ellipse {
        center: PlotPoint,
        radius: PlotPoint,
    },
}

impl PolygonGate {
    pub fn polygon(vertices: Vec<PlotPoint>) -> Self {
        Self::Polygon(vertices)
    }
    pub fn ellipse((xmin, xmax): (f32, f32), (ymin, ymax): (f32, f32)) -> Self {
        Self::Ellipse {
            center: PlotPoint::new((xmin + xmax) * 0.5, (ymin + ymax) * 0.5),
            radius: PlotPoint::new((xmax - xmin).abs() * 0.5, (ymax - ymin).abs() * 0.5),
        }
    }

    pub fn contains(&self, x: f32, y: f32) -> bool {
        if !(x.is_finite() && y.is_finite()) {
            return false;
        }
        match self {
            Self::Ellipse { center, radius } => {
                let dx = f64::from(x) - f64::from(center.x);
                let dy = f64::from(y) - f64::from(center.y);
                let (rx, ry) = (f64::from(radius.x), f64::from(radius.y));
                let det = rx * ry;
                if det == 0.0 {
                    return false;
                }
                let u = dx * ry / det;
                let v = dy * rx / det;
                u * u + v * v <= 1.0
            }
            Self::Polygon(vertices) => {
                if vertices.len() < 3 {
                    return false;
                }
                let mut inside = false;
                let mut prev = *vertices.last().unwrap();
                for &curr in vertices {
                    if (curr.y > y) != (prev.y > y) {
                        let at_y = (prev.x - curr.x) * (y - curr.y) / (prev.y - curr.y) + curr.x;
                        if x < at_y {
                            inside = !inside;
                        }
                    }
                    prev = curr;
                }
                inside
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn polygon_and_ellipse_preserve_edge_membership() {
        let square = PolygonGate::polygon(vec![
            PlotPoint::new(0., 0.),
            PlotPoint::new(1., 0.),
            PlotPoint::new(1., 1.),
            PlotPoint::new(0., 1.),
        ]);
        assert!(square.contains(0., 0.5) && square.contains(0.5, 0.));
        assert!(!square.contains(1., 0.5) && !square.contains(0.5, 1.));
        let oval = PolygonGate::ellipse((0.25, 0.75), (0., 1.));
        assert!(oval.contains(0.5, 0.) && oval.contains(0.75, 0.5));
        assert!(!oval.contains(0.75, 0.) && !oval.contains(f32::NAN, 0.5));
    }
}
