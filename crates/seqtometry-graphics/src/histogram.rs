//! Raster rendering for the signature-score plot modes offered by Studio.
mod density;
mod pseudocolor;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plot2DMode {
    Density,
    Contour,
    Dot,
    Pseudocolor,
    Histogram,
}

impl Plot2DMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::Density => "Density Plot",
            Self::Contour => "Contour Plot",
            Self::Dot => "Dot Plot",
            Self::Pseudocolor => "Pseudocolor",
            Self::Histogram => "Histogram",
        }
    }
    pub fn is_one_dimensional(self) -> bool {
        self == Self::Histogram
    }
}

pub struct RenderedPlot2D {
    pub width: usize,
    pub height: usize,
    pub rgba: Vec<u8>,
    pub y_range: (f32, f32),
}

pub fn render_plot_2d_full(
    mode: Plot2DMode,
    x: &[f32],
    y: &[f32],
    xr: (f32, f32),
    yr: (f32, f32),
    output_size: usize,
) -> RenderedPlot2D {
    let side = output_size.max(32);
    match mode {
        Plot2DMode::Histogram => histogram(x, xr, side),
        Plot2DMode::Pseudocolor => pseudocolor::render(x, y, xr, yr),
        Plot2DMode::Density | Plot2DMode::Contour => {
            density::render(mode, x, y, xr, yr, side.min(420))
        }
        Plot2DMode::Dot => {
            let mut image = blank(side, yr);
            let x_span = (xr.1 - xr.0).max(f32::MIN_POSITIVE);
            let y_span = (yr.1 - yr.0).max(f32::MIN_POSITIVE);
            let max = side - 1;
            let stride = (x.len().min(y.len()) / 180_000).max(1);
            for (&x, &y) in x.iter().zip(y).step_by(stride) {
                if !(x.is_finite()
                    && y.is_finite()
                    && x >= xr.0
                    && x <= xr.1
                    && y >= yr.0
                    && y <= yr.1)
                {
                    continue;
                }
                let px = ((x - xr.0) / x_span * max as f32).round() as usize;
                let py = max.saturating_sub(((y - yr.0) / y_span * max as f32).round() as usize);
                let index = (py * side + px) * 4;
                image.rgba[index..index + 4].copy_from_slice(&[20, 24, 30, 255]);
            }
            image
        }
    }
}

fn blank(side: usize, y_range: (f32, f32)) -> RenderedPlot2D {
    RenderedPlot2D {
        width: side,
        height: side,
        rgba: vec![255; side * side * 4],
        y_range,
    }
}

fn histogram(x: &[f32], xr: (f32, f32), side: usize) -> RenderedPlot2D {
    const BINS: usize = 256;
    let mut bins = [0_u32; BINS];
    let span = (xr.1 - xr.0).max(f32::MIN_POSITIVE);
    for &v in x {
        if v.is_finite() && v >= xr.0 && v <= xr.1 {
            let bx = (((v - xr.0) / span) * (BINS - 1) as f32).floor() as usize;
            let bin = &mut bins[bx.min(BINS - 1)];
            *bin = bin.saturating_add(1);
        }
    }
    let bins = gaussian_smooth_1d(&bins);
    let peak = bins.iter().copied().fold(1.0f32, f32::max);
    let mut image = blank(side, histogram_y_range(peak));
    let mut ys = vec![side - 1; side];
    for (x, top) in ys.iter_mut().enumerate() {
        let bpos = x as f32 / (side - 1) as f32 * (BINS - 1) as f32;
        let lo = (bpos.floor() as usize).min(BINS - 1);
        let hi = (lo + 1).min(BINS - 1);
        let count = bins[lo] + (bins[hi] - bins[lo]) * (bpos - lo as f32);
        let norm = (count / image.y_range.1).clamp(0., 1.);
        *top = ((1. - norm) * (side - 2) as f32).round() as usize;
        for y in *top..side {
            let offset = (y * side + x) * 4;
            image.rgba[offset..offset + 3].fill(178);
        }
    }
    let thickness = if side >= 400 { 2 } else { 1 };
    for x in 1..side {
        image.line((x - 1, ys[x - 1]), (x, ys[x]), [0, 0, 0], thickness);
    }
    image
}

impl RenderedPlot2D {
    fn line(
        &mut self,
        (x0, y0): (usize, usize),
        (x1, y1): (usize, usize),
        color: [u8; 3],
        radius: usize,
    ) {
        let dx = x1 as isize - x0 as isize;
        let dy = y1 as isize - y0 as isize;
        let steps = dx.unsigned_abs().max(dy.unsigned_abs()).max(1);
        for s in 0..=steps {
            let t = s as f32 / steps as f32;
            let px = (x0 as f32 + (x1 as f32 - x0 as f32) * t).round() as usize;
            let py = (y0 as f32 + (y1 as f32 - y0 as f32) * t).round() as usize;
            for y in py.saturating_sub(radius)..=(py + radius).min(self.height - 1) {
                for x in px.saturating_sub(radius)..=(px + radius).min(self.width - 1) {
                    let index = (y * self.width + x) * 4;
                    self.rgba[index..index + 3].copy_from_slice(&color);
                }
            }
        }
    }
}

fn gaussian_smooth_1d(bins: &[u32]) -> Vec<f32> {
    let n = bins.len();
    if n <= 2 {
        return bins.iter().map(|&b| b as f32).collect();
    }
    let sigma = (n as f32 / 160.0).clamp(1.25, 2.25);
    let radius = (sigma * 2.5).ceil().max(2.0) as isize;
    let mut weights = Vec::with_capacity((radius * 2 + 1) as usize);
    let mut wsum = 0.0f32;
    for off in -radius..=radius {
        let d = off as f32;
        let w = (-(d * d) / (2.0 * sigma * sigma)).exp();
        weights.push(w);
        wsum += w;
    }
    (0..n)
        .map(|i| {
            let mut acc = 0.0f32;
            for (k, off) in (-radius..=radius).enumerate() {
                let src = (i as isize + off).clamp(0, (n - 1) as isize) as usize;
                acc += bins[src] as f32 * weights[k];
            }
            acc / wsum.max(f32::MIN_POSITIVE)
        })
        .collect()
}

fn histogram_y_range(maximum: f32) -> (f32, f32) {
    let m = maximum.max(1.0);
    let exp = m.log10().floor();
    let mag = 10f32.powf(exp);
    let frac = m / mag;
    let nice = if frac <= 1.0 {
        1.0
    } else if frac <= 2.0 {
        2.0
    } else if frac <= 2.5 {
        2.5
    } else if frac <= 5.0 {
        5.0
    } else {
        10.0
    };
    (0.0, nice * mag)
}

#[cfg(test)]
mod tests;
