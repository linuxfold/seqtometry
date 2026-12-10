use super::{Plot2DMode, RenderedPlot2D, blank};

pub(super) fn render(
    mode: Plot2DMode,
    x: &[f32],
    y: &[f32],
    xr: (f32, f32),
    yr: (f32, f32),
    side: usize,
) -> RenderedPlot2D {
    let stride = (x.len().min(y.len()) / 120_000).max(1);
    let mut bins = vec![0u32; side * side];
    let xspan = (xr.1 - xr.0).max(f32::MIN_POSITIVE);
    let yspan = (yr.1 - yr.0).max(f32::MIN_POSITIVE);
    let max = side - 1;
    for (&x, &y) in x.iter().zip(y).step_by(stride) {
        if !(x.is_finite() && y.is_finite() && x >= xr.0 && x <= xr.1 && y >= yr.0 && y <= yr.1) {
            continue;
        }
        let bx = (((x - xr.0) / xspan) * max as f32).floor() as usize;
        let by = (((y - yr.0) / yspan) * max as f32).floor() as usize;
        let bin = &mut bins[by.min(max) * side + bx.min(max)];
        *bin = bin.saturating_add(1);
    }
    let density = normalized_smoothed_density(&bins, side);
    let mut image = blank(side, yr);
    if mode == Plot2DMode::Contour {
        contours(&mut image, &density);
    } else {
        for y in 0..side {
            for x in 0..side {
                let v = density[y * side + x];
                if v > 0.0 {
                    let emph = v.clamp(0.0, 1.0).powf(0.48);
                    let gray = (244.0 - emph * 222.0).clamp(22.0, 244.0) as u8;
                    let offset = 4 * ((side - 1 - y) * side + x);
                    image.rgba[offset..offset + 3].fill(gray);
                }
            }
        }
    }
    image
}

fn normalized_smoothed_density(bins: &[u32], side: usize) -> Vec<f32> {
    let (w, h) = (side, side);
    let area_r = (w.min(h) / 170).max(3);
    let stride = w + 1;
    let mut integral = vec![0i64; (w + 1) * (h + 1)];
    for y in 0..h {
        let mut row_sum = 0i64;
        for x in 0..w {
            row_sum += bins[y * w + x] as i64;
            integral[(y + 1) * stride + x + 1] = integral[y * stride + x + 1] + row_sum;
        }
    }
    let mut area = vec![0.0f32; w * h];
    for y in 0..h {
        let y0 = y.saturating_sub(area_r);
        let y1 = (y + area_r).min(h - 1);
        for x in 0..w {
            let x0 = x.saturating_sub(area_r);
            let x1 = (x + area_r).min(w - 1);
            let cnt = integral[(y1 + 1) * stride + x1 + 1]
                - integral[y0 * stride + x1 + 1]
                - integral[(y1 + 1) * stride + x0]
                + integral[y0 * stride + x0];
            let a = ((x1 - x0 + 1) * (y1 - y0 + 1)).max(1) as f32;
            area[y * w + x] = (cnt.max(0) as f32) / a;
        }
    }

    // Separable Gaussian blur across rows and columns.
    let sigma = (w.min(h) as f32 / 78.0).max(4.5);
    let radius = ((sigma * 2.5).ceil() as isize).max(3);
    let mut kernel = Vec::with_capacity((radius * 2 + 1) as usize);
    let mut ksum = 0.0f32;
    for off in -radius..=radius {
        let d = off as f32;
        let v = (-(d * d) / (2.0 * sigma * sigma)).exp();
        kernel.push(v);
        ksum += v;
    }
    for v in &mut kernel {
        *v /= ksum.max(f32::MIN_POSITIVE);
    }

    let mut horiz = vec![0.0f32; w * h];
    for y in 0..h {
        let row = y * w;
        for x in 0..w {
            let mut acc = 0.0f32;
            for (k, off) in (-radius..=radius).enumerate() {
                let cx = (x as isize + off).clamp(0, (w - 1) as isize) as usize;
                acc += area[row + cx] * kernel[k];
            }
            horiz[row + x] = acc;
        }
    }
    let mut raw = vec![0.0f32; w * h];
    for y in 0..h {
        for x in 0..w {
            let mut acc = 0.0f32;
            for (k, off) in (-radius..=radius).enumerate() {
                let cy = (y as isize + off).clamp(0, (h - 1) as isize) as usize;
                acc += horiz[cy * w + x] * kernel[k];
            }
            raw[y * w + x] = acc;
        }
    }

    let mut nonzero: Vec<f32> = raw
        .iter()
        .copied()
        .filter(|&v| v > 0.0 && v.is_finite())
        .collect();
    if nonzero.is_empty() {
        return raw;
    }
    nonzero.sort_by(|a, b| a.total_cmp(b));
    let low = nonzero[((nonzero.len() - 1) as f32 * 0.02).round() as usize].max(f32::MIN_POSITIVE);
    let high =
        nonzero[((nonzero.len() - 1) as f32 * 0.995).round() as usize].max(low + f32::MIN_POSITIVE);
    let log_low = low.ln_1p();
    let denom = (high.ln_1p() - log_low).max(f32::MIN_POSITIVE);
    raw.into_iter()
        .map(|v| {
            if v > 0.0 && v.is_finite() {
                ((v.clamp(low, high).ln_1p() - log_low) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            }
        })
        .collect()
}

fn contours(image: &mut RenderedPlot2D, density: &[f32]) {
    let (w, h) = (image.width, image.height);
    let mut nonzero: Vec<f32> = density
        .iter()
        .copied()
        .filter(|&v| v > 0.0 && v.is_finite())
        .collect();
    if nonzero.len() < 4 {
        return;
    }
    nonzero.sort_by(|a, b| a.total_cmp(b));
    let maximum = nonzero[nonzero.len() - 1];
    let threshold =
        nonzero[((nonzero.len() - 1) as f32 * 0.36).round() as usize].max(maximum * 0.08);
    let outer_level = threshold.max(maximum * 0.18);
    for i in 0..8 {
        let fraction = i as f32 / 7.0;
        let level = outer_level + (maximum * 0.88 - outer_level) * fraction.powf(0.78);
        for y in 0..(h - 1) {
            for x in 0..(w - 1) {
                let bl = density[y * w + x];
                let br = density[y * w + x + 1];
                let tr = density[(y + 1) * w + x + 1];
                let tl = density[(y + 1) * w + x];
                let mut pts = [(0.0f32, 0.0f32); 4];
                let mut n = 0usize;
                let mut cross = |x0: f32, y0: f32, v0: f32, x1: f32, y1: f32, v1: f32| {
                    if (v0 < level && v1 >= level) || (v0 >= level && v1 < level) {
                        let d = v1 - v0;
                        if d.abs() > f32::MIN_POSITIVE && n < 4 {
                            let t = ((level - v0) / d).clamp(0.0, 1.0);
                            pts[n] = (x0 + (x1 - x0) * t, y0 + (y1 - y0) * t);
                            n += 1;
                        }
                    }
                };
                let fx = x as f32;
                let fy = y as f32;
                cross(fx, fy, bl, fx + 1.0, fy, br);
                cross(fx + 1.0, fy, br, fx + 1.0, fy + 1.0, tr);
                cross(fx + 1.0, fy + 1.0, tr, fx, fy + 1.0, tl);
                cross(fx, fy + 1.0, tl, fx, fy, bl);
                if n >= 2 {
                    draw_line_flipped(image, pts[0], pts[1]);
                    if n >= 4 {
                        draw_line_flipped(image, pts[2], pts[3]);
                    }
                }
            }
        }
    }
}

fn draw_line_flipped(image: &mut RenderedPlot2D, a: (f32, f32), b: (f32, f32)) {
    let (w, h) = (image.width, image.height);
    let x0 = a.0.round().clamp(0.0, (w - 1) as f32) as usize;
    let y0 = (h - 1).saturating_sub(a.1.round().clamp(0.0, (h - 1) as f32) as usize);
    let x1 = b.0.round().clamp(0.0, (w - 1) as f32) as usize;
    let y1 = (h - 1).saturating_sub(b.1.round().clamp(0.0, (h - 1) as f32) as usize);
    image.line((x0, y0), (x1, y1), [18, 22, 28], 0);
}
