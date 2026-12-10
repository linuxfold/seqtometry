//! Unsmoothed pseudocolor uses a graph-resolution raster independent of the viewport.
use super::RenderedPlot2D;
use std::collections::BTreeMap;

pub(super) fn render(x: &[f32], y: &[f32], xr: (f32, f32), yr: (f32, f32)) -> RenderedPlot2D {
    let side = 256;
    let mut counts = vec![0u32; side * side];
    let dx = (xr.1 - xr.0).max(f32::MIN_POSITIVE);
    let dy = (yr.1 - yr.0).max(f32::MIN_POSITIVE);
    for (&x, &y) in x.iter().zip(y) {
        if !(x >= xr.0 && x <= xr.1 && y >= yr.0 && y <= yr.1) {
            continue;
        }
        let col = (((x - xr.0) / dx * side as f32).round() as usize).min(side - 1);
        let row = (((y - yr.0) / dy * side as f32).round() as usize).min(side - 1);
        counts[(side - 1 - row) * side + col] += 1;
    }

    // Color by the fraction of plotted events in less densely populated bins.
    // Bins with the same count share a color regardless of their surroundings.
    let mut levels = BTreeMap::new();
    let mut total = 0u64;
    for &count in &counts {
        if count > 0 {
            *levels.entry(count).or_insert(0u64) += u64::from(count);
            total += u64::from(count);
        }
    }
    let mut below = 0u64;
    let colors: BTreeMap<_, _> = levels
        .into_iter()
        .map(|(count, events)| {
            let color = rainbow(below as f64 / total as f64);
            below += events;
            (count, color)
        })
        .collect();
    let rgba = counts
        .into_iter()
        .flat_map(|n| colors.get(&n).copied().unwrap_or([255; 4]))
        .collect();
    RenderedPlot2D {
        width: side,
        height: side,
        rgba,
        y_range: yr,
    }
}

fn rainbow(fraction: f64) -> [u8; 4] {
    let phase = 4. * fraction;
    let up = (255. * phase.fract()).round() as u8;
    match phase as u8 {
        0 => [0, up, 255, 255],
        1 => [0, 255, 255 - up, 255],
        2 => [up, 255, 0, 255],
        3 => [255, 255 - up, 0, 255],
        _ => [255, 0, 0, 255],
    }
}
