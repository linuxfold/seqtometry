use super::*;

fn score_columns() -> (Vec<f32>, Vec<f32>) {
    let mut x = Vec::new();
    let mut y = Vec::new();
    for row in 0..851usize {
        let cluster = (row % 3) as f32;
        x.push(0.07 + 0.28 * cluster + ((17 * row) % 113) as f32 / 650.);
        y.push(0.08 + 0.33 * cluster + ((11 * row) % 59) as f32 / 505.);
    }
    x.extend_from_slice(&[1., 0., -0.3, f32::NAN, 0.1]);
    y.extend_from_slice(&[1., 0., 0.4, 0.5, f32::INFINITY]);
    (x, y)
}
fn checksum(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf29ce484222325, |h, &b| {
        (h ^ b as u64).wrapping_mul(0x100000001b3)
    })
}

#[test]
fn all_score_plots_preserve_their_reference_pixels_and_axis_ranges() {
    let (x, y) = score_columns();
    let range = (-0.075, 1.075);
    let expected = [
        (Plot2DMode::Density, 80, range, 2605886551921353471),
        (Plot2DMode::Contour, 80, range, 5504579012476115181),
        (Plot2DMode::Dot, 80, range, 10837615130965820229),
        (Plot2DMode::Pseudocolor, 256, range, 7243200515386861383),
        (Plot2DMode::Histogram, 80, (0., 10.), 10438669909013913181),
    ];
    for (mode, side, y_range, hash) in expected {
        let image = render_plot_2d_full(mode, &x, &y, range, range, 80);
        assert_eq!(
            (image.width, image.height, image.y_range),
            (side, side, y_range)
        );
        assert_eq!(checksum(&image.rgba), hash, "{mode:?} pixels changed");
    }
}
