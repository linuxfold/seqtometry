use eframe::egui::{self, Color32, FontId, Stroke};

pub(super) const INK: Color32 = Color32::from_rgb(31, 52, 64);
pub(super) const MUTED: Color32 = Color32::from_rgb(76, 97, 108);
pub(super) const ACCENT: Color32 = Color32::from_rgb(15, 105, 99);
pub(super) const DIVIDER: Color32 = Color32::from_rgb(199, 211, 214);
pub(super) const HEADER: Color32 = Color32::from_rgb(233, 241, 242);

pub(super) fn apply(ctx: &egui::Context) {
    ctx.set_visuals(egui::Visuals::light());
    let mut style = (*ctx.style()).clone();
    style
        .text_styles
        .insert(egui::TextStyle::Heading, FontId::proportional(20.));
    style.spacing.item_spacing = egui::vec2(8., 6.);
    style.spacing.button_padding = egui::vec2(7., 3.);
    style.spacing.menu_margin = egui::Margin::same(5);
    let v = &mut style.visuals;
    v.panel_fill = Color32::from_rgb(246, 249, 250);
    v.window_fill = Color32::WHITE;
    v.window_stroke = Stroke::new(1.0_f32, DIVIDER);
    v.hyperlink_color = ACCENT;
    v.selection.bg_fill = Color32::from_rgb(195, 230, 221);
    v.selection.stroke = Stroke::new(1.2_f32, Color32::from_rgb(12, 77, 72));

    v.widgets.noninteractive.fg_stroke.color = INK;
    v.widgets.noninteractive.bg_stroke.color = DIVIDER;
    v.widgets.inactive.fg_stroke.color = INK;
    v.widgets.inactive.weak_bg_fill = Color32::from_rgb(251, 252, 252);
    v.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, DIVIDER);
    for state in [
        &mut v.widgets.hovered,
        &mut v.widgets.active,
        &mut v.widgets.open,
    ] {
        state.fg_stroke.color = Color32::from_rgb(14, 66, 65);
        state.weak_bg_fill = Color32::from_rgb(224, 239, 236);
        state.bg_stroke = Stroke::new(1.0_f32, ACCENT);
        state.expansion = 0.;
    }
    ctx.set_style(style);

    // Reuse the application icon at the resolution of a small Retina toolbar image.
    if let Ok(icon) = image::load_from_memory(include_bytes!("../../assets/Studio.png")) {
        let icon = icon.thumbnail(64, 64).into_rgba8();
        let image = egui::ColorImage::from_rgba_unmultiplied(
            [icon.width() as usize, icon.height() as usize],
            icon.as_raw(),
        );
        let texture = ctx.load_texture("studio-menu-icon", image, egui::TextureOptions::LINEAR);
        ctx.data_mut(|d| d.insert_temp(egui::Id::new("studio-menu-icon"), texture));
    }
}

pub(super) fn app_mark(ui: &mut egui::Ui) {
    if let Some(texture) =
        ui.data(|d| d.get_temp::<egui::TextureHandle>(egui::Id::new("studio-menu-icon")))
    {
        ui.image((texture.id(), egui::vec2(27., 27.)));
    }
}
