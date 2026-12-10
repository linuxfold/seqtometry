use crate::{
    library::{Signature, Suggestion},
    plot::Plot,
};
use eframe::egui;

#[derive(Default)]
pub(super) struct AxisPicker {
    query: String,
    focus_search: bool,
    previous_y: Option<usize>,
}

const LABELS: [&str; 3] = ["X", "Y", "Z"];

fn matches(set: &Signature, query: &str) -> bool {
    query.is_empty() || {
        let name = set.name.to_lowercase();
        let source = set.source.to_lowercase();
        query.split_whitespace().all(|word| {
            name.contains(word)
                || source.contains(word)
                || set.genes.iter().any(|g| g.eq_ignore_ascii_case(word))
        })
    }
}

impl AxisPicker {
    pub(super) fn choose(
        &mut self,
        axes: &mut [usize; 2],
        plot: &mut Plot,
        axis: usize,
        signature: Option<usize>,
    ) {
        let [x, y] = *axes;
        if x != y {
            self.previous_y = Some(y);
        }
        *axes = match (axis, signature) {
            (0, Some(new_x)) if plot.mode.is_one_dimensional() => [new_x, new_x],
            (0, Some(new_x)) => [new_x, y],
            (1, Some(new_y)) => [x, new_y],
            (1, None) => [x, x],
            _ => return,
        };
        plot.suggested_dimensions(*axes);
    }

    // Histogram projects store [x, x], so their count axis survives a save or population switch.
    pub(super) fn sync_mode(
        &mut self,
        axes: &mut [usize; 2],
        plot: &mut Plot,
        ranked: &[Suggestion],
        sets: &[Signature],
    ) {
        let [x, y] = *axes;
        if plot.mode.is_one_dimensional() {
            if x != y {
                self.previous_y = Some(y);
            }
            *axes = [x, x];
        } else if x == y {
            let other = self
                .previous_y
                .filter(|&i| i < sets.len() && i != x)
                .or_else(|| ranked.iter().map(|s| s.id).find(|&i| i != x))
                .or_else(|| (0..sets.len()).find(|&i| i != x));
            if let Some(y) = other {
                axes[1] = y;
            } else {
                plot.suggested_dimensions(*axes);
            }
        }
    }

    fn header_button(ui: &mut egui::Ui, axis: usize, current: &str, width: f32) -> egui::Response {
        let label = LABELS[axis];
        let caption = match current.rsplit_once(" · ") {
            Some((family, target)) if family.contains(" · ") => format!("{target} · {family}"),
            _ => current.to_owned(),
        };
        ui.strong(label);
        let response = ui
            .scope(|ui| {
                ui.spacing_mut().button_padding.x = 15.;
                ui.add_sized([width.max(46.), 25.], egui::Button::new(caption).truncate())
            })
            .inner
            .on_hover_text(format!("Choose {label} axis · {current}"));
        let tip = response.rect.right_center() - egui::vec2(9., 0.);
        ui.painter().add(egui::Shape::line(
            vec![
                tip - egui::vec2(3., 1.5),
                tip + egui::vec2(0., 1.5),
                tip + egui::vec2(3., -1.5),
            ],
            egui::Stroke::new(1.2_f32, ui.visuals().text_color()),
        ));
        response
    }

    fn menu(
        &mut self,
        ui: &egui::Ui,
        response: &egui::Response,
        axis: usize,
        current: Option<usize>,
        allow_counts: bool,
        on_graph: bool,
        sets: &[Signature],
        ranked: &[Suggestion],
    ) -> Option<Option<usize>> {
        let label = LABELS[axis];
        let id = response.id.with("axis-menu");
        if response.clicked() {
            self.query.clear();
            self.focus_search = true;
            ui.memory_mut(|m| m.toggle_popup(id));
        }
        if !ui.memory(|m| m.is_popup_open(id)) {
            return None;
        }

        // Position the graph menu alongside its caption; the toolbar has separate anchors.
        let mut anchor = response.clone();
        let mut direction = egui::AboveOrBelow::Below;
        if on_graph && axis == 1 {
            let corner = response.rect.right_top() + egui::vec2(5., 0.);
            anchor.rect = egui::Rect::from_min_size(corner, egui::Vec2::ZERO);
        } else if on_graph && ui.ctx().screen_rect().bottom() - response.rect.bottom() < 310. {
            direction = egui::AboveOrBelow::Above;
        }
        let mut selection = None;
        egui::popup_above_or_below_widget(
            ui,
            id,
            &anchor,
            direction,
            egui::PopupCloseBehavior::CloseOnClickOutside,
            |ui| {
                let width = (ui.ctx().screen_rect().width() - 32.).clamp(140., 378.);
                ui.set_width(width);
                let search = ui.add(
                    egui::TextEdit::singleline(&mut self.query)
                        .hint_text(format!("Find {label} signature or gene"))
                        .desired_width(f32::INFINITY),
                );
                if self.focus_search {
                    search.request_focus();
                    self.focus_search = false;
                }
                if allow_counts
                    && ui
                        .selectable_label(current.is_none(), "Cell count (histogram)")
                        .clicked()
                {
                    selection = Some(None);
                }
                let query = self.query.trim().to_lowercase();
                let mut ranked_ids = vec![false; sets.len()];
                let mut options = Vec::with_capacity(sets.len());
                for suggestion in ranked {
                    ranked_ids[suggestion.id] = true;
                    if matches(&sets[suggestion.id], &query) {
                        options.push(suggestion.id);
                    }
                }
                options.extend(
                    (0..sets.len()).filter(|&i| !ranked_ids[i] && matches(&sets[i], &query)),
                );
                if options.is_empty() {
                    ui.weak("No matching signatures");
                } else {
                    if !query.is_empty()
                        && search.lost_focus()
                        && ui.input(|i| i.key_pressed(egui::Key::Enter))
                    {
                        selection = Some(Some(options[0]));
                    }
                    let row = ui.spacing().interact_size.y;
                    egui::ScrollArea::vertical()
                        .id_salt(id)
                        .max_height(236.)
                        .show_rows(ui, row, options.len(), |ui, visible| {
                            ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Truncate);
                            for &i in &options[visible] {
                                let set = &sets[i];
                                if ui
                                    .add_sized(
                                        [width, row],
                                        egui::SelectableLabel::new(current == Some(i), &set.name),
                                    )
                                    .on_hover_text(&set.name)
                                    .clicked()
                                {
                                    selection = Some(Some(i));
                                }
                            }
                        });
                }
            },
        );
        if selection.is_some() {
            ui.memory_mut(|m| m.close_popup());
        }
        selection
    }

    pub(super) fn graph_menus(
        &mut self,
        ui: &egui::Ui,
        axes: &mut [usize; 2],
        plot: &mut Plot,
        sets: &[Signature],
        ranked: &[Suggestion],
    ) -> bool {
        let Some(controls) = plot.axis_controls.take() else {
            return false;
        };
        for (axis, response) in controls.iter().enumerate() {
            let count = axis == 1 && plot.mode.is_one_dimensional();
            if let Some(choice) = self.menu(
                ui,
                response,
                axis,
                (!count).then_some(axes[axis]),
                axis == 1,
                true,
                sets,
                ranked,
            ) {
                self.choose(axes, plot, axis, choice);
                return true;
            }
        }
        false
    }

    pub(super) fn show(
        &mut self,
        ui: &mut egui::Ui,
        axes: &mut [usize; 2],
        plot: &mut Plot,
        sets: &[Signature],
        ranked: &[Suggestion],
    ) -> bool {
        let mut changed = false;
        let stacked = ui.available_width() < 330.;
        let group_width = if stacked {
            ui.available_width()
        } else {
            (ui.available_width() - 70.) / 2.
        };
        ui.horizontal_wrapped(|ui| {
            for axis in 0..2 {
                if axis == 1 && stacked {
                    ui.end_row();
                }
                let count = axis == 1 && plot.mode.is_one_dimensional();
                let current = (!count).then_some(axes[axis]);
                let name = current.map_or("Cell count", |id| sets[id].name.as_str());
                let response = Self::header_button(ui, axis, name, group_width - 22.);
                if let Some(choice) =
                    self.menu(ui, &response, axis, current, axis == 1, false, sets, ranked)
                {
                    self.choose(axes, plot, axis, choice);
                    changed = true;
                }
            }
            if ui
                .add_enabled(!plot.mode.is_one_dimensional(), egui::Button::new("Swap"))
                .on_hover_text("Swap X and Y axes")
                .clicked()
            {
                axes.swap(0, 1);
                plot.reset();
                changed = true;
            }
        });
        changed
    }

    pub(super) fn show_3d(
        &mut self,
        ui: &mut egui::Ui,
        axes: &mut [usize; 3],
        sets: &[Signature],
        ranked: &[Suggestion],
    ) -> bool {
        let width = ui.available_width();
        let per_row = if width < 450. { 2. } else { 3. };
        let button_width = (width - 12.) / per_row - 28.;
        let mut changed = false;
        ui.horizontal_wrapped(|ui| {
            for (axis, selected) in axes.iter_mut().enumerate() {
                let response = Self::header_button(ui, axis, &sets[*selected].name, button_width);
                if let Some(Some(choice)) = self.menu(
                    ui,
                    &response,
                    axis,
                    Some(*selected),
                    false,
                    false,
                    sets,
                    ranked,
                ) {
                    changed |= *selected != choice;
                    *selected = choice;
                }
            }
        });
        changed
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqtometry_graphics::histogram::Plot2DMode;

    #[test]
    fn plot_picker_finds_custom_genes_and_switches_from_counts_to_a_y_signature() {
        use egui::{Event, Key, Modifiers, PointerButton};
        let ctx = egui::Context::default();
        let sets = vec![
            Signature {
                name: "Lymphocytes".into(),
                genes: vec!["CD3D".into()],
                source: "Study".into(),
            },
            Signature {
                name: "Custom regulator".into(),
                genes: vec!["FOXP3".into()],
                source: "Custom".into(),
            },
        ];
        let mut axes = [0, 0];
        let mut plot = Plot::default();
        plot.suggested_dimensions(axes);
        let mut picker = AxisPicker::default();
        let mut frame = |events| {
            ctx.run(
                egui::RawInput {
                    screen_rect: Some(egui::Rect::from_min_size(
                        egui::Pos2::ZERO,
                        egui::vec2(650., 460.),
                    )),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        picker.show(ui, &mut axes, &mut plot, &sets, &[]);
                    });
                },
            )
        };
        let rendered = frame(vec![]);
        let caption = rendered
            .shapes
            .iter()
            .find_map(|s| match &s.shape {
                egui::Shape::Text(t) if t.galley.text().contains("Cell count") => {
                    Some(t.visual_bounding_rect().center())
                }
                _ => None,
            })
            .expect("Y count picker is visible on the plot");
        for pressed in [true, false] {
            frame(vec![
                Event::PointerMoved(caption),
                Event::PointerButton {
                    pos: caption,
                    button: PointerButton::Primary,
                    pressed,
                    modifiers: Modifiers::NONE,
                },
            ]);
        }
        frame(vec![]);
        assert!(ctx.memory(|m| m.any_popup_open()));
        let filtered = frame(vec![Event::Text("foxp3".into())]);
        assert!(filtered.shapes.iter().any(
            |s| matches!(&s.shape, egui::Shape::Text(t) if t.galley.text() == "Custom regulator")
        ));
        frame(vec![Event::Key {
            key: Key::Enter,
            physical_key: Some(Key::Enter),
            pressed: true,
            repeat: false,
            modifiers: Modifiers::NONE,
        }]);
        assert_eq!(axes, [0, 1]);
        assert!(!plot.mode.is_one_dimensional());
    }

    #[test]
    fn count_axis_survives_x_changes_and_restores_the_previous_y() {
        let sets: Vec<_> = ["first", "second", "third"]
            .into_iter()
            .map(|name| Signature {
                name: name.into(),
                genes: vec!["FOXP3".into()],
                source: "Custom".into(),
            })
            .collect();
        let mut picker = AxisPicker::default();
        let mut axes = [0, 1];
        let mut plot = Plot::default();
        picker.choose(&mut axes, &mut plot, 1, None);
        picker.choose(&mut axes, &mut plot, 0, Some(2));
        assert_eq!(axes, [2, 2]);
        assert!(plot.mode.is_one_dimensional());
        plot.mode = Plot2DMode::Density;
        picker.sync_mode(&mut axes, &mut plot, &[], &sets);
        assert_eq!(axes, [2, 1]);
        assert!(plot.mode == Plot2DMode::Density);
        picker.choose(&mut axes, &mut plot, 1, None);
        picker.choose(&mut axes, &mut plot, 1, Some(0));
        assert_eq!(axes, [2, 0]);
        assert!(!plot.mode.is_one_dimensional());
        assert!(matches(&sets[0], "custom foxp3"));
    }
}
