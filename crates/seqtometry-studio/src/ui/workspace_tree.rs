use super::{Pick, Project, Studio, theme};
use eframe::egui::{self, Align2, FontId, Rect, Sense, TextStyle};

const ROW_HEIGHT: f32 = 25.;
const PERCENT_WIDTH: f32 = 57.;
const COUNT_WIDTH: f32 = 58.;

// Projects store gates in creation order. Index their immediate children to keep a
// branch together even when its newest gate was created after a different branch.
fn children_by_parent(gates: &[crate::project::Gate]) -> Vec<Vec<usize>> {
    let mut children = vec![Vec::new(); gates.len() + 1];
    for (id, gate) in gates.iter().enumerate() {
        children[gate.parent.map_or(0, |p| p + 1)].push(id);
    }
    children
}

fn percent_of_parent(count: usize, parent_count: usize) -> String {
    if parent_count == 0 {
        "—".into()
    } else {
        format!("{:.1}%", 100. * count as f64 / parent_count as f64)
    }
}

fn branch_id(sample: usize, gate: Pick) -> egui::Id {
    egui::Id::new(("sample tree branch", sample, gate))
}

fn reveal_parents(ctx: &egui::Context, sample: usize, p: &Project, gate: Pick) {
    let mut node = gate;
    while let Some(id) = node {
        node = p.gates[id].parent;
        ctx.data_mut(|data| data.insert_temp(branch_id(sample, node), false));
    }
}

fn draw_sample(
    ui: &mut egui::Ui,
    sample: usize,
    project: &Project,
    name: &str,
    dirty: bool,
    active: bool,
) -> Option<Pick> {
    let children = children_by_parent(&project.gates);
    let len_id = egui::Id::new(("sample tree gate count", sample));
    let previous_count = ui.data_mut(|d| d.get_temp::<usize>(len_id));
    if let Some(previous) = previous_count {
        if project.gates.len() < previous {
            // Deleting a branch reindexes later gates. Discard their old disclosure state.
            ui.data_mut(|d| {
                for id in 0..previous {
                    d.remove::<bool>(branch_id(sample, Some(id)));
                }
            });
        }
        for index in previous..project.gates.len() {
            reveal_parents(ui.ctx(), sample, project, Some(index));
        }
    }
    ui.data_mut(|d| d.insert_temp(len_id, project.gates.len()));
    let mut choice = None;
    let mut stack: Vec<(Pick, usize)> = vec![(None, 0)];
    while let Some((id, depth)) = stack.pop() {
        let child_ids = &children[id.map_or(0, |i| i + 1)];
        let (title, count, parent_count) = if let Some(i) = id {
            let g = &project.gates[i];
            let denominator = g
                .parent
                .map_or(project.matrix.ids.len(), |p| project.gates[p].rows.len());
            (g.name.as_str(), g.rows.len(), denominator)
        } else {
            (name, project.matrix.ids.len(), project.matrix.ids.len())
        };
        let key = branch_id(sample, id);
        let mut closed = ui.data_mut(|d| d.get_temp::<bool>(key)).unwrap_or(false);
        let selected = active && project.selected == id;
        let pct = percent_of_parent(count, parent_count);
        let indent = (depth as f32 * 11.).min(55.);
        let (_, line) = ui.allocate_space(egui::vec2(ui.available_width(), ROW_HEIGHT));
        let row_rect = Rect::from_min_max(line.min + egui::vec2(indent + 18., 0.), line.max);
        let row = ui.interact(row_rect, key.with("row"), Sense::click());
        row.widget_info(|| {
            egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel, true, selected, title)
        });
        let style = ui.style().interact_selectable(&row, selected);
        let text_color = style.text_color();
        if selected || row.hovered() || row.has_focus() {
            ui.painter().rect_filled(line, 3., style.weak_bg_fill);
        }
        if selected {
            let edge = Rect::from_min_size(line.min, egui::vec2(2., line.height()));
            ui.painter().rect_filled(edge, 1., theme::ACCENT);
        }
        if !child_ids.is_empty() {
            let arrow_rect = Rect::from_min_size(
                line.min + egui::vec2(indent, 0.),
                egui::vec2(18., ROW_HEIGHT),
            );
            let arrow = ui.interact(arrow_rect, key.with("toggle"), Sense::click());
            let action = if closed { "Expand" } else { "Collapse" };
            arrow.widget_info(|| {
                egui::WidgetInfo::labeled(
                    egui::WidgetType::Button,
                    true,
                    format!("{action} {title}"),
                )
            });
            if arrow.on_hover_text(format!("{action} {title}")).clicked() {
                closed = !closed;
                ui.data_mut(|d| d.insert_temp(key, closed));
            }
            let c = arrow_rect.center();
            let points = if closed {
                [
                    c + egui::vec2(-2., -4.),
                    c + egui::vec2(2., 0.),
                    c + egui::vec2(-2., 4.),
                ]
            } else {
                [
                    c + egui::vec2(-4., -2.),
                    c + egui::vec2(0., 2.),
                    c + egui::vec2(4., -2.),
                ]
            };
            ui.painter().add(egui::Shape::line(
                points.to_vec(),
                egui::Stroke::new(1.4_f32, text_color),
            ));
        }

        let text = if id.is_none() {
            let label = if dirty {
                format!("{title} *")
            } else {
                title.to_owned()
            };
            egui::RichText::new(label).strong()
        } else {
            egui::RichText::new(title)
        };
        let galley = egui::WidgetText::from(text).into_galley(
            ui,
            Some(egui::TextWrapMode::Truncate),
            (row_rect.width() - COUNT_WIDTH - PERCENT_WIDTH).max(5.),
            TextStyle::Body,
        );
        let center = line.center().y;
        ui.painter().galley(
            egui::pos2(row_rect.left(), center - galley.size().y / 2.),
            galley,
            text_color,
        );
        ui.painter().text(
            egui::pos2(line.right() - PERCENT_WIDTH, center),
            Align2::RIGHT_CENTER,
            count.to_string(),
            FontId::proportional(12.),
            text_color,
        );
        ui.painter().text(
            egui::pos2(line.right() - 3., center),
            Align2::RIGHT_CENTER,
            &pct,
            FontId::proportional(12.),
            text_color,
        );
        let hint = if let Some(gate) = id.map(|i| &project.gates[i])
            && let crate::project::Region::Volume(volume) = &gate.region
        {
            format!(
                "{title} · 3D gate\n{count} of {parent_count} parent cells ({pct})\nX  {}\nY  {}\nZ  {}",
                project.sets[gate.x].name, project.sets[gate.y].name, project.sets[volume.z].name
            )
        } else if id.is_some() {
            format!("{title}\n{count} of {parent_count} parent cells ({pct})")
        } else {
            format!(
                "{title}\n{} · {count} cells · {} features",
                project.matrix.name,
                project.matrix.genes.len()
            )
        };
        if row.on_hover_text(hint).clicked() {
            choice = Some(id);
        }
        if !closed {
            stack.extend(child_ids.iter().rev().map(|&i| (Some(i), depth + 1)));
        }
    }
    choice
}

impl Studio {
    pub(super) fn tree(&mut self, ctx: &egui::Context) {
        let mut select = None;
        let mut add = false;
        let mut derive = false;
        let mut reference = self.marker_reference;
        egui::SidePanel::left("populations")
            .default_width(282.)
            .width_range(215.0..=450.0)
            .show(ctx, |ui| {
                ui.add_space(5.);
                ui.horizontal(|ui| {
                    ui.heading("Workspace");
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        add = ui.small_button("Add sample…").clicked();
                    });
                });
                ui.separator();
                let samples = self.workspace_samples();
                if samples.is_empty() {
                    ui.weak("No samples open");
                    return;
                }
                let active = self.active_sample_id();
                let p = self.project.as_ref().unwrap();
                let selection_key = ui.id().with("selected population");
                let selection = (active, p.selected);
                if ui.data_mut(|d| d.get_temp::<(usize, Pick)>(selection_key)) != Some(selection) {
                    reveal_parents(ctx, active, p, p.selected);
                    ui.data_mut(|d| d.insert_temp(selection_key, selection));
                }
                ui.label(egui::RichText::new(format!("Samples ({})", samples.len())).strong());
                let (_, header) = ui.allocate_space(egui::vec2(ui.available_width(), 21.));
                ui.painter().rect_filled(header, 3., theme::HEADER);
                for (x, label, align) in [
                    (header.left() + 3., "Population", Align2::LEFT_CENTER),
                    (
                        header.right() - PERCENT_WIDTH,
                        "Cells",
                        Align2::RIGHT_CENTER,
                    ),
                    (header.right() - 3., "% parent", Align2::RIGHT_CENTER),
                ] {
                    ui.painter().text(
                        egui::pos2(x, header.center().y),
                        align,
                        label,
                        FontId::proportional(11.5),
                        theme::MUTED,
                    );
                }
                let details_height = if p.selected.is_some() { 118. } else { 0. };
                egui::ScrollArea::vertical()
                    .id_salt("population tree")
                    .auto_shrink([false, false])
                    .max_height((ui.available_height() - details_height).max(45.))
                    .show(ui, |ui| {
                        ui.spacing_mut().item_spacing.y = 1.;
                        for (id, project, name, dirty) in samples {
                            if let Some(gate) =
                                draw_sample(ui, id, project, name, dirty, id == active)
                            {
                                select = Some((id, gate));
                            }
                        }
                    });
                if let Some(target) = p.selected {
                    ui.separator();
                    let siblings = p
                        .gates
                        .iter()
                        .enumerate()
                        .filter(|(i, g)| *i != target && g.parent == p.gates[target].parent);
                    if siblings.clone().next().is_some() {
                        ui.label("Compare with");
                        egui::ComboBox::from_id_salt("reference population")
                            .width(ui.available_width())
                            .truncate()
                            .selected_text(reference.map_or("Rest of parent", |i| &p.gates[i].name))
                            .show_ui(ui, |ui| {
                                ui.selectable_value(&mut reference, None, "Rest of parent");
                                for (i, g) in siblings {
                                    ui.selectable_value(&mut reference, Some(i), &g.name);
                                }
                            });
                    }
                    derive = ui.button("Derive signature…").clicked();
                }
            });
        self.marker_reference = reference;
        if add {
            self.open_dialog(ctx, false);
        }
        if let Some((sample, population)) = select {
            self.select_sample_population(sample, population, ctx);
        }
        if derive && let Err(e) = self.derive() {
            self.notice = e.to_string();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::project::{Gate, Region};

    #[test]
    fn tree_selects_nested_rows_and_collapses_only_the_requested_sample() {
        let mut p = Project::new(super::super::demo());
        let gate = |name: &str, parent| Gate {
            name: name.into(),
            parent,
            x: 0,
            y: 0,
            rows: vec![0],
            region: Region::Interval([0., 1.]),
        };
        p.gates = vec![gate("A", None), gate("B", None), gate("A1", Some(0))];
        let ctx = egui::Context::default();
        let frame = |events| {
            let input = egui::RawInput {
                screen_rect: Some(Rect::from_min_size(
                    egui::Pos2::ZERO,
                    egui::vec2(320., 400.),
                )),
                events,
                ..Default::default()
            };
            let mut clicked = None;
            let _ = ctx.run(input, |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    for sample in [1, 2] {
                        if let Some(id) = draw_sample(ui, sample, &p, "Sample", false, sample == 1)
                        {
                            clicked = Some((sample, id));
                        }
                    }
                });
            });
            clicked
        };
        let rect = |sample, gate, key: &str| {
            ctx.read_response(branch_id(sample, gate).with(key))
                .unwrap()
                .rect
        };
        let click = |at| {
            vec![
                egui::Event::PointerMoved(at),
                egui::Event::PointerButton {
                    pos: at,
                    button: egui::PointerButton::Primary,
                    pressed: true,
                    modifiers: egui::Modifiers::NONE,
                },
                egui::Event::PointerButton {
                    pos: at,
                    button: egui::PointerButton::Primary,
                    pressed: false,
                    modifiers: egui::Modifiers::NONE,
                },
            ]
        };

        frame(vec![]);
        assert!(rect(2, Some(0), "row").bottom() < rect(2, Some(2), "row").top());
        assert!(rect(2, Some(2), "row").bottom() < rect(2, Some(1), "row").top());
        assert_eq!(
            frame(click(rect(2, Some(2), "row").center())),
            Some((2, Some(2)))
        );
        assert_eq!(frame(click(rect(1, Some(0), "toggle").center())), None);
        frame(vec![]);
        assert!(
            ctx.read_response(branch_id(1, Some(2)).with("row"))
                .is_none()
        );
        assert!(
            ctx.read_response(branch_id(2, Some(2)).with("row"))
                .is_some()
        );
        assert_eq!(percent_of_parent(0, 0), "—");
        assert_eq!(percent_of_parent(5, 9), "55.6%");
    }
}
