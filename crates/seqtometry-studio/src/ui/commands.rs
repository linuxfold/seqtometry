use super::*;

impl Studio {
    pub(super) fn header(&mut self, ctx: &egui::Context) {
        let has_sample = self.project.is_some();
        let selected = self.project.as_ref().and_then(|p| p.selected);
        let shortcuts = self.gate_action.is_none()
            && self.pending.is_none()
            && !self.draft_open
            && self.gate_region.is_none()
            && self.counts_folder.is_none()
            && !self.show_qc
            && !self.show_agent_access;
        if shortcuts {
            let pressed = |modifiers, key| ctx.input_mut(|i| i.consume_key(modifiers, key));
            if pressed(
                egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                egui::Key::S,
            ) && has_sample
            {
                self.save_from_menu(true);
            } else if pressed(egui::Modifiers::COMMAND, egui::Key::S) && has_sample {
                self.save_from_menu(false);
            } else if pressed(egui::Modifiers::COMMAND, egui::Key::O) {
                self.open_dialog(ctx, false);
            }
        }

        egui::TopBottomPanel::top("workspace-menus")
            .frame(
                egui::Frame::new()
                    .fill(theme::HEADER)
                    .inner_margin(egui::Margin::symmetric(10, 4)),
            )
            .show(ctx, |ui| {
                egui::menu::bar(ui, |ui| {
                    ui.spacing_mut().button_padding = egui::vec2(6., 3.);
                    theme::app_mark(ui);
                    ui.label(
                        RichText::new("Seqtometry Studio")
                            .strong()
                            .size(15.)
                            .color(theme::INK),
                    );
                    ui.separator();
                    ui.menu_button("File", |ui| {
                        if ui.button("Open samples…").clicked() {
                            ui.close_menu();
                            self.open_dialog(ctx, false);
                        }
                        if ui.button("Open 10x folder…").clicked() {
                            ui.close_menu();
                            self.open_dialog(ctx, true);
                        }
                        ui.separator();
                        ui.add_enabled_ui(has_sample, |ui| {
                            if ui.button("Save sample").clicked() {
                                ui.close_menu();
                                self.save_from_menu(false);
                            }
                            if ui.button("Save sample as…").clicked() {
                                ui.close_menu();
                                self.save_from_menu(true);
                            }
                            if ui
                                .add_enabled(
                                    self.unsaved_count() > 0,
                                    egui::Button::new("Save all changed samples"),
                                )
                                .clicked()
                            {
                                ui.close_menu();
                                if let Err(e) = self.save_all_samples() {
                                    self.notice = e.to_string();
                                }
                            }
                            if ui.button("Close sample").clicked() {
                                ui.close_menu();
                                self.request(Request::CloseSample, ctx);
                            }
                        });
                        ui.separator();
                        if ui.button("Quit").clicked() {
                            ui.close_menu();
                            self.request(Request::Close, ctx);
                        }
                    });
                    ui.menu_button("Population", |ui| {
                        if ui
                            .add_enabled(selected.is_some(), egui::Button::new("Select parent"))
                            .clicked()
                        {
                            ui.close_menu();
                            let parent = selected
                                .and_then(|id| self.project.as_ref().unwrap().gates[id].parent);
                            self.select(parent, ctx);
                        }
                        if ui
                            .add_enabled(
                                selected.is_some(),
                                egui::Button::new("Rename population…"),
                            )
                            .clicked()
                        {
                            ui.close_menu();
                            self.edit_selected_gate(false);
                        }
                        if ui
                            .add_enabled(
                                selected.is_some(),
                                egui::Button::new("Delete population…"),
                            )
                            .clicked()
                        {
                            ui.close_menu();
                            self.edit_selected_gate(true);
                        }
                        if ui
                            .add_enabled(selected.is_some(), egui::Button::new("Derive signature…"))
                            .clicked()
                        {
                            ui.close_menu();
                            if let Err(e) = self.derive() {
                                self.notice = e.to_string();
                            }
                        }
                        if ui
                            .add_enabled(has_sample, egui::Button::new("Export cells…"))
                            .clicked()
                        {
                            ui.close_menu();
                            if let Err(e) = self.export() {
                                self.notice = e.to_string();
                            }
                        }
                    });
                    ui.menu_button("View", |ui| {
                        ui.checkbox(&mut self.show_tree, "Sample tree");
                        ui.checkbox(&mut self.show_signatures, "Signature library");
                        ui.separator();
                        let qc = self
                            .project
                            .as_ref()
                            .is_some_and(|p| p.preparation.is_some());
                        if ui
                            .add_enabled(qc, egui::Button::new("QC report…"))
                            .clicked()
                        {
                            self.show_qc = true;
                            ui.close_menu();
                        }
                        if ui
                            .add_enabled(
                                has_sample && self.displayed_plot_bounds().is_some(),
                                egui::Button::new("Export plot…"),
                            )
                            .clicked()
                        {
                            ui.close_menu();
                            if let Some(path) = rfd::FileDialog::new()
                                .set_file_name("signature-plot.png")
                                .add_filter("PNG", &["png"])
                                .save_file()
                            {
                                if extension(&path) == "png" {
                                    self.screenshot = Some((path, self.displayed_plot_bounds()));
                                    ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(
                                        Default::default(),
                                    ));
                                } else {
                                    self.notice = "Choose a .png output".into();
                                }
                            }
                        }
                    });
                    ui.menu_button("Help", |ui| {
                        if ui.button("Agent access…").clicked() {
                            self.show_agent_access = true;
                            ui.close_menu();
                        }
                        if ui.button("Open example cells").clicked() {
                            ui.close_menu();
                            self.request(Request::Demo, ctx);
                        }
                    });
                });
            });
    }

    fn save_from_menu(&mut self, save_as: bool) {
        if let Err(e) = self.save(save_as) {
            self.notice = e.to_string();
        }
    }
}
