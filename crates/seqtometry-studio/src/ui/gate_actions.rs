use super::*;

enum Edit {
    Rename(String),
    Delete,
}

pub(super) struct GateAction {
    sample: usize,
    gate: usize,
    edit: Edit,
    error: String,
}

impl Studio {
    pub(super) fn edit_selected_gate(&mut self, delete: bool) {
        let Some(p) = &self.project else { return };
        let Some(gate) = p.selected else { return };
        let edit = if delete {
            Edit::Delete
        } else {
            Edit::Rename(p.gates[gate].name.clone())
        };
        self.gate_action = Some(GateAction {
            sample: self.sample_id,
            gate,
            edit,
            error: String::new(),
        });
    }

    pub(super) fn gate_action_dialog(&mut self, ctx: &egui::Context) {
        let Some(action) = self.gate_action.as_mut() else {
            return;
        };
        let Some(p) = self
            .project
            .as_ref()
            .filter(|p| self.sample_id == action.sample && p.selected == Some(action.gate))
        else {
            self.gate_action = None;
            return;
        };
        let name = &p.gates[action.gate].name;
        let mut apply = false;
        let mut cancel = false;
        egui::Modal::new("edit-saved-gate".into()).show(ctx, |ui| {
            let verb = match &mut action.edit {
                Edit::Rename(draft) => {
                    ui.heading("Rename population");
                    ui.label("Population name");
                    ui.text_edit_singleline(draft);
                    "Rename"
                }
                Edit::Delete => {
                    ui.heading("Delete population?");
                    let descendants = p
                        .gate_branch_size(action.gate)
                        .expect("selected gate exists")
                        - 1;
                    let noun = if descendants == 1 {
                        "descendant"
                    } else {
                        "descendants"
                    };
                    ui.label(format!(
                        "Delete “{name}” and {descendants} {noun} from {}?",
                        self.sample_name
                    ));
                    "Delete"
                }
            };
            if !action.error.is_empty() {
                ui.colored_label(ui.visuals().error_fg_color, &action.error);
            }
            ui.horizontal(|ui| {
                cancel = ui.button("Cancel").clicked();
                apply = ui.button(verb).clicked();
            });
        });
        if cancel {
            self.gate_action = None;
        } else if apply {
            let mut action = self.gate_action.take().unwrap();
            match &action.edit {
                Edit::Rename(draft) => {
                    let p = self.project.as_mut().unwrap();
                    let changed = p.gates[action.gate].name != draft.trim();
                    if let Err(error) = p.rename_gate(action.gate, draft) {
                        action.error = error.to_string();
                        self.gate_action = Some(action);
                    } else {
                        self.dirty |= changed;
                    }
                }
                Edit::Delete => self.prepare_gate_deletion(action.sample, action.gate, ctx),
            }
        }
    }

    fn prepare_gate_deletion(&mut self, sample: usize, gate: usize, ctx: &egui::Context) {
        let p = self.project.as_ref().unwrap();
        let rows = p.rows(p.gates[gate].parent);
        let matrix = p.matrix.clone();
        let sets = p.sets.clone();
        let species = self.species.clone();
        self.work_label = "Restoring the parent population…";
        self.work(ctx, move || {
            let view = View::new(
                Arc::new(Population::new(&matrix, rows)),
                &sets,
                &matrix,
                &species,
            );
            Ok(Loaded::GateDeletion(sample, gate, view))
        });
    }

    pub(super) fn finish_gate_deletion(
        &mut self,
        sample: usize,
        gate: usize,
        parent_view: View,
    ) -> Result<()> {
        let p = self.project.as_mut().context("The sample was closed")?;
        ensure!(
            sample == self.sample_id && p.selected == Some(gate),
            "The selected population changed"
        );
        let parent = p.delete_gate_branch(gate)?;
        self.axes = p
            .axes_for(parent)
            .or(p.axes)
            .expect("deleting the selected gate restores parent axes");
        self.view = Some(parent_view);
        // Cached views and references address the old gate vector by index.
        self.previous = None;
        self.marker_reference = None;
        self.axis_picker = Default::default();
        self.plot.reset();
        self.plot.suggested_dimensions(self.axes);
        self.dirty = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples_tests::{click_dialog, finish_job};
    use super::*;

    #[test]
    fn rename_and_delete_dialogs_keep_sibling_ids_and_views_on_their_own_sample() {
        let ctx = egui::Context::default();
        let mut s = Studio::with_context(&ctx, vec![], None);
        let mut p = Project::new(demo());
        let gate = |name: &str, parent, rows: &[usize]| Gate {
            name: name.into(),
            parent,
            x: 0,
            y: 1,
            region: Region::Box([0., 1., 0., 1.]),
            rows: rows.into(),
        };
        p.gates = vec![
            gate("T cells", None, &[1, 2, 5, 8]),
            gate("T memory", Some(0), &[1, 5]),
            gate("T central memory", Some(1), &[5]),
            gate("T effector", Some(0), &[2, 8]),
        ];
        p.selected = Some(1);
        p.set_axes_for(Some(0), [2, 1]);
        p.set_axes_for(Some(1), [0, 1]);
        let view = View::new(
            Arc::new(Population::new(&p.matrix, p.rows(p.selected))),
            &p.sets,
            &p.matrix,
            "Human",
        );
        s.install_sample(p, view, None);
        let a = s.sample_id;
        s.edit_selected_gate(false);
        let Some(GateAction {
            edit: Edit::Rename(draft),
            ..
        }) = &mut s.gate_action
        else {
            panic!("Rename dialog was not opened")
        };
        *draft = "T effector".into();
        click_dialog(&mut s, &ctx, "Rename");
        assert!(s.gate_action.as_ref().is_some_and(|a| !a.error.is_empty()));
        let Some(GateAction {
            edit: Edit::Rename(draft),
            ..
        }) = &mut s.gate_action
        else {
            unreachable!()
        };
        *draft = "Memory".into();
        click_dialog(&mut s, &ctx, "Rename");
        assert_eq!(s.project.as_ref().unwrap().gates[1].name, "Memory");
        assert!(s.dirty);
        s.edit_selected_gate(true);
        click_dialog(&mut s, &ctx, "Cancel");
        assert_eq!(s.project.as_ref().unwrap().gates.len(), 4);

        s.select(Some(3), &ctx);
        finish_job(&mut s);
        s.select(Some(1), &ctx);
        finish_job(&mut s);
        s.marker_reference = Some(3);
        assert_eq!(s.previous.as_ref().unwrap().0, Some(3));
        s.edit_selected_gate(true);
        click_dialog(&mut s, &ctx, "Delete");
        finish_job(&mut s);
        let p = s.project.as_ref().unwrap();
        assert_eq!(
            p.gates.iter().map(|g| g.name.as_str()).collect::<Vec<_>>(),
            ["T cells", "T effector"]
        );
        assert_eq!(p.selected, Some(0));
        assert_eq!(s.view.as_ref().unwrap().pop.rows, [1, 2, 5, 8]);
        assert_eq!(s.axes, [2, 1]);
        assert!(s.previous.is_none() && s.marker_reference.is_none());

        s.request(Request::Demo, &ctx);
        finish_job(&mut s);
        s.select_sample_population(a, Some(1), &ctx);
        finish_job(&mut s);
        assert_eq!(s.view.as_ref().unwrap().pop.rows, [2, 8]);
        assert!(s.marker_reference.is_none());
    }
}
