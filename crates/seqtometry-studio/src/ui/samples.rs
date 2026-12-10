use super::*;
use std::path::Path;

/// Inactive samples keep their current population and scored view. Each sample saves to its own project.
pub(super) struct OpenSample {
    project: Project,
    view: View,
    axes: [usize; 2],
    plot: Plot,
    plot_3d: Plot3D,
    path: Option<PathBuf>,
    name: String,
    dirty: bool,
    species: String,
    chosen: Option<usize>,
    marker_reference: Option<usize>,
}

fn project_name(path: &Path) -> String {
    path.file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned()
}

fn same_path(a: &Path, b: &Path) -> bool {
    a == b
        || a.canonicalize()
            .ok()
            .zip(b.canonicalize().ok())
            .is_some_and(|(a, b)| a == b)
}

impl Studio {
    pub(super) fn workspace_samples(&self) -> Vec<(usize, &Project, &str, bool)> {
        let mut rows: Vec<_> = self
            .parked
            .iter()
            .map(|(&id, sample)| (id, &sample.project, sample.name.as_str(), sample.dirty))
            .collect();
        if let Some(project) = &self.project {
            let index = rows.partition_point(|r| r.0 < self.sample_id);
            rows.insert(
                index,
                (
                    self.sample_id,
                    project,
                    self.sample_name.as_str(),
                    self.dirty,
                ),
            );
        }
        rows
    }

    pub(super) fn active_sample_id(&self) -> usize {
        self.sample_id
    }

    pub(super) fn open_project_id(&self, path: &Path) -> Option<usize> {
        if self.path.as_ref().is_some_and(|p| same_path(p, path)) {
            return Some(self.sample_id);
        }
        self.parked.iter().find_map(|(&id, s)| {
            s.path
                .as_ref()
                .is_some_and(|p| same_path(p, path))
                .then_some(id)
        })
    }

    fn park_active(&mut self) {
        let Some(mut project) = self.project.take() else {
            return;
        };
        project.set_axes_for(project.selected, self.axes);
        self.parked.insert(
            self.sample_id,
            OpenSample {
                project,
                view: self.view.take().expect("loaded sample has a view"),
                axes: self.axes,
                plot: std::mem::take(&mut self.plot),
                plot_3d: std::mem::take(&mut self.plot_3d),
                path: self.path.take(),
                name: std::mem::take(&mut self.sample_name),
                dirty: self.dirty,
                species: std::mem::take(&mut self.species),
                chosen: self.chosen.take(),
                marker_reference: self.marker_reference.take(),
            },
        );
        self.previous = None;
    }

    pub(super) fn activate_sample(&mut self, id: usize) {
        let Some(sample) = self.parked.remove(&id) else {
            return;
        };
        self.park_active();
        self.sample_id = id;
        self.project = Some(sample.project);
        self.view = Some(sample.view);
        self.axes = sample.axes;
        self.plot = sample.plot;
        self.plot_3d = sample.plot_3d;
        self.path = sample.path;
        self.sample_name = sample.name;
        self.dirty = sample.dirty;
        self.species = sample.species;
        self.chosen = sample.chosen;
        self.marker_reference = sample.marker_reference;
        self.reset_sample_controls();
    }

    pub(super) fn select_sample_population(
        &mut self,
        id: usize,
        population: Pick,
        ctx: &egui::Context,
    ) {
        if self.project.is_none() || (id != self.sample_id && !self.parked.contains_key(&id)) {
            return;
        }
        self.activate_sample(id);
        self.select(population, ctx);
    }

    fn reset_sample_controls(&mut self) {
        self.bounds_3d = None;
        self.transition = Default::default();
        self.plot_3d.cancel_draft();
        self.previous = None;
        self.gate_region = None;
        self.gate_action = None;
        self.draft_open = false;
        self.show_qc = false;
        self.axis_picker = Default::default();
        self.query.clear();
        self.plot.reset();
    }

    pub(super) fn install_sample(&mut self, p: Project, v: View, source: Option<PathBuf>) {
        self.park_active();
        self.sample_id = self.next_sample_id;
        self.next_sample_id += 1;
        self.species = library::species_from_symbols(&p.matrix).into();
        self.axes = p.axes_for(p.selected).or(p.axes).unwrap_or_else(|| {
            library::suggested_axes(&p.sets, &v.rankings[&self.species], &v.pop, &self.species)
                .unwrap_or([0, 0])
        });
        self.plot = Plot::default();
        self.plot_3d = Plot3D::default();
        self.plot.suggested_dimensions(self.axes);
        self.path = source.filter(|p| extension(p) == "seqstudio");
        self.sample_name = self
            .path
            .as_ref()
            .map(|p| project_name(p))
            .unwrap_or_else(|| p.matrix.name.clone());
        self.dirty = p.preparation.is_some() && self.path.is_none();
        self.project = Some(p);
        self.view = Some(v);
        self.chosen = None;
        self.marker_reference = None;
        self.reset_sample_controls();
    }

    pub(super) fn close_sample(&mut self) {
        self.project = None;
        self.view = None;
        self.path = None;
        self.dirty = false;
        self.chosen = None;
        self.marker_reference = None;
        self.sample_name.clear();
        self.reset_sample_controls();
        if let Some((&id, _)) = self.parked.last_key_value() {
            self.activate_sample(id);
        }
    }

    pub(super) fn unsaved_count(&self) -> usize {
        usize::from(self.dirty) + self.parked.values().filter(|s| s.dirty).count()
    }

    pub(super) fn save_all_samples(&mut self) -> Result<bool> {
        let initial = self.sample_id;
        let mut ids: Vec<_> = self
            .parked
            .iter()
            .filter(|(_, s)| s.dirty)
            .map(|(&id, _)| id)
            .collect();
        if self.dirty {
            ids.insert(0, self.sample_id);
        }
        for id in ids {
            self.activate_sample(id);
            if !self.save(false)? {
                return Ok(false);
            }
        }
        self.activate_sample(initial);
        Ok(true)
    }

    pub(super) fn save(&mut self, save_as: bool) -> Result<bool> {
        if self.project.is_none() {
            return Ok(false);
        }
        let path = if save_as { None } else { self.path.clone() }.or_else(|| {
            rfd::FileDialog::new()
                .set_file_name(format!("{}.seqstudio", self.sample_name))
                .add_filter("Studio project", &["seqstudio"])
                .save_file()
        });
        let Some(path) = path else { return Ok(false) };
        ensure!(
            self.open_project_id(&path)
                .is_none_or(|id| id == self.sample_id),
            "Another open sample uses this project file. Choose a different name."
        );
        let p = self.project.as_mut().unwrap();
        p.set_axes_for(p.selected, self.axes);
        p.save(&path)?;
        self.notice = format!("Saved {}", path.display());
        self.sample_name = project_name(&path);
        self.path = Some(path);
        self.dirty = false;
        Ok(true)
    }

    pub(super) fn enqueue_inputs(
        &mut self,
        paths: impl IntoIterator<Item = PathBuf>,
        ctx: &egui::Context,
    ) {
        self.open_queue
            .extend(paths.into_iter().map(WorkspaceInput::Import));
        ctx.request_repaint();
    }

    pub(super) fn next_input(&mut self, ctx: &egui::Context) {
        if self.job.is_none()
            && self.counts_folder.is_none()
            && self.pending.is_none()
            && !self.draft_open
            && self.gate_region.is_none()
            && self.gate_action.is_none()
            && let Some(input) = self.open_queue.pop_front()
        {
            match input {
                WorkspaceInput::Import(path) => self.open_input(path, ctx),
                WorkspaceInput::Open(path) => self.request(Request::Open(path), ctx),
            }
            ctx.request_repaint();
        }
    }
}
