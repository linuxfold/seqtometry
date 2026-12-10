mod axes;
mod commands;
mod gate_actions;
mod samples;
#[cfg(test)]
mod samples_tests;
mod theme;
mod workspace_tree;

use crate::{
    input::{Matrix, extension},
    library::{self, Signature, Suggestion},
    plot::Plot,
    plot3d::{Cloud, FlatTransition, Plot3D},
    preprocess::Options,
    project::{Gate, Project, Region, SignatureView3D, export_set},
    score::{MarkerEvidence, Population},
    transition::{Flatland, Morph},
    workflow::{self, PbmcWorkflow},
};
use anyhow::{Context, Result, ensure};
use eframe::egui::{self, Color32, RichText};
use std::{
    collections::{BTreeMap, HashMap, VecDeque},
    path::PathBuf,
    sync::{Arc, mpsc},
    time::Duration,
};

type Pick = Option<usize>;
struct View {
    pop: Arc<Population>,
    rankings: HashMap<String, Vec<Suggestion>>,
    pending_rankings: HashMap<String, mpsc::Receiver<Vec<Suggestion>>>,
    scores: HashMap<usize, Vec<f64>>,
    cloud: Option<([usize; 3], Cloud)>,
    pending: Option<mpsc::Receiver<Vec<(usize, Vec<f64>)>>>,
}
impl View {
    fn new(pop: Arc<Population>, sets: &[Signature], matrix: &Matrix, species: &str) -> Self {
        let ranked = library::suggest_for_species(sets, &pop, matrix, species);
        Self {
            rankings: HashMap::from([(species.to_owned(), ranked)]),
            pending_rankings: HashMap::new(),
            pop,
            scores: HashMap::new(),
            cloud: None,
            pending: None,
        }
    }
    fn request_ranking(
        &mut self,
        sets: &[Signature],
        matrix: &Arc<Matrix>,
        species: &str,
        ctx: &egui::Context,
    ) {
        if self.rankings.contains_key(species) {
            return;
        }
        if let Some(rx) = self.pending_rankings.get(species) {
            match rx.try_recv() {
                Ok(ranked) => {
                    self.rankings.insert(species.to_owned(), ranked);
                    self.pending_rankings.remove(species);
                    return;
                }
                Err(mpsc::TryRecvError::Empty) => return,
                Err(mpsc::TryRecvError::Disconnected) => {
                    self.pending_rankings.remove(species);
                }
            }
        }
        let (tx, rx) = mpsc::channel();
        self.pending_rankings.insert(species.to_owned(), rx);
        let pop = self.pop.clone();
        let matrix = matrix.clone();
        let sets = sets.to_vec();
        let species = species.to_owned();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(library::suggest_for_species(&sets, &pop, &matrix, &species));
            ctx.request_repaint();
        });
    }
    fn prepare_cloud(&mut self, axes: [usize; 3]) {
        if self
            .cloud
            .as_ref()
            .is_none_or(|(cached, _)| *cached != axes)
        {
            self.cloud = Some((axes, Cloud::new(axes.map(|i| self.scores[&i].as_slice()))));
        }
    }
    fn ready<const N: usize>(&self, axes: [usize; N]) -> bool {
        axes.iter().all(|i| self.scores.contains_key(i))
    }
    fn prepare<const N: usize>(
        &mut self,
        axes: [usize; N],
        sets: &[Signature],
        ctx: &egui::Context,
    ) -> bool {
        if let Some(rx) = &self.pending {
            match rx.try_recv() {
                Ok(columns) => {
                    self.scores.extend(columns);
                    self.pending = None;
                }
                Err(mpsc::TryRecvError::Empty) => return self.ready(axes),
                Err(_) => {
                    self.pending = None;
                }
            }
        }
        if self.ready(axes) {
            return true;
        }
        let mut missing: Vec<_> = axes
            .into_iter()
            .filter(|id| !self.scores.contains_key(id))
            .collect();
        missing.sort_unstable();
        missing.dedup();
        let genes: Vec<_> = missing.iter().map(|&id| sets[id].genes.clone()).collect();
        let ctx = ctx.clone();
        let population = self.pop.clone();
        let (tx, rx) = mpsc::channel();
        self.pending = Some(rx);
        std::thread::spawn(move || {
            let refs: Vec<_> = genes.iter().map(Vec::as_slice).collect();
            let columns = population.scores_many(&refs, true);
            let _ = tx.send(missing.into_iter().zip(columns).collect());
            ctx.request_repaint();
        });
        false
    }
}
enum Loaded {
    Open(Project, View, Option<PathBuf>),
    Population(Pick, View),
    GateDeletion(usize, usize, View),
}
enum WorkspaceInput {
    Open(PathBuf),
    Import(PathBuf),
}
enum Request {
    Open(PathBuf),
    Prepare(PathBuf, Options, bool),
    Demo,
    CloseSample,
    Close,
}
pub struct Studio {
    capture: Option<PathBuf>,
    screenshot: Option<(PathBuf, Option<egui::Rect>)>,
    project: Option<Project>,
    parked: BTreeMap<usize, samples::OpenSample>,
    sample_id: usize,
    next_sample_id: usize,
    sample_name: String,
    open_queue: VecDeque<WorkspaceInput>,
    show_tree: bool,
    show_signatures: bool,
    view: Option<View>,
    previous: Option<(Pick, View)>,
    job: Option<mpsc::Receiver<Result<Loaded>>>,
    axes: [usize; 2],
    plot: Plot,
    plot_3d: Plot3D,
    transition: Flatland,
    bounds_3d: Option<egui::Rect>,
    axis_picker: axes::AxisPicker,
    path: Option<PathBuf>,
    dirty: bool,
    notice: String,
    query: String,
    species: String,
    chosen: Option<usize>,
    draft_name: String,
    draft_genes: String,
    draft_source: String,
    marker_reference: Option<usize>,
    draft_markers: Vec<MarkerEvidence>,
    draft_open: bool,
    gate_name: String,
    gate_region: Option<Region>,
    gate_axes: [usize; 2],
    gate_action: Option<gate_actions::GateAction>,
    pending: Option<Request>,
    closing: bool,
    counts_folder: Option<PathBuf>,
    prepare_options: Options,
    run_vignette: bool,
    show_qc: bool,
    show_agent_access: bool,
    work_label: &'static str,
}
impl Studio {
    pub fn new(
        cc: &eframe::CreationContext<'_>,
        paths: Vec<PathBuf>,
        capture: Option<PathBuf>,
    ) -> Self {
        Self::with_context(&cc.egui_ctx, paths, capture)
    }
    fn with_context(ctx: &egui::Context, paths: Vec<PathBuf>, capture: Option<PathBuf>) -> Self {
        theme::apply(ctx);
        let mut s = Self {
            capture,
            screenshot: None,
            project: None,
            parked: BTreeMap::new(),
            sample_id: 0,
            next_sample_id: 0,
            sample_name: String::new(),
            open_queue: VecDeque::new(),
            show_tree: true,
            show_signatures: true,
            view: None,
            previous: None,
            job: None,
            axes: [0, 1],
            plot: Default::default(),
            plot_3d: Default::default(),
            transition: Default::default(),
            bounds_3d: None,
            axis_picker: Default::default(),
            path: None,
            dirty: false,
            notice: String::new(),
            query: String::new(),
            species: "All".into(),
            chosen: None,
            draft_name: String::new(),
            draft_genes: String::new(),
            draft_source: String::new(),
            marker_reference: None,
            draft_markers: Vec::new(),
            draft_open: false,
            gate_name: String::new(),
            gate_region: None,
            gate_axes: [0, 0],
            gate_action: None,
            pending: None,
            closing: false,
            counts_folder: None,
            prepare_options: Options::default(),
            run_vignette: false,
            show_qc: false,
            show_agent_access: false,
            work_label: "Preparing population scores…",
        };
        // Command-line matrices open directly, including preprocessed 10x folders.
        s.open_queue
            .extend(paths.into_iter().map(WorkspaceInput::Open));
        s.next_input(ctx);
        s
    }
    fn work(&mut self, ctx: &egui::Context, f: impl FnOnce() -> Result<Loaded> + Send + 'static) {
        let (tx, rx) = mpsc::channel();
        let ctx = ctx.clone();
        self.job = Some(rx);
        std::thread::spawn(move || {
            let _ = tx.send(f());
            ctx.request_repaint();
        });
    }
    fn request(&mut self, r: Request, ctx: &egui::Context) {
        let needs_decision = match &r {
            Request::Close => self.unsaved_count() != 0,
            Request::CloseSample => self.dirty,
            _ => false,
        };
        if needs_decision {
            self.pending = Some(r);
        } else {
            self.run(r, ctx);
        }
    }
    fn run(&mut self, r: Request, ctx: &egui::Context) {
        if matches!(r, Request::Close) {
            self.closing = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            return;
        }
        if matches!(r, Request::CloseSample) {
            self.close_sample();
            return;
        }
        if let Request::Open(path) = &r
            && extension(path) == "seqstudio"
            && let Some(id) = self.open_project_id(path)
        {
            self.activate_sample(id);
            return;
        }
        self.work_label = if matches!(r, Request::Prepare(..)) {
            "Preparing raw 10x counts…"
        } else {
            "Opening expression data…"
        };
        self.work(ctx, move || {
            let (p, path) = match r {
                Request::Open(path) => {
                    let p = Project::open(&path)?;
                    (p, Some(path))
                }
                Request::Prepare(folder, options, vignette) => {
                    let mut project = workflow::prepare_counts(&folder, &options)?;
                    if vignette {
                        PbmcWorkflow::apply(&mut project)?;
                    }
                    (project, None)
                }
                Request::Demo => (Project::new(demo()), None),
                _ => unreachable!(),
            };
            let v = View::new(
                Arc::new(Population::new(&p.matrix, p.rows(p.selected))),
                &p.sets,
                &p.matrix,
                library::species_from_symbols(&p.matrix),
            );
            Ok(Loaded::Open(p, v, path))
        });
    }
    fn poll(&mut self) {
        let Some(rx) = &self.job else {
            return;
        };
        let msg = match rx.try_recv() {
            Ok(v) => v,
            Err(mpsc::TryRecvError::Empty) => return,
            Err(_) => Err(anyhow::anyhow!("The scoring worker stopped")),
        };
        self.job = None;
        match msg {
            Err(e) if self.capture.is_some() => {
                eprintln!("Seqtometry Studio: {e:#}");
                std::process::exit(1);
            }
            Err(e) => self.notice = format!("{e:#}"),
            Ok(Loaded::Open(p, v, path)) => self.install_sample(p, v, path),
            Ok(Loaded::Population(id, v)) => self.install_population(id, v),
            Ok(Loaded::GateDeletion(sample, gate, view)) => {
                if let Err(e) = self.finish_gate_deletion(sample, gate, view) {
                    self.notice = e.to_string();
                }
            }
        }
    }
    fn install_population(&mut self, id: Pick, v: View) {
        self.axis_picker = Default::default();
        let p = self.project.as_mut().unwrap();
        self.previous = self.view.replace(v).map(|old| (p.selected, old));
        p.set_axes_for(p.selected, self.axes);
        p.selected = id;
        self.plot_3d.cancel_draft();
        self.transition = Flatland::default();
        if let Some(gate) = id.map(|index| &p.gates[index])
            && let Region::Volume(volume) = &gate.region
        {
            p.view_3d = Some(SignatureView3D {
                axes: [gate.x, gate.y, volume.z],
                active: true,
            });
        }
        self.marker_reference = None;
        if let Some(axes) = p.axes_for(id) {
            self.axes = axes;
            self.plot.suggested_dimensions(axes);
        }
        self.gate_region = None;
        self.gate_action = None;
        self.plot.reset();
        self.dirty = true;
    }
    fn select(&mut self, id: Pick, ctx: &egui::Context) {
        let p = self.project.as_ref().unwrap();
        if p.selected == id {
            return;
        }
        if self.previous.as_ref().is_some_and(|(prev, _)| *prev == id) {
            let (_, v) = self.previous.take().unwrap();
            self.install_population(id, v);
            return;
        }
        let rows = p.rows(id);
        let matrix = p.matrix.clone();
        let sets = p.sets.clone();
        let species = self.species.clone();
        self.work_label = "Rescoring the selected population…";
        self.work(ctx, move || {
            Ok(Loaded::Population(
                id,
                View::new(
                    Arc::new(Population::new(&matrix, rows)),
                    &sets,
                    &matrix,
                    &species,
                ),
            ))
        });
    }
    fn open_dialog(&mut self, ctx: &egui::Context, folder: bool) {
        if folder {
            if let Some(path) = rfd::FileDialog::new()
                .set_title("Choose a 10x folder")
                .pick_folder()
            {
                self.enqueue_inputs([path], ctx);
            }
        } else if let Some(paths) = rfd::FileDialog::new()
            .add_filter(
                "Expression matrices and Studio projects",
                &["csv", "tsv", "seqstudio"],
            )
            .pick_files()
        {
            self.enqueue_inputs(paths, ctx);
        }
    }
    fn open_input(&mut self, path: PathBuf, ctx: &egui::Context) {
        if path.is_dir() {
            self.counts_folder = Some(path);
            self.prepare_options = Options::default();
            self.run_vignette = false;
        } else {
            self.request(Request::Open(path), ctx);
        }
    }
    fn preprocessing_dialogs(&mut self, ctx: &egui::Context) {
        if let Some(folder) = self.counts_folder.clone() {
            egui::Modal::new("prepare-counts".into()).show(ctx, |ui| {
                ui.set_width(420.);
                ui.heading("Prepare 10x counts");
                ui.weak(folder.display().to_string());
                ui.label("The PBMC vignette starts with raw counts from Cell Ranger’s filtered barcode matrix.");
                ui.checkbox(&mut self.run_vignette, "Run the PBMC vignette");
                if self.run_vignette {
                    self.prepare_options.qc = true;
                    self.prepare_options.normalize = true;
                    self.prepare_options.magic = true;
                    ui.label("Gate T/B double-negative cells, then rescore that population for monocytes and NK cells.");
                }
                ui.separator();
                ui.add_enabled_ui(!self.run_vignette, |ui| {
                    ui.checkbox(&mut self.prepare_options.qc, "Filter cells by library size, detected genes and mitochondrial counts");
                    ui.checkbox(&mut self.prepare_options.normalize, "Normalize by library size and log-transform expression");
                    ui.checkbox(&mut self.prepare_options.magic, "Impute expression with MAGIC");
                });
                if self.prepare_options.magic {
                    ui.horizontal(|ui| {
                        ui.label("Random seed");
                        ui.add(egui::DragValue::new(&mut self.prepare_options.seed).range(0..=i32::MAX));
                    });
                }
                ui.horizontal(|ui| {
                    let opts = &self.prepare_options;
                    if ui.add_enabled(opts.qc || opts.normalize || opts.magic, egui::Button::new("Prepare counts")).clicked() {
                        self.counts_folder = None;
                        self.request(Request::Prepare(folder.clone(), self.prepare_options.clone(), self.run_vignette), ctx);
                    }
                    if ui.button("Open as supplied").clicked() {
                        self.counts_folder = None;
                        self.request(Request::Open(folder), ctx);
                    }
                    if ui.button("Cancel").clicked() { self.counts_folder = None; }
                });
            });
        }
        if self.show_qc
            && let Some(report) = self.project.as_ref().and_then(|p| p.preparation.as_ref())
        {
            egui::Window::new("Preprocessing report").open(&mut self.show_qc)
                .default_width(480.).show(ctx, |ui| {
                    ui.strong(format!("{} of {} cells retained", report.retained_cells, report.input_cells));
                    ui.label(format!("{} input genes · {} output genes", report.input_genes, report.output_genes));
                    if report.options.qc {
                        ui.label(format!("Low library size {} · Low detected genes {} · High mitochondrial fraction {}",
                            report.low_library, report.low_features, report.high_mito));
                    }
                    if let Some(t) = &report.thresholds {
                        ui.label(format!("QC cutoffs · {:.1} counts minimum · {:.1} genes minimum · {:.2}% mitochondrial maximum ({})",
                            t.min_counts, t.min_detected, t.max_mito_percent, report.mitochondrial_prefix));
                    }
                    if report.options.normalize {
                        ui.label("Normalized using centered library size factors and log₂(1 + expression).");
                    }
                    if let Some(steps) = report.diffusion_steps {
                        ui.label(format!("MAGIC · {steps} diffusion steps · seed {}", report.options.seed));
                    }
                    if ui.button("Export per-cell QC…").clicked()
                        && let Some(path) = rfd::FileDialog::new().set_file_name("qc.csv").add_filter("CSV", &["csv"]).save_file() {
                        self.notice = match workflow::write_qc(report, &path) {
                            Ok(()) => format!("Exported QC for {} cells", report.input_cells),
                            Err(e) => e.to_string(),
                        };
                    }
                });
        }
    }
    fn update_sets(&mut self, sets: Vec<Signature>) -> Result<()> {
        let p = self.project.as_mut().context("Open a matrix first")?;
        let first = p.sets.len();
        p.insert_sets(sets)?;
        self.chosen = Some(first);
        self.library_changed();
        Ok(())
    }

    fn library_changed(&mut self) {
        if let Some(v) = &mut self.view {
            v.rankings.clear();
            v.pending_rankings.clear();
        }
        self.previous = None;
        self.dirty = true;
    }
    fn derive(&mut self) -> Result<()> {
        let p = self.project.as_ref().unwrap();
        let i = p.selected.context("Select a gated population")?;
        let g = &p.gates[i];
        let contrast = p.derive_markers(i, self.marker_reference, 30)?;
        self.draft_name = format!("{} markers", g.name);
        self.draft_genes = contrast
            .markers
            .iter()
            .map(|m| m.gene.as_str())
            .collect::<Vec<_>>()
            .join(", ");
        self.draft_source = contrast.source;
        self.draft_markers = contrast.markers;
        self.draft_open = true;
        Ok(())
    }
    fn agent_access(&mut self, ctx: &egui::Context) {
        if !self.show_agent_access {
            return;
        }
        egui::Window::new("Agent access").open(&mut self.show_agent_access)
            .default_width(450.).show(ctx, |ui| {
                let Ok(executable) = std::env::current_exe() else {
                    ui.label("Could not locate the running Studio executable.");
                    return;
                };
                ui.label("Use Studio from a script or connect a local MCP client.");
                ui.horizontal_wrapped(|ui| {
                    if ui.button("Copy executable path").clicked() {
                        ctx.copy_text(executable.display().to_string());
                    }
                    if ui.button("Copy MCP configuration").clicked() {
                        let config = crate::agent_cli::mcp_config(&executable);
                        ctx.copy_text(serde_json::to_string_pretty(&config).unwrap());
                    }
                });
                ui.monospace("agent schema");
                ui.label("Print the workflow schema. Pass a JSON file to agent run, or use a dash to read from stdin.");
                if let (Some(project), Some(path)) = (&self.project, &self.path) {
                    if ui.add_enabled(!self.dirty, egui::Button::new("Copy request for current population"))
                        .on_disabled_hover_text("Save the current project to reference this selection.").clicked() {
                        let population = project.selected.map_or_else(|| serde_json::json!("root"), |id| serde_json::json!(id));
                        let request = serde_json::json!({"api_version":1,"steps":[
                            {"op":"open","path":path.canonicalize().unwrap_or_else(|_|path.clone())},
                            {"op":"suggest","population":population,"species":self.species,"limit":10},
                            {"op":"score","population":population,"signatures":"last_suggestions","csv":"suggested-scores.csv"}
                        ]});
                        ctx.copy_text(serde_json::to_string_pretty(&request).unwrap());
                    }
                }
            });
    }
    fn displayed_plot_bounds(&self) -> Option<egui::Rect> {
        if self
            .project
            .as_ref()?
            .view_3d
            .is_some_and(|view| view.active)
        {
            self.bounds_3d
        } else {
            self.plot.bounds
        }
    }

    fn export(&mut self) -> Result<()> {
        let v = self.view.as_mut().context("Wait for scoring")?;
        let p = self.project.as_ref().unwrap();
        let active_3d = p.view_3d.filter(|view| view.active);
        let axes: &[usize] = active_3d
            .as_ref()
            .map_or(self.axes.as_slice(), |view| view.axes.as_slice());
        let mut cols = Vec::new();
        for (position, &id) in axes.iter().enumerate() {
            if !axes[..position].contains(&id) {
                let scores = v
                    .scores
                    .get(&id)
                    .context("Wait for axis scoring to finish")?;
                cols.push((p.sets[id].name.as_str(), scores.as_slice()));
            }
        }
        if let Some(path) = rfd::FileDialog::new()
            .set_file_name("selected-cells.csv")
            .add_filter("CSV", &["csv"])
            .save_file()
        {
            p.export_members(&path, &v.pop.rows, &cols)?;
            self.notice = format!("Exported {} cell IDs and axis scores", v.pop.rows.len());
        }
        Ok(())
    }
    fn library(&mut self, ctx: &egui::Context) {
        let p = self.project.as_mut().unwrap();
        let v = self.view.as_mut().unwrap();
        let mut import = false;
        let mut add_defaults = false;
        let mut compare = None;
        egui::SidePanel::right("signatures")
            .default_width(298.)
            .width_range(230.0..=450.0)
            .show(ctx, |ui| {
                ui.add_space(8.);
                ui.heading("Signatures");
                ui.horizontal_wrapped(|ui| {
                    import = ui.button("Import…").clicked();
                    if ui.button("New…").clicked() {
                        self.draft_name.clear();
                        self.draft_genes.clear();
                        self.draft_source = "Custom".into();
                        self.draft_markers.clear();
                        self.draft_open = true;
                    }
                    add_defaults = ui.button("Add missing defaults")
                        .on_hover_text("Append built-in signatures with names missing from this project.")
                        .clicked();
                });
                ui.add(egui::TextEdit::singleline(&mut self.query)
                    .hint_text("Find a cell type, tissue or gene"));
                ui.horizontal(|ui| {
                    for species in ["All", "Human", "Mouse"] {
                        ui.selectable_value(&mut self.species, species.into(), species);
                    }
                });
                v.request_ranking(&p.sets, &p.matrix, &self.species, ctx);
                let Some(ranked) = v.rankings.get(&self.species) else {
                    ui.horizontal(|ui| { ui.spinner(); ui.label("Ranking signatures…"); });
                    return;
                };
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new("Population suggestions").strong())
                        .on_hover_text("Ranked by marker enrichment in groups of similar cells. Suggestions with similar evidence are downweighted.");
                    if ui.small_button("Suggest axes").on_hover_text(
                        "Plot the strongest signature and a second one with different variable markers."
                    ).clicked() {
                        if let Some(axes) = library::suggested_axes(&p.sets, ranked, &v.pop, &self.species) {
                            if let Some(view) = p.view_3d.as_mut().filter(|view| view.active) {
                                view.axes = initial_3d_axes(axes, ranked, p.sets.len());
                            } else {
                                self.axes = axes;
                                self.plot.suggested_dimensions(axes);
                            }
                            self.dirty = true;
                        } else {
                            self.notice = "No signatures have variable markers for this population and species filter.".into();
                        }
                    }
                });
                let query = self.query.trim().to_lowercase();
                let keep = |s: &Signature| {
                    s.accepts_species(&self.species)
                        && (query.is_empty()
                            || s.name.to_lowercase().contains(&query)
                            || s.source.to_lowercase().contains(&query)
                            || s.genes.iter().any(|gene| gene.eq_ignore_ascii_case(&query)))
                };
                egui::ScrollArea::vertical()
                    .id_salt("sets")
                    .max_height((ui.available_height() * 0.53).max(95.))
                    .show(ui, |ui| {
                        for r in ranked {
                            let set = &p.sets[r.id];
                            if keep(set) {
                                let text = format!("{}  ·  {}/{}", set.name, r.matched, set.genes.len());
                                if ui.selectable_label(self.chosen == Some(r.id), text).clicked() {
                                    self.chosen = Some(r.id);
                                }
                            }
                        }
                        ui.collapsing("No variable markers detected", |ui| {
                            let seen: std::collections::HashSet<_> = ranked.iter().map(|r| r.id).collect();
                            for (i, set) in p.sets.iter().enumerate() {
                                if !seen.contains(&i) && keep(set)
                                    && ui.selectable_label(self.chosen == Some(i), &set.name).clicked() {
                                    self.chosen = Some(i);
                                }
                            }
                        });
                    });
                ui.separator();
                if let Some(id) = self.chosen {
                    egui::ScrollArea::vertical().id_salt(("signature-details", id)).show(ui, |ui| {
                        let set = &p.sets[id];
                        ui.strong(&set.name);
                        ui.weak(&set.source);
                        if let Some(cal) = library::t_cell_calibration(set) {
                            ui.collapsing("Donor-calibrated gate", |ui| {
                                ui.label(format!("{} · {} · {} cells from {} donors",
                                                 cal.cohort, cal.source, cal.profiles, cal.donors));
                                ui.label(format!("Held-out precision and recall across {} folds", cal.fold_thresholds.len()));
                                let pct = |v: Option<f64>| v.map_or_else(|| "undefined".to_string(), |v| format!("{:.1}%", 100. * v));
                                for (label, performance) in [("Single-cell fit", &cal.single_cell), ("Bulk cutoff", &cal.bulk)] {
                                    ui.label(format!("{label} · {} precision · {} recall",
                                                     pct(performance.precision), pct(performance.recall)));
                                }
                                ui.weak(cal.assay_note);
                                ui.label(format!("All-donor cutoff {:.2} · bulk cutoff {:.3}", cal.threshold, cal.bulk_threshold));
                                if ui.add_enabled(p.selected.is_none(), egui::Button::new("Create calibrated root gate…"))
                                    .on_disabled_hover_text("Select All cells to use this root-scaled cutoff.")
                                    .clicked() {
                                    if let Some(view) = &mut p.view_3d { view.active = false; }
                                    self.axes = [id, id];
                                    self.plot.suggested_dimensions(self.axes);
                                    self.gate_name = format!("{} · single-cell calibration", cal.target);
                                    self.gate_axes = self.axes;
                                    self.gate_region = Some(Region::Interval([cal.threshold, 1.]));
                                    self.dirty = true;
                                }
                            });
                        }
                        for evidence in library::t_cell_evidence(set) {
                            ui.label(format!("{} · {} · average precision {:.2} · {} of {} profiles positive",
                                evidence.study, evidence.target, evidence.average_precision,
                                evidence.positives, evidence.profiles));
                            if let Some(gate) = &evidence.gate_recovery {
                                ui.label(format!("Score ≥ {:.3} recovered {} of {} target cells with {} false positives",
                                    gate.threshold, gate.true_positives, evidence.positives, gate.false_positives));
                                if !gate.assay_note.is_empty() {
                                    ui.weak(gate.assay_note);
                                }
                            }
                        }
                        if let Some(validation) = library::cross_study_validation(set) {
                            ui.label(format!("Median held-out average precision {:.2} across {} studies",
                                validation.median_average_precision, validation.evaluated_studies));
                            if let Some(comparison) = validation.external_comparison {
                                ui.collapsing("External average precision", |ui| {
                                    for cohort in &comparison.cohorts {
                                        let label = ui.strong(format!("{} · {} PP / {} profiles", cohort.study,
                                            cohort.positives, cohort.cells));
                                        if let Some(note) = &cohort.note {
                                            label.on_hover_text(note);
                                        }
                                        ui.label(format!("Shipped {:.3} · PanglaoDB {:.3} · Candidate {:.3}",
                                            cohort.shipped_average_precision, cohort.atlas_average_precision,
                                            cohort.candidate_average_precision));
                                    }
                                });
                            }
                            if validation.comparator == "panglaodb" && ui.button("Use original PanglaoDB reference").clicked() {
                                compare = Some(id);
                            }
                        }
                        if let Some(r) = ranked.iter().find(|r| r.id == id) {
                            ui.label(format!(
                                "{} of {} genes vary · mean detection {:.0}% · co-expression {:.2}",
                                r.matched, set.genes.len(), 100. * r.support, r.coherence
                            ));
                            if !r.supporting_markers.is_empty() {
                                ui.label(format!("Enriched markers: {}", r.supporting_markers.join(", ")));
                            }
                            ui.horizontal(|ui| {
                                let in_3d = p.view_3d.is_some_and(|view| view.active);
                                for (axis, label) in ["Use for X", "Use for Y", "Use for Z"].into_iter().take(if in_3d { 3 } else { 2 }).enumerate() {
                                    if ui.button(label).clicked() {
                                        if let Some(view) = p.view_3d.as_mut().filter(|view| view.active) {
                                            view.axes[axis] = id;
                                        } else {
                                            self.axis_picker.choose(&mut self.axes, &mut self.plot, axis, Some(id));
                                        }
                                        self.dirty = true;
                                    }
                                }
                            });
                        }
                        if ui.button("Export signature…").clicked()
                            && let Some(path) = rfd::FileDialog::new().set_file_name("signature.gmt")
                                .add_filter("GMT", &["gmt"]).save_file()
                            && let Err(e) = export_set(&path, set) {
                            self.notice = e.to_string();
                        }
                        ui.label(set.genes.join(", "));
                    });
                } else {
                    ui.weak("Select a signature to inspect its genes or set a plot axis.");
                }
            });
        if add_defaults {
            match self.project.as_mut().unwrap().add_missing_defaults() {
                Ok(added) if added.is_empty() => {
                    self.notice =
                        "This project already contains all default signature names.".into();
                }
                Ok(added) => {
                    self.library_changed();
                    self.notice = format!("Added {} default signatures.", added.len());
                }
                Err(e) => self.notice = e.to_string(),
            }
        }
        if let Some(id) = compare {
            match self.project.as_mut().unwrap().add_atlas_reference(id) {
                Ok((reference_id, created)) => {
                    self.chosen = Some(reference_id);
                    if created {
                        self.library_changed();
                    }
                }
                Err(e) => self.notice = e.to_string(),
            }
        }
        if import
            && let Some(path) = rfd::FileDialog::new()
                .add_filter("Gene sets", &["gmt", "tsv"])
                .pick_file()
        {
            match library::read_sets(&path).and_then(|s| self.update_sets(s)) {
                Ok(()) => self.notice = "Imported signatures".into(),
                Err(e) => self.notice = e.to_string(),
            }
        }
    }
    fn central(&mut self, ctx: &egui::Context) {
        self.bounds_3d = None;
        egui::CentralPanel::default()
            .frame(
                egui::Frame::central_panel(&ctx.style())
                    .fill(Color32::WHITE)
                    .inner_margin(egui::Margin::symmetric(12, 10)),
            )
            .show(ctx, |ui| {
                let p = self.project.as_mut().unwrap();
                let v = self.view.as_mut().unwrap();
                let ranked = v
                    .rankings
                    .get(&self.species)
                    .map(Vec::as_slice)
                    .unwrap_or_default();
                let title = p
                    .selected
                    .map_or(self.sample_name.as_str(), |id| p.gates[id].name.as_str());
                let mut in_3d = p.view_3d.is_some_and(|view| view.active);
                ui.horizontal(|ui| {
                    let width = (ui.available_width() - 95.).max(55.);
                    ui.allocate_ui_with_layout(
                        egui::vec2(width, 25.),
                        egui::Layout::left_to_right(egui::Align::Center),
                        |ui| {
                            ui.add(
                                egui::Label::new(RichText::new(title).size(21.).strong())
                                    .truncate(),
                            )
                            .on_hover_text(title);
                        },
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.spacing_mut().item_spacing.x = 2.;
                        let three = ui
                            .add_enabled(p.sets.len() >= 3, egui::Button::new("3D").selected(in_3d))
                            .on_hover_text("Explore three signature scores")
                            .on_disabled_hover_text("Add three signatures to enable the 3D view");
                        let two = ui
                            .add(egui::Button::new("2D").selected(!in_3d))
                            .on_hover_text("Plot signatures and draw gates");
                        if (three.clicked() && !in_3d) || (two.clicked() && in_3d) {
                            in_3d = three.clicked();
                            let view = p.view_3d.get_or_insert_with(|| SignatureView3D {
                                axes: initial_3d_axes(self.axes, ranked, p.sets.len()),
                                active: in_3d,
                            });
                            view.active = in_3d;
                            self.plot_3d.cancel_draft();
                            self.plot.reset();
                            self.dirty = true;
                        }
                    });
                });
                if let Some(id) = p.selected {
                    let gate = &p.gates[id];
                    let (parent_name, parent_cells) = gate
                        .parent
                        .map_or(("All cells", p.matrix.ids.len()), |parent| {
                            (p.gates[parent].name.as_str(), p.gates[parent].rows.len())
                        });
                    let percentage = if parent_cells == 0 {
                        String::from("—")
                    } else {
                        format!(
                            "{:.1}%",
                            100. * v.pop.rows.len() as f64 / parent_cells as f64
                        )
                    };
                    ui.label(format!(
                        "{}  ·  {} cells  ·  {} of {}",
                        self.sample_name,
                        v.pop.rows.len(),
                        percentage,
                        parent_name
                    ))
                    .on_hover_text("Axis scores are recalculated within this population.");
                } else {
                    ui.label(format!(
                        "All cells  ·  {} cells  ·  {} genes",
                        p.matrix.ids.len(),
                        p.matrix.genes.len()
                    ));
                }
                ui.separator();
                let axes3 = p.view_3d.map(|view| view.axes);
                let ready = if self.transition.will_animate(in_3d) {
                    let [x, y, z] = axes3.expect("both views have been configured");
                    v.prepare([self.axes[0], self.axes[1], x, y, z], &p.sets, ctx)
                } else {
                    true
                };
                let morph = self.transition.frame(ctx, in_3d, ready);
                if morph.is_between() && !ready {
                    // Keep the source graph visible while the destination's scores are computed.
                    ui.scope(|ui| {
                        ui.disable();
                        ui.set_opacity(1.0);
                        if in_3d {
                            self.graph_2d(ui, ctx);
                        } else {
                            self.graph_3d(ui, ctx, None);
                        }
                    });
                    self.plot.bounds = None;
                    self.bounds_3d = None;
                } else if morph.is_between() {
                    // Both endpoints use the same layout they have when interactive.
                    // Input stays with the view switch until a single graph is active.
                    let area = ui.available_rect_before_wrap();
                    let mut flat =
                        ui.new_child(egui::UiBuilder::new().id_salt("flat-morph").max_rect(area));
                    flat.disable();
                    flat.set_opacity(morph.flat_opacity());
                    self.graph_2d(&mut flat, ctx);
                    if let Some(rect) = self.plot.data_rect {
                        let mut volume = ui.new_child(
                            egui::UiBuilder::new()
                                .id_salt("volume-morph")
                                .max_rect(area),
                        );
                        volume.disable();
                        self.graph_3d(&mut volume, ctx, Some((morph, rect)));
                    }
                    self.plot.bounds = None;
                    self.bounds_3d = None;
                } else if in_3d {
                    self.graph_3d(ui, ctx, None);
                } else {
                    self.graph_2d(ui, ctx);
                }
            });
    }

    fn graph_3d(
        &mut self,
        ui: &mut egui::Ui,
        ctx: &egui::Context,
        tween: Option<(Morph, egui::Rect)>,
    ) {
        let p = self.project.as_mut().unwrap();
        let v = self.view.as_mut().unwrap();
        let ranked = v
            .rankings
            .get(&self.species)
            .map(Vec::as_slice)
            .unwrap_or_default();
        let view = p.view_3d.as_mut().unwrap();
        ui.scope(|ui| {
            if let Some((m, _)) = tween {
                ui.set_opacity(m.volume_opacity());
            }
            self.dirty |= self
                .axis_picker
                .show_3d(ui, &mut view.axes, &p.sets, ranked);
        });
        let axes = view.axes;
        if !v.prepare(axes, &p.sets, ctx) {
            if tween.is_none() {
                ui.spinner();
                ui.label("Scoring plot axes…");
            }
            return;
        }
        v.prepare_cloud(axes);
        let flat = tween.map(|(morph, flat_data)| FlatTransition {
            morph,
            flat_data,
            flat_scores: (!self.plot.mode.is_one_dimensional() && v.ready(self.axes))
                .then(|| self.axes.map(|i| v.scores[&i].as_slice())),
        });
        let outlines: Vec<_> = p
            .gates
            .iter()
            .filter_map(|g| match &g.region {
                Region::Volume(prism) if g.parent == p.selected && [g.x, g.y, prism.z] == axes => {
                    Some((g.name.as_str(), prism))
                }
                _ => None,
            })
            .collect();
        let (bounds, drawn) = self.plot_3d.show(
            ui,
            &v.cloud.as_ref().unwrap().1,
            axes.map(|i| p.sets[i].name.as_str()),
            axes,
            p.selected,
            &outlines,
            flat,
        );
        if tween.is_none() {
            self.bounds_3d = Some(bounds);
            if let Some(prism) = drawn {
                self.gate_name = format!("Population {}", p.gates.len() + 1);
                self.gate_axes = [axes[0], axes[1]];
                self.gate_region = Some(Region::Volume(prism));
            }
        }
    }

    fn graph_2d(&mut self, ui: &mut egui::Ui, ctx: &egui::Context) {
        let p = self.project.as_ref().unwrap();
        let v = self.view.as_mut().unwrap();
        let ranked = v
            .rankings
            .get(&self.species)
            .map(Vec::as_slice)
            .unwrap_or_default();
        self.dirty |= self
            .axis_picker
            .show(ui, &mut self.axes, &mut self.plot, &p.sets, ranked);
        let histogram = self.plot.mode.is_one_dimensional();
        self.plot.toolbar(ui);
        if histogram != self.plot.mode.is_one_dimensional() {
            self.axis_picker
                .sync_mode(&mut self.axes, &mut self.plot, ranked, &p.sets);
            self.dirty = true;
        }
        if !v.prepare(self.axes, &p.sets, ctx) {
            ui.spinner();
            ui.label("Scoring plot axes…");
            return;
        }
        let [x, y] = self.axes;
        ui.weak(self.plot.instruction());
        let outlines = p
            .gates
            .iter()
            .filter(|g| {
                !matches!(g.region, Region::Volume(_))
                    && g.parent == p.selected
                    && g.x == x
                    && (matches!(g.region, Region::Interval(_)) || g.y == y)
            })
            .map(|g| (g.name.as_str(), &g.region))
            .collect::<Vec<_>>();
        if let Some(region) = self.plot.show(
            ui,
            &v.scores[&x],
            &v.scores[&y],
            [&p.sets[x].name, &p.sets[y].name],
            &outlines,
        ) {
            self.gate_name = format!("Population {}", p.gates.len() + 1);
            self.gate_axes = self.axes;
            self.gate_region = Some(region);
        }
        let ranked = v
            .rankings
            .get(&self.species)
            .map(Vec::as_slice)
            .unwrap_or_default();
        self.dirty |=
            self.axis_picker
                .graph_menus(ui, &mut self.axes, &mut self.plot, &p.sets, ranked);
    }
    fn dialogs(&mut self, ctx: &egui::Context) {
        self.gate_action_dialog(ctx);
        if self.gate_region.is_some() {
            let mut save = false;
            let mut cancel = false;
            egui::Modal::new("save-population".into()).show(ctx, |ui| {
                ui.heading("Save population");
                ui.label("Population name");
                ui.text_edit_singleline(&mut self.gate_name);
                ui.horizontal(|ui| {
                    let view = self.view.as_ref().unwrap();
                    let [x, y] = self.gate_axes;
                    let z = match self.gate_region.as_ref().unwrap() {
                        Region::Volume(prism) => prism.z,
                        _ => y,
                    };
                    let ready = view.ready([x, y, z]);
                    let finite = ready
                        && view.scores[&x].iter().enumerate().any(|(i, value)| {
                            value.is_finite()
                                && view.scores[&y][i].is_finite()
                                && view.scores[&z][i].is_finite()
                        });
                    save = ui
                        .add_enabled(finite, egui::Button::new("Save gate"))
                        .clicked();
                    if !ready {
                        ui.spinner();
                    } else if !finite {
                        ui.weak("The signature has no finite scaled scores.");
                    }

                    cancel = ui.button("Cancel").clicked();
                });
            });
            if cancel {
                self.gate_region = None;
            }
            if save {
                let p = self.project.as_mut().unwrap();
                let v = self.view.as_ref().unwrap();
                let [x, y] = self.gate_axes;
                let result = (|| -> Result<()> {
                    let name = self.gate_name.trim();
                    p.validate_gate_name(p.selected, None, name)?;
                    let region = self.gate_region.as_ref().unwrap();
                    let rows = match region {
                        Region::Volume(prism) => prism.members(
                            &v.pop.rows,
                            [x, y, prism.z].map(|i| v.scores[&i].as_slice()),
                        )?,
                        _ => region.members(&v.pop.rows, &v.scores[&x], &v.scores[&y])?,
                    };
                    self.notice = format!("Saved {name} with {} cells", rows.len());
                    p.gates.push(Gate {
                        name: name.into(),
                        parent: p.selected,
                        x,
                        y,
                        region: region.clone(),
                        rows,
                    });
                    Ok(())
                })();
                match result {
                    Ok(()) => {
                        self.gate_region = None;
                        self.dirty = true;
                    }
                    Err(e) => self.notice = e.to_string(),
                }
            }
        }
        if self.draft_open {
            let mut submit = false;
            egui::Modal::new("signature-editor".into()).show(ctx, |ui| {
                ui.set_width(420.);
                ui.heading("Signature editor");
                ui.label("Name");
                ui.text_edit_singleline(&mut self.draft_name);
                ui.weak(&self.draft_source);
                if !self.draft_markers.is_empty() {
                    ui.collapsing("Marker evidence", |ui| {
                        egui::ScrollArea::vertical()
                            .max_height(160.)
                            .show(ui, |ui| {
                                egui::Grid::new("derived-marker-evidence")
                                    .striped(true)
                                    .show(ui, |ui| {
                                        for label in [
                                            "Gene",
                                            "Target detected",
                                            "Reference detected",
                                            "Mean difference",
                                            "Effect",
                                        ] {
                                            ui.small(label);
                                        }
                                        ui.end_row();
                                        for m in &self.draft_markers {
                                            ui.label(&m.gene);
                                            ui.label(format!(
                                                "{:.0}%",
                                                100. * m.selected_detected_fraction
                                            ));
                                            ui.label(format!(
                                                "{:.0}%",
                                                100. * m.comparison_detected_fraction
                                            ));
                                            ui.label(format!(
                                                "{:.3}",
                                                m.selected_mean - m.comparison_mean
                                            ));
                                            ui.label(format!("{:.3}", m.effect));
                                            ui.end_row();
                                        }
                                    });
                            });
                    });
                }
                ui.label("Gene symbols");
                ui.add(
                    egui::TextEdit::multiline(&mut self.draft_genes)
                        .desired_rows(5)
                        .desired_width(f32::INFINITY),
                );
                ui.horizontal(|ui| {
                    submit = ui.button("Add signature").clicked();
                    if ui.button("Cancel").clicked() {
                        self.draft_open = false;
                    }
                });
            });
            if submit {
                let mut seen = std::collections::HashSet::new();
                let genes = self
                    .draft_genes
                    .split(|c: char| c == ',' || c.is_whitespace())
                    .filter(|g| !g.is_empty() && seen.insert(*g))
                    .map(str::to_owned)
                    .collect();
                let s = Signature {
                    name: self.draft_name.trim().into(),
                    genes,
                    source: self.draft_source.clone(),
                };
                match self.update_sets(vec![s]) {
                    Ok(()) => self.draft_open = false,
                    Err(e) => self.notice = e.to_string(),
                }
            }
        }
        if self.pending.is_some() {
            let mut proceed = false;
            egui::Modal::new("unsaved-project".into()).show(ctx, |ui| {
                let quit = matches!(self.pending, Some(Request::Close));
                let count = if quit { self.unsaved_count() } else { 1 };
                ui.heading(if count > 1 {
                    "Save the open samples?"
                } else {
                    "Save changes?"
                });
                if quit && count > 1 {
                    ui.label(format!("{count} samples have unsaved changes."));
                } else {
                    let name = if quit && !self.dirty {
                        self.workspace_samples()
                            .into_iter()
                            .find(|s| s.3)
                            .map(|s| s.2)
                            .unwrap_or("")
                    } else {
                        &self.sample_name
                    };
                    ui.label(format!("{name} has unsaved changes."));
                }
                ui.horizontal(|ui| {
                    if ui
                        .button(if count > 1 { "Save all…" } else { "Save…" })
                        .clicked()
                    {
                        match if quit {
                            self.save_all_samples()
                        } else {
                            self.save(false)
                        } {
                            Ok(saved) => proceed = saved,
                            Err(e) => self.notice = e.to_string(),
                        }
                    }
                    if ui.button("Discard changes").clicked() {
                        proceed = true;
                    }
                    if ui.button("Cancel").clicked() {
                        self.pending = None;
                    }
                });
            });
            if proceed && let Some(r) = self.pending.take() {
                self.run(r, ctx);
            }
        }
    }
}

impl eframe::App for Studio {
    fn update(&mut self, ctx: &egui::Context, _: &mut eframe::Frame) {
        self.poll();
        if let Some(image) = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        }) && let Some((path, bounds)) = self.screenshot.take()
        {
            let ppp = ctx.pixels_per_point();
            let visible = egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(image.size[0] as f32 / ppp, image.size[1] as f32 / ppp),
            );
            let image = if let Some(r) = bounds {
                std::sync::Arc::new(image.region(&r.intersect(visible), Some(ppp)))
            } else {
                image
            };
            let bytes: Vec<_> = image.pixels.iter().flat_map(|c| c.to_array()).collect();
            let result = seqtometry_graphics::document_io::atomic_write(&path, |w| {
                use image::ImageEncoder;
                image::codecs::png::PngEncoder::new(w).write_image(
                    &bytes,
                    image.size[0] as u32,
                    image.size[1] as u32,
                    image::ExtendedColorType::Rgba8,
                )?;
                Ok(())
            });
            if self.capture.is_some() {
                if let Err(e) = result {
                    eprintln!("{e}");
                    std::process::exit(1);
                }
                self.closing = true;
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                return;
            }
            self.notice = match result {
                Ok(()) => format!("Exported {}", path.display()),
                Err(e) => e.to_string(),
            };
        }
        if self.unsaved_count() != 0
            && !self.closing
            && ctx.input(|i| i.viewport().close_requested())
        {
            ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            self.pending = Some(Request::Close);
        }
        self.next_input(ctx);
        if self.job.is_some() {
            egui::CentralPanel::default().show(ctx, |ui| {
                ui.centered_and_justified(|ui| {
                    ui.horizontal(|ui| {
                        ui.spinner();
                        ui.heading(self.work_label);
                    });
                });
            });
            ctx.request_repaint_after(Duration::from_millis(100));
            return;
        }
        if self.pending.is_none()
            && !self.draft_open
            && self.gate_action.is_none()
            && self.gate_region.is_none()
            && self.counts_folder.is_none()
        {
            let dropped = ctx.input(|i| {
                i.raw
                    .dropped_files
                    .iter()
                    .filter_map(|f| f.path.clone())
                    .collect::<Vec<_>>()
            });
            if !dropped.is_empty() {
                self.enqueue_inputs(dropped, ctx);
            }
        }
        self.header(ctx);
        if !self.notice.is_empty() {
            egui::TopBottomPanel::bottom("notice").show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(&self.notice);
                    if ui.small_button("Dismiss").clicked() {
                        self.notice.clear();
                    }
                });
            });
        }
        if self.show_tree {
            self.tree(ctx);
        }
        if self.project.is_some() {
            if self.show_signatures {
                self.library(ctx);
            }
            self.central(ctx);
        } else {
            egui::CentralPanel::default().show(ctx, |ui| {
                ui.vertical_centered(|ui| {
                    ui.add_space(ui.available_height() * 0.23);
                    ui.heading(RichText::new("Gate cells by gene signature").size(32.));
                    ui.label(
                        "Open an expression matrix or explore the workflow with example cells.",
                    );
                    ui.add_space(12.);
                    if ui.button("Open expression matrix…").clicked() {
                        self.open_dialog(ctx, false);
                    }
                    if ui.button("Open 10x folder…").clicked() {
                        self.open_dialog(ctx, true);
                    }
                    if ui.link("Explore example cells").clicked() {
                        self.request(Request::Demo, ctx);
                    }
                    ui.add_space(10.);
                    ui.weak(
                        "CSV or TSV: cell IDs in the first column, gene symbols across the header.",
                    );
                });
            });
        }
        self.dialogs(ctx);
        self.preprocessing_dialogs(ctx);
        self.agent_access(ctx);
        if let Some(path) = &self.capture {
            if self.project.is_none() && self.job.is_none() {
                eprintln!("{}", self.notice);
                std::process::exit(1);
            }
            if self.open_queue.is_empty()
                && self.job.is_none()
                && self.project.as_ref().is_some_and(|p| {
                    let in_3d = p.view_3d.is_some_and(|view| view.active);
                    if self.transition.will_animate(in_3d) {
                        return false;
                    }
                    if in_3d {
                        self.bounds_3d.is_some()
                    } else {
                        self.view.as_ref().is_some_and(|v| v.ready(self.axes))
                    }
                })
                && self.screenshot.is_none()
            {
                self.screenshot = Some((path.clone(), None));
                ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(Default::default()));
                ctx.request_repaint();
            }
        }
    }
}

fn initial_3d_axes([x, y]: [usize; 2], ranked: &[Suggestion], count: usize) -> [usize; 3] {
    let candidates = || ranked.iter().map(|item| item.id).chain(0..count);
    let y = if x == y {
        candidates().find(|&id| id != x).unwrap_or(y)
    } else {
        y
    };
    let z = candidates().find(|&id| id != x && id != y).unwrap_or(y);
    [x, y, z]
}

fn demo() -> Matrix {
    let genes:Vec<String>="CD3D TRAC CD3G CD3E IL7R MS4A1 CD79A CD79B CD74 CD19 LYZ FCN1 CTSS MNDA CD14 NKG7 GNLY KLRD1 PRF1 GZMB".split_whitespace().map(str::to_owned).collect();
    let mut seed = 17u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed >> 8) as f64 / 16777216.
    };
    let cells = (0..512)
        .map(|i| {
            (0..genes.len())
                .filter_map(|g| {
                    let v = if g / 5 == i % 4 {
                        3. + next() * 5.
                    } else {
                        (next() * 2.5 - 1.4).max(0.)
                    };
                    (v != 0.).then_some((g, v))
                })
                .collect()
        })
        .collect();
    Matrix {
        name: "Example immune cells (synthetic)".into(),
        sparse_input: false,
        genes,
        ids: (0..512).map(|i| format!("cell-{:04}", i + 1)).collect(),
        cells,
    }
}
