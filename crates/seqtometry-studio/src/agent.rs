use anyhow::{Context, Result, bail, ensure};
use seqtometry_graphics::gate::PlotPoint;
use seqtometry_studio::{
    input::extension,
    library::{self, Signature},
    preprocess::Options,
    project::{Gate, PrismGate, Project, Region},
    score::Population,
    workflow,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{
    collections::{HashMap, HashSet},
    fs,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicBool, Ordering},
};
use tempfile::TempDir;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    api_version: u32,
    steps: Vec<Step>,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Reference {
    Id(usize),
    Name(String),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum ScoreSets {
    List(Vec<Reference>),
    Suggested(SuggestionRef),
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum SuggestionRef {
    LastSuggestions,
}

#[derive(Deserialize)]
#[serde(tag = "shape", rename_all = "snake_case", deny_unknown_fields)]
enum Geometry {
    Box {
        bounds: [f64; 4],
    },
    Ellipse {
        bounds: [f64; 4],
    },
    Polygon {
        points: Vec<[f32; 2]>,
    },
    Interval {
        bounds: [f64; 2],
    },
    BelowBoth {
        bounds: [f64; 2],
    },
    Prism {
        right: [f64; 3],
        up: [f64; 3],
        footprint: Vec<[f64; 2]>,
        depth: Option<[f64; 2]>,
    },
}

impl Geometry {
    fn region(self, z: Option<usize>) -> Result<Region> {
        ensure!(
            matches!(self, Self::Prism { .. }) || z.is_none(),
            "Only a 3D prism uses z"
        );
        Ok(match self {
            Self::Box { bounds } => Region::Box(bounds),
            Self::Ellipse { bounds } => Region::Ellipse(bounds),
            Self::Polygon { points } => Region::Polygon(
                points
                    .into_iter()
                    .map(|[x, y]| PlotPoint::new(x, y))
                    .collect(),
            ),
            Self::Interval { bounds } => Region::Interval(bounds),
            Self::BelowBoth { bounds } => Region::BelowBoth(bounds),
            Self::Prism {
                right,
                up,
                footprint,
                depth,
            } => Region::Volume(PrismGate {
                z: z.context("A 3D prism requires z")?,
                right,
                up,
                footprint,
                depth,
            }),
        })
    }
}

fn describe_region(region: &Region) -> Value {
    match region {
        Region::Box(b) => json!({"shape":"box","bounds":b}),
        Region::Ellipse(b) => json!({"shape":"ellipse","bounds":b}),
        Region::Interval(b) => json!({"shape":"interval","bounds":b}),
        Region::BelowBoth(b) => json!({"shape":"below_both","bounds":b}),
        Region::Polygon(p) => {
            json!({"shape":"polygon","points":p.iter().map(|q|[q.x,q.y]).collect::<Vec<_>>()})
        }
        Region::Volume(v) => {
            let mut region =
                json!({"shape":"prism","right":v.right,"up":v.up,"footprint":v.footprint});
            if let Some(bounds) = v.depth {
                region["depth"] = json!(bounds);
            }
            region
        }
    }
}

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
enum Step {
    Open {
        path: PathBuf,
    },
    PrepareCounts {
        path: PathBuf,
        #[serde(default)]
        options: Options,
    },
    Inspect {},
    ListSignatures {
        species: Option<String>,
        query: Option<String>,
        offset: Option<usize>,
        limit: Option<usize>,
        gmt: Option<PathBuf>,
    },
    ImportSignatures {
        path: PathBuf,
        prefix: Option<String>,
    },
    AddMissingDefaults {},
    ApplyCalibratedGate {
        signature: Reference,
        name: String,
    },
    DefineSignature {
        name: String,
        genes: Vec<String>,
        source: Option<String>,
    },
    AddAtlasReference {
        signature: Reference,
    },
    Select {
        population: Reference,
    },
    Suggest {
        #[serde(default)]
        catalog_only: bool,
        population: Option<Reference>,
        species: Option<String>,
        limit: Option<usize>,
        gmt: Option<PathBuf>,
    },
    Score {
        population: Option<Reference>,
        signatures: ScoreSets,
        scaled: Option<bool>,
        csv: PathBuf,
    },
    Gate {
        name: String,
        parent: Option<Reference>,
        x: Reference,
        y: Option<Reference>,
        z: Option<Reference>,
        region: Geometry,
        reason: Option<String>,
    },
    Derive {
        population: Option<Reference>,
        reference: Option<Reference>,
        name: String,
        limit: Option<usize>,
        gmt: Option<PathBuf>,
    },
    Members {
        population: Option<Reference>,
        csv: PathBuf,
    },
    QcExport {
        csv: PathBuf,
    },
    Save {
        path: PathBuf,
    },
}

impl Step {
    fn output(&self) -> Option<(&Path, &'static str)> {
        match self {
            Self::Score { csv, .. } | Self::Members { csv, .. } | Self::QcExport { csv } => {
                Some((csv, "csv"))
            }
            Self::Derive {
                gmt: Some(path), ..
            }
            | Self::Suggest {
                gmt: Some(path), ..
            }
            | Self::ListSignatures {
                gmt: Some(path), ..
            } => Some((path, "gmt")),
            Self::Save { path } => Some((path, "seqstudio")),
            _ => None,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Open { .. } => "open",
            Self::PrepareCounts { .. } => "prepare_counts",
            Self::Inspect {} => "inspect",
            Self::ListSignatures { .. } => "list_signatures",
            Self::ImportSignatures { .. } => "import_signatures",
            Self::AddMissingDefaults {} => "add_missing_defaults",
            Self::DefineSignature { .. } => "define_signature",
            Self::AddAtlasReference { .. } => "add_atlas_reference",
            Self::Select { .. } => "select",
            Self::Suggest { .. } => "suggest",
            Self::Score { .. } => "score",
            Self::Gate { .. } => "gate",
            Self::ApplyCalibratedGate { .. } => "apply_calibrated_gate",
            Self::Derive { .. } => "derive",
            Self::Members { .. } => "members",
            Self::QcExport { .. } => "qc_export",
            Self::Save { .. } => "save",
        }
    }
}

struct PendingFile {
    dest: PathBuf,
    staged: PathBuf,
    _dir: TempDir,
}

fn output_name(path: &Path) -> Result<PathBuf> {
    let name = path.file_name().context("Output needs a file name")?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    Ok(parent
        .canonicalize()
        .with_context(|| format!("Output directory {} does not exist", parent.display()))?
        .join(name))
}

impl PendingFile {
    fn new(path: &Path, ext: &str) -> Result<Self> {
        ensure!(
            extension(path) == ext,
            "Expected a .{ext} output at {}",
            path.display()
        );
        let dest = output_name(path)?;
        match fs::symlink_metadata(&dest) {
            Ok(_) => bail!("Output already exists: {}", dest.display()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
        let dir = tempfile::Builder::new()
            .prefix(".seqstudio-agent-")
            .tempdir_in(dest.parent().unwrap())?;
        let staged = dir.path().join(format!("artifact.{ext}"));
        Ok(Self {
            dest,
            staged,
            _dir: dir,
        })
    }
}

fn check_cancelled(cancelled: &AtomicBool) -> Result<()> {
    ensure!(!cancelled.load(Ordering::Relaxed), "Request cancelled");
    Ok(())
}

#[cfg(windows)]
fn remove_published_link(staged: &Path, dest: &Path) -> std::io::Result<()> {
    use std::io;
    use std::os::windows::{fs::OpenOptionsExt, io::AsRawHandle};
    use windows_sys::Win32::Storage::FileSystem::{
        DELETE, FILE_DISPOSITION_INFO, FILE_FLAG_OPEN_REPARSE_POINT, FILE_ID_INFO,
        FILE_READ_ATTRIBUTES, FILE_SHARE_READ, FILE_SHARE_WRITE, FileDispositionInfo, FileIdInfo,
        GetFileInformationByHandleEx, SetFileInformationByHandle,
    };

    fn identity(file: &fs::File) -> io::Result<(u64, [u8; 16])> {
        let mut info = FILE_ID_INFO::default();
        // The handle is live and the writable buffer matches FileIdInfo.
        let ok = unsafe {
            GetFileInformationByHandleEx(
                file.as_raw_handle(),
                FileIdInfo,
                std::ptr::from_mut(&mut info).cast(),
                size_of::<FILE_ID_INFO>() as u32,
            )
        };
        if ok == 0 {
            return Err(io::Error::last_os_error());
        }
        Ok((info.VolumeSerialNumber, info.FileId.Identifier))
    }

    let staged = fs::File::open(staged)?;
    // Inspect the entry itself and deny renames until deletion on this handle completes.
    let dest = fs::OpenOptions::new()
        .access_mode(DELETE | FILE_READ_ATTRIBUTES)
        .share_mode(FILE_SHARE_READ | FILE_SHARE_WRITE)
        .custom_flags(FILE_FLAG_OPEN_REPARSE_POINT)
        .open(dest)?;
    if identity(&staged)? != identity(&dest)? {
        return Err(io::Error::other("Output was replaced"));
    }
    let disposition = FILE_DISPOSITION_INFO { DeleteFile: true };
    // This marks the verified link for deletion when its handle closes.
    let ok = unsafe {
        SetFileInformationByHandle(
            dest.as_raw_handle(),
            FileDispositionInfo,
            std::ptr::from_ref(&disposition).cast(),
            size_of::<FILE_DISPOSITION_INFO>() as u32,
        )
    };
    if ok == 0 {
        return Err(io::Error::last_os_error());
    }
    Ok(())
}

fn publish(files: &[PendingFile], cancelled: &AtomicBool) -> Result<()> {
    for (index, file) in files.iter().enumerate() {
        // Linking on the same filesystem publishes complete data with an atomic no-clobber check.
        let publish_one =
            check_cancelled(cancelled).and_then(|()| Ok(fs::hard_link(&file.staged, &file.dest)?));
        if let Err(error) = publish_one {
            let mut retained = Vec::new();
            for prior in &files[..index] {
                // Roll back only links that still point to this request's staged inode.
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    let same = fs::symlink_metadata(&prior.dest)
                        .ok()
                        .zip(fs::metadata(&prior.staged).ok())
                        .is_some_and(|(a, b)| (a.dev(), a.ino()) == (b.dev(), b.ino()));
                    if same && fs::remove_file(&prior.dest).is_ok() {
                        continue;
                    }
                }
                #[cfg(windows)]
                if remove_published_link(&prior.staged, &prior.dest).is_ok() {
                    continue;
                }
                retained.push(prior.dest.display().to_string());
            }
            bail!(
                "Could not publish {}: {error}. Earlier outputs remaining: {retained:?}",
                file.dest.display()
            );
        }
    }
    Ok(())
}

type Pick = Option<usize>;

fn population_id(project: &Project, target: Option<&Reference>) -> Result<Pick> {
    match target {
        None => Ok(project.selected),
        Some(Reference::Name(name)) if name == "active" => Ok(project.selected),
        Some(Reference::Name(name)) if name == "root" => Ok(None),
        Some(Reference::Id(id)) => {
            ensure!(*id < project.gates.len(), "Unknown gate ID {id}");
            Ok(Some(*id))
        }
        Some(Reference::Name(name)) => {
            let mut hits = project
                .gates
                .iter()
                .enumerate()
                .filter(|(_, g)| g.name == *name);
            let (id, _) = hits
                .next()
                .with_context(|| format!("Unknown gate {name:?}"))?;
            ensure!(
                hits.next().is_none(),
                "Ambiguous gate name {name:?}; use its numeric ID"
            );
            Ok(Some(id))
        }
    }
}

fn signature_id(project: &Project, target: &Reference) -> Result<usize> {
    match target {
        Reference::Id(id) => {
            ensure!(*id < project.sets.len(), "Unknown signature ID {id}");
            Ok(*id)
        }
        Reference::Name(name) => project
            .sets
            .iter()
            .position(|s| s.name == *name)
            .with_context(|| format!("Unknown signature {name:?}; use list_signatures")),
    }
}

fn species(project: &Project, filter: Option<String>) -> Result<String> {
    let name = filter.unwrap_or_else(|| library::species_from_symbols(&project.matrix).into());
    ensure!(
        ["All", "Human", "Mouse"].contains(&name.as_str()),
        "species must be All, Human, or Mouse"
    );
    Ok(name)
}

fn pop_name(id: Pick) -> Value {
    id.map_or_else(|| json!("root"), |i| json!(i))
}

fn set_name(name: &str) -> Result<()> {
    ensure!(
        !name.trim().is_empty() && !name.contains(['\t', '\n', '\r']),
        "Provide a nonempty single-line name"
    );
    Ok(())
}

fn write_library(path: &Path, sets: &[&Signature]) -> Result<()> {
    let mut out = BufWriter::new(fs::File::create(path)?);
    for s in sets {
        ensure!(
            std::iter::once(&s.name)
                .chain(std::iter::once(&s.source))
                .chain(&s.genes)
                .all(|s| !s.contains(['\t', '\n', '\r'])),
            "GMT fields cannot include tabs or line breaks"
        );
        writeln!(out, "{}\t{}\t{}", s.name, s.source, s.genes.join("\t"))?;
    }
    out.flush()?;
    Ok(())
}

/// Match the shipped catalogue against the saved project before ranking. GMT
/// copies can carry the same source string, and project IDs need not match catalogue IDs.
fn ranked_signatures(
    p: &Project,
    pop: &Population,
    species: &str,
    catalog_only: bool,
) -> Vec<library::Suggestion> {
    if !catalog_only {
        return library::suggest_for_species(&p.sets, pop, &p.matrix, species);
    }
    let ids = library::built_in_matches(&p.matrix, &p.sets);
    let sets: Vec<_> = ids.iter().map(|&id| p.sets[id].clone()).collect();
    let mut ranked = library::suggest_for_species(&sets, pop, &p.matrix, species);
    for r in &mut ranked {
        r.id = ids[r.id];
    }
    ranked
}

struct Columns {
    id: Pick,
    population: Population,
    values: HashMap<(usize, bool), Vec<f64>>,
}

struct Session {
    project: Project,
    columns: Option<Columns>,
    reasons: HashMap<usize, String>,
    last_suggestions: Vec<usize>,
}

impl Session {
    fn population(&mut self, id: Pick) -> &mut Columns {
        if !self.columns.as_ref().is_some_and(|c| c.id == id) {
            self.columns = Some(Columns {
                id,
                population: Population::new(&self.project.matrix, self.project.rows(id)),
                values: HashMap::new(),
            });
        }
        self.columns.as_mut().unwrap()
    }

    fn score(&mut self, id: Pick, ids: &[usize], scaled: bool) -> Result<()> {
        self.population(id);
        let c = self.columns.as_mut().unwrap();
        ensure!(
            c.population.rows.len() >= 2,
            "Scoring needs at least two cells in the selected population"
        );
        let mut missing = Vec::new();
        for &i in ids {
            if !c.values.contains_key(&(i, scaled)) && !missing.contains(&i) {
                missing.push(i)
            }
        }
        if !missing.is_empty() {
            let genes: Vec<_> = missing
                .iter()
                .map(|&i| self.project.sets[i].genes.as_slice())
                .collect();
            let scored = c.population.scores_many(&genes, scaled);
            c.values.extend(
                missing
                    .into_iter()
                    .zip(scored)
                    .map(|(i, v)| ((i, scaled), v)),
            );
        }
        Ok(())
    }

    fn inspect(&self) -> Value {
        let p = &self.project;
        let gates: Vec<_> = p
            .gates
            .iter()
            .enumerate()
            .map(|(id, g)| {
                let mut gate = json!({
                    "id":id, "name":g.name, "parent":pop_name(g.parent), "cells":g.rows.len(),
                    "x":p.sets[g.x].name, "y":p.sets[g.y].name, "region":describe_region(&g.region)
                });
                if let Region::Volume(v) = &g.region {
                    gate["z"] = json!(p.sets[v.z].name);
                }
                gate
            })
            .collect();
        let prep = p.preparation.as_ref().map(|r| json!({
            "options":r.options, "input_cells":r.input_cells, "retained_cells":r.retained_cells,
            "input_genes":r.input_genes, "output_genes":r.output_genes, "diffusion_steps":r.diffusion_steps
        }));
        json!({"dataset":p.matrix.name,"cells":p.matrix.ids.len(),"genes":p.matrix.genes.len(),
            "species":library::species_from_symbols(&p.matrix),"signature_count":p.sets.len(),
            "population":pop_name(p.selected),"gates":gates,"preparation":prep,"view_3d":p.view_3d})
    }

    fn step(&mut self, step: Step, output: Option<&PendingFile>) -> Result<Value> {
        match step {
            Step::Open { .. } | Step::PrepareCounts { .. } => {
                bail!("Start a separate request to load another dataset")
            }
            Step::Inspect {} => Ok(self.inspect()),
            Step::Select { population } => {
                let id = population_id(&self.project, Some(&population))?;
                if let Some(old_axes) = self.project.axes {
                    self.project.set_axes_for(self.project.selected, old_axes);
                }
                self.project.selected = id;
                self.project.axes = self.project.axes_for(id);
                Ok(json!({"population":pop_name(id),"cells":self.project.rows(id).len()}))
            }
            Step::ListSignatures {
                species: kind,
                query,
                offset,
                limit,
                gmt: _,
            } => {
                let kind = species(&self.project, kind)?;
                let query = query.unwrap_or_default().to_lowercase();
                let eligible: Vec<_> = self
                    .project
                    .sets
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| {
                        s.accepts_species(&kind)
                            && (s.name.to_lowercase().contains(&query)
                                || s.source.to_lowercase().contains(&query)
                                || s.genes.iter().any(|g| g.eq_ignore_ascii_case(&query)))
                    })
                    .collect();
                let page: Vec<_> = eligible
                    .iter()
                    .skip(offset.unwrap_or(0))
                    .take(limit.unwrap_or(50))
                    .copied()
                    .collect();
                if let Some(file) = output {
                    let sets = page.iter().map(|(_, s)| *s).collect::<Vec<_>>();
                    write_library(&file.staged, &sets)?;
                }
                let entries: Vec<_> = page
                    .iter()
                    .map(|(id, set)| {
                        json!({
                            "id": id,
                            "name": set.name,
                            "source": set.source,
                            "gene_count": set.genes.len(),
                            "genes": set.genes,
                            "cross_study_validation": library::cross_study_validation(set),
                            "t_cell_evidence": library::t_cell_evidence(set),
                            "t_cell_calibration": library::t_cell_calibration(set)
                        })
                    })
                    .collect();
                Ok(json!({"species":kind,"total":eligible.len(),"signatures":entries}))
            }
            Step::ImportSignatures { path, prefix } => {
                let mut sets = library::read_sets(&path)?;
                if let Some(prefix) = prefix {
                    set_name(&prefix)?;
                    for s in &mut sets {
                        s.name.insert_str(0, &prefix);
                    }
                }
                let start = self.project.sets.len();
                self.project.insert_sets(sets)?;
                Ok(
                    json!({"added":(start..self.project.sets.len()).map(|id|json!({"id":id,"name":self.project.sets[id].name})).collect::<Vec<_>>()}),
                )
            }
            Step::AddMissingDefaults {} => {
                let added = self
                    .project
                    .add_missing_defaults()?
                    .map(|id| json!({"id":id,"name":self.project.sets[id].name}))
                    .collect::<Vec<_>>();
                Ok(json!({"added_count":added.len(),"added":added}))
            }
            Step::AddAtlasReference { signature } => {
                let target = signature_id(&self.project, &signature)?;
                let (id, created) = self.project.add_atlas_reference(target)?;
                let set = &self.project.sets[id];
                Ok(
                    json!({"id":id,"name":set.name,"source":set.source,"gene_count":set.genes.len(),"target":target,"created":created}),
                )
            }
            Step::DefineSignature {
                name,
                genes,
                source,
            } => {
                set_name(&name)?;
                let mut seen = HashSet::new();
                ensure!(
                    !genes.is_empty()
                        && genes.iter().all(|g| !g.trim().is_empty()
                            && !g.contains(['\t', '\n', '\r'])
                            && seen.insert(g)),
                    "Provide a nonempty list of unique gene symbols"
                );
                let id = self.project.sets.len();
                self.project.insert_sets(vec![Signature {
                    name: name.clone(),
                    genes,
                    source: source.unwrap_or_else(|| "Custom".into()),
                }])?;
                Ok(json!({"id":id,"name":name}))
            }
            Step::Suggest {
                catalog_only,
                population,
                species: kind,
                limit,
                gmt: _,
            } => {
                let id = population_id(&self.project, population.as_ref())?;
                let kind = species(&self.project, kind)?;
                self.population(id);
                let pop = &self.columns.as_ref().unwrap().population;
                ensure!(
                    pop.rows.len() >= 2,
                    "Suggestions require at least two cells"
                );
                let p = &self.project;
                let ranked = ranked_signatures(p, pop, &kind, catalog_only);
                let axes = library::suggested_axes(&p.sets, &ranked, pop, &kind);
                let mut sets = Vec::new();
                let mut hits = Vec::new();
                self.last_suggestions.clear();
                for (index, r) in ranked.iter().take(limit.unwrap_or(10)).enumerate() {
                    let s = &p.sets[r.id];
                    sets.push(s);
                    self.last_suggestions.push(r.id);
                    hits.push(json!({"id":r.id,"name":s.name,"source":s.source,"rank":r.rank,
                        "marker_count":s.genes.len(),"matched":r.matched,"coverage": r.matched as f64/s.genes.len() as f64,
                        "position":index+1, "mean_detection":r.support,"coexpression":r.coherence,
                        "enrichment":r.enrichment,"supporting_markers":r.supporting_markers,
                        "neighborhood_fraction":r.neighborhood_fraction,"redundancy":r.redundancy,
                        "sampled_cells":r.sampled_cells,"cross_study_validation":library::cross_study_validation(s),
                        "variable_markers":s.genes.iter().filter(|g|pop.contains_gene(g)).collect::<Vec<_>>()}));
                }
                if let Some(file) = output {
                    write_library(&file.staged, &sets)?;
                }
                Ok(
                    json!({"population":pop_name(id),"species":kind,"catalog_only":catalog_only,
                    "ranking_method":"neighborhood_enrichment_v1","suggestions":hits,"axes":axes}),
                )
            }
            Step::Score {
                population,
                signatures,
                scaled,
                csv: _,
            } => {
                let id = population_id(&self.project, population.as_ref())?;
                let ids = match signatures {
                    ScoreSets::List(references) => {
                        ensure!(!references.is_empty(), "Request at least one signature");
                        references
                            .iter()
                            .map(|s| signature_id(&self.project, s))
                            .collect::<Result<Vec<_>>>()?
                    }
                    ScoreSets::Suggested(SuggestionRef::LastSuggestions) => {
                        ensure!(
                            !self.last_suggestions.is_empty(),
                            "No previous suggestions; run suggest and select at least one eligible signature"
                        );
                        self.last_suggestions.clone()
                    }
                };
                ensure!(
                    ids.iter().collect::<HashSet<_>>().len() == ids.len(),
                    "Duplicate score columns"
                );
                let scaled = scaled.unwrap_or(true);
                self.score(id, &ids, scaled)?;
                let c = self.columns.as_ref().unwrap();
                let columns: Vec<_> = ids
                    .iter()
                    .map(|i| {
                        (
                            self.project.sets[*i].name.as_str(),
                            c.values[&(*i, scaled)].as_slice(),
                        )
                    })
                    .collect();
                self.project.export_members(
                    &output.unwrap().staged,
                    &c.population.rows,
                    &columns,
                )?;
                Ok(
                    json!({"population":pop_name(id),"cells":c.population.rows.len(),"scaled":scaled,
                    "columns":columns.iter().map(|(name,v)|json!({"name":name,"undefined":v.iter().filter(|x|!x.is_finite()).count()})).collect::<Vec<_>>()}),
                )
            }
            Step::ApplyCalibratedGate { signature, name } => {
                let id = signature_id(&self.project, &signature)?;
                let calibration = library::t_cell_calibration(&self.project.sets[id])
                    .context("No donor calibration for this exact signature definition")?;
                self.score(None, &[id], true)?;
                ensure!(
                    self.columns.as_ref().unwrap().values[&(id, true)]
                        .iter()
                        .any(|v| v.is_finite()),
                    "The signature has no finite scaled scores at the root"
                );
                let mut receipt = self.step(
                    Step::Gate {
                        name,
                        parent: Some(Reference::Name("root".into())),
                        x: signature,
                        y: None,
                        z: None,
                        region: Geometry::Interval {
                            bounds: [calibration.threshold, 1.],
                        },
                        reason: Some(format!(
                            "Single-cell calibration, {}. Root scaled score ≥ {}",
                            calibration.source, calibration.threshold
                        )),
                    },
                    None,
                )?;
                receipt["t_cell_calibration"] = json!(calibration);
                Ok(receipt)
            }
            Step::Gate {
                name,
                parent,
                x,
                y,
                z,
                region,
                reason,
            } => {
                let parent = population_id(&self.project, parent.as_ref())?;
                self.project.validate_gate_name(parent, None, &name)?;
                let x = signature_id(&self.project, &x)?;
                let z = z
                    .as_ref()
                    .map(|axis| signature_id(&self.project, axis))
                    .transpose()?;
                let region = region.region(z)?;
                let y = match (&region, y) {
                    (Region::Interval(_), None) => x,
                    (Region::Interval(_), Some(_)) => bail!("An interval uses only x; omit y"),
                    (_, Some(y)) => signature_id(&self.project, &y)?,
                    (_, None) => bail!("This gate requires y"),
                };
                self.score(parent, &[x, y, z.unwrap_or(x)], true)?;
                let c = self.columns.as_ref().unwrap();
                let (xs, ys) = (&c.values[&(x, true)], &c.values[&(y, true)]);
                let rows = match &region {
                    Region::Volume(v) => {
                        v.members(&c.population.rows, [xs, ys, &c.values[&(v.z, true)]])?
                    }
                    _ => region.members(&c.population.rows, xs, ys)?,
                };
                let id = self.project.gates.len();
                let cells = rows.len();
                if let Some(reason) = &reason {
                    set_name(reason)?;
                    self.reasons.insert(id, reason.clone());
                }
                if z.is_none() {
                    self.project.set_axes_for(parent, [x, y]);
                }
                self.project.gates.push(Gate {
                    name: name.clone(),
                    parent,
                    x,
                    y,
                    region,
                    rows,
                });
                Ok(
                    json!({"id":id,"name":name,"parent":pop_name(parent),"parent_cells":c.population.rows.len(),"cells":cells,"reason":reason}),
                )
            }
            Step::Derive {
                population,
                reference,
                name,
                limit,
                gmt: _,
            } => {
                set_name(&name)?;
                let id = population_id(&self.project, population.as_ref())?
                    .context("Select a gate to derive a signature")?;
                let gate = &self.project.gates[id];
                let cells = gate.rows.len();
                let reference = reference
                    .as_ref()
                    .map(|r| {
                        population_id(&self.project, Some(r))?
                            .context("The comparison must be a saved sibling gate")
                    })
                    .transpose()?;
                let contrast = self
                    .project
                    .derive_markers(id, reference, limit.unwrap_or(30))?;
                let mut source = contrast.source;
                if let Some(reason) = self.reasons.get(&id) {
                    source.push_str(" · ");
                    source.push_str(reason);
                }
                let derived = Signature {
                    name: name.clone(),
                    source: source.clone(),
                    genes: contrast.markers.iter().map(|m| m.gene.clone()).collect(),
                };
                if let Some(file) = output {
                    write_library(&file.staged, &[&derived])?;
                }
                let sig = self.project.sets.len();
                self.project.insert_sets(vec![derived])?;
                Ok(
                    json!({"id":sig,"name":name,"population":id,"selected_cells":cells,
                    "reference":reference,"comparison_cells":contrast.comparison_cells,"excluded_overlap":contrast.excluded_overlap,
                    "source":source,"markers":contrast.markers}),
                )
            }
            Step::Members { population, csv: _ } => {
                let id = population_id(&self.project, population.as_ref())?;
                let rows = self.project.rows(id);
                self.project
                    .export_members(&output.unwrap().staged, &rows, &[])?;
                Ok(json!({"population":pop_name(id),"cells":rows.len()}))
            }
            Step::QcExport { csv: _ } => {
                let report = self
                    .project
                    .preparation
                    .as_ref()
                    .context("This dataset has no preprocessing report; use prepare_counts")?;
                workflow::write_qc(report, &output.unwrap().staged)?;
                Ok(json!({"input_cells":report.input_cells,"retained_cells":report.retained_cells}))
            }
            Step::Save { path: _ } => {
                self.project.save(&output.unwrap().staged)?;
                Ok(
                    json!({"population":pop_name(self.project.selected),"gates":self.project.gates.len(),"signatures":self.project.sets.len()}),
                )
            }
        }
    }
}

/// Evaluate a versioned request against one in-memory project. Paths are relative to the process CWD.
pub fn execute(request: Value) -> Result<Value> {
    execute_cancellable(request, &AtomicBool::new(false))
}

pub fn execute_cancellable(request: Value, cancelled: &AtomicBool) -> Result<Value> {
    check_cancelled(cancelled)?;
    let request: Request = serde_json::from_value(request).context("Invalid agent request")?;
    ensure!(
        request.api_version == 1,
        "Unsupported api_version {}; expected 1",
        request.api_version
    );
    ensure!(
        !request.steps.is_empty(),
        "Provide at least one step, starting with open or prepare_counts"
    );
    let mut files = Vec::new();
    let mut pending = HashMap::new();
    let mut destinations = HashSet::new();
    for (index, step) in request.steps.iter().enumerate() {
        check_cancelled(cancelled)?;
        if let Some((path, ext)) = step.output() {
            let file = PendingFile::new(path, ext).with_context(|| {
                format!(
                    "Step {} ({}): output {}",
                    index + 1,
                    step.name(),
                    path.display()
                )
            })?;
            ensure!(
                destinations.insert(file.dest.clone()),
                "Step {} repeats output {}",
                index + 1,
                file.dest.display()
            );
            pending.insert(index, files.len());
            files.push(file);
        }
    }
    let mut steps = request.steps.into_iter();
    let first = steps.next().unwrap();
    check_cancelled(cancelled)?;
    let op = first.name();
    let project = (match first {
        Step::Open { path } => {
            Project::open(&path).with_context(|| format!("Opening {}", path.display()))
        }
        Step::PrepareCounts { path, options } => workflow::prepare_counts(&path, &options)
            .with_context(|| format!("Preparing {}", path.display())),
        _ => bail!("Step 1 must be open or prepare_counts"),
    })
    .with_context(|| format!("Step 1 ({op})"))?;
    let mut session = Session {
        project,
        columns: None,
        reasons: HashMap::new(),
        last_suggestions: Vec::new(),
    };
    let mut first = session.inspect();
    first["op"] = json!(op);
    let mut results = vec![first];
    for (index, step) in steps.enumerate() {
        check_cancelled(cancelled)?;
        let op = step.name();
        let file = pending.get(&(index + 1)).map(|&slot| &files[slot]);
        let mut result = session
            .step(step, file)
            .with_context(|| format!("Step {} ({op})", index + 2))?;
        result["op"] = json!(op);
        if let Some(file) = file {
            result["output"] = json!(file.dest);
        }
        results.push(result);
    }
    check_cancelled(cancelled)?;
    publish(&files, cancelled)?;
    Ok(
        json!({"api_version":1,"results":results,"outputs":files.iter().map(|f|&f.dest).collect::<Vec<_>>()}),
    )
}

fn object(fields: Vec<(&str, Value)>, required: &[&str]) -> Value {
    let properties: serde_json::Map<String, Value> = fields
        .into_iter()
        .map(|(key, value)| (key.into(), value))
        .collect();
    json!({"type":"object","properties":properties,"required":required,"additionalProperties":false})
}

fn tagged<'a>(
    tag: &'a str,
    name: &str,
    description: &str,
    mut fields: Vec<(&'a str, Value)>,
    required: &[&str],
) -> Value {
    fields.push((tag, json!({"const":name})));
    let mut keys = required.to_vec();
    keys.push(tag);
    let mut value = object(fields, &keys);
    value["description"] = json!(description);
    value
}

/// JSON Schema 2020-12, shared by the direct CLI and MCP tool discovery.
pub fn schema() -> Value {
    let text = || json!({"type":"string","minLength":1});
    let path = || json!({"type":"string","minLength":1,"description":"Filesystem path relative to the working directory or absolute."});
    let id = || json!({"$ref":"#/$defs/id"});
    let population = || json!({"$ref":"#/$defs/population"});
    let kind = || json!({"type":"string","enum":["All","Human","Mouse"],"description":"Default inferred from gene symbols, or All if ambiguous."});
    let boolean = || json!({"type":"boolean"});
    let count = || json!({"type":"integer","minimum":0});
    let array = |item: Value| json!({"type":"array","minItems":1,"uniqueItems":true,"items":item});
    let coordinates =
        |n: usize| json!({"type":"array","minItems":n,"maxItems":n,"items":{"type":"number"}});
    let make = |name, description, fields, required: &[&str]| {
        tagged("op", name, description, fields, required)
    };
    let options = object(
        vec![
            ("qc", json!({"type":"boolean","default":true})),
            ("normalize", json!({"type":"boolean","default":true})),
            ("magic", json!({"type":"boolean","default":true})),
            (
                "seed",
                json!({"type":"integer","minimum":-2147483647,"maximum":2147483647,"default":1}),
            ),
        ],
        &[],
    );
    let shapes = vec![
        tagged(
            "shape",
            "box",
            "Inclusive x and y bounds [xmin,xmax,ymin,ymax].",
            vec![("bounds", coordinates(4))],
            &["bounds"],
        ),
        tagged(
            "shape",
            "ellipse",
            "Ellipse defined by [xmin,xmax,ymin,ymax].",
            vec![("bounds", coordinates(4))],
            &["bounds"],
        ),
        tagged(
            "shape",
            "interval",
            "Inclusive x score interval [low,high]; omit y.",
            vec![("bounds", coordinates(2))],
            &["bounds"],
        ),
        tagged(
            "shape",
            "below_both",
            "Both scores must be strictly below [x_threshold,y_threshold].",
            vec![("bounds", coordinates(2))],
            &["bounds"],
        ),
        tagged(
            "shape",
            "polygon",
            "Ordered [x,y] vertices in signature score coordinates.",
            vec![(
                "points",
                json!({"type":"array","minItems":3,"items":coordinates(2)}),
            )],
            &["points"],
        ),
        tagged(
            "shape",
            "prism",
            "A polygon drawn in a frozen 3D projection. Subtract 0.5 from each scaled X/Y/Z score, then take dot products with the orthonormal right and up vectors for footprint coordinates. Depth is the dot product with right cross up. Omit depth to include the full thickness. Footprint edges and depth limits are inclusive.",
            vec![
                ("right", coordinates(3)),
                ("up", coordinates(3)),
                (
                    "footprint",
                    json!({"type":"array","minItems":3,"items":coordinates(2)}),
                ),
                ("depth", coordinates(2)),
            ],
            &["right", "up", "footprint"],
        ),
    ];
    let mut gate = make(
        "gate",
        "Save original cell membership against scaled signature axes in its parent. The name must be unique within the parent. For a nested gate, set parent to the previous gate's ID or name. Optional reason is recorded in the receipt and same-session derived provenance. Active selection stays unchanged.",
        vec![
            ("parent", population()),
            ("name", text()),
            ("x", id()),
            ("y", id()),
            ("z", id()),
            ("region", json!({"$ref":"#/$defs/region"})),
            ("reason", text()),
        ],
        &["name", "x", "region"],
    );
    gate["allOf"] = json!([
        {
            "if":{"properties":{"region":{"properties":{"shape":{"const":"prism"}}}}},
            "then":{"required":["z"]},"else":{"not":{"required":["z"]}}
        },
        {
            "if":{"properties":{"region":{"properties":{"shape":{"const":"interval"}}}}},
            "then":{"not":{"required":["y"]}},"else":{"required":["y"]}
        }
    ]);
    let loaders = vec![
        make(
            "open",
            "Open an expression CSV/TSV, 10x folder as supplied, or .seqstudio project.",
            vec![("path", path())],
            &["path"],
        ),
        make(
            "prepare_counts",
            "Load a raw 10x folder. Selected QC, normalization and MAGIC steps run before following operations.",
            vec![("path", path()), ("options", options)],
            &["path"],
        ),
    ];
    let operations = vec![
        make(
            "inspect",
            "List dataset dimensions, preprocessing summary, active population and gate IDs.",
            vec![],
            &[],
        ),
        make(
            "list_signatures",
            "Page through catalog and custom signatures. Search cell type, tissue, source or exact gene symbol. The t_cell_calibration field reports available single-cell cutoffs and held-out donor performance. Optional GMT contains precisely the returned page.",
            vec![
                ("query", json!({"type":"string"})),
                ("species", kind()),
                ("offset", count()),
                ("limit", count()),
                ("gmt", path()),
            ],
            &[],
        ),
        make(
            "import_signatures",
            "Append sets from GMT or a signature TSV. An optional literal prefix is prepended to each imported name to avoid collisions. Gene symbols and source fields are preserved.",
            vec![("path", path()), ("prefix", text())],
            &["path"],
        ),
        make(
            "add_missing_defaults",
            "Append current built-in signatures whose exact names are absent. Existing signature IDs, definitions and gates are preserved. Returns added_count and the added names and IDs.",
            vec![],
            &[],
        ),
        make(
            "add_atlas_reference",
            "Add the original PanglaoDB comparison axis for a validated signature, or reuse its existing project ID. The separately named reference can be scored or gated and is excluded from catalog-only suggestions.",
            vec![("signature", id())],
            &["signature"],
        ),
        make(
            "define_signature",
            "Append an inline set; gene names are case sensitive when scored.",
            vec![
                ("name", text()),
                ("genes", array(text())),
                ("source", text()),
            ],
            &["name", "genes"],
        ),
        make(
            "select",
            "Make root or an existing gate the active population; omitted populations in following steps use this selection.",
            vec![("population", population())],
            &["population"],
        ),
        make(
            "suggest",
            "Rank signatures from expression in the selected population without cell labels. Returns a 1-based position, ranking evidence, enriched markers and suggested axis IDs. The optional GMT contains the suggested sets in order.",
            vec![
                ("population", population()),
                ("species", kind()),
                (
                    "catalog_only",
                    json!({"type":"boolean","default":false,"description":"Limit ranking to the original, unmodified built-in signatures. Excludes imported copies and gate-derived sets."}),
                ),
                ("limit", count()),
                ("gmt", path()),
            ],
            &[],
        ),
        make(
            "score",
            "Score the requested existing sets in order. With scaled=true (default) normalize each signature within the specified population. CSV preserves original barcodes and represents undefined scores as NaN.",
            vec![
                ("population", population()),
                (
                    "signatures",
                    json!({"oneOf":[array(id()),{"const":"last_suggestions"}],"description":"Explicit signature IDs or names, or last_suggestions for the filtered top signatures from the most recent suggest step."}),
                ),
                ("scaled", boolean()),
                ("csv", path()),
            ],
            &["signatures", "csv"],
        ),
        make(
            "apply_calibrated_gate",
            "Apply the full-cohort single-cell cutoff to this signature's scaled root scores, using an inclusive interval up to 1. Preserves the active population. Use list_signatures to inspect calibration cohorts and held-out precision and recall. The new name must be unique at root.",
            vec![("signature", id()), ("name", text())],
            &["signature", "name"],
        ),
        gate,
        make(
            "derive",
            "Derive ranked positive markers against the remaining cells of the target's parent or an explicit sibling gate. Shared cells are excluded from the comparison group. Each marker includes the mean expression and nonzero fraction in each group. Appends the named signature and optionally writes GMT. Default marker limit 30.",
            vec![
                ("population", population()),
                (
                    "reference",
                    json!({"oneOf":[{"type":"integer","minimum":0},{"type":"string","minLength":1}],"description":"Saved sibling gate ID or unambiguous name. Omission uses the remaining cells of the immediate parent."}),
                ),
                ("name", text()),
                ("limit", json!({"type":"integer","minimum":1})),
                ("gmt", path()),
            ],
            &["name"],
        ),
        make(
            "members",
            "Write original barcodes for a population to a new one-column CSV.",
            vec![("population", population()), ("csv", path())],
            &["csv"],
        ),
        make(
            "qc_export",
            "Write the per-barcode QC table from a prepared project as CSV.",
            vec![("csv", path())],
            &["csv"],
        ),
        make(
            "save",
            "Save the analyzed matrix, signature library, gates and active population to a new .seqstudio file.",
            vec![("path", path())],
            &["path"],
        ),
    ];
    let mut schema = object(
        vec![
            ("api_version", json!({"const":1})),
            (
                "steps",
                json!({"type":"array","minItems":1,"prefixItems":[{"oneOf":loaders}],"items":{"oneOf":operations}}),
            ),
        ],
        &["api_version", "steps"],
    );
    schema["$schema"] = json!("https://json-schema.org/draft/2020-12/schema");
    schema["title"] = json!("Seqtometry Studio workflow");
    schema["description"] = json!(
        "Load one dataset, then execute steps in order in memory. All output paths must be new and distinct. Outputs are published after every step succeeds. A subsequent step may use a gate or signature added in memory. Input files must exist before the run."
    );
    schema["$defs"] = json!({
        "id":{"oneOf":[{"type":"integer","minimum":0},{"type":"string","minLength":1}],"description":"Project-local zero-based signature ID or exact signature name."},
        "population":{"oneOf":[{"type":"integer","minimum":0},{"type":"string","minLength":1}],"description":"Project-local zero-based gate ID, unambiguous gate name, root or active. Omission means active."},
        "region":{"oneOf":shapes}
    });
    schema
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture(dir: &Path) -> PathBuf {
        let matrix = dir.join("data.csv");
        fs::write(&matrix, "cell,A,B,C,D,E\nc0,10,9,1,1,0\nc1,9,10,2,1,0\nc2,1,1,10,8,0\nc3,1,2,8,10,1\nc4,2,1,9,9,9\nc5,11,8,1,2,2\n").unwrap();
        matrix
    }

    #[test]
    fn nested_prism_matches_independent_depth_interval_and_replays_after_open() {
        let tmp = tempfile::tempdir().unwrap();
        let matrix = fixture(tmp.path());
        let saved = tmp.path().join("volume.seqstudio");
        let out = tmp.path().join("volume.csv");
        let replayed_members = tmp.path().join("replay.csv");
        let projected = json!({"shape":"prism","right":[1.,0.,0.],"up":[0.,1.,0.],
            "footprint":[[-0.5,-0.5],[0.5,-0.5],[0.5,0.5],[-0.5,0.5]],"depth":[0.25,0.5]});
        execute(json!({"api_version":1,"steps":[
            {"op":"open","path":matrix},
            {"op":"define_signature","name":"AB","genes":["A","B"]},
            {"op":"define_signature","name":"A only","genes":["A"]},
            {"op":"define_signature","name":"B only","genes":["B"]},
            {"op":"define_signature","name":"C only","genes":["C"]},
            {"op":"gate","name":"Parent","x":"AB","region":{"shape":"interval","bounds":[0.5,1]}},
            {"op":"select","population":"Parent"},
            {"op":"gate","name":"Top depth","x":"A only","y":"B only","z":"C only","region":projected},
            {"op":"gate","name":"Control","x":"C only","region":{"shape":"interval","bounds":[0.75,1]}},
            {"op":"members","population":"Top depth","csv":out},
            {"op":"save","path":saved}
        ]})).unwrap();
        let project = Project::open(&saved).unwrap();
        assert_eq!(project.selected, Some(0));
        assert_eq!(project.gates[0].rows, [0, 1, 5]);
        assert_eq!(project.gates[1].parent, Some(0));
        let members = &project.gates[1].rows;
        assert!(!members.is_empty() && members.len() < 3);
        assert_eq!(*members, project.gates[2].rows);
        assert_eq!(
            fs::read_to_string(&out)
                .unwrap()
                .lines()
                .skip(1)
                .collect::<Vec<_>>(),
            members
                .iter()
                .map(|&row| project.matrix.ids[row].as_str())
                .collect::<Vec<_>>()
        );
        let reopened =
            execute(json!({"api_version":1,"steps":[{"op":"open","path":saved},{"op":"inspect"}]}))
                .unwrap();
        let gate = &reopened["results"][1]["gates"][1];
        assert_eq!(gate["region"], projected);
        let replay = execute(json!({"api_version":1,"steps":[{"op":"open","path":saved},
            {"op":"gate","name":"Replay","parent":gate["parent"],"x":gate["x"],"y":gate["y"],
                "z":gate["z"],"region":gate["region"]},
            {"op":"members","population":"Replay","csv":replayed_members}]}))
        .unwrap();
        assert_eq!(replay["results"][1]["cells"], members.len());
        assert_eq!(fs::read(replayed_members).unwrap(), fs::read(out).unwrap());
    }

    #[test]
    fn invalid_prism_does_not_publish_staged_outputs() {
        let tmp = tempfile::tempdir().unwrap();
        let path = fixture(tmp.path());
        let saved = tmp.path().join("untouched.seqstudio");
        let mut gate = json!({"op":"gate","name":"Volume","x":0,"y":1,"z":2,
            "region":{"shape":"prism","right":[1,0,0],"up":[0,1,0],"footprint":[[0,0],[1,0],[0,1]]}});
        for field in ["z", "y"] {
            let mut invalid = gate.clone();
            invalid.as_object_mut().unwrap().remove(field);
            assert!(
                execute(json!({"api_version":1,"steps":[{"op":"open","path":path},
                {"op":"save","path":saved},invalid]}))
                .is_err()
            );
        }
        gate["region"]["up"] = json!([1, 0, 0]);
        assert!(
            execute(json!({"api_version":1,"steps":[{"op":"open","path":path},
            {"op":"save","path":saved},gate]}))
            .is_err()
        );
        gate["region"] = json!({"shape":"box","bounds":[0,1,0,1]});
        assert!(
            execute(json!({"api_version":1,"steps":[{"op":"open","path":path},
            {"op":"save","path":saved},gate]}))
            .is_err()
        );
        assert!(!saved.exists());
    }

    #[test]
    fn agent_workflow_scores_gates_derives_and_reopens() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let counts = fixture(d);
        let project = d.join("result.seqstudio");
        let csv = d.join("scores.csv");
        let markers = d.join("derived.gmt");
        let candidates = d.join("suggested.gmt");
        let members = d.join("barcodes.csv");
        let r=execute(json!({"api_version":1,"steps":[
            {"op":"open","path":counts},
            {"op":"define_signature","name":"AB","genes":["A","B"]},
            {"op":"define_signature","name":"CD","genes":["C","D"]},
            {"op":"suggest","species":"All","limit":2,"gmt":candidates},
            {"op":"score","signatures":["AB","CD"],"csv":csv},
            {"op":"gate","name":"AB high","x":"AB","region":{"shape":"interval","bounds":[0.5,1.0]},"reason":"High AB expression"},
            {"op":"derive","population":"AB high","name":"AB gate markers","gmt":markers,"limit":3},
            {"op":"gate","parent":"AB high","name":"both finite","x":"AB","y":"CD","region":{"shape":"below_both","bounds":[1.01,1.01]}},
            {"op":"select","population":1},
            {"op":"members","csv":members},
            {"op":"save","path":project}
        ]})).unwrap();
        let steps = r["results"].as_array().unwrap();
        assert_eq!(steps[4]["cells"], 6);
        assert_eq!(steps[5]["cells"], 3);
        assert_eq!(steps[6]["comparison_cells"], 3);
        assert_eq!(steps[7]["parent"], 0);
        assert_eq!(steps[8]["population"], 1);
        assert!(
            fs::read_to_string(markers)
                .unwrap()
                .contains("High AB expression")
        );
        assert!(fs::read_to_string(candidates).unwrap().contains("AB"));
        assert_eq!(fs::read_to_string(csv).unwrap().lines().count(), 7);
        let p = Project::open(&project).unwrap();
        assert_eq!(p.selected, Some(1));
        assert_eq!(p.gates[0].rows, [0, 1, 5]);
        assert_eq!(p.gates[1].parent, Some(0));
        let ids = fs::read_to_string(members).unwrap();
        assert_eq!(
            ids.lines().skip(1).collect::<Vec<_>>(),
            p.gates[1]
                .rows
                .iter()
                .map(|&r| p.matrix.ids[r].as_str())
                .collect::<Vec<_>>()
        );
        let result = execute(
            json!({"api_version":1,"steps":[{"op":"open","path":project},{"op":"inspect"}]}),
        )
        .unwrap();
        assert_eq!(
            result["results"][1]["gates"][0]["region"]["shape"],
            "interval"
        );
    }

    #[test]
    fn calibrated_gate_applies_the_fitted_interval_at_root_after_selecting_a_child() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let data = d.join("cd4.csv");
        fs::write(&data, "cell,ANXA3,GZMK,TBX21,CD3D,ACTB,GAPDH\na,11,9,7,1,1,2\nb,9,7,10,1,2,1\nc,0,1,0,8,7,10\nd,1,0,1,9,8,7\ne,2,3,0,7,5,5\n").unwrap();
        let signature = "T cell · CD4 naive-origin · Th1";
        let members = d.join("preset.csv");
        let manual = d.join("manual.csv");
        let saved = d.join("calibrated.seqstudio");
        let open = json!({"op":"open","path":data});
        let calibrated =
            json!({"op":"apply_calibrated_gate","signature":signature,"name":"Calibrated Th1"});
        let r = execute(json!({"api_version":1,"steps":[open,
            {"op":"list_signatures","query":signature},
            {"op":"gate","x":signature,"name":"Parent","region":{"shape":"interval","bounds":[0.5,1.0]}},
            {"op":"select","population":"Parent"},calibrated,{"op":"save","path":saved}
        ]})).unwrap();
        let rule = &r["results"][1]["signatures"][0]["t_cell_calibration"];
        assert_eq!(rule["source"], "E-MTAB-10026");
        assert_eq!(r["results"][4]["parent"], "root");
        assert_eq!(r["results"][4]["t_cell_calibration"], *rule);
        let replay = json!({"op":"open","path":saved});
        execute(json!({"api_version":1,"steps":[replay,
            {"op":"gate","parent":"root","x":signature,"name":"Manual interval",
             "region":{"shape":"interval","bounds":[rule["threshold"],1.0]}},
            {"op":"members","population":"Calibrated Th1","csv":members},
            {"op":"members","population":"Manual interval","csv":manual}
        ]}))
        .unwrap();
        assert!(fs::read_to_string(&members).unwrap().lines().count() > 1);
        assert_eq!(fs::read(members).unwrap(), fs::read(manual).unwrap());
        let err = execute(json!({"api_version":1,"steps":[replay,calibrated]})).unwrap_err();
        assert!(format!("{err:#}").contains("Duplicate gate name"));
    }

    #[test]
    fn sibling_marker_contrast_uses_disjoint_groups_and_reports_both_fractions() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        let data = dir.join("expression.csv");
        fs::write(
            &data,
            "cell,X,Y,Z\na,8,0,1\nb,4,4,1\nc,0,1,1\nd,0,0,1\noutside,99,0,99\n",
        )
        .unwrap();
        let mut p = Project::open(&data).unwrap();
        for (name, parent, rows) in [
            ("Target", None, vec![0, 1]),
            ("Sibling", None, vec![1, 2, 3]),
            ("Nested", Some(0), vec![1]),
            ("Contained", None, vec![0]),
        ] {
            p.gates.push(Gate {
                name: name.into(),
                parent,
                x: 0,
                y: 0,
                region: Region::Interval([0., 1.]),
                rows,
            });
        }
        let project = dir.join("gate.seqstudio");
        p.save(&project).unwrap();
        let run = |reference: Value| {
            execute(json!({"api_version":1,"steps":[
                {"op":"open","path":project},{"op":"derive","population":"Target","reference":reference,"name":"Pair"}
            ]}))
        };
        let result = run(json!("Sibling")).unwrap();
        let contrast = &result["results"][1];
        assert_eq!(contrast["selected_cells"], 2);
        assert_eq!(contrast["reference"], 1);
        assert_eq!(contrast["excluded_overlap"], 1);
        assert_eq!(contrast["comparison_cells"], 2);
        let markers = contrast["markers"].as_array().unwrap();
        assert_eq!(markers.len(), 2);
        assert_eq!(markers[0]["gene"], "X");
        assert_eq!(markers[0]["selected_mean"], 6.0);
        assert_eq!(markers[0]["comparison_mean"], 0.0);
        assert_eq!(markers[0]["selected_detected_fraction"], 1.0);
        assert_eq!(markers[0]["comparison_detected_fraction"], 0.0);
        assert_eq!(markers[1]["gene"], "Y");
        assert_eq!(markers[1]["selected_detected_fraction"], 0.5);
        assert_eq!(markers[1]["comparison_detected_fraction"], 0.5);
        assert_eq!(markers[1]["selected_mean"], 2.0);
        assert_eq!(markers[1]["comparison_mean"], 0.5);
        assert!(
            contrast["source"]
                .as_str()
                .unwrap()
                .contains("versus Sibling")
        );
        assert_eq!(run(json!(1)).unwrap()["results"][1], *contrast);
        for invalid in ["Target", "Nested", "Contained", "root"] {
            assert!(run(json!(invalid)).is_err());
        }
    }

    #[test]
    fn old_projects_add_only_missing_defaults_and_keep_saved_gates() {
        let tmp = tempfile::tempdir().unwrap();
        let mut project = Project::open(&fixture(tmp.path())).unwrap();
        let later = project.sets.remove(5);
        let earlier = project.sets.remove(2);
        project.sets[0].genes = vec!["A".into(), "B".into()];
        project.sets[0].source = "User-edited default".into();
        project.sets.push(Signature {
            name: "Saved marker set".into(),
            genes: vec!["C".into()],
            source: "Custom".into(),
        });
        let custom = project.sets.len() - 1;
        project.gates.push(Gate {
            name: "Saved population".into(),
            parent: None,
            x: 0,
            y: custom,
            region: Region::Interval([0.4, 1.]),
            rows: vec![0, 1],
        });
        project.selected = Some(0);
        project.set_axes_for(None, [0, custom]);
        project.set_axes_for(Some(0), [custom, 0]);
        let before = tmp.path().join("old.seqstudio");
        let after = tmp.path().join("expanded.seqstudio");
        project.save(&before).unwrap();
        assert_eq!(
            serde_json::to_value(Project::open(&before).unwrap()).unwrap(),
            serde_json::to_value(&project).unwrap()
        );
        let result = execute(json!({"api_version":1,"steps":[
            {"op":"open","path":before},
            {"op":"add_missing_defaults"},
            {"op":"add_missing_defaults"},
            {"op":"save","path":after}
        ]}))
        .unwrap();
        let first = project.sets.len();
        assert_eq!(result["results"][1]["added_count"], 2);
        assert_eq!(
            result["results"][1]["added"],
            json!([
                {"id":first,"name":earlier.name}, {"id":first+1,"name":later.name}
            ])
        );
        assert_eq!(result["results"][2]["added_count"], 0);
        assert_eq!(result["results"][2]["added"], json!([]));
        project.sets.extend([earlier, later]);
        let loaded = Project::open(&after).unwrap();
        assert_eq!(
            serde_json::to_value(loaded).unwrap(),
            serde_json::to_value(project).unwrap()
        );
    }

    #[test]
    fn atlas_reference_is_explicit_idempotent_and_preserves_existing_signatures() {
        let tmp = tempfile::tempdir().unwrap();
        let path = fixture(tmp.path());
        let saved = tmp.path().join("compare.seqstudio");
        let mut project = Project::open(&path).unwrap();
        let name = "Human · Gamma (PP) cells";
        let archived = include_str!("../assets/archived-consensus.tsv")
            .lines()
            .skip(1)
            .find(|row| row.starts_with("Human\tGamma (PP) cells\t"))
            .unwrap();
        let fields: Vec<_> = archived.split('\t').collect();
        let target = project.sets.iter().position(|s| s.name == name).unwrap();
        project.sets[target].source =
            format!("Cross-study consensus · Human · Pancreas · {}", fields[2]);
        project.sets[target].genes = fields[3].split(',').map(str::to_owned).collect();
        let original = project.sets.clone();
        let input = tmp.path().join("before.seqstudio");
        project.save(&input).unwrap();
        let result = execute(json!({"api_version":1,"steps":[
            {"op":"open","path":input},{"op":"add_atlas_reference","signature":name},
            {"op":"add_atlas_reference","signature":target},{"op":"save","path":saved}
        ]}))
        .unwrap();
        let first = &result["results"][1];
        let second = &result["results"][2];
        assert_eq!(first["created"], true);
        assert_eq!(second["created"], false);
        assert_eq!(first["id"], second["id"]);
        let mut loaded = Project::open(&saved).unwrap();
        let id = original.len();
        assert_eq!(first["id"], id);
        assert_eq!(&loaded.sets[..id], &original);
        assert_eq!(loaded.sets.len(), id + 1);
        assert_eq!(loaded.add_atlas_reference(target).unwrap(), (id, false));
        let reference = &loaded.sets[id];
        assert_eq!(reference.name, format!("PanglaoDB reference · {name}"));
        assert_eq!(reference.source, "PanglaoDB · Human · Pancreas");
        assert!(!library::built_in_matches(&loaded.matrix, &loaded.sets).contains(&id));
        assert!(loaded.add_atlas_reference(id).is_err());
        loaded.sets[id].genes.push("EXTRA".into());
        assert!(loaded.add_atlas_reference(target).is_err());
        assert_eq!(loaded.sets.len(), id + 1);
    }

    #[test]
    fn publish_collision_rolls_back_only_files_from_this_request() {
        let tmp = tempfile::tempdir().unwrap();
        let first = PendingFile::new(&tmp.path().join("first.csv"), "csv").unwrap();
        let second = PendingFile::new(&tmp.path().join("second.csv"), "csv").unwrap();
        fs::write(&first.staged, b"first").unwrap();
        fs::write(&second.staged, b"second").unwrap();
        fs::write(&second.dest, b"concurrent output").unwrap();

        let files = [first, second];
        assert!(publish(&files, &AtomicBool::new(false)).is_err());
        assert!(!files[0].dest.exists());
        assert_eq!(fs::read(&files[1].dest).unwrap(), b"concurrent output");
    }

    #[cfg(windows)]
    #[test]
    fn rollback_keeps_replacements_with_matching_contents() {
        let tmp = tempfile::tempdir().unwrap();
        let output = PendingFile::new(&tmp.path().join("scores.csv"), "csv").unwrap();
        fs::write(&output.staged, b"same contents").unwrap();
        fs::write(&output.dest, b"same contents").unwrap();
        assert!(remove_published_link(&output.staged, &output.dest).is_err());
        assert_eq!(fs::read(&output.dest).unwrap(), b"same contents");
    }

    #[test]
    fn invalid_or_cancelled_requests_leave_existing_and_staged_files_untouched() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let counts = fixture(d);
        let new = d.join("new.csv");
        let existing = d.join("existing.csv");
        fs::write(&existing, b"existing").unwrap();
        let rows = json!({"op":"members","csv":new});
        let base = json!({"op":"open","path":counts});
        let run = |tail: Value| execute(json!({"api_version":1,"steps":[base,rows,tail]}));
        assert!(run(json!({"op":"members","csv":existing})).is_err());
        assert!(run(json!({"op":"select","population":"missing"})).is_err());
        assert!(run(json!({"op":"inspect","unrecognized":1})).is_err());
        assert!(run(json!({"op":"members","csv":new})).is_err());
        assert!(
            run(
                json!({"op":"gate","name":"bad","x":0,"region":{"shape":"interval","bounds":[1,0]}})
            )
            .is_err()
        );
        assert!(run(json!({"op":"qc_export","csv":d.join("qc.csv")})).is_err());
        assert!(
            execute_cancellable(
                json!({"api_version":1,"steps":[base,rows]}),
                &AtomicBool::new(true)
            )
            .is_err()
        );
        assert!(!new.exists());
        assert_eq!(fs::read(&existing).unwrap(), b"existing");
        assert!(fs::read_dir(d).unwrap().all(|f| {
            !f.unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(".seqstudio-agent-")
        }));
    }

    #[test]
    fn catalog_only_suggestions_ignore_saved_custom_and_reimported_sets() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let matrix = d.join("matrix.csv");
        fs::write(&matrix, "cell,Cd3d,Cd3e,Actb,Lyz2,C1qa,Adgre1,Col1a1,Col1a2\na,20,22,4,0,0,0,1,0\nb,18,19,6,0,1,0,0,0\nc,0,1,2,18,20,17,0,0\nd,1,0,3,22,16,20,0,1\ne,2,0,4,0,0,1,16,18\nf,0,1,4,2,0,0,20,22\n").unwrap();
        let gmt = d.join("library.gmt");
        let saved = d.join("custom.seqstudio");
        let suggest = json!({"op":"suggest","species":"Mouse","catalog_only":true,"limit":1000});
        let original = execute(json!({"api_version":1,"steps":[
            {"op":"open","path":matrix}, suggest,
            {"op":"list_signatures","species":"Mouse","limit":1000,"gmt":gmt}
        ]}))
        .unwrap();
        execute(json!({"api_version":1,"steps":[
            {"op":"open","path":matrix},
            {"op":"import_signatures","path":gmt,"prefix":"Copied / "},
            {"op":"define_signature","name":"Saved gate","genes":["Cd3d","Cd3e"]},
            {"op":"save","path":saved}
        ]}))
        .unwrap();
        let replay = execute(json!({"api_version":1,"steps":[
            {"op":"open","path":saved}, suggest,
            {"op":"score","signatures":"last_suggestions","csv":d.join("scores.csv")},
            {"op":"suggest","species":"Mouse","limit":1000}
        ]}))
        .unwrap();
        assert_eq!(original["results"][1], replay["results"][1]);
        let hits = replay["results"][1]["suggestions"].as_array().unwrap();
        assert!(!hits.is_empty());
        for (i, hit) in hits.iter().enumerate() {
            assert_eq!(hit["position"].as_u64(), Some(i as u64 + 1));
            assert!(hit["name"].as_str().unwrap().starts_with("Mouse · "));
            assert!(hit["enrichment"].is_number() && hit["supporting_markers"].is_array());
        }
        let all = replay["results"][3]["suggestions"].as_array().unwrap();
        assert!(all.iter().any(|hit| hit["name"] == "Saved gate"));
        assert!(
            all.iter()
                .any(|hit| hit["name"].as_str().unwrap().starts_with("Copied / "))
        );
    }

    #[test]
    fn frozen_suggestions_score_and_import_with_original_gene_lists() {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let matrix = fixture(d);
        let gmt = d.join("frozen.gmt");
        let catalog = d.join("page.gmt");
        let scores = d.join("discovery.csv");
        let loaded_scores = d.join("scores-from-gmt.csv");
        let open = json!({"op":"open","path":matrix});
        let define = json!({"op":"define_signature","name":"My AB","genes":["A","B"],"source":"training sample"});
        let first = execute(json!({"api_version":1,"steps":[open,define,
            {"op":"list_signatures","query":"My AB","gmt":catalog},
            {"op":"suggest","limit":1,"gmt":gmt},
            {"op":"score","signatures":"last_suggestions","csv":scores}
        ]}))
        .unwrap();
        assert_eq!(first["results"][3]["suggestions"][0]["name"], "My AB");
        assert_eq!(fs::read(&catalog).unwrap(), fs::read(&gmt).unwrap());
        let second = execute(json!({"api_version":1,"steps":[open,define,
            {"op":"import_signatures","path":gmt,"prefix":"Frozen / "},
            {"op":"score","signatures":["Frozen / My AB"],"csv":loaded_scores}
        ]}))
        .unwrap();
        assert_eq!(second["results"][2]["added"][0]["name"], "Frozen / My AB");
        assert_eq!(
            fs::read_to_string(scores)
                .unwrap()
                .lines()
                .skip(1)
                .collect::<Vec<_>>(),
            fs::read_to_string(loaded_scores)
                .unwrap()
                .lines()
                .skip(1)
                .collect::<Vec<_>>()
        );
        let invalid = execute(
            json!({"api_version":1,"steps":[open,{"op":"score","signatures":"last_suggestions","csv":d.join("unset.csv")}]}),
        );
        assert!(invalid.is_err());
        assert!(!d.join("unset.csv").exists());
    }
}
