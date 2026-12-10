use crate::{
    input::{self, Matrix, extension},
    library::{self, Signature},
    preprocess,
    score::{MarkerEvidence, Population, marker_evidence},
};
use anyhow::{Context, Result, bail, ensure};
use flate2::{Compression, read::GzDecoder, write::GzEncoder};
use seqtometry_graphics::{
    document_io::atomic_write,
    gate::{PlotPoint, PolygonGate},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, HashSet},
    fs::File,
    io::Write,
    path::Path,
    sync::Arc,
};

mod prism;
pub use prism::PrismGate;

#[derive(Clone, Serialize, Deserialize)]
pub enum Region {
    Box([f64; 4]),
    Ellipse([f64; 4]),
    Polygon(Vec<PlotPoint>),
    Interval([f64; 2]),
    BelowBoth([f64; 2]),
    Volume(PrismGate),
}
impl Region {
    fn valid(&self) -> bool {
        match self {
            Self::Volume(prism) => prism.validate().is_ok(),
            Self::Box(b) | Self::Ellipse(b) => {
                b.iter().all(|x| x.is_finite()) && b[0] < b[1] && b[2] < b[3]
            }
            Self::Interval(b) => b.iter().all(|x| x.is_finite()) && b[0] < b[1],
            Self::BelowBoth(b) => b.iter().all(|x| x.is_finite()),
            Self::Polygon(p) => {
                p.len() >= 3
                    && p.iter().all(|v| v.x.is_finite() && v.y.is_finite())
                    && (0..p.len())
                        .map(|i| {
                            let a = p[i];
                            let b = p[(i + 1) % p.len()];
                            f64::from(a.x) * f64::from(b.y) - f64::from(b.x) * f64::from(a.y)
                        })
                        .sum::<f64>()
                        .abs()
                        > 1e-12
            }
        }
    }
    pub fn members(&self, rows: &[usize], x: &[f64], y: &[f64]) -> Result<Vec<usize>> {
        ensure!(
            !matches!(self, Self::Volume(_)),
            "A 3D gate requires Z scores"
        );
        ensure!(self.valid(), "Draw a gate with nonzero area or width");
        ensure!(
            rows.len() == x.len() && rows.len() == y.len(),
            "Scores do not match the selected population"
        );
        let shape = match self {
            Self::Polygon(p) => Some(PolygonGate::polygon(p.clone())),
            Self::Ellipse(b) => Some(PolygonGate::ellipse(
                (b[0] as f32, b[1] as f32),
                (b[2] as f32, b[3] as f32),
            )),
            _ => None,
        };
        Ok(rows
            .iter()
            .enumerate()
            .filter_map(|(i, &row)| {
                let (a, c) = (x[i], y[i]);
                let inside = match self {
                    Self::Box(b) => a >= b[0] && a <= b[1] && c >= b[2] && c <= b[3],
                    Self::Interval(b) => a >= b[0] && a <= b[1],
                    Self::BelowBoth(b) => a < b[0] && c < b[1],
                    _ => {
                        a.is_finite()
                            && c.is_finite()
                            && shape.as_ref().unwrap().contains(a as f32, c as f32)
                    }
                };
                inside.then_some(row)
            })
            .collect())
    }
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Gate {
    pub name: String,
    pub parent: Option<usize>,
    pub x: usize,
    pub y: usize,
    pub region: Region,
    pub rows: Vec<usize>,
}

pub struct GateMarkers {
    pub source: String,
    pub markers: Vec<MarkerEvidence>,
    pub comparison_cells: usize,
    pub excluded_overlap: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SignatureView3D {
    pub axes: [usize; 3],
    pub active: bool,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Project {
    format: String,
    version: u32,
    #[serde(skip)]
    original_matrix: Option<std::path::PathBuf>,
    pub matrix: Arc<Matrix>,
    pub sets: Vec<Signature>,
    pub gates: Vec<Gate>,
    pub selected: Option<usize>,
    pub axes: Option<[usize; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub view_3d: Option<SignatureView3D>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    population_axes: BTreeMap<usize, [usize; 2]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preparation: Option<preprocess::Report>,
}
impl Project {
    pub fn new(matrix: Matrix) -> Self {
        let sets = library::library(&matrix);
        Self {
            format: "Seqtometry Studio".into(),
            version: 1,
            original_matrix: None,
            matrix: Arc::new(matrix),
            sets,
            gates: vec![],
            selected: None,
            axes: None,
            view_3d: None,
            population_axes: BTreeMap::new(),
            preparation: None,
        }
    }
    pub fn open(path: &Path) -> Result<Self> {
        if extension(path) != "seqstudio" || path.is_dir() {
            let mut p = Self::new(input::load(path)?);
            p.original_matrix = Some(path.canonicalize()?);
            return Ok(p);
        }
        let file = File::open(path)?;
        let p: Self = serde_json::from_reader(std::io::BufReader::new(GzDecoder::new(file)))
            .context("Invalid Seqtometry Studio project")?;
        p.validate()?;
        Ok(p)
    }
    fn validate(&self) -> Result<()> {
        ensure!(
            self.format == "Seqtometry Studio" && self.version == 1,
            "Unsupported project format"
        );
        self.matrix.validate()?;
        if let Some(report) = &self.preparation {
            report.validate(&self.matrix)?;
        }
        ensure!(!self.sets.is_empty(), "Missing signature library");
        let mut names = HashSet::new();
        for s in &self.sets {
            ensure!(
                !s.name.trim().is_empty()
                    && !s.genes.is_empty()
                    && s.genes.iter().all(|g| !g.is_empty())
                    && names.insert(&s.name),
                "Invalid signature library"
            );
        }
        for (i, g) in self.gates.iter().enumerate() {
            ensure!(
                g.parent.is_none_or(|p| p < i)
                    && g.x < self.sets.len()
                    && g.y < self.sets.len()
                    && g.region.valid()
                    && !matches!(&g.region, Region::Volume(v) if v.z >= self.sets.len()),
                "Invalid gate {}",
                g.name
            );
            ensure!(
                g.rows.windows(2).all(|w| w[0] < w[1])
                    && g.rows.iter().all(|&r| r < self.matrix.ids.len()
                        && g.parent
                            .is_none_or(|p| self.gates[p].rows.binary_search(&r).is_ok())),
                "Invalid cells in gate {}",
                g.name
            );
        }
        ensure!(
            self.population_axes
                .iter()
                .all(|(key, axes)| *key <= self.gates.len()
                    && axes.iter().all(|&i| i < self.sets.len()))
                && self.selected.is_none_or(|i| i < self.gates.len())
                && self
                    .axes
                    .is_none_or(|a| a.iter().all(|&i| i < self.sets.len())),
            "Invalid saved selection"
        );
        ensure!(
            self.view_3d
                .is_none_or(|view| view.axes.iter().all(|&i| i < self.sets.len())),
            "Invalid signature index in saved 3D view"
        );
        Ok(())
    }
    pub fn save(&self, path: &Path) -> Result<()> {
        ensure!(
            extension(path) == "seqstudio",
            "Save with the .seqstudio extension"
        );
        atomic_write(path, |w| {
            let mut zip = GzEncoder::new(w, Compression::fast());
            {
                let mut buffered = std::io::BufWriter::with_capacity(256 * 1024, &mut zip);
                serde_json::to_writer(&mut buffered, self)?;
                buffered.flush()?;
            }
            zip.finish()?.flush()?;
            Ok(())
        })
    }
    pub fn rows(&self, id: Option<usize>) -> Vec<usize> {
        id.map(|i| self.gates[i].rows.clone())
            .unwrap_or_else(|| (0..self.matrix.ids.len()).collect())
    }
    pub fn validate_gate_name(
        &self,
        parent: Option<usize>,
        except: Option<usize>,
        name: &str,
    ) -> Result<()> {
        ensure!(
            !name.trim().is_empty() && !name.contains(['\t', '\r', '\n']),
            "Choose a nonempty gate name without tabs or line breaks"
        );
        let name = name.trim();
        ensure!(
            name != "root" && name != "active",
            "The gate names root and active are reserved"
        );
        ensure!(
            !self
                .gates
                .iter()
                .enumerate()
                .any(|(i, g)| Some(i) != except && g.parent == parent && g.name.trim() == name),
            "Duplicate gate name in the same parent"
        );
        Ok(())
    }

    pub fn rename_gate(&mut self, id: usize, name: &str) -> Result<()> {
        let parent = self.gates.get(id).context("Unknown gate")?.parent;
        self.validate_gate_name(parent, Some(id), name)?;
        self.gates[id].name = name.trim().to_owned();
        Ok(())
    }

    fn branch_mask(&self, id: usize) -> Result<Vec<bool>> {
        ensure!(id < self.gates.len(), "Unknown gate");
        let mut removed = vec![false; self.gates.len()];
        for (i, gate) in self.gates.iter().enumerate() {
            ensure!(
                gate.parent.is_none_or(|parent| parent < i),
                "Invalid gate parent"
            );
            removed[i] = i == id || gate.parent.is_some_and(|parent| removed[parent]);
        }
        Ok(removed)
    }

    /// Includes the gate itself and descendants at any depth.
    pub fn gate_branch_size(&self, id: usize) -> Result<usize> {
        Ok(self.branch_mask(id)?.into_iter().filter(|v| *v).count())
    }

    /// Return the new selection. A removed selection moves to the surviving parent.
    pub fn delete_gate_branch(&mut self, id: usize) -> Result<Option<usize>> {
        let removed = self.branch_mask(id)?;
        ensure!(
            self.selected.is_none_or(|i| i < self.gates.len()),
            "Invalid selected gate"
        );
        let mut new_ids = vec![None; removed.len()];
        for (new, old) in (0..removed.len()).filter(|&i| !removed[i]).enumerate() {
            new_ids[old] = Some(new);
        }
        let mut selected = self.selected;
        if selected.is_some_and(|i| removed[i]) {
            let gate = &self.gates[id];
            selected = gate.parent;
            let axes = self.axes_for(selected).unwrap_or([gate.x, gate.y]);
            self.set_axes_for(selected, axes);
            self.axes = Some(axes);
        }
        self.selected = selected.and_then(|i| new_ids[i]);
        self.gates = std::mem::take(&mut self.gates)
            .into_iter()
            .enumerate()
            .filter_map(|(i, mut gate)| {
                if removed[i] {
                    return None;
                }
                gate.parent = gate.parent.and_then(|parent| new_ids[parent]);
                Some(gate)
            })
            .collect();
        // Population zero stores the sample axes; the other keys are gate index + 1.
        self.population_axes = std::mem::take(&mut self.population_axes)
            .into_iter()
            .filter_map(|(key, axes)| {
                if key == 0 {
                    Some((0, axes))
                } else {
                    new_ids[key - 1].map(|id| (id + 1, axes))
                }
            })
            .collect();
        Ok(self.selected)
    }

    pub fn derive_markers(
        &self,
        id: usize,
        reference: Option<usize>,
        limit: usize,
    ) -> Result<GateMarkers> {
        let gate = self.gates.get(id).context("Unknown target gate")?;
        ensure!(limit > 0, "Marker limit must be positive");
        ensure!(!gate.rows.is_empty(), "The target gate contains no cells");
        let (universe, excluded_overlap, description) = if let Some(index) = reference {
            let sibling = self.gates.get(index).context("Unknown comparison gate")?;
            ensure!(
                index != id && gate.parent == sibling.parent,
                "Choose another gate with the same parent for comparison"
            );
            let mut union = [gate.rows.as_slice(), sibling.rows.as_slice()].concat();
            union.sort_unstable();
            union.dedup();
            let comparison = union.len() - gate.rows.len();
            let overlap = sibling.rows.len() - comparison;
            let description = format!(
                "{} ({} comparison cells, {} shared cells excluded from comparison)",
                sibling.name, comparison, overlap
            );
            (union, overlap, description)
        } else {
            let parent = self.rows(gate.parent);
            let name = gate.parent.map_or("root", |p| self.gates[p].name.as_str());
            let description = format!(
                "remaining {} cells of {}",
                parent.len() - gate.rows.len(),
                name
            );
            (parent, 0, description)
        };
        let comparison_cells = universe.len() - gate.rows.len();
        ensure!(
            comparison_cells > 0,
            "No comparison cells remain outside the target gate"
        );
        let markers = marker_evidence(&self.matrix, &universe, &gate.rows, limit);
        ensure!(
            !markers.is_empty(),
            "This gate has no detectable enriched genes against the selected comparison"
        );
        let source = format!(
            "{} · {} ({} cells) versus {}",
            self.matrix.name,
            gate.name,
            gate.rows.len(),
            description
        );
        Ok(GateMarkers {
            source,
            markers,
            comparison_cells,
            excluded_overlap,
        })
    }
    pub fn set_axes_for(&mut self, population: Option<usize>, axes: [usize; 2]) {
        self.population_axes
            .insert(population.map_or(0, |i| i + 1), axes);
        if self.selected == population {
            self.axes = Some(axes);
        }
    }
    pub fn axes_for(&self, population: Option<usize>) -> Option<[usize; 2]> {
        self.population_axes
            .get(&population.map_or(0, |i| i + 1))
            .copied()
    }
    pub fn add_atlas_reference(&mut self, id: usize) -> Result<(usize, bool)> {
        let selected = self.sets.get(id).context("Unknown signature ID")?;
        let reference = library::atlas_reference(&self.matrix, selected)?;
        if let Some((index, existing)) = self
            .sets
            .iter()
            .enumerate()
            .find(|(_, s)| s.name == reference.name)
        {
            ensure!(
                *existing == reference,
                "A different signature already uses the comparison name {:?}",
                reference.name
            );
            return Ok((index, false));
        }
        let index = self.sets.len();
        self.insert_sets(vec![reference])?;
        Ok((index, true))
    }

    /// Append current defaults by exact name so saved signature and gate IDs stay stable.
    pub fn add_missing_defaults(&mut self) -> Result<std::ops::Range<usize>> {
        let existing: HashSet<_> = self.sets.iter().map(|s| s.name.as_str()).collect();
        let missing = library::library(&self.matrix)
            .into_iter()
            .filter(|s| !existing.contains(s.name.as_str()))
            .collect();
        let first = self.sets.len();
        self.insert_sets(missing)?;
        Ok(first..self.sets.len())
    }

    pub fn insert_sets(&mut self, sets: Vec<Signature>) -> Result<()> {
        let mut names: HashSet<_> = self.sets.iter().map(|s| s.name.clone()).collect();
        for s in &sets {
            ensure!(
                !s.name.trim().is_empty() && !s.genes.is_empty() && names.insert(s.name.clone()),
                "Empty or duplicate signature name: {}",
                s.name
            );
        }
        self.sets.extend(sets);
        Ok(())
    }
    pub fn export_members(
        &self,
        path: &Path,
        rows: &[usize],
        cols: &[(&str, &[f64])],
    ) -> Result<()> {
        ensure!(extension(path) == "csv", "Use .csv for cell exports");
        if path.exists()
            && let Some(source) = &self.original_matrix
        {
            ensure!(
                path.canonicalize()? != *source,
                "Choose a different file from the input matrix"
            );
        }

        ensure!(
            cols.iter().all(|(_, v)| v.len() == rows.len()),
            "Mismatched score length"
        );
        atomic_write(path, |w| {
            let mut writer = csv::Writer::from_writer(w);
            writer.write_record(std::iter::once("cell_id").chain(cols.iter().map(|x| x.0)))?;
            for (i, &row) in rows.iter().enumerate() {
                writer.write_field(&self.matrix.ids[row])?;
                for (_, vals) in cols {
                    writer.write_field(if vals[i].is_nan() {
                        "NaN".into()
                    } else {
                        vals[i].to_string()
                    })?;
                }
                writer.write_record(None::<&[u8]>)?;
            }
            writer.flush()?;
            Ok(())
        })
    }
}

pub fn export_set(path: &Path, s: &Signature) -> Result<()> {
    ensure!(extension(path) == "gmt", "Use .gmt for signature exports");
    ensure!(
        std::iter::once(&s.name)
            .chain(std::iter::once(&s.source))
            .chain(&s.genes)
            .all(|s| !s.contains(['\t', '\n', '\r'])),
        "GMT fields cannot include tabs or line breaks"
    );
    atomic_write(path, |w| {
        writeln!(w, "{}\t{}\t{}", s.name, s.source, s.genes.join("\t"))?;
        Ok(())
    })
}
pub fn score_file(matrix: &Path, sets: &Path, output: &Path, scaled: bool) -> Result<()> {
    for source in [matrix, sets] {
        ensure!(
            !output.exists() || source.canonicalize()? != output.canonicalize()?,
            "Choose an output different from the input"
        );
    }
    let project = Project::open(matrix)?;
    let sets = library::read_sets(sets)?;
    let pop = Population::new(&project.matrix, project.rows(project.selected));
    if pop.rows.len() < 2 {
        bail!("Scoring requires at least two selected cells");
    }
    let genes: Vec<_> = sets.iter().map(|s| s.genes.as_slice()).collect();
    let values = pop.scores_many(&genes, scaled);
    let cols: Vec<_> = sets
        .iter()
        .zip(&values)
        .map(|(s, v)| (s.name.as_str(), v.as_slice()))
        .collect();
    project.export_members(output, &pop.rows, &cols)
}

#[cfg(test)]
mod gate_management_tests;
