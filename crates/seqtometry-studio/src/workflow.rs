use crate::{
    input,
    preprocess::{self, Options, Report},
    project::{Gate, Project, Region},
    score::Population,
};
use anyhow::{Context, Result, ensure};
use seqtometry_graphics::document_io::atomic_write;
use std::{fs, path::Path};

pub fn prepare_counts(folder: &Path, options: &Options) -> Result<Project> {
    ensure!(
        folder.is_dir(),
        "Choose a 10x Matrix Market folder containing raw counts"
    );
    let counts = input::load(folder)?;
    let (prepared, report) = preprocess::run(&counts, options)?;
    let mut project = Project::new(prepared);
    project.preparation = Some(report);
    Ok(project)
}

pub fn write_qc(report: &Report, file: &Path) -> Result<()> {
    atomic_write(file, |out| {
        let mut writer = csv::Writer::from_writer(out);
        for row in &report.cells {
            writer.serialize(row)?;
        }
        writer.flush()?;
        Ok(())
    })
}

struct ScoredPopulation {
    rows: Vec<usize>,
    scores: Vec<Vec<f64>>,
}

impl ScoredPopulation {
    fn score(project: &Project, population: Option<usize>, axes: [usize; 2]) -> Self {
        let data = Population::new(&project.matrix, project.rows(population));
        let genes = axes.map(|axis| project.sets[axis].genes.as_slice());
        let scores = data.scores_many(&genes, true);
        Self {
            rows: data.rows,
            scores,
        }
    }

    fn export(&self, project: &Project, names: [&str; 2], path: &Path) -> Result<()> {
        let columns = [
            (names[0], self.scores[0].as_slice()),
            (names[1], self.scores[1].as_slice()),
        ];
        project.export_members(path, &self.rows, &columns)
    }
}

pub struct PbmcWorkflow {
    root: ScoredPopulation,
    double_negative: ScoredPopulation,
}

impl PbmcWorkflow {
    pub fn apply(project: &mut Project) -> Result<Self> {
        let id = |name: &str| {
            project
                .sets
                .iter()
                .position(|s| {
                    s.source.starts_with("Seqtometry PBMC")
                        && s.name.strip_prefix("PBMC · ") == Some(name)
                })
                .with_context(|| format!("Missing PBMC {name} signature"))
        };
        let t = id("T cell")?;
        let b = id("B cell")?;
        let monocyte = id("Monocyte")?;
        let nk = id("NK cell")?;
        let root = ScoredPopulation::score(project, None, [t, b]);
        let region = Region::BelowBoth([0.5, 0.5]);
        let rows = region.members(&root.rows, &root.scores[0], &root.scores[1])?;
        ensure!(
            rows.len() >= 2,
            "The vignette requires at least two T/B double-negative cells"
        );

        let gate_id = project.gates.len();
        project.gates.push(Gate {
            name: "T/B double-negative".into(),
            parent: None,
            x: t,
            y: b,
            region,
            rows,
        });
        project.set_axes_for(None, [t, b]);
        project.set_axes_for(Some(gate_id), [monocyte, nk]);
        let double_negative = ScoredPopulation::score(project, Some(gate_id), [nk, monocyte]);
        Ok(Self {
            root,
            double_negative,
        })
    }

    pub fn from_counts(folder: &Path, output: &Path, options: &Options) -> Result<()> {
        ensure!(
            !output.exists(),
            "Choose a new directory for the vignette results"
        );
        let directory = output
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let staging = tempfile::Builder::new()
            .prefix(".seqtometry-")
            .tempdir_in(directory)?;
        let mut project = prepare_counts(folder, options)?;
        let run = Self::apply(&mut project)?;
        let dest = staging.path();
        run.root
            .export(&project, ["T cell", "B cell"], &dest.join("all-scores.csv"))?;
        run.double_negative.export(
            &project,
            ["NK cell", "Monocyte"],
            &dest.join("gate-scores.csv"),
        )?;
        write_qc(project.preparation.as_ref().unwrap(), &dest.join("qc.csv"))?;
        project.save(&dest.join("PBMC.seqstudio"))?;
        fs::rename(dest, output)?;
        println!(
            "{} retained cells, {} T/B double-negative cells",
            run.root.rows.len(),
            run.double_negative.rows.len()
        );
        Ok(())
    }
}
