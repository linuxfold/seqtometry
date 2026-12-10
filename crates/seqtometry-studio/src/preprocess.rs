use crate::input::Matrix;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::{
    env, fs,
    io::{BufReader, BufWriter, Read, Write},
    path::{Path, PathBuf},
    process::Command,
};
use tempfile::tempdir;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Options {
    pub qc: bool,
    pub normalize: bool,
    pub magic: bool,
    pub seed: i32,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            qc: true,
            normalize: true,
            magic: true,
            seed: 1,
        }
    }
}

impl Options {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.qc || self.normalize || self.magic,
            "Select at least one preprocessing step"
        );
        ensure!(
            self.seed != i32::MIN,
            "The MAGIC seed must be a valid R integer"
        );
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct QcThresholds {
    pub min_counts: f64,
    pub min_detected: f64,
    pub max_mito_percent: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CellQc {
    pub barcode: String,
    pub counts: f64,
    pub detected: usize,
    pub mitochondrial_percent: Option<f64>,
    pub low_library: bool,
    pub low_features: bool,
    pub high_mito: bool,
    pub discard: bool,
    pub size_factor: Option<f64>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Report {
    pub options: Options,
    pub input_cells: usize,
    pub retained_cells: usize,
    pub input_genes: usize,
    pub output_genes: usize,
    pub mitochondrial_prefix: String,
    pub thresholds: Option<QcThresholds>,
    pub low_library: usize,
    pub low_features: usize,
    pub high_mito: usize,
    pub diffusion_steps: Option<usize>,
    pub principal_components: Option<usize>,
    pub neighbors: Option<usize>,
    pub adaptive_neighbor: Option<usize>,
    pub cells: Vec<CellQc>,
}

impl Report {
    pub fn validate(&self, prepared: &Matrix) -> Result<()> {
        self.options.validate()?;
        ensure!(
            self.input_cells == self.cells.len()
                && self.input_cells >= self.retained_cells
                && self.retained_cells == prepared.ids.len()
                && self.input_genes >= self.output_genes
                && self.output_genes == prepared.genes.len(),
            "Preprocessing dimensions do not match the expression matrix"
        );
        ensure!(
            self.thresholds.is_some() == self.options.qc,
            "Missing or unexpected QC thresholds"
        );
        if let Some(t) = &self.thresholds {
            ensure!(
                [t.min_counts, t.min_detected, t.max_mito_percent]
                    .iter()
                    .all(|v| v.is_finite() && *v >= 0.),
                "Invalid QC thresholds"
            );
        }
        let mut seen = std::collections::HashSet::new();
        let mut barcodes = prepared.ids.iter();
        let (mut library, mut features, mut mito) = (0, 0, 0);
        for c in &self.cells {
            ensure!(
                !c.barcode.is_empty()
                    && seen.insert(&c.barcode)
                    && c.counts.is_finite()
                    && c.counts >= 0.
                    && c.detected <= self.input_genes
                    && ((c.counts == 0.) == (c.detected == 0))
                    && (c.mitochondrial_percent.is_some() == (c.counts > 0.))
                    && c.mitochondrial_percent
                        .is_none_or(|x| (0.0..=100.0).contains(&x)),
                "Invalid QC metrics for barcode {}",
                c.barcode
            );
            ensure!(
                c.discard
                    == (c.low_library
                        || c.low_features
                        || c.high_mito
                        || (self.options.qc && c.counts == 0.))
                    && (self.options.qc || !c.discard),
                "Invalid QC filter for barcode {}",
                c.barcode
            );
            ensure!(
                (c.size_factor.is_some() == (self.options.normalize && !c.discard))
                    && c.size_factor.is_none_or(|f| f.is_finite() && f > 0.),
                "Invalid size factor for barcode {}",
                c.barcode
            );
            if !c.discard {
                ensure!(
                    barcodes.next() == Some(&c.barcode),
                    "Prepared barcodes do not match the QC report"
                );
            }
            library += usize::from(c.low_library);
            features += usize::from(c.low_features);
            mito += usize::from(c.high_mito);
        }
        ensure!(
            barcodes.next().is_none()
                && (library, features, mito)
                    == (self.low_library, self.low_features, self.high_mito),
            "Inconsistent QC totals"
        );
        if self.options.magic {
            ensure!(
                !prepared.sparse_input
                    && self.diffusion_steps.is_some_and(|n| (1..=17).contains(&n))
                    && self
                        .principal_components
                        .is_some_and(|n| (1..=100).contains(&n))
                    && self
                        .neighbors
                        .is_some_and(|n| (2..=16).contains(&n) && n <= self.retained_cells)
                    && self
                        .adaptive_neighbor
                        .is_some_and(|n| (2..=6).contains(&n) && Some(n) <= self.neighbors),
                "Invalid MAGIC provenance"
            );
        } else {
            ensure!(
                self.input_genes == self.output_genes
                    && self.diffusion_steps.is_none()
                    && self.principal_components.is_none()
                    && self.neighbors.is_none()
                    && self.adaptive_neighbor.is_none(),
                "Unexpected MAGIC provenance"
            );
        }
        Ok(())
    }
}

fn median(mut x: Vec<f64>) -> f64 {
    x.sort_unstable_by(f64::total_cmp);
    let mid = x.len() / 2;
    if x.len() % 2 == 0 {
        (x[mid - 1] + x[mid]) * 0.5
    } else {
        x[mid]
    }
}

// scuttle::isOutlier defaults to three Gaussian-consistent MADs.
fn limits(x: Vec<f64>) -> (f64, f64) {
    let center = median(x.clone());
    let mad = median(x.into_iter().map(|v| (v - center).abs()).collect()) * 1.4826;
    (center - 3. * mad, center + 3. * mad)
}

fn mean(x: &[f64]) -> f64 {
    // Reuse the two-pass long-double mean used by our R-compatible scorer.
    unsafe extern "C" {
        fn seq_moments(x: *const f64, n: usize, mean: *mut f64, sd: *mut f64);
    }
    let (mut mean, mut sd) = (0., 0.);
    // x contains at least two retained, finite observations.
    unsafe { seq_moments(x.as_ptr(), x.len(), &mut mean, &mut sd) }
    mean
}

pub fn run(raw: &Matrix, options: &Options) -> Result<(Matrix, Report)> {
    options.validate()?;
    raw.validate()?;
    let prefix = if !raw.genes.iter().any(|s| s.starts_with("MT-"))
        && raw.genes.iter().any(|s| s.starts_with("mt-"))
    {
        "mt-"
    } else {
        "MT-"
    };
    let mito: Vec<_> = raw.genes.iter().map(|g| g.starts_with(prefix)).collect();
    let mut metrics = Vec::with_capacity(raw.cells.len());
    for (barcode, row) in raw.ids.iter().zip(&raw.cells) {
        let mut total = 0.;
        let mut mitochondrial = 0.;
        let mut detected = 0;
        for &(gene, count) in row {
            ensure!(
                count >= 0.,
                "Negative input at barcode {barcode}; preprocessing requires nonnegative expression"
            );
            if options.qc || options.normalize {
                ensure!(
                    count.fract() == 0.,
                    "Fractional input at barcode {barcode}; QC and count normalization require raw counts"
                );
            }
            total += count;
            if count > 0. {
                detected += 1;
            }
            if mito[gene] {
                mitochondrial += count;
            }
        }
        ensure!(
            total.is_finite(),
            "Count total overflow at barcode {barcode}"
        );
        metrics.push(CellQc {
            barcode: barcode.clone(),
            counts: total,
            detected,
            mitochondrial_percent: (total > 0.).then(|| mitochondrial / total * 100.),
            low_library: false,
            low_features: false,
            high_mito: false,
            discard: false,
            size_factor: None,
        });
    }

    let thresholds = if options.qc {
        let nonempty: Vec<_> = metrics.iter().filter(|x| x.counts > 0.).collect();
        ensure!(
            nonempty.len() >= 2,
            "QC requires at least two nonempty barcodes"
        );
        // Zero-count droplets have no finite metrics; remove them before fitting the
        // MADs so an unfiltered droplet directory cannot produce infinite cutoffs.
        let (log_counts, _) = limits(nonempty.iter().map(|c| c.counts.log2()).collect());
        let (log_detected, _) = limits(
            nonempty
                .iter()
                .map(|c| (c.detected as f64).log2())
                .collect(),
        );
        let (_, max_mito_percent) = limits(
            nonempty
                .iter()
                .filter_map(|c| c.mitochondrial_percent)
                .collect(),
        );
        for metric in &mut metrics {
            metric.low_library = metric.counts.log2() < log_counts;
            metric.low_features = (metric.detected as f64).log2() < log_detected;
            metric.high_mito = metric
                .mitochondrial_percent
                .is_some_and(|x| x > max_mito_percent);
            metric.discard = metric.low_library
                || metric.low_features
                || metric.high_mito
                || metric.counts == 0.;
        }
        Some(QcThresholds {
            min_counts: log_counts.exp2(),
            min_detected: log_detected.exp2(),
            max_mito_percent,
        })
    } else {
        None
    };

    let keep: Vec<_> = metrics
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (!c.discard).then_some(i))
        .collect();
    ensure!(keep.len() >= 2, "QC retained fewer than two cells");
    if options.normalize {
        let total: Vec<_> = keep.iter().map(|&i| metrics[i].counts).collect();
        ensure!(
            total.iter().all(|&v| v > 0.),
            "Normalization requires nonempty libraries; enable QC to remove empty barcodes"
        );
        let average = mean(&total);
        let factors: Vec<_> = total.iter().map(|&v| v / average).collect();
        // librarySizeFactors centers once; normalizeCounts then centers again.
        let center = mean(&factors);
        for (&i, factor) in keep.iter().zip(factors) {
            metrics[i].size_factor = Some(factor / center);
        }
    }
    let mut matrix = Matrix {
        name: raw.name.clone(),
        sparse_input: raw.sparse_input,
        genes: raw.genes.clone(),
        ids: keep.iter().map(|&i| raw.ids[i].clone()).collect(),
        cells: keep
            .iter()
            .map(|&i| {
                if let Some(factor) = metrics[i].size_factor {
                    raw.cells[i]
                        .iter()
                        .map(|&(g, x)| (g, (x / factor).ln_1p() / std::f64::consts::LN_2))
                        .collect()
                } else {
                    raw.cells[i].clone()
                }
            })
            .collect(),
    };
    let mut report = Report {
        options: options.clone(),
        input_cells: raw.ids.len(),
        retained_cells: keep.len(),
        input_genes: raw.genes.len(),
        output_genes: raw.genes.len(),
        mitochondrial_prefix: prefix.into(),
        thresholds,
        low_library: metrics.iter().filter(|c| c.low_library).count(),
        low_features: metrics.iter().filter(|c| c.low_features).count(),
        high_mito: metrics.iter().filter(|c| c.high_mito).count(),
        diffusion_steps: None,
        principal_components: None,
        neighbors: None,
        adaptive_neighbor: None,
        cells: metrics,
    };
    if options.magic {
        diffuse(&mut matrix, &mut report)?;
    }
    matrix.validate()?;
    report.validate(&matrix)?;
    Ok((matrix, report))
}

fn write_sparse(matrix: &Matrix, path: &Path) -> Result<()> {
    let mut out = BufWriter::new(fs::File::create(path)?);
    let entries: usize = matrix.cells.iter().map(Vec::len).sum();
    for n in [matrix.genes.len(), matrix.ids.len(), entries] {
        let count = i32::try_from(n).context("The dataset exceeds the MAGIC sparse index limit")?;
        out.write_all(&count.to_le_bytes())?;
    }
    let mut end = 0i32;
    out.write_all(&end.to_le_bytes())?;
    for row in &matrix.cells {
        end += row.len() as i32;
        out.write_all(&end.to_le_bytes())?;
    }
    for row in &matrix.cells {
        for &(idx, _) in row {
            out.write_all(&(idx as i32).to_le_bytes())?;
        }
    }
    for row in &matrix.cells {
        for &(_, x) in row {
            out.write_all(&x.to_le_bytes())?;
        }
    }
    out.flush()?;
    Ok(())
}

fn integer(reader: &mut impl Read) -> Result<usize> {
    let mut bytes = [0; 4];
    reader.read_exact(&mut bytes)?;
    usize::try_from(i32::from_le_bytes(bytes)).context("Invalid MAGIC output dimension")
}

fn bundled_runtime(executable: &Path) -> Option<PathBuf> {
    // macOS preserves the public launcher's symlink in current_exe().
    let executable = executable.canonicalize().ok()?;
    Some(executable.parent()?.parent()?.join("Resources/R"))
}

fn r_command() -> Command {
    let runtime = env::current_exe()
        .ok()
        .and_then(|exe| bundled_runtime(&exe));
    let bundled_r = runtime
        .as_ref()
        .map(|p| p.join("bin/Rscript"))
        .filter(|p| p.is_file());
    let exe = env::var_os("SEQTOMETRY_RSCRIPT")
        .map(PathBuf::from)
        .or(bundled_r)
        .unwrap_or_else(|| {
            ["/usr/local/bin/Rscript", "/opt/homebrew/bin/Rscript"]
                .iter()
                .map(PathBuf::from)
                .find(|p| p.is_file())
                .unwrap_or_else(|| "Rscript".into())
        });
    let mut command = Command::new(exe);
    if let Some(lib) = runtime.map(|p| p.join("library")).filter(|p| p.is_dir()) {
        let mut paths = vec![lib];
        if let Some(existing) = env::var_os("R_LIBS") {
            paths.extend(env::split_paths(&existing));
        }
        if let Ok(paths) = env::join_paths(paths) {
            command.env("R_LIBS", paths);
        }
    }
    command
}

fn diffuse(matrix: &mut Matrix, report: &mut Report) -> Result<()> {
    ensure!(
        matrix.ids.len() >= 3 && matrix.genes.len() >= 3,
        "MAGIC requires at least three cells and three variable genes; deselect MAGIC for this matrix"
    );
    let tmp = tempdir().context("Cannot create private MAGIC working directory")?;
    let script = tmp.path().join("magic.R");
    let input = tmp.path().join("input.bin");
    let output = tmp.path().join("expression.bin");
    fs::write(&script, include_str!("../assets/magic.R"))?;
    write_sparse(matrix, &input)?;
    let result = r_command().arg("--vanilla").arg(&script).arg(&input).arg(&output)
        .arg(report.options.seed.to_string()).output().context(
            "Could not start the MAGIC R runtime; repair the Studio bundle or set SEQTOMETRY_RSCRIPT to Rscript")?;
    ensure!(
        result.status.success(),
        "MAGIC failed ({}): {}",
        result.status,
        String::from_utf8_lossy(&result.stderr).trim()
    );

    let file = fs::File::open(&output).context("Missing imputed matrix")?;
    let size = file.metadata()?.len();
    let mut source = BufReader::new(file);
    let cells = integer(&mut source)?;
    let genes = integer(&mut source)?;
    let steps = integer(&mut source)?;
    let pcs = integer(&mut source)?;
    let neighbors = integer(&mut source)?;
    let adaptive = integer(&mut source)?;
    ensure!(
        cells == matrix.ids.len()
            && genes > 0
            && genes <= matrix.genes.len()
            && (1..=17).contains(&steps)
            && (1..=100).contains(&pcs)
            && neighbors <= cells
            && (2..=neighbors).contains(&adaptive),
        "Invalid MAGIC output header"
    );
    let expected = 24u128 + 4 * genes as u128 + 8 * (cells as u128) * (genes as u128);
    ensure!(size as u128 == expected, "Incomplete MAGIC output matrix");
    let mut kept = Vec::with_capacity(genes);
    for _ in 0..genes {
        kept.push(integer(&mut source)?);
    }
    ensure!(
        kept.iter().all(|&i| i < matrix.genes.len()) && kept.windows(2).all(|p| p[0] < p[1]),
        "Invalid MAGIC gene indices"
    );
    let mut rows = Vec::with_capacity(cells);
    for _ in 0..cells {
        let mut row = Vec::new();
        row.try_reserve_exact(genes)
            .context("Insufficient memory for imputed matrix")?;
        rows.push(row);
    }
    let mut bytes = vec![0; cells * 8];
    for gene in 0..genes {
        source.read_exact(&mut bytes)?;
        for (row, word) in rows.iter_mut().zip(bytes.chunks_exact(8)) {
            let value = f64::from_le_bytes(word.try_into().unwrap());
            ensure!(value.is_finite(), "MAGIC returned nonfinite expression");
            if value != 0. {
                row.push((gene, value));
            }
        }
    }
    matrix.genes = kept.iter().map(|&i| matrix.genes[i].clone()).collect();
    matrix.cells = rows;
    // impute() returns an ordinary dense R matrix even for sparse raw counts.
    matrix.sparse_input = false;
    report.output_genes = genes;
    report.diffusion_steps = Some(steps);
    report.principal_components = Some(pcs);
    report.neighbors = Some(neighbors);
    report.adaptive_neighbor = Some(adaptive);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn launcher_symlink_finds_the_same_bundled_runtime_as_the_native_binary() {
        let install = tempdir().unwrap();
        let contents = install.path().join("Seqtometry Studio.app/Contents");
        let macos = contents.join("MacOS");
        let resources = contents.join("Resources/R");
        fs::create_dir_all(&macos).unwrap();
        fs::create_dir_all(&resources).unwrap();
        let executable = macos.join("seqtometry-studio");
        fs::write(&executable, []).unwrap();
        let launcher = install.path().join("seqtometry-studio");
        std::os::unix::fs::symlink(
            "Seqtometry Studio.app/Contents/MacOS/seqtometry-studio",
            &launcher,
        )
        .unwrap();

        assert_eq!(bundled_runtime(&launcher), resources.canonicalize().ok());
        assert_eq!(bundled_runtime(&launcher), bundled_runtime(&executable));
    }

    fn counts() -> Matrix {
        Matrix {
            name: "QC".into(),
            sparse_input: true,
            genes: vec!["A".into(), "MT-X".into()],
            ids: (0..6).map(|i| format!("barcode{i}")).collect(),
            cells: vec![
                vec![(0, 8.)],
                vec![(0, 10.)],
                vec![(0, 12.)],
                vec![(0, 14.)],
                vec![(0, 16.)],
                vec![(0, 10.), (1, 20.)],
            ],
        }
    }

    #[test]
    fn mitochondrial_outlier_removed_before_centering_size_factors() {
        let m = counts();
        let (normalized, report) = run(
            &m,
            &Options {
                magic: false,
                ..Options::default()
            },
        )
        .unwrap();
        assert_eq!(normalized.ids, m.ids[..5]);
        assert_eq!(report.high_mito, 1);
        assert_eq!(report.thresholds.as_ref().unwrap().max_mito_percent, 0.);
        assert_eq!(report.cells[5].size_factor, None);
        assert!(
            normalized
                .cells
                .iter()
                .all(|row| (row[0].1 - 13f64.log2()).abs() <= 1e-15)
        );
        let mut stale = report;
        stale.cells.swap(0, 1);
        assert!(stale.validate(&normalized).is_err());
    }

    #[test]
    fn empty_and_fractional_libraries_have_clear_preprocessing_behavior() {
        let mut m = counts();
        m.cells[0].clear();
        let opts = Options {
            magic: false,
            ..Options::default()
        };
        let (_, report) = run(&m, &opts).unwrap();
        assert!(report.cells[0].discard);
        assert_eq!(report.cells[0].mitochondrial_percent, None);
        assert!(
            run(
                &m,
                &Options {
                    qc: false,
                    ..opts.clone()
                }
            )
            .is_err()
        );
        m.cells[1][0].1 = 0.5;
        assert!(run(&m, &opts).is_err());
    }
}
