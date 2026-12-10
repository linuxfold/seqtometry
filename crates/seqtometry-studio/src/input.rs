use anyhow::{Context, Result, bail, ensure};
use flate2::read::MultiGzDecoder;
use serde::{Deserialize, Serialize};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufRead, BufReader, Read},
    path::{Path, PathBuf},
};

/// Stored by cell, with strictly increasing feature indices. Barcodes never become expression columns.
#[derive(Serialize, Deserialize, Debug)]
#[serde(deny_unknown_fields)]
pub struct Matrix {
    pub name: String,
    pub sparse_input: bool,
    pub genes: Vec<String>,
    pub ids: Vec<String>,
    pub cells: Vec<Vec<(usize, f64)>>,
}

pub fn extension(path: &Path) -> String {
    path.extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
}

pub fn read_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("Cannot open {}", path.display()))?;
    let input: Box<dyn Read> = if extension(path) == "gz" {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut input = BufReader::new(input);
    let prefix = input.fill_buf()?;
    ensure!(
        !(prefix.starts_with(b"FCS")
            && prefix.get(3).is_some_and(u8::is_ascii_digit)
            && prefix.get(4) == Some(&b'.')),
        "FCS acquisitions are unsupported"
    );
    Ok(Box::new(input))
}

impl Matrix {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            !self.genes.is_empty() && self.genes.iter().all(|s| !s.trim().is_empty()),
            "Missing gene symbols"
        );
        ensure!(
            self.ids.len() == self.cells.len() && self.ids.len() >= 2,
            "Scoring requires at least two cells"
        );
        let mut seen = HashSet::new();
        for (id, row) in self.ids.iter().zip(&self.cells) {
            ensure!(
                !id.trim().is_empty() && seen.insert(id),
                "Missing or duplicate cell ID {id:?}"
            );
            ensure!(
                row.iter()
                    .all(|&(i, v)| i < self.genes.len() && v.is_finite())
                    && row.windows(2).all(|p| p[0].0 < p[1].0),
                "Invalid expression data for {id}"
            );
        }
        Ok(())
    }
}

pub fn load(path: &Path) -> Result<Matrix> {
    let m = if path.is_dir() {
        tenx(path)?
    } else {
        let delimiter = match extension(path).as_str() {
            "csv" => b',',
            "tsv" => b'\t',
            _ => bail!(
                "Choose a cell-by-gene CSV or TSV, a 10x Matrix Market folder, or a .seqstudio project"
            ),
        };
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .trim(csv::Trim::All)
            .from_reader(read_text(path)?);
        let header = reader.headers()?.clone();
        ensure!(
            header.len() >= 2,
            "The first column must contain cell IDs, followed by gene columns"
        );
        let mut matrix = Matrix {
            name: filename(path),
            sparse_input: false,
            genes: header.iter().skip(1).map(str::to_owned).collect(),
            ids: vec![],
            cells: vec![],
        };
        for (row, record) in reader.records().enumerate() {
            let record = record.with_context(|| format!("Invalid matrix row {}", row + 2))?;
            let mut entries = Vec::new();
            for (i, field) in record.iter().skip(1).enumerate() {
                let v: f64 = field.parse().with_context(|| {
                    format!(
                        "Invalid expression at row {}, gene {}",
                        row + 2,
                        matrix.genes[i]
                    )
                })?;
                ensure!(v.is_finite(), "Nonfinite expression at row {}", row + 2);
                if v != 0. {
                    entries.push((i, v));
                }
            }
            matrix.ids.push(record[0].to_owned());
            matrix.cells.push(entries);
        }
        matrix
    };
    m.validate()?;
    Ok(m)
}

fn filename(path: &Path) -> String {
    path.file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned()
}

fn member(dir: &Path, names: &[&str]) -> Result<PathBuf> {
    for name in names {
        for suffix in ["", ".gz"] {
            let p = dir.join(format!("{name}{suffix}"));
            if p.is_file() {
                return Ok(p);
            }
        }
    }
    bail!("Missing {} in {}", names.join(" or "), dir.display())
}

fn tenx(dir: &Path) -> Result<Matrix> {
    let mut genes = Vec::new();
    let mut kept = Vec::new();
    for line in read_text(&member(dir, &["features.tsv", "genes.tsv"])?)?.lines() {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(fields.len() >= 2, "Invalid 10x feature row");
        if fields.get(2).is_none_or(|s| *s == "Gene Expression") {
            kept.push(Some(genes.len()));
            genes.push(fields[1].to_owned());
        } else {
            kept.push(None);
        }
    }
    let ids: Vec<_> = read_text(&member(dir, &["barcodes.tsv"])?)?
        .lines()
        .collect::<std::io::Result<_>>()?;
    let mut lines = read_text(&member(dir, &["matrix.mtx"])?)?.lines();
    let header = lines
        .next()
        .context("Empty Matrix Market file")??
        .to_ascii_lowercase();
    ensure!(
        matches!(
            header.trim(),
            "%%matrixmarket matrix coordinate integer general"
                | "%%matrixmarket matrix coordinate real general"
        ),
        "Expected a general numeric coordinate matrix"
    );
    let mut data = lines.filter_map(|l| match l {
        Ok(s) if s.trim().is_empty() || s.trim_start().starts_with('%') => None,
        other => Some(other),
    });
    let dims: Vec<usize> = data
        .next()
        .context("Missing dimensions")??
        .split_whitespace()
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    ensure!(
        dims.len() == 3 && dims[0] == kept.len() && dims[1] == ids.len(),
        "10x dimensions disagree with features or barcodes"
    );
    let mut cells = vec![Vec::new(); ids.len()];
    let mut n = 0;
    for line in data {
        let line = line?;
        let mut f = line.split_whitespace();
        let gene: usize = f.next().context("Missing feature")?.parse()?;
        let cell: usize = f.next().context("Missing barcode")?.parse()?;
        let value: f64 = f.next().context("Missing expression")?.parse()?;
        ensure!(
            gene > 0
                && gene <= kept.len()
                && cell > 0
                && cell <= ids.len()
                && value.is_finite()
                && f.next().is_none(),
            "Invalid 10x entry {}",
            n + 1
        );
        if let Some(index) = kept[gene - 1] {
            if value != 0. {
                cells[cell - 1].push((index, value));
            }
        }
        n += 1;
    }
    ensure!(n == dims[2], "Wrong number of Matrix Market entries");
    for row in &mut cells {
        row.sort_unstable_by_key(|e| e.0);
        row.dedup_by(|a, b| {
            if a.0 == b.0 {
                b.1 += a.1;
                true
            } else {
                false
            }
        });
    }
    Ok(Matrix {
        name: filename(dir),
        sparse_input: true,
        genes,
        ids,
        cells,
    })
}
