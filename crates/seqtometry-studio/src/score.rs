use crate::input::Matrix;
use rayon::prelude::*;
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

#[repr(C)]
#[derive(Clone, Copy)]
struct RankedGene {
    value: f64,
    index: usize,
}
unsafe extern "C" {
    fn seq_walk(hits: *const usize, k: usize, n: usize) -> f64;
    fn seq_sparse_moments(x: *const f64, k: usize, n: usize, mean: *mut f64, sd: *mut f64);
    fn seq_rank(x: *mut RankedGene, n: usize);
    fn seq_moments(x: *const f64, n: usize, mean: *mut f64, sd: *mut f64);
}

enum Ranks {
    Short(Vec<u16>),
    Long(Vec<u32>),
}
impl Ranks {
    fn get(&self, i: usize) -> usize {
        match self {
            Self::Short(v) => v[i] as usize,
            Self::Long(v) => v[i] as usize,
        }
    }
}

/// A population has its own reference distribution. Reuse its ranks for every signature.
pub struct Population {
    pub rows: Vec<usize>,
    pub means: Vec<f64>,
    pub sds: Vec<f64>,
    pub detected: Vec<usize>,
    active: Vec<usize>,
    ranks: Vec<Ranks>,
    matrix: Arc<Matrix>,
    template: Vec<RankedGene>,
    indices: Vec<Option<usize>>,
    by_symbol: HashMap<String, Vec<usize>>,
}
impl Population {
    pub fn new(m: &Arc<Matrix>, rows: Vec<usize>) -> Self {
        Self::with_budget(m, rows, 128 * 1024 * 1024)
    }
    pub fn with_budget(m: &Arc<Matrix>, rows: Vec<usize>, bytes: usize) -> Self {
        let n = rows.len();
        let mut columns = vec![Vec::new(); m.genes.len()];
        for (local, &cell) in rows.iter().enumerate() {
            for &(g, v) in &m.cells[cell] {
                columns[g].push((local, v));
            }
        }
        let moments: Vec<_> = columns
            .par_iter()
            .map_init(Vec::new, |scratch, col| {
                if col.is_empty() || n < 2 {
                    return (col.first().map_or(0., |x| x.1), 0., col.len());
                }
                if m.sparse_input {
                    scratch.clear();
                    scratch.extend(col.iter().map(|x| x.1));
                    let (mut mean, mut sd) = (0., 0.);
                    unsafe {
                        seq_sparse_moments(scratch.as_ptr(), scratch.len(), n, &mut mean, &mut sd);
                    }
                    return (mean, sd, col.len());
                }
                scratch.resize(n, 0.);
                for &(c, v) in col {
                    scratch[c] = v;
                }
                let (mut mean, mut sd) = (0., 0.);
                // The C function reads exactly n initialized doubles and writes two scalars.
                unsafe {
                    seq_moments(scratch.as_ptr(), n, &mut mean, &mut sd);
                }
                for &(c, _) in col {
                    scratch[c] = 0.;
                }
                (mean, sd, col.len())
            })
            .collect();
        drop(columns);
        let means = moments.iter().map(|x| x.0).collect::<Vec<_>>();
        let sds = moments.iter().map(|x| x.1).collect::<Vec<_>>();
        let detected = moments.iter().map(|x| x.2).collect();
        let active: Vec<_> = (0..m.genes.len())
            .filter(|&g| sds[g] > 0. && sds[g].is_finite())
            .collect();
        let mut indices = vec![None; m.genes.len()];
        let mut by_symbol = HashMap::<String, Vec<usize>>::new();
        for (k, &g) in active.iter().enumerate() {
            indices[g] = Some(k);
            by_symbol.entry(m.genes[g].clone()).or_default().push(k);
        }
        let template: Vec<_> = active
            .iter()
            .enumerate()
            .map(|(index, &g)| RankedGene {
                index,
                value: (0. - means[g]) / sds[g],
            })
            .collect();
        let per_cell = active
            .len()
            .saturating_mul(if active.len() <= u16::MAX as usize {
                2
            } else {
                4
            });
        let mut result = Self {
            rows,
            means,
            sds,
            detected,
            active,
            ranks: vec![],
            matrix: m.clone(),
            indices,
            template,
            by_symbol,
        };
        if per_cell.saturating_mul(result.rows.len()) <= bytes {
            result.ranks = result
                .rows
                .par_iter()
                .map_init(Vec::new, |scratch, &row| result.rank_row(scratch, row))
                .collect();
        }
        result
    }
    fn rank_row(&self, scratch: &mut Vec<RankedGene>, row: usize) -> Ranks {
        scratch.clear();
        scratch.extend_from_slice(&self.template);
        for &(g, v) in &self.matrix.cells[row] {
            if let Some(i) = self.indices[g] {
                scratch[i].value = (v - self.means[g]) / self.sds[g];
            }
        }
        // The packet buffer is initialized, contiguous and layout-compatible with C++.
        if !scratch.is_empty() {
            unsafe {
                seq_rank(scratch.as_mut_ptr(), scratch.len());
            }
        }
        if scratch.len() <= u16::MAX as usize {
            let mut inverse = vec![0u16; scratch.len()];
            for (pos, g) in scratch.iter().enumerate() {
                inverse[g.index] = pos as u16;
            }
            Ranks::Short(inverse)
        } else {
            let mut inverse = vec![0u32; scratch.len()];
            for (pos, g) in scratch.iter().enumerate() {
                inverse[g.index] = pos as u32;
            }
            Ranks::Long(inverse)
        }
    }
    pub fn indices(&self, genes: &[String]) -> Vec<usize> {
        let mut out: Vec<_> = genes
            .iter()
            .filter_map(|g| self.by_symbol.get(g))
            .flatten()
            .copied()
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
    pub fn active_gene(&self, index: usize) -> usize {
        self.active[index]
    }
    pub fn contains_gene(&self, g: &str) -> bool {
        self.by_symbol.contains_key(g)
    }
    pub fn scores_many(&self, sets: &[&[String]], minmax: bool) -> Vec<Vec<f64>> {
        if sets.is_empty() {
            return Vec::new();
        }
        let members: Vec<_> = sets.iter().map(|s| self.indices(s)).collect();
        let n = self.active.len();
        let by_cell: Vec<Vec<f64>> = self
            .rows
            .par_iter()
            .enumerate()
            .map_init(
                || (Vec::new(), Vec::new()),
                |(scratch, hits), (i, &row)| {
                    let transient;
                    let cell = if let Some(r) = self.ranks.get(i) {
                        r
                    } else {
                        transient = self.rank_row(scratch, row);
                        &transient
                    };
                    members
                        .iter()
                        .map(|genes| {
                            if genes.is_empty() {
                                return -1.;
                            }
                            if genes.len() == n {
                                return 1.;
                            }
                            hits.clear();
                            hits.extend(genes.iter().map(|&g| cell.get(g)));
                            hits.sort_unstable_by(|a, b| b.cmp(a));
                            // Sorted positions are distinct, within [0,n), and k is nonzero and less than n.
                            unsafe { seq_walk(hits.as_ptr(), hits.len(), n) }
                        })
                        .collect()
                },
            )
            .collect();
        (0..sets.len())
            .map(|j| {
                let mut col: Vec<_> = by_cell.iter().map(|v| v[j]).collect();
                if minmax {
                    let low = col.iter().copied().fold(f64::INFINITY, f64::min);
                    let high = col.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    for v in &mut col {
                        *v = (*v - low) / (high - low);
                    }
                }
                col
            })
            .collect()
    }
}

/// Sample up to 128 evenly spaced cells for a bounded co-expression estimate.
/// Each vector is centered and length-normalized. Its dot product with another
/// gene is the sampled correlation. The squared norm of the sum gives the mean
/// pairwise correlation without enumerating gene pairs.
pub fn marker_profiles(
    matrix: &Matrix,
    p: &Population,
    sets: &[crate::library::Signature],
) -> HashMap<String, Vec<f64>> {
    let n = p.rows.len().min(128);
    let mut profiles = HashMap::new();
    if n < 2 {
        return profiles;
    }
    let sample: Vec<_> = (0..n)
        .map(|j| &matrix.cells[p.rows[(2 * j + 1) * p.rows.len() / (2 * n)]])
        .collect();
    let wanted: HashSet<_> = sets
        .iter()
        .flat_map(|s| s.genes.iter().map(String::as_str))
        .collect();
    for &g in &p.active {
        let name = &matrix.genes[g];
        if !wanted.contains(name.as_str()) || profiles.contains_key(name) {
            continue;
        }
        let mut vals: Vec<_> = sample
            .iter()
            .map(|cell| {
                cell.binary_search_by_key(&g, |e| e.0)
                    .map_or(0., |i| cell[i].1)
            })
            .collect();
        let mean = vals.iter().sum::<f64>() / n as f64;
        for v in &mut vals {
            *v -= mean;
        }
        let norm = vals.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm > 0. {
            for v in &mut vals {
                *v /= norm;
            }
            profiles.insert(name.clone(), vals);
        }
    }
    profiles
}

#[derive(serde::Serialize)]
pub struct MarkerEvidence {
    pub gene: String,
    pub effect: f64,
    pub selected_mean: f64,
    pub comparison_mean: f64,
    pub selected_detected_fraction: f64,
    pub comparison_detected_fraction: f64,
}

pub fn markers(
    matrix: &Matrix,
    parent: &[usize],
    selected: &[usize],
    limit: usize,
) -> Vec<(String, f64)> {
    marker_evidence(matrix, parent, selected, limit)
        .into_iter()
        .map(|m| (m.gene, m.effect))
        .collect()
}

/// Rank positive differences from the other rows in the comparison using
/// standardized expression contrast and detection support. Duplicate symbols
/// retain the measurements for the feature with the highest effect.
pub(crate) fn marker_evidence(
    matrix: &Matrix,
    parent: &[usize],
    selected: &[usize],
    limit: usize,
) -> Vec<MarkerEvidence> {
    if selected.is_empty() || selected.len() >= parent.len() {
        return vec![];
    }
    let fg = selected.len() as f64;
    let bg = (parent.len() - selected.len()) as f64;
    let n = parent.len() as f64;
    let mut total = vec![0.; matrix.genes.len()];
    let mut squares = vec![0.; total.len()];
    let mut total_detected = vec![0usize; total.len()];
    for &r in parent {
        for &(g, v) in &matrix.cells[r] {
            total[g] += v;
            squares[g] += v * v;
            total_detected[g] += usize::from(v != 0.);
        }
    }
    let mut sums = vec![0.; total.len()];
    let mut nonzero = vec![0usize; total.len()];
    for &r in selected {
        for &(g, v) in &matrix.cells[r] {
            sums[g] += v;
            nonzero[g] += usize::from(v != 0.);
        }
    }
    let mut scored = Vec::new();
    for g in 0..total.len() {
        let support = nonzero[g] as f64 / fg;
        let variance = (squares[g] - total[g] * total[g] / n) / (n - 1.);
        if support < 0.1 || variance <= 0. {
            continue;
        }
        let selected_mean = sums[g] / fg;
        let comparison_mean = (total[g] - sums[g]) / bg;
        let contrast = selected_mean - comparison_mean;
        let effect = contrast / variance.sqrt() * support.sqrt();
        if effect > 0. && effect.is_finite() {
            scored.push(MarkerEvidence {
                gene: matrix.genes[g].clone(),
                effect,
                selected_mean,
                comparison_mean,
                selected_detected_fraction: support,
                comparison_detected_fraction: (total_detected[g] - nonzero[g]) as f64 / bg,
            });
        }
    }
    scored.sort_by(|a, b| b.effect.total_cmp(&a.effect).then(a.gene.cmp(&b.gene)));
    let mut seen = HashSet::new();
    scored.retain(|m| seen.insert(m.gene.clone()));
    scored.truncate(limit);
    scored
}
