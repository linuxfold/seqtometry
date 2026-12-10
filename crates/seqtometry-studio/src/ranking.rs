use super::Signature;
use crate::{input::Matrix, score::Population};
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub struct Suggestion {
    pub id: usize,
    pub matched: usize,
    pub support: f64,
    pub coherence: f64,
    pub rank: f64,
    pub enrichment: f64,
    pub supporting_markers: Vec<String>,
    pub neighborhood_fraction: f64,
    pub sampled_cells: usize,
    pub redundancy: f64,
}

// Bound analysis cost and make the selected barcodes independent of row order.
// Use FNV-1a with a SplitMix64 finalizer to disperse even short, similar IDs.
fn sample_rows(matrix: &Matrix, rows: &[usize]) -> Vec<usize> {
    let mut ordered: Vec<_> = rows
        .iter()
        .map(|&row| {
            let mut h = 0xcbf29ce484222325u64;
            for &b in matrix.ids[row].as_bytes() {
                h = (h ^ b as u64).wrapping_mul(0x100000001b3);
            }
            h = (h ^ (h >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            h = (h ^ (h >> 27)).wrapping_mul(0x94d049bb133111eb);
            (h ^ (h >> 31), matrix.ids[row].as_str(), row)
        })
        .collect();
    if ordered.len() > 512 {
        ordered.select_nth_unstable(512);
        ordered.truncate(512);
    }
    ordered.sort_unstable();
    ordered.into_iter().map(|(_, _, row)| row).collect()
}

fn expression(matrix: &Matrix, row: usize, gene: usize) -> f64 {
    let cell = &matrix.cells[row];
    cell.binary_search_by_key(&gene, |v| v.0)
        .map_or(0., |i| cell[i].1)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn squared_distance(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum()
}

fn normalize(values: &mut [f64]) -> bool {
    let norm = dot(values, values).sqrt();
    if norm > 0. && norm.is_finite() {
        for v in values {
            *v /= norm;
        }
        true
    } else {
        false
    }
}

// Lloyd's algorithm with deterministic farthest-first centers. Stop early if
// the sampled cells have fewer distinct profiles than requested centers.
fn partition(features: &[Vec<f64>], requested: usize) -> Vec<Vec<usize>> {
    let width = features[0].len();
    let mut centers = vec![features[0].clone()];
    let mut nearest = vec![f64::INFINITY; features.len()];
    for _ in 1..requested {
        let mut farthest = 0;
        for (i, row) in features.iter().enumerate() {
            nearest[i] = nearest[i].min(squared_distance(row, centers.last().unwrap()));
            if nearest[i] > nearest[farthest] {
                farthest = i;
            }
        }
        if nearest[farthest] <= 0. {
            break;
        }
        centers.push(features[farthest].clone());
    }
    let mut assignments = vec![usize::MAX; features.len()];
    for _ in 0..12 {
        let mut counts = vec![0; centers.len()];
        let mut sums = vec![vec![0.; width]; centers.len()];
        let mut changed = false;
        for (i, row) in features.iter().enumerate() {
            let cluster = centers
                .iter()
                .map(|c| squared_distance(c, row))
                .enumerate()
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap()
                .0;
            changed |= assignments[i] != cluster;
            assignments[i] = cluster;
            counts[cluster] += 1;
            for (sum, x) in sums[cluster].iter_mut().zip(row) {
                *sum += x;
            }
        }
        if !changed {
            break;
        }
        for ((center, sum), count) in centers.iter_mut().zip(sums).zip(counts) {
            if count > 0 {
                for (v, x) in center.iter_mut().zip(sum) {
                    *v = x / count as f64;
                }
            }
        }
    }
    let mut members = vec![Vec::new(); centers.len()];
    for (i, k) in assignments.into_iter().enumerate() {
        members[k].push(i);
    }
    members
}

struct Neighborhood {
    // A bounded rank weight for each gene in a neighborhood's upregulated tail.
    evidence: Vec<f64>,
    mean: f64,
    variance: f64,
    size: usize,
}

fn neighborhoods(matrix: &Matrix, p: &Population, rows: &[usize]) -> Vec<Neighborhood> {
    let mut active: Vec<_> = (0..matrix.genes.len())
        .filter(|&g| p.sds[g] > 0. && p.sds[g].is_finite())
        .collect();
    if active.is_empty() {
        return Vec::new();
    }
    let mut dispersions: Vec<_> = active.iter().map(|&g| p.sds[g]).collect();
    let q90 = (dispersions.len() - 1) * 9 / 10;
    dispersions.select_nth_unstable_by(q90, f64::total_cmp);
    // Stabilize effects near zero, especially after expression imputation.
    let scale = dispersions[q90] * 0.25;
    let dispersion = |g: usize| p.sds[g] / (p.means[g].abs() + scale).sqrt();
    active.sort_unstable_by(|&a, &b| dispersion(b).total_cmp(&dispersion(a)).then(a.cmp(&b)));
    let variable = &active[..active.len().min(256)];
    let features: Vec<Vec<_>> = rows
        .iter()
        .map(|&row| {
            variable
                .iter()
                .map(|&g| {
                    ((expression(matrix, row, g) - p.means[g]) / (p.sds[g] + scale)).clamp(-4., 4.)
                })
                .collect()
        })
        .collect();
    let mut totals = vec![0.; matrix.genes.len()];
    for &row in rows {
        for &(g, x) in &matrix.cells[row] {
            totals[g] += x;
        }
    }
    let n = rows.len();
    let fine = ((n as f64 / 2.).sqrt().round() as usize).clamp(2, 16);
    let mut resolutions = vec![fine.div_ceil(3).max(2), fine];
    resolutions.dedup();
    let mut distinct = HashSet::new();
    let mut out = Vec::new();
    for k in resolutions {
        for cells in partition(&features, k) {
            let size = cells.len();
            if size < n.div_ceil(128) || size >= n || !distinct.insert(cells.clone()) {
                continue;
            }
            let mut effects = vec![0.; totals.len()];
            for i in cells {
                for &(g, x) in &matrix.cells[rows[i]] {
                    effects[g] += x;
                }
            }
            for &g in &active {
                let sum = effects[g];
                let difference = sum / size as f64 - (totals[g] - sum) / (n - size) as f64;
                effects[g] = difference / (p.sds[g] + scale);
            }
            let mut order = active.clone();
            order.sort_unstable_by(|&a, &b| effects[b].total_cmp(&effects[a]).then(a.cmp(&b)));
            // Tied effects get the same rank. Taper the top decile rather than
            // letting one exceptionally abundant marker decide a signature.
            let window = order.len().div_ceil(10).max(4).min(order.len());
            let mut evidence = vec![0.; totals.len()];
            let mut first = 0;
            for (i, &g) in order.iter().enumerate() {
                if i == 0 || effects[g] != effects[order[i - 1]] {
                    first = i;
                }
                if first >= window || effects[g] <= 0. {
                    break;
                }
                evidence[g] = (1. - first as f64 / window as f64).powi(3);
            }
            let mean = evidence.iter().sum::<f64>() / active.len() as f64;
            let variance = (dot(&evidence, &evidence) / active.len() as f64 - mean * mean).max(0.);
            out.push(Neighborhood {
                evidence,
                mean,
                variance,
                size,
            });
        }
    }
    out
}

struct Candidate {
    suggestion: Suggestion,
    genes: Vec<usize>,
    // Positive enrichment across the same coarse and fine neighborhoods for all candidates.
    pattern: Vec<f64>,
    exact_duplicate: bool,
}

fn intersection(a: &[usize], b: &[usize]) -> usize {
    let (mut i, mut j, mut shared) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
                shared += 1;
            }
        }
    }
    shared
}

fn diversify(mut remaining: Vec<Candidate>) -> Vec<Suggestion> {
    let mut out = Vec::with_capacity(remaining.len());
    while !remaining.is_empty() {
        let i = remaining
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                a.suggestion
                    .rank
                    .total_cmp(&b.suggestion.rank)
                    .then_with(|| b.exact_duplicate.cmp(&a.exact_duplicate))
                    .then_with(|| b.suggestion.id.cmp(&a.suggestion.id))
            })
            .unwrap()
            .0;
        let selected = remaining.swap_remove(i);
        if selected.suggestion.enrichment > 0. && !selected.exact_duplicate {
            for other in &mut remaining {
                if other.genes == selected.genes {
                    other.exact_duplicate = true;
                    other.suggestion.redundancy = 1.;
                    other.suggestion.rank = 0.;
                    continue;
                }
                if other.exact_duplicate {
                    continue;
                }
                let shared = intersection(&selected.genes, &other.genes);
                let jaccard =
                    shared as f64 / (selected.genes.len() + other.genes.len() - shared) as f64;
                let similarity = dot(&selected.pattern, &other.pattern)
                    .clamp(0., 1.)
                    .powi(2)
                    .max(jaccard);
                let s = &mut other.suggestion;
                s.redundancy = s.redundancy.max(similarity);
                s.rank = s.enrichment * (1. - 0.9 * s.redundancy);
            }
        }
        out.push(selected.suggestion);
    }
    out
}

pub fn suggest_for_species(
    sets: &[Signature],
    p: &Population,
    matrix: &Matrix,
    species: &str,
) -> Vec<Suggestion> {
    if p.rows.len() < 2 {
        return Vec::new();
    }
    let rows = sample_rows(matrix, &p.rows);
    let n = rows.len();
    let mut by_symbol = HashMap::new();
    for (g, symbol) in matrix.genes.iter().enumerate() {
        if p.sds[g] > 0. && p.sds[g].is_finite() {
            // One feature per symbol in recommendation evidence. Scoring uses
            // the released R behavior for duplicate features independently.
            let representative = by_symbol.entry(symbol.as_str()).or_insert(g);
            if p.sds[g] > p.sds[*representative] {
                *representative = g;
            }
        }
    }
    let mut candidates = Vec::new();
    let mut frequency = vec![0; matrix.genes.len()];
    let mut unique_sets = HashSet::new();
    for (id, s) in sets
        .iter()
        .enumerate()
        .filter(|(_, s)| s.accepts_species(species))
    {
        let mut genes: Vec<_> = s
            .genes
            .iter()
            .filter_map(|g| by_symbol.get(g.as_str()).copied())
            .collect();
        genes.sort_unstable();
        genes.dedup();
        if genes.is_empty() {
            continue;
        }
        if unique_sets.insert(genes.clone()) {
            for &g in &genes {
                frequency[g] += 1;
            }
        }
        candidates.push((id, genes));
    }
    if candidates.is_empty() {
        return Vec::new();
    }
    let groups = neighborhoods(matrix, p, &rows);
    let mut profiles = HashMap::new();
    let mut weights = vec![0.; frequency.len()];
    for (g, frequency) in frequency.into_iter().enumerate().filter(|(_, f)| *f > 0) {
        weights[g] = 1. + ((1. + unique_sets.len() as f64) / (1. + frequency as f64)).ln();
        let mut values: Vec<_> = rows.iter().map(|&r| expression(matrix, r, g)).collect();
        let mean = values.iter().sum::<f64>() / n as f64;
        for x in &mut values {
            *x -= mean;
        }
        if normalize(&mut values) {
            profiles.insert(g, values);
        }
    }
    let mut ranked = Vec::with_capacity(candidates.len());
    for (id, genes) in candidates {
        let matched = genes.len();
        let mut combined = vec![0.; n];
        let mut count = 0;
        for &g in &genes {
            if let Some(values) = profiles.get(&g) {
                for (sum, x) in combined.iter_mut().zip(values) {
                    *sum += x;
                }
                count += 1;
            }
        }
        let coherence = if count > 1 {
            ((dot(&combined, &combined) - count as f64) / (count * (count - 1)) as f64)
                .clamp(-1., 1.)
        } else {
            0.
        };
        let weight = genes.iter().map(|&g| weights[g]).sum::<f64>();
        let squared = genes.iter().map(|&g| weights[g].powi(2)).sum::<f64>();
        let support = genes
            .iter()
            .map(|&g| p.detected[g] as f64 / p.rows.len() as f64)
            .sum::<f64>()
            / matched as f64;
        let coverage = matched as f64 / sets[id].genes.len() as f64;
        let mut pattern = Vec::with_capacity(groups.len());
        let mut best = 0.;
        let mut best_group = None;
        for group in &groups {
            let sum = genes
                .iter()
                .map(|&g| weights[g] * group.evidence[g])
                .sum::<f64>();
            // Standardize against the full variable-gene background. Eight
            // mean-weight pseudo-markers stabilize very short or partial sets.
            let variance = group.variance * (squared + 8. * (weight / matched as f64).powi(2));
            let standardized = if variance > 0. {
                ((sum - weight * group.mean) / variance.sqrt()).max(0.)
            } else {
                0.
            };
            let enrichment = standardized
                * coverage.sqrt()
                * (group.size as f64 / (group.size + 4) as f64).sqrt();
            pattern.push(enrichment);
            if enrichment > best {
                best = enrichment;
                best_group = Some(group);
            }
        }
        let mut supporting = Vec::new();
        let mut neighborhood_fraction = 0.;
        if let Some(group) = best_group {
            neighborhood_fraction = group.size as f64 / n as f64;
            // 0.125 is the midpoint of the rank window after the cubic taper.
            supporting.extend(
                genes
                    .iter()
                    .copied()
                    .filter(|&g| group.evidence[g] >= 0.125),
            );
            supporting.sort_unstable_by(|&a, &b| {
                group.evidence[b]
                    .total_cmp(&group.evidence[a])
                    .then(a.cmp(&b))
            });
        }
        for v in &mut pattern {
            *v = (*v - 0.25 * best).max(0.);
        }
        normalize(&mut pattern);
        ranked.push(Candidate {
            suggestion: Suggestion {
                id,
                matched,
                support,
                coherence,
                enrichment: best,
                rank: best,
                supporting_markers: supporting
                    .into_iter()
                    .map(|g| matrix.genes[g].clone())
                    .collect(),
                sampled_cells: n,
                neighborhood_fraction,
                redundancy: 0.,
            },
            genes,
            pattern,
            exact_duplicate: false,
        });
    }
    diversify(ranked)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    fn signatures() -> Vec<Signature> {
        [
            ("A", vec![0, 1, 2, 3, 4, 5]),
            ("A copy", vec![4, 5, 3, 2, 1, 0]),
            ("B", vec![6, 7, 8, 9, 10, 11]),
            ("mixed background", vec![20, 24, 36, 40, 61, 67]),
        ]
        .into_iter()
        .map(|(name, genes)| Signature {
            name: name.to_string(),
            source: "PanglaoDB · Mouse · test".into(),
            genes: genes.into_iter().map(|i| format!("G{i}")).collect(),
        })
        .collect()
    }

    fn matrix() -> Arc<Matrix> {
        let n = 900;
        let cells = (0..n)
            .map(|i| {
                (0..80)
                    .map(|g| {
                        let x = ((i * 31 + g * 43 + (i + 1) * (g + 13)) % 19) as f64 / 8.;
                        let program =
                            (g < 6 && i % 10 <= 1) || ((6..12).contains(&g) && i % 20 == 7);
                        (g, if program { x + 24. } else { x })
                    })
                    .collect()
            })
            .collect();
        Arc::new(Matrix {
            genes: (0..80).map(|g| format!("G{g}")).collect(),
            ids: (0..n).map(|r| format!("c{r}")).collect(),
            cells,
            name: "synthetic".into(),
            sparse_input: false,
        })
    }

    #[test]
    fn ranks_separate_enriched_programs_before_duplicates_and_mixed_markers() {
        let m = matrix();
        let p = Population::with_budget(&m, (0..m.cells.len()).collect(), 0);
        let mut sets = signatures();
        let initial = suggest_for_species(&sets, &p, &m, "Mouse");
        let ids: Vec<_> = initial.iter().map(|x| x.id).collect();
        assert!(ids[..2].contains(&0) && ids[..2].contains(&2), "{ids:?}");
        assert_eq!(*ids.last().unwrap(), 1);
        assert_eq!(initial.last().unwrap().redundancy, 1.);
        assert!(initial[..2].iter().all(|x| x.supporting_markers.len() >= 3
            && x.enrichment > 0.
            && x.sampled_cells == 512));
        assert!(initial.windows(2).all(|rs| rs[0].rank >= rs[1].rank));
        for g in 0..40 {
            sets.push(Signature {
                name: format!("wrong organism {g}"),
                source: "PanglaoDB · Human · test".into(),
                genes: vec!["G1".into(), format!("G{g}")],
            });
        }
        let reordered = Population::with_budget(&m, (0..m.cells.len()).rev().collect(), 0);
        let filtered = suggest_for_species(&sets, &reordered, &m, "Mouse");
        for (a, b) in filtered.iter().zip(&initial) {
            assert_eq!(a.id, b.id);
            assert!((a.rank - b.rank).abs() < 1e-8);
            assert_eq!(a.supporting_markers, b.supporting_markers);
        }
    }

    #[test]
    fn empty_or_invariant_gate_has_no_suggestion() {
        let m = Arc::new(Matrix {
            genes: vec!["G1".into()],
            ids: vec!["a".into(), "b".into()],
            cells: vec![vec![(0, 1.)]; 2],
            name: "constant".into(),
            sparse_input: false,
        });
        for rows in [vec![], vec![0], vec![0, 1]] {
            let p = Population::with_budget(&m, rows, 0);
            assert!(suggest_for_species(&signatures(), &p, &m, "Mouse").is_empty());
        }
    }
}
