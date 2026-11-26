//! `--mst_knn` sparsification: prune a square similarity matrix to the
//! maximum spanning tree (MST) plus the OR-symmetric k-nearest-neighbor (kNN)
//! edges. Mirrors `domainator.transform_matrix.apply_mst_knn_sparsification`
//! (the canonical batch path; the Python tools also have a streaming
//! `StreamingMstKnnAccumulator` that is proven equivalent to it).
//!
//! Used by `seq_dist`/`compare_contigs` to keep SSN output small: the result
//! preserves connected-component structure (what mst_knn is used for in
//! clustering) while dropping the bulk of low-weight edges.

use std::collections::{HashMap, HashSet};

use rayon::prelude::*;

use super::ssn::{desc_key, score_from_desc_key};
use super::{
    balanced_row_ranges, build_sparse_max, csr_index, csr_row, csr_rows_sorted,
    for_each_lower_pair, DataMatrix, Storage,
};

/// A canonical undirected pair, always `(min_index, max_index)`.
type Pair = (usize, usize);
/// The pairs an MST/kNN pass keeps, in upstream's edge-dict insertion order (the MST
/// in tree order, then each node's ranked neighbors in node order), plus the
/// symmetric score of each kept pair that has one.
type KeptEdges = (Vec<Pair>, HashMap<Pair, f64>);

/// How the maximum spanning forest breaks ties between equal-scoring edges, which
/// decides which of two equal edges joins the tree. Upstream builds it two ways and
/// documents that they may pick different, equally valid forests: the batch
/// `MaxTree` (`transform_matrix`, `build_ssn`) and the streaming accumulator
/// (`seq_dist`, `compare_contigs`), so each port follows its tool's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TreeTies {
    /// `MaxTree`'s order: score descending, ties by row-major index descending.
    Batch,
    /// Score descending, ties by (larger index, smaller index) ascending, which is
    /// what the streaming accumulator ends with.
    Streaming,
    /// Score descending, ties by the stored cell's (row, column) ascending: the
    /// streaming accumulator's own order over the cells it is fed, for a matrix that
    /// holds exactly those cells. `kmer_dist` feeds the upper triangle of an uncapped
    /// self-comparison and whole capped rows otherwise, and keeps its matrix that way
    /// until the forest is built.
    Entries,
}

/// `score > lower_bound` (the `include_equal=False` gate used everywhere here).
#[inline]
fn passes_lb(score: f64, lower_bound: f64) -> bool {
    score > lower_bound
}

/// Visit every stored entry `(row, col, value)` of `m` (dense or sparse).
fn for_each_entry(m: &DataMatrix, mut f: impl FnMut(usize, usize, f64)) {
    let nc = m.ncols();
    match &m.storage {
        Storage::Dense(d) => {
            for r in 0..m.nrows() {
                for c in 0..nc {
                    f(r, c, d[r * nc + c]);
                }
            }
        }
        Storage::Sparse {
            values,
            indices,
            indptr,
        } => {
            for r in 0..m.nrows() {
                for k in csr_row(indptr, r) {
                    f(r, csr_index(indices[k]), values[k]);
                }
            }
        }
    }
}

/// Disjoint-set (union-find) with path compression, used for Kruskal's MST.
/// Shared with the `ssn` module (the SSN `MaxTree` builds the same forest).
pub(crate) struct UnionFind {
    parent: Vec<usize>,
}

impl UnionFind {
    pub(crate) fn new(n: usize) -> Self {
        UnionFind {
            parent: (0..n).collect(),
        }
    }
    pub(crate) fn find(&mut self, mut x: usize) -> usize {
        let mut root = x;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        while self.parent[x] != x {
            let next = self.parent[x];
            self.parent[x] = root;
            x = next;
        }
        root
    }
    /// Merge the sets of `x` and `y`; returns `true` if they were distinct.
    pub(crate) fn union(&mut self, x: usize, y: usize) -> bool {
        let (rx, ry) = (self.find(x), self.find(y));
        if rx != ry {
            self.parent[rx] = ry;
            true
        } else {
            false
        }
    }
}

/// The symmetric candidate score of a pair stored as `a` and `b` (`None` = not stored):
/// the max over its **non-zero** stored sides, folded with `>` from `-inf` (so a NaN
/// never wins), or `None` when no side is non-zero. Zeros are skipped *before* the max,
/// unlike the SSN tree's rule, so a pair stored only as a negative keeps it. This is
/// [`mst_knn_kept_by_maps`]'s `sym` rule, pair by pair.
fn sym_pair_score(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    let mut best = None;
    for v in [a, b].into_iter().flatten() {
        if v != 0.0 {
            let e = best.get_or_insert(f64::NEG_INFINITY);
            if v > *e {
                *e = v;
            }
        }
    }
    best
}

/// Every pair's symmetric score, both directions, as CSR: row `x` lists `(y, score)`
/// for every `y != x` with a score, in ascending `y`. A node's neighbor list for the
/// kNN ranking, and the score of any pair by binary search.
struct SymScores {
    indptr: Vec<usize>,
    cols: Vec<u32>,
    scores: Vec<f64>,
}

impl SymScores {
    fn row(&self, x: usize) -> std::ops::Range<usize> {
        self.indptr[x]..self.indptr[x + 1]
    }

    /// The score of the pair `(x, y)`, if it has one.
    fn get(&self, x: usize, y: usize) -> Option<f64> {
        let row = self.row(x);
        let at = self.cols[row.clone()].binary_search(&node_u32(y)).ok()?;
        Some(self.scores[row.start + at])
    }

    /// Build them from `m`, or `None` for a sparse matrix whose rows are not sorted.
    ///
    /// First the lower triangle, by row ranges in parallel (a sparse matrix through
    /// [`for_each_lower_pair`]); then the full rows, each output range filling only its
    /// own rows: its lower half copied, its upper half gathered from the later rows by
    /// binary search.
    fn from_matrix(m: &DataMatrix) -> Option<SymScores> {
        let n = m.nrows();
        let lower_rows = |rows: std::ops::Range<usize>| -> (Vec<usize>, Vec<u32>, Vec<f64>) {
            let (mut lengths, mut cols, mut scores) = (Vec::new(), Vec::new(), Vec::new());
            let mut push_row = |cols: &Vec<u32>| lengths.push(cols.len());
            match &m.storage {
                Storage::Dense(d) => {
                    let nc = m.ncols();
                    for hi in rows {
                        for lo in 0..hi {
                            let pair = (Some(d[hi * nc + lo]), Some(d[lo * nc + hi]));
                            if let Some(s) = sym_pair_score(pair.0, pair.1) {
                                cols.push(node_u32(lo));
                                scores.push(s);
                            }
                        }
                        push_row(&cols);
                    }
                }
                Storage::Sparse {
                    values,
                    indices,
                    indptr,
                } => {
                    // Rows are visited in order, so a row ends when the next begins.
                    let mut current = rows.start;
                    for_each_lower_pair(values, indices, indptr, rows.clone(), |hi, lo, a, b| {
                        while current < hi {
                            push_row(&cols);
                            current += 1;
                        }
                        if let Some(s) = sym_pair_score(a, b) {
                            cols.push(node_u32(lo));
                            scores.push(s);
                        }
                    });
                    while current < rows.end {
                        push_row(&cols);
                        current += 1;
                    }
                }
            }
            (lengths, cols, scores)
        };
        let ranges = match &m.storage {
            Storage::Dense(_) => balanced_row_ranges(n, |r| r * r.saturating_sub(1) / 2),
            Storage::Sparse {
                indices, indptr, ..
            } => {
                if !csr_rows_sorted(n, indices, indptr) {
                    return None;
                }
                balanced_row_ranges(n, |r| csr_index(indptr[r]))
            }
        };
        let pieces: Vec<_> = ranges.into_par_iter().map(lower_rows).collect();

        // The lower triangle as one CSR (each piece's lengths are cumulative within it).
        let mut l_indptr = Vec::with_capacity(n + 1);
        l_indptr.push(0usize);
        let total: usize = pieces.iter().map(|p| p.1.len()).sum();
        let (mut l_cols, mut l_scores) = (Vec::with_capacity(total), Vec::with_capacity(total));
        for (lengths, cols, scores) in pieces {
            let base = l_cols.len();
            l_indptr.extend(lengths.iter().map(|&len| base + len));
            l_cols.extend(cols);
            l_scores.extend(scores);
        }

        // Full rows: the lower half of `x` is its own row, the upper half is `x`'s
        // column in every later row.
        let mut degree: Vec<usize> = (0..n).map(|x| l_indptr[x + 1] - l_indptr[x]).collect();
        for &c in &l_cols {
            degree[c as usize] += 1;
        }
        let mut indptr = Vec::with_capacity(n + 1);
        indptr.push(0usize);
        for x in 0..n {
            indptr.push(indptr[x] + degree[x]);
        }
        let mut cols = vec![0u32; indptr[n]];
        let mut scores = vec![0.0f64; indptr[n]];
        let ranges = balanced_row_ranges(n, |r| indptr[r]);
        let mut slices = Vec::with_capacity(ranges.len());
        let (mut cols_rest, mut scores_rest) = (&mut cols[..], &mut scores[..]);
        for rows in &ranges {
            let len = indptr[rows.end] - indptr[rows.start];
            let (c, c_rest) = cols_rest.split_at_mut(len);
            let (s, s_rest) = scores_rest.split_at_mut(len);
            (cols_rest, scores_rest) = (c_rest, s_rest);
            slices.push((rows.clone(), c, s));
        }
        slices.into_par_iter().for_each(|(rows, out_c, out_s)| {
            let base = indptr[rows.start];
            let mut next: Vec<usize> = rows.clone().map(|x| indptr[x] - base).collect();
            for x in rows.clone() {
                let own = l_indptr[x]..l_indptr[x + 1];
                let at = next[x - rows.start];
                out_c[at..at + own.len()].copy_from_slice(&l_cols[own.clone()]);
                out_s[at..at + own.len()].copy_from_slice(&l_scores[own.clone()]);
                next[x - rows.start] += own.len();
            }
            for h in rows.start + 1..n {
                let row = l_indptr[h]..l_indptr[h + 1];
                let from =
                    row.start + l_cols[row.clone()].partition_point(|&c| (c as usize) < rows.start);
                for k in from..row.end {
                    let c = l_cols[k] as usize;
                    if c >= rows.end {
                        break;
                    }
                    let slot = &mut next[c - rows.start];
                    out_c[*slot] = node_u32(h);
                    out_s[*slot] = l_scores[k];
                    *slot += 1;
                }
            }
        });
        Some(SymScores {
            indptr,
            cols,
            scores,
        })
    }
}

fn node_u32(i: usize) -> u32 {
    u32::try_from(i).expect("node indices fit in u32")
}

/// `(score, a, b)` as a key whose ascending order is score descending, then `a`
/// ascending, then `b` ascending: the streaming and per-cell trees' order.
fn ascending_tie_key(score: f64, a: usize, b: usize) -> u128 {
    ((desc_key(score) as u128) << 64) | ((node_u32(a) as u128) << 32) | node_u32(b) as u128
}

/// The pairs of a Kruskal scan over `keys` ([`ascending_tie_key`]s, sorted here) that
/// join two components and pass the lower bound, as canonical pairs in scan order.
fn kruskal_kept(n: usize, mut keys: Vec<u128>, lower_bound: f64) -> Vec<Pair> {
    keys.par_sort_unstable();
    let mut uf = UnionFind::new(n);
    let mut kept = Vec::new();
    for key in keys {
        let score = score_from_desc_key((key >> 64) as u64);
        let (a, b) = (((key >> 32) as u32) as usize, (key as u32) as usize);
        if uf.union(a, b) && passes_lb(score, lower_bound) {
            kept.push((a.min(b), a.max(b)));
        }
    }
    kept
}

/// Compute the kept undirected edge set (canonical pairs `a < b`) for MST ∪
/// OR-symmetric kNN, along with the symmetric candidate score `max(M[i,j], M[j,i])`
/// of each kept pair. Shared by [`apply_mst_knn`] (which writes the pruned matrix) and
/// `build_ssn`'s `--mst_knn` edge list, so both select identical edges.
///
/// Edge candidates are the *symmetric* scores ([`sym_pair_score`]); the MST is the
/// maximum spanning forest over them, and each node contributes its top-`k` neighbors
/// by symmetric score (an edge survives if it is in *either* endpoint's top-`k` — the
/// OR-symmetric rule).
///
/// The scores are computed once into [`SymScores`]; each node's `k` best neighbors are
/// a partial sort of its row, taken in parallel. A sparse matrix whose rows are not
/// sorted goes through [`mst_knn_kept_by_maps`], which selects the same edges.
pub(crate) fn mst_knn_kept(
    m: &DataMatrix,
    k: usize,
    lower_bound: f64,
    include_mst: bool,
    ties: TreeTies,
) -> KeptEdges {
    let n = m.nrows();
    let Some(sym) = SymScores::from_matrix(m) else {
        return mst_knn_kept_by_maps(m, k, lower_bound, include_mst, ties);
    };

    let mut seen: HashSet<Pair> = HashSet::new();
    let mut kept: Vec<Pair> = Vec::new();
    let mut scores: HashMap<Pair, f64> = HashMap::new();

    // --- MST (Kruskal over the maximum spanning forest) ---
    // Skipped entirely for a pure `--knn` graph, which therefore does NOT preserve
    // the connected components of the input. The forest is built over all nonzero
    // edges; an edge is kept only when it also passes the lower bound.
    let tree: Vec<Pair> = match (include_mst, ties) {
        (false, _) => Vec::new(),
        (true, TreeTies::Batch) => super::ssn::MaxTree::from_matrix(m)
            .edges
            .iter()
            .filter(|e| passes_lb(e.weight, lower_bound))
            .map(|e| (e.i.min(e.j), e.i.max(e.j)))
            .collect(),
        (true, TreeTies::Streaming) => {
            // (score, larger, smaller): each row's entries below its diagonal.
            let keys: Vec<u128> = (0..n)
                .into_par_iter()
                .flat_map_iter(|x| {
                    let sym = &sym;
                    sym.row(x)
                        .take_while(move |&p| (sym.cols[p] as usize) < x)
                        .map(move |p| ascending_tie_key(sym.scores[p], x, sym.cols[p] as usize))
                })
                .collect();
            kruskal_kept(n, keys, lower_bound)
        }
        (true, TreeTies::Entries) => {
            let mut keys = Vec::new();
            for_each_entry(m, |r, c, v| {
                if v != 0.0 && r != c {
                    keys.push(ascending_tie_key(v, r, c));
                }
            });
            kruskal_kept(n, keys, lower_bound)
        }
    };
    for pair in tree {
        if seen.insert(pair) {
            kept.push(pair);
            if let Some(s) = sym.get(pair.0, pair.1) {
                scores.insert(pair, s);
            }
        }
    }

    // --- OR-symmetric kNN ---
    // `k == 0` selects no neighbors at all, which with include_mst is how
    // `--mst_knn 0` spells "MST only". Each node's neighbors ranked by descending
    // symmetric score, ties by neighbor index ascending; keep the top-k that pass the
    // lower bound. Only the first `k` in that order can be kept, so a partial sort
    // finds them.
    if k > 0 {
        let chosen: Vec<Vec<(usize, f64)>> = (0..n)
            .into_par_iter()
            .map_init(Vec::new, |ranked: &mut Vec<u128>, node| {
                ranked.clear();
                ranked.extend(
                    sym.row(node)
                        .map(|p| ((desc_key(sym.scores[p]) as u128) << 64) | sym.cols[p] as u128),
                );
                if ranked.len() > k {
                    ranked.select_nth_unstable(k - 1);
                    ranked.truncate(k);
                }
                ranked.sort_unstable();
                ranked
                    .iter()
                    .map(|&key| (key as u32 as usize, score_from_desc_key((key >> 64) as u64)))
                    .take_while(|&(_, score)| passes_lb(score, lower_bound))
                    .collect()
            })
            .collect();
        for (node, neighbors) in chosen.into_iter().enumerate() {
            for (neighbor, score) in neighbors {
                let pair = (node.min(neighbor), node.max(neighbor));
                if seen.insert(pair) {
                    kept.push(pair);
                    scores.insert(pair, score);
                }
            }
        }
    }

    (kept, scores)
}

/// [`mst_knn_kept`] through maps over every entry: the original implementation, for a
/// sparse matrix whose rows are not sorted, and the oracle the fast path is tested
/// against. Its map holds every pair's score, not only the kept ones'.
fn mst_knn_kept_by_maps(
    m: &DataMatrix,
    k: usize,
    lower_bound: f64,
    include_mst: bool,
    ties: TreeTies,
) -> KeptEdges {
    let n = m.nrows();

    // Symmetric (undirected) candidate score per canonical pair (min, max).
    let mut sym: HashMap<(usize, usize), f64> = HashMap::new();
    for_each_entry(m, |r, c, v| {
        if v == 0.0 || r == c {
            return;
        }
        let key = if r < c { (r, c) } else { (c, r) };
        let e = sym.entry(key).or_insert(f64::NEG_INFINITY);
        if v > *e {
            *e = v;
        }
    });

    let mut seen: HashSet<Pair> = HashSet::new();
    let mut kept: Vec<Pair> = Vec::new();
    let mut keep = |pair: Pair| {
        if seen.insert(pair) {
            kept.push(pair);
        }
    };

    // --- MST (Kruskal over the maximum spanning forest) ---
    // Skipped entirely for a pure `--knn` graph, which therefore does NOT preserve
    // the connected components of the input.
    // The forest is built over all nonzero edges; an edge is kept only when it also
    // passes the lower bound.
    if include_mst && ties == TreeTies::Batch {
        for e in &super::ssn::MaxTree::from_matrix(m).edges {
            if passes_lb(e.weight, lower_bound) {
                keep((e.i.min(e.j), e.i.max(e.j)));
            }
        }
    }
    if include_mst && ties == TreeTies::Entries {
        let mut cells: Vec<(f64, usize, usize)> = Vec::new();
        for_each_entry(m, |r, c, v| {
            if v != 0.0 && r != c {
                cells.push((v, r, c));
            }
        });
        cells.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
        let mut uf = UnionFind::new(n);
        for &(score, r, c) in &cells {
            if uf.union(r, c) && passes_lb(score, lower_bound) {
                keep((r.min(c), r.max(c)));
            }
        }
    }
    if include_mst && ties == TreeTies::Streaming {
        let mut candidates: Vec<(f64, usize, usize)> =
            sym.iter().map(|(&(a, b), &s)| (s, b, a)).collect(); // (score, larger=b, smaller=a)
        candidates.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
        let mut uf = UnionFind::new(n);
        for &(score, larger, smaller) in &candidates {
            if uf.union(larger, smaller) && passes_lb(score, lower_bound) {
                keep((smaller, larger));
            }
        }
    }

    // --- OR-symmetric kNN ---
    // `k == 0` selects no neighbors at all, which with include_mst is how
    // `--mst_knn 0` spells "MST only".
    // Each node's neighbors ranked by descending symmetric score, ties by
    // neighbor index ascending; keep the top-k that pass the lower bound.
    let mut adj: Vec<Vec<(f64, usize)>> = vec![Vec::new(); n];
    for (&(a, b), &s) in &sym {
        adj[a].push((s, b));
        adj[b].push((s, a));
    }
    for (node, neighbors) in adj.iter_mut().enumerate().filter(|_| k > 0) {
        neighbors.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(&y.1)));
        let mut selected = 0;
        for &(score, neighbor) in neighbors.iter() {
            if !passes_lb(score, lower_bound) {
                break;
            }
            let edge = if node < neighbor {
                (node, neighbor)
            } else {
                (neighbor, node)
            };
            keep(edge);
            selected += 1;
            if selected >= k {
                break;
            }
        }
    }

    (kept, sym)
}

/// Prune to the OR-symmetric kNN edges, plus the maximum spanning tree when asked.
///
/// `include_mst = true` is `--mst_knn k`; `false` is a pure `--knn k` graph, which does
/// **not** preserve the connected components of the input.
///
/// Kept edges are written as a strict max over the diagonal: both cells of a pair get
/// `max(M[i,j], M[j,i])`, the same score the kNN ranking and the spanning tree select
/// on. The output is therefore symmetric, and the batch and streaming paths now agree
/// on values, not just on which edges are kept.
pub fn apply_mst_knn(
    m: &DataMatrix,
    k: usize,
    lower_bound: f64,
    include_mst: bool,
    ties: TreeTies,
) -> DataMatrix {
    let n = m.nrows();

    // The diagonal is kept as stored; the last non-zero entry of a cell stored twice wins.
    let mut diagonal: Vec<Option<f64>> = vec![None; n];
    for_each_entry(m, |r, c, v| {
        if r == c && v != 0.0 {
            diagonal[r] = Some(v);
        }
    });

    let (kept, sym) = mst_knn_kept(m, k, lower_bound, include_mst, ties);

    // --- Assemble the pruned matrix ---
    let mut rows_v: Vec<i64> = Vec::new();
    let mut cols_v: Vec<i64> = Vec::new();
    let mut vals_v: Vec<f64> = Vec::new();
    for (i, v) in diagonal.into_iter().enumerate() {
        if let Some(v) = v {
            rows_v.push(i as i64);
            cols_v.push(i as i64);
            vals_v.push(v);
        }
    }
    // Both cells of a kept pair get its symmetric max, not their own directional value.
    for &(a, b) in &kept {
        let value = sym.get(&(a, b)).copied().unwrap_or(0.0);
        if value != 0.0 {
            rows_v.push(a as i64);
            cols_v.push(b as i64);
            vals_v.push(value);
            rows_v.push(b as i64);
            cols_v.push(a as i64);
            vals_v.push(value);
        }
    }

    let storage = build_sparse_max(rows_v, cols_v, vals_v, n, n);
    DataMatrix {
        rows: m.rows.clone(),
        cols: m.cols.clone(),
        row_lengths: m.row_lengths.clone(),
        col_lengths: m.col_lengths.clone(),
        data_type: m.data_type.clone(),
        storage,
    }
}
/// `--mst`/`--knn` as the user typed them, e.g. `--mst --knn 5`, for error messages
/// (upstream `sparsify_option_label`).
pub fn sparsify_option_label(mst: bool, knn: Option<usize>) -> String {
    let mut parts = Vec::new();
    if mst {
        parts.push("--mst".to_string());
    }
    if let Some(k) = knn {
        parts.push(format!("--knn {k}"));
    }
    parts.join(" ")
}

/// Refuse `--mst`/`--knn` on distance data (upstream `check_sparsify_data_type`): both
/// keep the *highest* values, which in a distance matrix are the weakest
/// relationships.
pub fn check_sparsify_data_type(
    data_type: &str,
    mst: bool,
    knn: Option<usize>,
) -> Result<(), String> {
    if !mst && knn.is_none() {
        return Ok(());
    }
    match data_type.strip_suffix("_dist") {
        Some(score_type) => Err(format!(
            "{} keeps the highest-valued edges, so it cannot be applied to a '{data_type}' \
             (distance) matrix. Sparsify the '{score_type}' matrix instead.",
            sparsify_option_label(mst, knn)
        )),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A triangle of equal scores has three spanning trees; the tie rule picks one.
    /// Upstream's batch `MaxTree` (row-major index descending) and its streaming
    /// accumulator settle on different ones, and each tool must match its own.
    #[test]
    fn tied_edges_follow_the_tools_tree() {
        let names: Vec<String> = ["a", "b", "c"].iter().map(|s| s.to_string()).collect();
        #[rustfmt::skip]
        let m = DataMatrix {
            rows: names.clone(),
            cols: names,
            row_lengths: None,
            col_lengths: None,
            data_type: "score".into(),
            storage: Storage::Dense(vec![
                0.0, 5.0, 5.0,
                5.0, 0.0, 5.0,
                5.0, 5.0, 0.0,
            ]),
        };
        let (batch, _) = mst_knn_kept(&m, 0, 0.0, true, TreeTies::Batch);
        assert_eq!(batch, [(1, 2), (0, 2)]);
        let (streaming, _) = mst_knn_kept(&m, 0, 0.0, true, TreeTies::Streaming);
        assert_eq!(streaming, [(0, 1), (0, 2)]);
    }

    /// Row-major cells from a small pool (heavy ties, negatives, NaN, the infinities),
    /// as symmetric, one-sided and asymmetric pairs, with a few diagonal entries.
    fn random_cells(seed: u64, n: usize) -> Vec<f64> {
        let mut state = seed;
        let mut next = move |m: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % m
        };
        let pool = [
            1.0,
            2.0,
            2.0,
            5.5,
            -3.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            0.25,
        ];
        let mut d = vec![0.0; n * n];
        for hi in 1..n {
            for lo in 0..hi {
                let v = pool[next(pool.len() as u64) as usize];
                match next(6) {
                    0 | 1 => {}
                    2 => {
                        d[hi * n + lo] = v;
                        d[lo * n + hi] = v;
                    }
                    3 => d[hi * n + lo] = v,
                    4 => d[lo * n + hi] = v,
                    _ => {
                        d[hi * n + lo] = v;
                        d[lo * n + hi] = pool[next(pool.len() as u64) as usize];
                    }
                }
            }
        }
        for i in (0..n).step_by(3) {
            d[i * n + i] = 9.0;
        }
        d
    }

    fn matrix(n: usize, storage: Storage) -> DataMatrix {
        let labels: Vec<String> = (0..n).map(|i| format!("n{i}")).collect();
        DataMatrix {
            rows: labels.clone(),
            cols: labels,
            row_lengths: None,
            col_lengths: None,
            data_type: "score".into(),
            storage,
        }
    }

    /// CSR of the non-zero cells, each row reordered by `fixup`.
    fn sparse(n: usize, d: &[f64], fixup: impl Fn(&mut Vec<(i32, f64)>)) -> Storage {
        let (mut values, mut indices, mut indptr) = (Vec::new(), Vec::new(), vec![0i32]);
        for r in 0..n {
            let mut row: Vec<(i32, f64)> = (0..n)
                .filter(|&c| d[r * n + c] != 0.0)
                .map(|c| (c as i32, d[r * n + c]))
                .collect();
            fixup(&mut row);
            for (c, v) in row {
                indices.push(c);
                values.push(v);
            }
            indptr.push(values.len() as i32);
        }
        Storage::Sparse {
            values,
            indices,
            indptr,
        }
    }

    fn sparse_bits(m: &DataMatrix) -> (Vec<u64>, Vec<i32>, Vec<i32>) {
        match &m.storage {
            Storage::Sparse {
                values,
                indices,
                indptr,
            } => (
                values.iter().map(|v| v.to_bits()).collect(),
                indices.clone(),
                indptr.clone(),
            ),
            Storage::Dense(_) => panic!("a pruned matrix is sparse"),
        }
    }

    /// The fast path keeps the same pairs, in the same order, with the same scores, as
    /// the maps it replaced: every tie rule, `k` (0, small, past every degree), and a
    /// lower bound below, at and above zero; dense, sparse and unsorted-sparse input.
    #[test]
    fn the_fast_path_keeps_what_the_maps_kept() {
        for (seed, n) in [(1, 1), (2, 2), (3, 6), (4, 13), (5, 24)] {
            let d = random_cells(seed, n);
            for m in [
                matrix(n, Storage::Dense(d.clone())),
                matrix(n, sparse(n, &d, |_| {})),
                matrix(n, sparse(n, &d, |row| row.reverse())),
            ] {
                for ties in [TreeTies::Batch, TreeTies::Streaming, TreeTies::Entries] {
                    for (k, include_mst) in
                        [(0, true), (1, false), (2, true), (3, false), (40, true)]
                    {
                        for lower_bound in [-5.0, 0.0, 1.5] {
                            let (kept, scores) =
                                mst_knn_kept(&m, k, lower_bound, include_mst, ties);
                            let (want, all) =
                                mst_knn_kept_by_maps(&m, k, lower_bound, include_mst, ties);
                            let what =
                                format!("n={n} {ties:?} k={k} mst={include_mst} lb={lower_bound}");
                            assert_eq!(kept, want, "{what}");
                            for pair in &kept {
                                assert_eq!(
                                    scores.get(pair).map(|s| s.to_bits()),
                                    all.get(pair).map(|s| s.to_bits()),
                                    "{what} {pair:?}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    /// The pruned matrix is the same as before, the diagonal included.
    #[test]
    fn the_pruned_matrix_is_unchanged() {
        for (seed, n) in [(7, 9), (8, 17)] {
            let d = random_cells(seed, n);
            for m in [
                matrix(n, Storage::Dense(d.clone())),
                matrix(n, sparse(n, &d, |_| {})),
            ] {
                for ties in [TreeTies::Batch, TreeTies::Streaming, TreeTies::Entries] {
                    let fast = apply_mst_knn(&m, 2, 0.0, true, ties);
                    // The same assembly over the maps' selection.
                    let (kept, all) = mst_knn_kept_by_maps(&m, 2, 0.0, true, ties);
                    let (mut rows, mut cols, mut vals) = (Vec::new(), Vec::new(), Vec::new());
                    for i in 0..n {
                        let v = d[i * n + i];
                        if v != 0.0 {
                            rows.push(i as i64);
                            cols.push(i as i64);
                            vals.push(v);
                        }
                    }
                    for (a, b) in kept {
                        let value = all.get(&(a, b)).copied().unwrap_or(0.0);
                        if value != 0.0 {
                            rows.extend([a as i64, b as i64]);
                            cols.extend([b as i64, a as i64]);
                            vals.extend([value, value]);
                        }
                    }
                    let want = matrix(n, build_sparse_max(rows, cols, vals, n, n));
                    assert_eq!(sparse_bits(&fast), sparse_bits(&want), "n={n} {ties:?}");
                }
            }
        }
    }
}
