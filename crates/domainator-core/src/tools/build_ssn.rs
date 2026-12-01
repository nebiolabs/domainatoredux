//! `build_ssn`: build a sequence-similarity network from a symmetric score matrix, for
//! Cytoscape (XGMML) or the Domainator Viewer (a `.dvb` bundle and its page). Mirrors
//! `domainator.build_ssn`: three edge modes (all edges above `--threshold`, `--mst`,
//! `--knn`, the last two combinable), optional MST edge marks, connected-component
//! clustering (`SSN_cluster`), TSV node metadata, and node coloring. The viewer always
//! shows the network's maximum spanning tree above `--threshold`, whatever the edge mode.

use std::collections::{HashMap, HashSet};
use std::io;

use serde_json::Value;

use crate::matrix::cytoscape::{Cell, ColType, NodeTable};
use crate::matrix::mst_knn::check_sparsify_data_type;
use crate::matrix::ssn::{mst_knn_edge_list, MaxTree, MERGE_IMPACT_MIN_CHILD};
use crate::matrix::{
    balanced_row_ranges, csr_index, csr_row, csr_rows_sorted, for_each_lower_pair,
    require_similarity, sorted_csr_rows, DataMatrix, Storage,
};
use crate::tools::node_table::{read_node_table, resolve_colors, ColorOptions, LeadingColumn};
use crate::tools::ssn_bundle::ssn_view;
use crate::tools::viewer_bundle::{viewer_bundle, viewer_colors, viewer_defaults, ViewerDefaults};

pub const SCORE_COLUMN: &str = "SSN_SCORE";
pub const CLUSTER_COLUMN: &str = "SSN_cluster";

/// What goes into the Domainator Viewer bundle (`--html_out`/`--dvb_out`).
pub struct ViewerOptions {
    /// The network's name, shown in the viewer.
    pub name: String,
    /// How the viewer's split chart measures a merge.
    pub merge_impact_metric: String,
    /// The metadata column the viewer labels nodes by at first.
    pub label_by: Option<String>,
    /// Numeric metadata columns the viewer colors as categories, not a gradient.
    pub categorical: Vec<String>,
}

impl Default for ViewerOptions {
    fn default() -> Self {
        ViewerOptions {
            name: String::new(),
            merge_impact_metric: MERGE_IMPACT_MIN_CHILD.to_string(),
            label_by: None,
            categorical: Vec::new(),
        }
    }
}

/// Options for [`build_ssn`].
#[derive(Default)]
pub struct BuildSsnOptions {
    /// `--threshold`: exclude edges with weight `<= threshold`.
    pub threshold: f64,
    /// Add an `SSN_cluster` column of size-ranked connected-component ids.
    pub cluster: bool,
    /// Keep only maximum-spanning-tree edges.
    pub mst: bool,
    /// Keep OR-symmetric kNN edges (`k >= 1`); with `mst`, the union. On its own it
    /// may split a cluster the full graph held together, since it does not preserve
    /// connected components.
    pub knn: Option<usize>,
    /// `--mark_mst`: give every edge a boolean `MST` property.
    pub mark_mst: bool,
    /// TSV metadata files keyed by node id (first column).
    pub metadata_files: Vec<String>,
    /// Keep only these labels (rows/cols) if set.
    pub subset_labels: Option<HashSet<String>>,
    /// Color nodes by this metadata column.
    pub color_by: Option<String>,
    /// Explicit value → hex color map (`--color_table`).
    pub color_table: Option<HashMap<String, String>>,
    /// Give distinct colors only to this many of the largest `--color_by` groups;
    /// the rest share the neutral gray. `None` colors every group.
    pub max_color_groups: Option<usize>,
    /// Skip this many palette colors before coloring the `--color_by` groups.
    /// Ignored with a `color_table`.
    pub palette_offset: usize,
    /// Build the viewer bundle too (`--html_out`/`--dvb_out`).
    pub viewer: Option<ViewerOptions>,
    /// Leave [`BuildSsnResult::edges`] (and `edge_mst`) empty, for a run that writes no
    /// network file. Ignored where clustering reads the edge list (`--knn` without
    /// `--mst`).
    pub skip_edges: bool,
}

/// The assembled network, ready for the CLI to write (XGMML / cluster TSV /
/// color-table TSV).
pub struct BuildSsnResult {
    pub table: NodeTable,
    pub edges: Vec<(usize, usize, f64)>,
    /// With `--mark_mst`, whether each edge is in the maximum spanning tree.
    pub edge_mst: Option<Vec<bool>>,
    pub node_fills: Option<Vec<Option<String>>>,
    pub resolved_color_table: Option<HashMap<String, String>>,
    /// Whether some node has no `--color_by` value while the palette was built here
    /// (not given with `--color_table`): upstream's palette then holds a `None` entry
    /// in the neutral gray, which `--color_table_out` writes last.
    pub palette_has_missing: bool,
    /// Size-ranked cluster id per node (aligned to `table.names`), when clustered.
    pub cluster_labels: Option<Vec<i64>>,
    /// The Domainator Viewer bundle, when [`BuildSsnOptions::viewer`] asked for one.
    pub bundle: Option<Value>,
}

/// `m` restricted to the rows (and the same columns) whose labels are in `subset`, in
/// their original order; all of `m` when there is no subset. The storage is kept: a
/// sparse matrix's subset is sparse, never densified (8 bytes a cell of the full
/// matrix).
pub fn subset_matrix(m: &DataMatrix, subset: &Option<HashSet<String>>) -> DataMatrix {
    let keep: Vec<usize> = match subset {
        Some(s) => (0..m.nrows()).filter(|&i| s.contains(&m.rows[i])).collect(),
        None => (0..m.nrows()).collect(),
    };
    let row_lengths: Option<Vec<i64>> = m
        .row_lengths
        .as_ref()
        .map(|v| keep.iter().map(|&i| v[i]).collect());
    let storage = match &m.storage {
        Storage::Dense(dense) => {
            let nc = m.ncols();
            let mut sub = Vec::with_capacity(keep.len() * keep.len());
            for &r in &keep {
                for &c in &keep {
                    sub.push(dense[r * nc + c]);
                }
            }
            Storage::Dense(sub)
        }
        Storage::Sparse {
            values,
            indices,
            indptr,
        } => {
            // Old column -> new column, for the kept ones.
            let mut new_index: Vec<Option<i32>> = vec![None; m.ncols()];
            for (new, &old) in keep.iter().enumerate() {
                new_index[old] = Some(i32::try_from(new).expect("CSR index fits i32"));
            }
            let (mut vals, mut idx, mut ptr) = (Vec::new(), Vec::new(), vec![0i32]);
            for &r in &keep {
                for k in csr_row(indptr, r) {
                    if let Some(c) = new_index[csr_index(indices[k])] {
                        vals.push(values[k]);
                        idx.push(c);
                    }
                }
                ptr.push(i32::try_from(vals.len()).expect("CSR index fits i32"));
            }
            Storage::Sparse {
                values: vals,
                indices: idx,
                indptr: ptr,
            }
        }
    };
    let names: Vec<String> = keep.iter().map(|&i| m.rows[i].clone()).collect();
    DataMatrix {
        rows: names.clone(),
        cols: names,
        row_lengths: row_lengths.clone(),
        col_lengths: row_lengths,
        data_type: m.data_type.clone(),
        storage,
    }
}

/// Size-ranked labels (1-based) from union-find over edges, matching Python's
/// `rename_labels_by_frequency(...) + 1`: assign component ids in node order,
/// then relabel by descending size (ties by ascending original id).
fn size_ranked_labels(n: usize, roots: &[usize]) -> Vec<i64> {
    // Component id per node in first-appearance (node) order.
    let mut root_to_id: HashMap<usize, usize> = HashMap::new();
    let mut comp: Vec<usize> = vec![0; n];
    let mut next = 0;
    for i in 0..n {
        let id = *root_to_id.entry(roots[i]).or_insert_with(|| {
            let v = next;
            next += 1;
            v
        });
        comp[i] = id;
    }
    // Sizes per component id.
    let mut counts: Vec<usize> = vec![0; next];
    for &c in &comp {
        counts[c] += 1;
    }
    // Order ids by size desc, ties by id asc.
    let mut order: Vec<usize> = (0..next).collect();
    order.sort_by(|&a, &b| counts[b].cmp(&counts[a]).then(a.cmp(&b)));
    let mut rank = vec![0i64; next];
    for (new_id, &old_id) in order.iter().enumerate() {
        rank[old_id] = new_id as i64;
    }
    comp.iter().map(|&c| rank[c] + 1).collect()
}

struct Uf {
    parent: Vec<usize>,
}
impl Uf {
    fn new(n: usize) -> Self {
        Uf {
            parent: (0..n).collect(),
        }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[ra] = rb;
        }
    }
}

fn cluster_from_tree(tree: &MaxTree, lb: f64) -> Vec<i64> {
    let mut uf = Uf::new(tree.n_nodes);
    for e in &tree.edges {
        if e.weight <= lb {
            break; // edges are descending
        }
        uf.union(e.i, e.j);
    }
    let roots: Vec<usize> = (0..tree.n_nodes).map(|i| uf.find(i)).collect();
    size_ranked_labels(tree.n_nodes, &roots)
}

/// Visit every pair `(hi, lo)`, `hi > lo`, with at least one side stored in a sparse
/// matrix, in the dense scan's order (`hi` ascending, then `lo` ascending), as
/// `(hi, lo, M[hi, lo], M[lo, hi])` with an unstored side read as `0.0` — what the dense
/// copy would hold. Returns `false`, having visited nothing, when the matrix is dense. A
/// matrix whose rows are not strictly increasing is read from a sorted copy
/// ([`sorted_csr_rows`]).
///
/// Every pair *not* visited reads `(0.0, 0.0)`, so a caller whose rule rejects that pair
/// (any `lb >= 0` cut) gets exactly the dense scan without the `n x n` copy.
fn for_each_stored_pair(m: &DataMatrix, mut f: impl FnMut(usize, usize, f64, f64)) -> bool {
    let Storage::Sparse {
        values,
        indices,
        indptr,
    } = &m.storage
    else {
        return false;
    };
    let n = m.nrows();
    // A loaded file is not guaranteed canonical; sort a copy rather than fall back to
    // the dense scan's n x n copy.
    let sorted;
    let (values, indices, indptr) = if csr_rows_sorted(n, indices, indptr) {
        (values.as_slice(), indices.as_slice(), indptr.as_slice())
    } else {
        sorted = sorted_csr_rows(n, values, indices, indptr);
        (
            sorted.0.as_slice(),
            sorted.1.as_slice(),
            sorted.2.as_slice(),
        )
    };
    // In ascending ranges, so in the dense scan's order; a range at a time keeps the
    // transposed slice small.
    for rows in balanced_row_ranges(n, |r| csr_index(indptr[r])) {
        for_each_lower_pair(values, indices, indptr, rows, |hi, lo, below, above| {
            f(hi, lo, below.unwrap_or(0.0), above.unwrap_or(0.0));
        });
    }
    true
}

pub(crate) fn cluster_from_graph(m: &DataMatrix, lb: f64) -> Vec<i64> {
    let n = m.nrows();
    // Component labels depend only on which nodes are joined (they are ranked by size,
    // ties by first node), so the union order does not matter.
    if lb >= 0.0 {
        let mut uf = Uf::new(n);
        if for_each_stored_pair(m, |hi, lo, a, b| {
            if a > lb || b > lb {
                uf.union(hi, lo);
            }
        }) {
            let roots: Vec<usize> = (0..n).map(|i| uf.find(i)).collect();
            return size_ranked_labels(n, &roots);
        }
    }
    let d = m.densify();
    let mut uf = Uf::new(n);
    for r in 1..n {
        for c in 0..r {
            if d[r * n + c] > lb || d[c * n + r] > lb {
                uf.union(r, c);
            }
        }
    }
    let roots: Vec<usize> = (0..n).map(|i| uf.find(i)).collect();
    size_ranked_labels(n, &roots)
}

/// Connected components of an explicit edge list, size-ranked like the other two
/// clustering paths. Used for `--knn` without `--mst`, where the selected edges are
/// the only evidence of what is connected.
fn cluster_from_edges(n: usize, edges: &[(usize, usize, f64)]) -> Vec<i64> {
    let mut uf = Uf::new(n);
    for &(a, b, _) in edges {
        uf.union(a, b);
    }
    let roots: Vec<usize> = (0..n).map(|i| uf.find(i)).collect();
    size_ranked_labels(n, &roots)
}

/// Default-path edges: every off-diagonal pair with `max(M[i,j],M[j,i]) > lb`,
/// oriented so the source has the lexicographically smaller name.
fn default_edges(m: &DataMatrix, lb: f64) -> Vec<(usize, usize, f64)> {
    let n = m.nrows();
    let mut edges = Vec::new();
    // With a cut at 0 or above, an unstored pair scores 0 and is never an edge.
    if lb >= 0.0
        && for_each_stored_pair(m, |r, c, a, b| {
            let score = a.max(b);
            if score <= lb {
                return;
            }
            let (mut s, mut t) = (r, c);
            if m.rows[t] < m.rows[s] {
                std::mem::swap(&mut s, &mut t);
            }
            edges.push((s, t, score));
        })
    {
        return edges;
    }
    let d = m.densify();
    for r in 1..n {
        for c in 0..r {
            let score = d[r * n + c].max(d[c * n + r]);
            if score <= lb {
                continue;
            }
            let (mut s, mut t) = (r, c);
            if m.rows[t] < m.rows[s] {
                std::mem::swap(&mut s, &mut t);
            }
            edges.push((s, t, score));
        }
    }
    edges
}

fn orient_by_name(m: &DataMatrix, a: usize, b: usize) -> (usize, usize) {
    if m.rows[b] < m.rows[a] {
        (b, a)
    } else {
        (a, b)
    }
}

/// Build the SSN. `matrix` must have symmetric labels after subsetting.
pub fn build_ssn(matrix: &DataMatrix, opts: &BuildSsnOptions) -> io::Result<BuildSsnResult> {
    let invalid = |msg: String| io::Error::new(io::ErrorKind::InvalidInput, msg);
    check_sparsify_data_type(&matrix.data_type, opts.mst, opts.knn).map_err(invalid)?;
    // Only a subset is copied: the full matrix is read where it is, sparse or not.
    let subset;
    let matrix: &DataMatrix = match &opts.subset_labels {
        None => matrix,
        Some(_) => {
            subset = subset_matrix(matrix, &opts.subset_labels);
            &subset
        }
    };
    if !matrix.symmetric_labels() {
        return Err(invalid(
            "Input does not have symmetric axis labels. Can only build an SSN from a symmetric matrix."
                .into(),
        ));
    }
    require_similarity(&matrix.data_type, "build_ssn").map_err(invalid)?;
    let n = matrix.nrows();
    let names = matrix.rows.clone();
    let (use_mst, knn_k) = (opts.mst, opts.knn);

    // `--mark_mst` only annotates edges, so it keeps the graph-derived clustering. The
    // viewer's network is the spanning tree.
    let tree =
        (use_mst || opts.mark_mst || opts.viewer.is_some()).then(|| MaxTree::from_matrix(matrix));

    // Edges per mode.
    let edges_needed = !opts.skip_edges || (opts.cluster && !use_mst && knn_k.is_some());
    let edges: Vec<(usize, usize, f64)> = if !edges_needed {
        Vec::new()
    } else if use_mst && knn_k.is_none() {
        let t = tree.as_ref().unwrap();
        let mut out = Vec::new();
        for e in &t.edges {
            if e.weight <= opts.threshold {
                break;
            }
            let (s, tt) = orient_by_name(matrix, e.i, e.j);
            out.push((s, tt, e.weight));
        }
        out
    } else if let Some(k) = knn_k {
        mst_knn_edge_list(matrix, k, opts.threshold, use_mst)
            .into_iter()
            .map(|(a, b, s)| {
                let (x, y) = orient_by_name(matrix, a, b);
                (x, y, s)
            })
            .collect()
    } else {
        default_edges(matrix, opts.threshold)
    };

    // `--mark_mst`: which edges are in the spanning tree (above the threshold).
    let edge_mst = opts.mark_mst.then(|| {
        let t = tree.as_ref().expect("a tree is built for --mark_mst");
        let in_tree: HashSet<(usize, usize)> = t
            .edges
            .iter()
            .take_while(|e| e.weight > opts.threshold)
            .map(|e| (e.i.min(e.j), e.i.max(e.j)))
            .collect();
        edges
            .iter()
            .map(|&(a, b, _)| in_tree.contains(&(a.min(b), a.max(b))))
            .collect()
    });

    // Cluster labels (SSN_cluster column). A pure `--knn` graph drops edges the MST
    // would have kept, so its components have to be read off the edges actually
    // selected rather than off the input graph or the spanning tree.
    let cluster_labels: Option<Vec<i64>> = if opts.cluster {
        Some(if !use_mst && knn_k.is_some() {
            cluster_from_edges(n, &edges)
        } else {
            match &tree {
                Some(t) if use_mst => cluster_from_tree(t, opts.threshold),
                _ => cluster_from_graph(matrix, opts.threshold),
            }
        })
    } else {
        None
    };

    // Node table: SSN_cluster first (if any), then metadata columns.
    let leading = cluster_labels
        .iter()
        .map(|labels| LeadingColumn {
            name: CLUSTER_COLUMN.to_string(),
            coltype: ColType::Integer,
            cells: labels.iter().map(|&l| Cell::Int(l)).collect(),
        })
        .collect();
    let table = read_node_table(&names, leading, &opts.metadata_files)?;

    let colors = resolve_colors(
        &table,
        &ColorOptions {
            color_by: opts.color_by.as_deref(),
            color_table: opts.color_table.as_ref(),
            max_color_groups: opts.max_color_groups,
            palette_offset: opts.palette_offset,
        },
    );

    let bundle = match &opts.viewer {
        None => None,
        Some(viewer) => {
            let defaults = viewer_defaults(
                &table,
                &ViewerDefaults {
                    color_by: opts.color_by.as_deref(),
                    color_table: viewer_colors(
                        opts.color_table.as_ref(),
                        colors.as_ref().map(|c| &c.table),
                        opts.palette_offset,
                        opts.max_color_groups,
                    ),
                    label_by: viewer.label_by.as_deref(),
                    categorical: &viewer.categorical,
                },
            )?;
            let tree = tree.as_ref().expect("a tree is built for the viewer");
            let view = ssn_view(tree, opts.threshold, &viewer.merge_impact_metric)?;
            Some(viewer_bundle(
                &viewer.name,
                &names,
                &table,
                defaults,
                "ssn",
                view,
            ))
        }
    };

    let (node_fills, resolved_color_table, palette_has_missing) = match colors {
        Some(c) => (Some(c.fills), Some(c.table), c.palette_has_missing),
        None => (None, None, false),
    };
    Ok(BuildSsnResult {
        table,
        edges,
        edge_mst,
        node_fills,
        resolved_color_table,
        palette_has_missing,
        cluster_labels,
        bundle,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(n: usize, storage: Storage) -> DataMatrix {
        // Names out of index order (a permutation while `n` is coprime to 7), so
        // orienting an edge by name is exercised.
        let labels: Vec<String> = (0..n).map(|i| format!("s{}", (i * 7) % n)).collect();
        DataMatrix {
            rows: labels.clone(),
            cols: labels,
            row_lengths: None,
            col_lengths: None,
            data_type: "score".into(),
            storage,
        }
    }

    /// Row-major cells with tied, one-sided, asymmetric and negative pairs.
    fn cells(seed: u64, n: usize) -> Vec<f64> {
        let mut state = seed;
        let mut next = move |m: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % m
        };
        let pool = [1.0, 2.0, 2.0, 3.5, -2.0, 0.5];
        let mut d = vec![0.0; n * n];
        for hi in 1..n {
            for lo in 0..hi {
                let v = pool[next(pool.len() as u64) as usize];
                match next(5) {
                    0 => {}
                    1 => {
                        d[hi * n + lo] = v;
                        d[lo * n + hi] = v;
                    }
                    2 => d[hi * n + lo] = v,
                    3 => d[lo * n + hi] = v,
                    _ => {
                        d[hi * n + lo] = v;
                        d[lo * n + hi] = pool[next(pool.len() as u64) as usize];
                    }
                }
            }
        }
        d
    }

    fn sparse(n: usize, d: &[f64]) -> Storage {
        let (mut values, mut indices, mut indptr) = (Vec::new(), Vec::new(), vec![0i32]);
        for r in 0..n {
            for c in 0..n {
                if d[r * n + c] != 0.0 {
                    values.push(d[r * n + c]);
                    indices.push(c as i32);
                }
            }
            indptr.push(values.len() as i32);
        }
        Storage::Sparse {
            values,
            indices,
            indptr,
        }
    }

    type Outcome = (
        Vec<(usize, usize, u64)>,
        Option<Vec<bool>>,
        Option<Vec<i64>>,
        Option<Value>,
    );

    fn outcome(m: &DataMatrix, opts: &BuildSsnOptions) -> Outcome {
        let r = build_ssn(m, opts).unwrap();
        (
            r.edges
                .iter()
                .map(|&(a, b, s)| (a, b, s.to_bits()))
                .collect(),
            r.edge_mst,
            r.cluster_labels,
            r.bundle,
        )
    }

    /// A sparse matrix is read in place, never densified, and gives the network its
    /// dense copy gives, in the same edge order, for cuts above, at and below zero.
    #[test]
    fn sparse_and_dense_inputs_build_the_same_network() {
        for (seed, n) in [(1, 1), (2, 2), (3, 8), (4, 16), (5, 31)] {
            let d = cells(seed, n);
            let dense = matrix(n, Storage::Dense(d.clone()));
            let csr = matrix(n, sparse(n, &d));
            for threshold in [0.0, 1.5, -1.0] {
                for (mst, mark_mst, viewer) in [
                    (false, false, false),
                    (true, false, false),
                    (false, true, true),
                ] {
                    let opts = BuildSsnOptions {
                        threshold,
                        cluster: true,
                        mst,
                        mark_mst,
                        viewer: viewer.then(ViewerOptions::default),
                        ..BuildSsnOptions::default()
                    };
                    assert_eq!(
                        outcome(&csr, &opts),
                        outcome(&dense, &opts),
                        "n={n} threshold={threshold} mst={mst} mark_mst={mark_mst}"
                    );
                }
            }
        }
    }

    /// A subset of a sparse matrix stays sparse and builds the network its dense
    /// subset builds; so does a matrix whose stored rows are out of column order.
    #[test]
    fn sparse_subsets_and_unsorted_rows_build_the_dense_network() {
        let n = 16;
        let d = cells(7, n);
        let dense = matrix(n, Storage::Dense(d.clone()));
        let csr = matrix(n, sparse(n, &d));
        let keep: HashSet<String> = dense.rows.iter().step_by(3).cloned().collect();
        for threshold in [0.0, 1.5] {
            let opts = BuildSsnOptions {
                threshold,
                cluster: true,
                subset_labels: Some(keep.clone()),
                ..BuildSsnOptions::default()
            };
            assert_eq!(outcome(&csr, &opts), outcome(&dense, &opts), "{threshold}");
        }
        let sub = subset_matrix(&csr, &Some(keep));
        assert!(matches!(sub.storage, Storage::Sparse { .. }));

        // Reverse every row's stored entries.
        let Storage::Sparse {
            mut values,
            mut indices,
            indptr,
        } = sparse(n, &d)
        else {
            unreachable!()
        };
        for r in 0..n {
            let row = csr_row(&indptr, r);
            values[row.clone()].reverse();
            indices[row].reverse();
        }
        let unsorted = matrix(
            n,
            Storage::Sparse {
                values,
                indices,
                indptr,
            },
        );
        let opts = BuildSsnOptions {
            cluster: true,
            ..BuildSsnOptions::default()
        };
        assert_eq!(outcome(&unsorted, &opts), outcome(&dense, &opts));
    }

    /// `skip_edges` drops the edge list and nothing else, except where clustering reads it.
    #[test]
    fn skipping_edges_changes_nothing_else() {
        let n = 12;
        let m = matrix(n, sparse(n, &cells(9, n)));
        for knn in [None, Some(2)] {
            let opts = |skip_edges| BuildSsnOptions {
                cluster: true,
                knn,
                viewer: Some(ViewerOptions::default()),
                skip_edges,
                ..BuildSsnOptions::default()
            };
            let (full, skipped) = (outcome(&m, &opts(false)), outcome(&m, &opts(true)));
            assert!(!full.0.is_empty());
            if knn.is_some() {
                assert_eq!(skipped.0, full.0, "--knn alone clusters off the edges");
            } else {
                assert!(skipped.0.is_empty());
            }
            assert_eq!((&skipped.2, &skipped.3), (&full.2, &full.3));
        }
    }
}
