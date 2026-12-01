//! `DataMatrix`: the dense/sparse score-matrix model behind `seq_dist` and
//! `compare_contigs`, with HDF5 (`hdf5-pure`) and TSV persistence. Mirrors
//! `domainator.data_matrix.{DenseDataMatrix,SparseDataMatrix}` and the canonical
//! CSR layout (zeros eliminated, indices sorted, duplicate `(row,col)` max-merged).

pub mod cytoscape;
pub mod estimate;
pub mod hdf5_io;
pub mod hierarchy;
pub mod mst_knn;
pub mod ssn;
pub mod text;
pub mod transform;

/// Backing storage for a [`DataMatrix`].
pub enum Storage {
    /// Row-major dense buffer of length `nrows * ncols`.
    Dense(Vec<f64>),
    /// Canonical CSR: `values`/`indices` per stored entry, `indptr` of length
    /// `nrows + 1`. Zeros eliminated, column indices sorted within each row.
    Sparse {
        values: Vec<f64>,
        indices: Vec<i32>,
        indptr: Vec<i32>,
    },
}

/// A stored CSR index -- an `indptr` or `indices` entry -- as a `usize`.
///
/// Never negative: every `Storage::Sparse` is either built by this module or loaded
/// through [`validate_csr`], which rejects a negative entry with a read error. The
/// check here only turns a broken invariant into a clear panic instead of a wild index.
pub(crate) fn csr_index(i: i32) -> usize {
    usize::try_from(i).expect("CSR indices are non-negative (checked by validate_csr)")
}

/// The stored-entry range of row `r` in a CSR matrix, into its `values`/`indices`.
pub(crate) fn csr_row(indptr: &[i32], r: usize) -> std::ops::Range<usize> {
    csr_index(indptr[r])..csr_index(indptr[r + 1])
}

/// Rows `0..n` cut into contiguous ranges of about equal weight, for splitting a pass
/// over a CSR matrix across threads. `weight_before(r)` is the total weight of rows
/// `0..r` (non-decreasing, like an `indptr`). One range per thread would leave the
/// pool waiting on the slowest, so this aims for a few per thread.
pub(crate) fn balanced_row_ranges(
    n: usize,
    weight_before: impl Fn(usize) -> usize,
) -> Vec<std::ops::Range<usize>> {
    let pieces = 4 * rayon::current_num_threads();
    let total = weight_before(n);
    let mut ranges = Vec::new();
    let mut start = 0;
    for piece in 1..pieces {
        let target = total / pieces * piece + total % pieces * piece / pieces;
        // The first row boundary at or past the target.
        let (mut lo, mut hi) = (start, n);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if weight_before(mid) < target {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if lo > start {
            ranges.push(start..lo);
            start = lo;
        }
    }
    if start < n {
        ranges.push(start..n);
    }
    ranges
}

/// Whether every row's columns strictly increase: sorted, no duplicates. `Storage::Sparse`
/// is documented so, but a loaded file is not checked for it.
pub(crate) fn csr_rows_sorted(n: usize, indices: &[i32], indptr: &[i32]) -> bool {
    (0..n).all(|r| indices[csr_row(indptr, r)].windows(2).all(|w| w[0] < w[1]))
}

/// A copy of CSR arrays with every row's columns strictly increasing, holding what
/// [`DataMatrix::densify`] would read: each row sorted by column, and of a column stored
/// more than once the last value. For a matrix [`csr_rows_sorted`] rejects, at
/// `O(stored)` memory rather than a dense copy's `O(n²)`.
pub(crate) fn sorted_csr_rows(
    n: usize,
    values: &[f64],
    indices: &[i32],
    indptr: &[i32],
) -> (Vec<f64>, Vec<i32>, Vec<i32>) {
    let (mut vals, mut idx, mut ptr) = (
        Vec::with_capacity(values.len()),
        Vec::with_capacity(indices.len()),
        Vec::with_capacity(n + 1),
    );
    ptr.push(0i32);
    let mut row: Vec<(i32, f64)> = Vec::new();
    for r in 0..n {
        row.clear();
        row.extend(csr_row(indptr, r).map(|k| (indices[k], values[k])));
        // Stable, so equal columns stay in storage order and the last one wins.
        row.sort_by_key(|&(c, _)| c);
        for (i, &(c, v)) in row.iter().enumerate() {
            if row.get(i + 1).is_some_and(|&(next, _)| next == c) {
                continue;
            }
            idx.push(c);
            vals.push(v);
        }
        ptr.push(i32::try_from(vals.len()).expect("CSR index fits i32"));
    }
    (vals, idx, ptr)
}

/// For each row `hi` in `rows` of a square CSR whose rows are sorted
/// ([`csr_rows_sorted`]), every pair `(hi, lo)`, `lo < hi`, with at least one side
/// stored, in ascending `lo`: `f(hi, lo, M[hi, lo], M[lo, hi])`, `None` for a side not
/// stored. The diagonal is never visited.
///
/// `M[lo, hi]` sits in another row, so the range first gathers the stored entries above
/// the diagonal that fall in its columns — a transpose of just its slice, read with one
/// binary search per earlier row — and then merges it row by row with the entries below
/// the diagonal. Every access is sequential, so ranges cut by [`balanced_row_ranges`]
/// can run on separate threads.
pub(crate) fn for_each_lower_pair(
    values: &[f64],
    indices: &[i32],
    indptr: &[i32],
    rows: std::ops::Range<usize>,
    mut f: impl FnMut(usize, usize, Option<f64>, Option<f64>),
) {
    let base = rows.start;
    // `M[lo, r]` for `lo < r`, `r` in `rows`: each earlier row's stored columns in
    // `rows`, above that row's diagonal.
    let upper_window = |lo: usize| {
        let from = csr_row_seek(indices, indptr, lo, rows.start.max(lo + 1));
        (from..csr_index(indptr[lo + 1])).take_while(|&k| csr_index(indices[k]) < rows.end)
    };
    let mut starts = vec![0usize; rows.len() + 1];
    for lo in 0..rows.end {
        for k in upper_window(lo) {
            starts[csr_index(indices[k]) - base + 1] += 1;
        }
    }
    for i in 0..rows.len() {
        starts[i + 1] += starts[i];
    }
    let mut next = starts.clone();
    // Filled in ascending `lo`, so each row's run is sorted.
    let mut upper = vec![(0usize, 0.0f64); starts[rows.len()]];
    for lo in 0..rows.end {
        for k in upper_window(lo) {
            let slot = &mut next[csr_index(indices[k]) - base];
            upper[*slot] = (lo, values[k]);
            *slot += 1;
        }
    }
    for hi in rows {
        let below = csr_row(indptr, hi);
        let below_end = csr_row_seek(indices, indptr, hi, hi);
        let mut i = below.start;
        let above = &upper[starts[hi - base]..starts[hi - base + 1]];
        let mut j = 0;
        while i < below_end || j < above.len() {
            let li = if i < below_end {
                csr_index(indices[i])
            } else {
                usize::MAX
            };
            let uj = above.get(j).map_or(usize::MAX, |e| e.0);
            if li == uj {
                f(hi, li, Some(values[i]), Some(above[j].1));
                i += 1;
                j += 1;
            } else if li < uj {
                f(hi, li, Some(values[i]), None);
                i += 1;
            } else {
                f(hi, uj, None, Some(above[j].1));
                j += 1;
            }
        }
    }
}

/// The first position in CSR row `r` whose column is at least `col` (rows sorted).
pub(crate) fn csr_row_seek(indices: &[i32], indptr: &[i32], r: usize, col: usize) -> usize {
    let row = csr_row(indptr, r);
    row.start + indices[row].partition_point(|&c| csr_index(c) < col)
}

/// Check that CSR arrays describe an `nrows x ncols` matrix: `indptr` has `nrows + 1`
/// entries, starts at 0, never decreases and ends at the entry count, and every
/// column index is in `0..ncols`. A file breaking any of these would otherwise fail
/// later, as an out-of-bounds panic inside whichever tool first walks the rows.
pub fn validate_csr(
    nrows: usize,
    ncols: usize,
    n_values: usize,
    indices: &[i32],
    indptr: &[i32],
) -> Result<(), String> {
    if indptr.len() != nrows + 1 {
        return Err(format!(
            "indptr has {} entries, expected nrows + 1 = {}",
            indptr.len(),
            nrows + 1
        ));
    }
    if indices.len() != n_values {
        return Err(format!(
            "{} column indices for {} stored values",
            indices.len(),
            n_values
        ));
    }
    if indptr[0] != 0 {
        return Err(format!("indptr starts at {}, not 0", indptr[0]));
    }
    if let Some(w) = indptr.windows(2).position(|w| w[1] < w[0]) {
        return Err(format!("indptr decreases at row {w}"));
    }
    let last = indptr[nrows];
    if usize::try_from(last).ok() != Some(n_values) {
        return Err(format!(
            "indptr ends at {last}, not the value count {n_values}"
        ));
    }
    if let Some(&c) = indices
        .iter()
        .find(|&&c| usize::try_from(c).map_or(true, |c| c >= ncols))
    {
        return Err(format!("column index {c} is outside 0..{ncols}"));
    }
    Ok(())
}

/// A labeled 2-D matrix of scores. Row/column labels, optional sequence lengths,
/// and a `data_type` string (`"score"`, `"bool"`, `"norm_score"`, ...).
pub struct DataMatrix {
    pub rows: Vec<String>,
    pub cols: Vec<String>,
    pub row_lengths: Option<Vec<i64>>,
    pub col_lengths: Option<Vec<i64>>,
    pub data_type: String,
    pub storage: Storage,
}

/// Read a [`DataMatrix`] from `path`, choosing the format by extension the same
/// way as `domainator.data_matrix.DataMatrix.from_file`: `.hdf5`/`.hdf`/`.h5` are
/// HDF5 (dense or sparse per `ARRAY_TYPE`), anything else is a dense TSV.
pub fn read_matrix(path: &str) -> std::io::Result<DataMatrix> {
    let ext = std::path::Path::new(path)
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.to_ascii_lowercase())
        .unwrap_or_default();
    match ext.as_str() {
        "hdf5" | "hdf" | "h5" => hdf5_io::read(path),
        _ => text::read_dense_text(path),
    }
}

/// Refuse a distance matrix where 0 must mean "no edge" (upstream
/// `DataMatrix.require_similarity`).
pub fn require_similarity(data_type: &str, tool: &str) -> Result<(), String> {
    match data_type.strip_suffix("_dist") {
        Some(score_type) => Err(format!(
            "{tool} needs a similarity matrix (higher values mean more similar, 0 means no \
             edge), but the input is a '{data_type}' distance matrix. Use the '{score_type}' \
             matrix instead."
        )),
        None => Ok(()),
    }
}

impl DataMatrix {
    pub fn nrows(&self) -> usize {
        self.rows.len()
    }
    pub fn ncols(&self) -> usize {
        self.cols.len()
    }

    /// True when row and column labels are identical (the symmetric-labels case
    /// that lets the writer omit the `COL_*` datasets).
    pub fn symmetric_labels(&self) -> bool {
        self.rows == self.cols && self.row_lengths == self.col_lengths
    }

    /// True for a `bool` matrix whose every value is 0 or 1: upstream holds those as
    /// int8 (`transform_matrix --mode bool`), so they are written as integers.
    pub fn is_integer_bool(&self) -> bool {
        let is_01 = |v: &f64| *v == 0.0 || *v == 1.0;
        self.data_type == "bool"
            && match &self.storage {
                Storage::Dense(d) => d.iter().all(is_01),
                Storage::Sparse { values, .. } => values.iter().all(is_01),
            }
    }

    /// Materialize the matrix as a row-major dense `Vec<f64>` (`nrows * ncols`).
    pub fn densify(&self) -> Vec<f64> {
        let (nr, nc) = (self.nrows(), self.ncols());
        match &self.storage {
            Storage::Dense(d) => d.clone(),
            Storage::Sparse {
                values,
                indices,
                indptr,
            } => {
                let mut out = vec![0.0; nr * nc];
                for r in 0..nr {
                    for k in csr_row(indptr, r) {
                        out[r * nc + csr_index(indices[k])] = values[k];
                    }
                }
                out
            }
        }
    }

    /// Return a dense copy of this matrix (same labels/lengths/data_type).
    pub fn to_dense(&self) -> DataMatrix {
        DataMatrix {
            rows: self.rows.clone(),
            cols: self.cols.clone(),
            row_lengths: self.row_lengths.clone(),
            col_lengths: self.col_lengths.clone(),
            data_type: self.data_type.clone(),
            storage: Storage::Dense(self.densify()),
        }
    }
}

/// Build a canonical max-merged CSR matrix from `(row, col, value)` triples,
/// mirroring `seq_dist._build_sparse_max_matrix`: sort by `(row, col)`, collapse
/// duplicate cells by `max`, drop nothing else (callers pre-filter zeros).
pub fn build_sparse_max(
    mut rows: Vec<i64>,
    mut cols: Vec<i64>,
    mut vals: Vec<f64>,
    nrows: usize,
    ncols: usize,
) -> Storage {
    let _ = ncols;
    if vals.is_empty() {
        return Storage::Sparse {
            values: Vec::new(),
            indices: Vec::new(),
            indptr: vec![0; nrows + 1],
        };
    }

    // Sort entries by (row, col) — np.lexsort((col, row)).
    let mut order: Vec<usize> = (0..vals.len()).collect();
    order.sort_by(|&a, &b| rows[a].cmp(&rows[b]).then(cols[a].cmp(&cols[b])));
    rows = order.iter().map(|&i| rows[i]).collect();
    cols = order.iter().map(|&i| cols[i]).collect();
    vals = order.iter().map(|&i| vals[i]).collect();

    // Collapse consecutive duplicate (row, col) by max.
    let mut d_rows: Vec<i64> = Vec::new();
    let mut d_cols: Vec<i64> = Vec::new();
    let mut d_vals: Vec<f64> = Vec::new();
    for i in 0..vals.len() {
        if let Some(last) = d_rows.len().checked_sub(1) {
            if d_rows[last] == rows[i] && d_cols[last] == cols[i] {
                if vals[i] > d_vals[last] {
                    d_vals[last] = vals[i];
                }
                continue;
            }
        }
        d_rows.push(rows[i]);
        d_cols.push(cols[i]);
        d_vals.push(vals[i]);
    }

    // Emit CSR (entries already sorted by row then col).
    let mut indptr = vec![0i32; nrows + 1];
    for &r in &d_rows {
        let r = usize::try_from(r).expect("row indices are non-negative");
        indptr[r + 1] += 1;
    }
    for r in 0..nrows {
        indptr[r + 1] += indptr[r];
    }
    let indices: Vec<i32> = d_cols.iter().map(|&c| c as i32).collect();
    Storage::Sparse {
        values: d_vals,
        indices,
        indptr,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dm(storage: Storage) -> DataMatrix {
        DataMatrix {
            rows: vec!["a".into(), "b".into()],
            cols: vec!["a".into(), "b".into()],
            row_lengths: None,
            col_lengths: None,
            data_type: "score".into(),
            storage,
        }
    }

    /// Unsorted rows with a repeated column sort to what `densify` reads: the last
    /// stored value of the column wins.
    #[test]
    fn sorted_csr_rows_reads_like_densify() {
        let (values, indices, indptr) = (vec![3.0, 1.0, 2.0, 5.0], vec![1, 0, 1, 0], vec![0, 3, 4]);
        let m = dm(Storage::Sparse {
            values: values.clone(),
            indices: indices.clone(),
            indptr: indptr.clone(),
        });
        let sorted = sorted_csr_rows(2, &values, &indices, &indptr);
        assert_eq!(sorted, (vec![1.0, 2.0, 5.0], vec![0, 1, 0], vec![0, 2, 3]));
        assert!(csr_rows_sorted(2, &sorted.1, &sorted.2));
        let resorted = dm(Storage::Sparse {
            values: sorted.0,
            indices: sorted.1,
            indptr: sorted.2,
        });
        assert_eq!(resorted.densify(), m.densify());
    }

    #[test]
    fn build_sparse_max_dedups_by_max_and_densifies() {
        // (0,1) appears twice (3, 5) -> max 5; (1,0)=2.
        let s = build_sparse_max(vec![0, 0, 1], vec![1, 1, 0], vec![3.0, 5.0, 2.0], 2, 2);
        let m = dm(s);
        assert_eq!(m.densify(), vec![0.0, 5.0, 2.0, 0.0]);
    }

    #[test]
    fn build_sparse_max_empty() {
        let s = build_sparse_max(vec![], vec![], vec![], 2, 2);
        let m = dm(s);
        assert_eq!(m.densify(), vec![0.0; 4]);
    }

    #[test]
    fn validate_csr_accepts_canonical_and_rejects_malformed() {
        // 2x3: row 0 = {1}, row 1 = {0, 2}.
        let (idx, ptr) = (vec![1, 0, 2], vec![0, 1, 3]);
        assert!(validate_csr(2, 3, 3, &idx, &ptr).is_ok());
        assert!(validate_csr(0, 0, 0, &[], &[0]).is_ok());
        for (why, idx, ptr) in [
            ("indptr length", vec![1, 0, 2], vec![0, 3]),
            ("indptr start", vec![1, 0, 2], vec![1, 1, 3]),
            ("indptr decreases", vec![1, 0, 2], vec![0, 2, 1]),
            ("indptr end", vec![1, 0, 2], vec![0, 1, 2]),
            ("negative column", vec![1, -1, 2], vec![0, 1, 3]),
            ("column past ncols", vec![1, 0, 3], vec![0, 1, 3]),
        ] {
            assert!(validate_csr(2, 3, 3, &idx, &ptr).is_err(), "{why}");
        }
        assert!(
            validate_csr(2, 3, 2, &[1, 0, 2], &[0, 1, 3]).is_err(),
            "value count"
        );
    }

    #[test]
    fn symmetric_labels_detection() {
        let sym = dm(Storage::Dense(vec![0.0; 4]));
        assert!(sym.symmetric_labels());
        let mut asym = dm(Storage::Dense(vec![0.0; 4]));
        asym.cols = vec!["x".into(), "y".into()];
        assert!(!asym.symmetric_labels());
    }
}
