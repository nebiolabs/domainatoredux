//! Dense TSV output for [`DataMatrix`], matching
//! `domainator.data_matrix.DataMatrix.write_dense_text`: a leading empty header
//! cell, tab-separated column labels, then one row per record prefixed by its
//! label. Values use NumPy's `str(float64)` formatting.

use std::io::{self, Write};

use super::{csr_index, csr_row, DataMatrix, Storage};

/// Format `x` like NumPy/Python `str(np.float64(x))`, which is Python's `repr`: the
/// shortest round-trip digits, positional with a decimal point (`410` -> `410.0`) when
/// the exponent is in `-4..16`, otherwise in exponent form (`1e-05`, `1.5e+16`), and
/// `nan`/`inf`/`-inf` spelled the Python way.
pub fn py_float_str(x: f64) -> String {
    if x.is_nan() {
        return "nan".to_string();
    }
    if x.is_infinite() {
        return if x < 0.0 {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    let sci = format!("{x:e}"); // shortest digits: "1.5e16", "-1e-5"
    let (mantissa, exp) = sci.split_once('e').unwrap_or((&sci, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    if (-4..16).contains(&exp) {
        let s = format!("{x}");
        if s.contains('.') {
            s
        } else {
            format!("{s}.0")
        }
    } else {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{mantissa}e{sign}{:02}", exp.abs())
    }
}

/// Read a dense matrix from a tab-separated file, matching
/// `domainator.data_matrix.DenseDataMatrix._from_text`: first row is an empty
/// cell followed by column labels; each subsequent row is a label followed by
/// numeric values. `data_type` is empty and lengths are absent (as in Python).
pub fn read_dense_text(path: &str) -> io::Result<DataMatrix> {
    use super::Storage;
    let text = std::fs::read_to_string(path)?;
    let mut lines = text.lines();
    let header = lines.next().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "Dense text matrix file is empty.",
        )
    })?;
    let cols: Vec<String> = header.split('\t').skip(1).map(|s| s.to_string()).collect();

    let mut rows: Vec<String> = Vec::new();
    let mut data: Vec<f64> = Vec::new();
    for (line_number, line) in lines.enumerate() {
        if line.is_empty() {
            continue;
        }
        let mut fields = line.split('\t');
        let label = fields.next().unwrap_or_default().to_string();
        let mut count = 0;
        for f in fields {
            let v: f64 = f.trim().parse().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Dense text matrix values must be numeric (row {})",
                        line_number + 2
                    ),
                )
            })?;
            data.push(v);
            count += 1;
        }
        if count != cols.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Dense text matrix row {} has {} values; expected {}.",
                    line_number + 2,
                    count,
                    cols.len()
                ),
            ));
        }
        rows.push(label);
    }

    Ok(DataMatrix {
        rows,
        cols,
        row_lengths: None,
        col_lengths: None,
        data_type: String::new(),
        storage: Storage::Dense(data),
    })
}

/// Write `m` as a dense tab-separated matrix to `path`.
pub fn write_dense_text(path: &str, m: &DataMatrix) -> io::Result<()> {
    let file = std::fs::File::create(path)?;
    write_dense_text_to(&mut io::BufWriter::new(file), m)
}

/// [`write_dense_text`] to any writer. A sparse matrix is expanded one row at a time,
/// never as a whole: the text is `n²` cells either way, but memory need not be.
pub fn write_dense_text_to(w: &mut impl Write, m: &DataMatrix) -> io::Result<()> {
    let (nr, nc) = (m.nrows(), m.ncols());

    // Header: empty first cell, then column labels.
    w.write_all(b"\t")?;
    w.write_all(m.cols.join("\t").as_bytes())?;
    w.write_all(b"\n")?;

    // Upstream's bool matrices are int8, which numpy prints without a decimal point.
    let integers = m.is_integer_bool();
    let zero = if integers {
        "0".to_string()
    } else {
        py_float_str(0.0)
    };
    let mut line = String::new();
    let push_cell = |line: &mut String, v: f64| {
        line.push('\t');
        if v == 0.0 && v.is_sign_positive() {
            line.push_str(&zero);
        } else if integers {
            line.push(if v == 1.0 { '1' } else { '0' });
        } else {
            line.push_str(&py_float_str(v));
        }
    };
    for r in 0..nr {
        line.clear();
        line.push_str(&m.rows[r]);
        match &m.storage {
            Storage::Dense(d) => {
                for &v in &d[r * nc..(r + 1) * nc] {
                    push_cell(&mut line, v);
                }
            }
            Storage::Sparse {
                values,
                indices,
                indptr,
            } => {
                // Canonical CSR has sorted, unique columns; anything else is expanded
                // into a dense row, as `densify` does (the last value wins).
                let row = csr_row(indptr, r);
                let mut next = 0usize;
                let sorted = row.clone().all(|k| {
                    let c = csr_index(indices[k]);
                    let ok = c >= next;
                    next = c + 1;
                    ok
                });
                if sorted {
                    let mut c = 0usize;
                    for k in row {
                        let col = csr_index(indices[k]);
                        while c < col {
                            push_cell(&mut line, 0.0);
                            c += 1;
                        }
                        push_cell(&mut line, values[k]);
                        c += 1;
                    }
                    while c < nc {
                        push_cell(&mut line, 0.0);
                        c += 1;
                    }
                } else {
                    let mut dense = vec![0.0; nc];
                    for k in row {
                        dense[csr_index(indices[k])] = values[k];
                    }
                    for v in dense {
                        push_cell(&mut line, v);
                    }
                }
            }
        }
        line.push('\n');
        w.write_all(line.as_bytes())?;
    }
    w.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sparse matrix writes the same text as its dense copy, row by row, and the
    /// size estimate (which never densifies) matches the bytes; bool matrices too.
    #[test]
    fn sparse_writes_like_dense() {
        for (data_type, cells) in [
            ("score", [0.0, 2.5, 0.0, -1.0, 0.0, 0.0, 1e-7, 0.0, 3.0]),
            ("bool", [0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0]),
        ] {
            let names: Vec<String> = ["a", "b", "c"].iter().map(|s| s.to_string()).collect();
            let dense = DataMatrix {
                rows: names.clone(),
                cols: names,
                row_lengths: None,
                col_lengths: None,
                data_type: data_type.into(),
                storage: Storage::Dense(cells.to_vec()),
            };
            let (mut values, mut indices, mut indptr) = (Vec::new(), Vec::new(), vec![0]);
            for r in 0..3 {
                for c in 0..3 {
                    if cells[r * 3 + c] != 0.0 {
                        values.push(cells[r * 3 + c]);
                        indices.push(c as i32);
                    }
                }
                indptr.push(values.len() as i32);
            }
            let sparse = DataMatrix {
                storage: Storage::Sparse {
                    values,
                    indices,
                    indptr,
                },
                ..dense.to_dense()
            };
            let text = |m: &DataMatrix| {
                let mut out = Vec::new();
                write_dense_text_to(&mut out, m).unwrap();
                String::from_utf8(out).unwrap()
            };
            assert_eq!(text(&sparse), text(&dense), "{data_type}");
            if data_type == "score" {
                assert_eq!(
                    crate::matrix::estimate::estimate_dense_text_size(&sparse),
                    text(&dense).len() as u64
                );
                assert_eq!(
                    text(&dense),
                    "\ta\tb\tc\na\t0.0\t2.5\t0.0\nb\t-1.0\t0.0\t0.0\nc\t1e-07\t0.0\t3.0\n"
                );
            }
        }
    }

    #[test]
    fn py_float_str_formatting() {
        assert_eq!(py_float_str(410.0), "410.0");
        assert_eq!(py_float_str(0.0), "0.0");
        assert_eq!(py_float_str(-2.0), "-2.0");
        assert_eq!(py_float_str(0.5), "0.5");
        assert_eq!(py_float_str(f64::NAN), "nan");
        assert_eq!(py_float_str(f64::INFINITY), "inf");
        assert_eq!(py_float_str(f64::NEG_INFINITY), "-inf");
        assert_eq!(py_float_str(-0.0), "-0.0");
        assert_eq!(py_float_str(0.0001), "0.0001");
        assert_eq!(py_float_str(0.00001), "1e-05");
        assert_eq!(py_float_str(-1.25e-7), "-1.25e-07");
        assert_eq!(py_float_str(1e15), "1000000000000000.0");
        assert_eq!(py_float_str(1.5e16), "1.5e+16");
        assert_eq!(py_float_str(1e100), "1e+100");
    }
}
