//! `seq_dist`: compute a similarity matrix between input and reference
//! sequences/profiles. Algorithms (`--algorithm`, mirroring the Python suite):
//! `diamond_*` (DIAMOND `blastp` at varying sensitivity, via the external
//! `diamond` binary — the default), `hmmer` (`hmmsearch` when the reference is an
//! HMM file, `phmmer` when it is a sequence file, including the all-vs-all
//! `input == reference` case that feeds the SSN), and `hmmer_compare`
//! (profile-vs-profile Viterbi; auto-selected for HMM-vs-HMM).

use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::io::{detect_filetype, fasta, genbank::iter_genbank, FileType};
use crate::matrix::mst_knn::{apply_mst_knn, sparsify_option_label, TreeTies};
use crate::matrix::transform::{apply_mode, symmetrize, transform_values};
use crate::matrix::{build_sparse_max, DataMatrix};

/// `--mode` values whose post-transform value is computable per edge (no global
/// matrix maxima), and therefore compatible with `--mst`/`--knn`. Mirrors
/// `seq_dist.SPARSIFY_STREAMABLE_MODES`, in the sorted order its errors print.
pub const SPARSIFY_STREAMABLE_MODES: [&str; 3] = ["bool", "efi_score", "score"];
use crate::progress::Progress;
use crate::search::hmm_compare::hmm_compare_scores;
use crate::search::seq_compare::{hmmsearch_scores, phmmer_scores, CmpResult};

/// What kind of file a `seq_dist` input/reference is.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum InputKind {
    Fasta,
    Genbank,
    Hmm,
}

/// Detect input kind from a path (`.hmm`, optionally gzipped, -> Hmm, else
/// FASTA/GenBank by extension).
pub fn detect_kind(path: &Path) -> Option<InputKind> {
    let name = path.file_name()?.to_str()?.to_ascii_lowercase();
    let unwrapped = crate::io::COMPRESSION_EXTENSIONS
        .iter()
        .find_map(|ext| name.strip_suffix(&format!(".{ext}")))
        .unwrap_or(&name);
    if unwrapped.ends_with(".hmm") {
        return Some(InputKind::Hmm);
    }
    match detect_filetype(path)? {
        FileType::Fasta => Some(InputKind::Fasta),
        FileType::Genbank => Some(InputKind::Genbank),
    }
}

/// Scoring algorithm, selected by `--algorithm`. Mirrors the Python suite's
/// `diamond_*` / `hmmer` / `hmmer_compare` choices.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Algorithm {
    /// DIAMOND `blastp` at the given sensitivity (external `diamond` binary).
    Diamond(Sensitivity),
    /// pyhmmer-style `phmmer` (sequence reference) or `hmmsearch` (HMM reference).
    Hmmer,
    /// Profile-vs-profile Viterbi comparison (HMM input and reference).
    HmmerCompare,
}

/// DIAMOND sensitivity preset (the suffix on `diamond_*`).
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Sensitivity {
    Fast,
    Default,
    MidSensitive,
    Sensitive,
    MoreSensitive,
    VerySensitive,
    UltraSensitive,
}

/// Parse an `--algorithm` value into an [`Algorithm`].
pub fn parse_algorithm(s: &str) -> Result<Algorithm, String> {
    Ok(match s {
        "diamond_f" => Algorithm::Diamond(Sensitivity::Fast),
        "diamond_d" => Algorithm::Diamond(Sensitivity::Default),
        "diamond_mids" => Algorithm::Diamond(Sensitivity::MidSensitive),
        "diamond_s" => Algorithm::Diamond(Sensitivity::Sensitive),
        "diamond_mors" => Algorithm::Diamond(Sensitivity::MoreSensitive),
        "diamond_vs" => Algorithm::Diamond(Sensitivity::VerySensitive),
        "diamond_us" => Algorithm::Diamond(Sensitivity::UltraSensitive),
        "hmmer" => Algorithm::Hmmer,
        "hmmer_compare" => Algorithm::HmmerCompare,
        other => return Err(format!("unknown algorithm '{other}'")),
    })
}

/// DIAMOND CLI flag(s) for a sensitivity preset (`d`/default takes none). Mirrors
/// `seq_dist.diamond`'s `mode_to_arg`.
fn sensitivity_args(s: Sensitivity) -> &'static [&'static str] {
    match s {
        Sensitivity::Fast => &["--fast"],
        Sensitivity::Default => &[],
        Sensitivity::MidSensitive => &["--mid-sensitive"],
        Sensitivity::Sensitive => &["--sensitive"],
        Sensitivity::MoreSensitive => &["--more-sensitive"],
        Sensitivity::VerySensitive => &["--very-sensitive"],
        Sensitivity::UltraSensitive => &["--ultra-sensitive"],
    }
}

/// Ordered name->index map with per-entry lengths (sequence length or HMM `M`).
struct NameIndex {
    idx: HashMap<String, usize>,
    names: Vec<String>,
    lens: Vec<i64>,
}

/// Clone a [`NameIndex`] (used for the symmetric `input == reference` case, where
/// the column axis is the same as the row axis).
fn clone_index(src: &NameIndex) -> NameIndex {
    NameIndex {
        idx: src.idx.clone(),
        names: src.names.clone(),
        lens: src.lens.clone(),
    }
}

impl NameIndex {
    fn new() -> Self {
        NameIndex {
            idx: HashMap::new(),
            names: Vec::new(),
            lens: Vec::new(),
        }
    }
    fn push(&mut self, name: String, len: i64) {
        if self.idx.contains_key(&name) {
            crate::log::warn(format_args!(
                "duplicate name found in seq_dist input: {name}"
            ));
            return;
        }
        self.idx.insert(name.clone(), self.names.len());
        self.names.push(name);
        self.lens.push(len);
    }
}

/// Loaded sequences: `(name, residues)` in file order, plus the name index.
struct Seqs {
    records: Vec<(String, Vec<u8>)>,
    index: NameIndex,
}

fn load_seqs(path: &str, kind: InputKind) -> std::io::Result<Seqs> {
    let mut index = NameIndex::new();
    let mut records = Vec::new();
    for r in iter_seqs(path, kind)? {
        let (name, seq) = r?;
        index.push(name.clone(), seq.len() as i64);
        records.push((name, seq));
    }
    Ok(Seqs { records, index })
}

type SeqIter = Box<dyn Iterator<Item = std::io::Result<(String, Vec<u8>)>>>;

/// The `(id, residues)` of `path`'s records, read one at a time: only the sequence of
/// each parsed record is kept, never its features.
fn iter_seqs(path: &str, kind: InputKind) -> std::io::Result<SeqIter> {
    Ok(match kind {
        InputKind::Fasta => {
            Box::new(fasta::iter_fasta(path, Some("protein"))?.map(|r| r.map(|r| (r.id, r.seq))))
        }
        InputKind::Genbank => Box::new(iter_genbank(path)?.map(|r| r.map(|r| (r.id, r.seq)))),
        InputKind::Hmm => unreachable!("iter_seqs called for HMM input"),
    })
}

/// Copy `path`'s sequences into the FASTA `fasta` for DIAMOND, record by record, with
/// headers that are just the record id (so DIAMOND's `qseqid`/`sseqid` match the name
/// index exactly). Returns the name index; no sequence is kept.
fn stage_diamond_fasta(path: &str, kind: InputKind, fasta: &Path) -> std::io::Result<NameIndex> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(fasta)?);
    let mut index = NameIndex::new();
    for r in iter_seqs(path, kind)? {
        let (name, seq) = r?;
        super::external::write_fasta_id(&mut w, &name, &seq)?;
        index.push(name, seq.len() as i64);
    }
    std::io::Write::flush(&mut w)?;
    Ok(index)
}

fn load_hmms(path: &str) -> std::io::Result<(Vec<hmmer_pure_rs::Hmm>, NameIndex)> {
    let hmms = crate::search::hmm_read::read_hmm_file(Path::new(path)).map_err(|e| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            crate::search::hmm_read::error_message(Path::new(path), &e),
        )
    })?;
    let mut index = NameIndex::new();
    for h in &hmms {
        index.push(h.name.clone(), h.m as i64);
    }
    Ok((hmms, index))
}

/// Options for [`seq_dist`].
pub struct SeqDistOptions {
    /// `--algorithm` (e.g. `"diamond_us"`, `"hmmer"`, `"hmmer_compare"`).
    pub algorithm: String,
    /// Matrix value type / `--mode` (`"score"`, `"bool"`, `"norm_score"`, ...).
    pub mode: String,
    /// `--threshold`: drop raw scores `<= threshold` (before any mode transform).
    pub threshold: f64,
    /// `--max_hits_per_query`: keep each input row's best hits only. Caps the search
    /// itself, before `--mst`/`--knn` and `--symmetrize`.
    pub max_hits_per_query: Option<usize>,
    /// `--mst`: keep the maximum spanning forest's edges (with `knn`, the union).
    /// Requires a square comparison (reference == input) and a streamable `--mode`.
    pub mst: bool,
    /// `--knn`: keep the OR-symmetric k-nearest-neighbor edges.
    pub knn: Option<usize>,
    /// `--symmetrize`: `none`, `max`, `min` or `mean` (see
    /// [`crate::matrix::transform::symmetrize`]).
    pub symmetrize: String,
    /// Extra `(flag, value)` options for `diamond blastp` (`--diamond_args`, from
    /// [`parse_diamond_args`]). A `None` value means a bare flag.
    pub diamond_args: Vec<(String, Option<String>)>,
    /// `--diamond_path`: the diamond executable, instead of locating it.
    pub diamond_path: Option<String>,
    /// Worker threads (`0` = all available cores).
    pub cpu: usize,
    /// Draw a bar of the queries scored (`--progress`).
    pub progress: bool,
}

impl Default for SeqDistOptions {
    fn default() -> Self {
        SeqDistOptions {
            algorithm: "diamond_us".to_string(),
            mode: "score".to_string(),
            threshold: 0.0,
            max_hits_per_query: None,
            mst: false,
            knn: None,
            symmetrize: "none".to_string(),
            diamond_args: Vec::new(),
            diamond_path: None,
            cpu: 0,
            progress: false,
        }
    }
}

/// Compute the similarity matrix. `input`/`reference` are paths; when `reference`
/// is `None` the input is used as its own reference (square symmetric matrix).
pub fn seq_dist(
    input: &str,
    input_kind: InputKind,
    reference: Option<&str>,
    reference_kind: Option<InputKind>,
    opts: &SeqDistOptions,
) -> std::io::Result<DataMatrix> {
    let ref_path = reference.unwrap_or(input);
    let ref_kind = reference_kind.unwrap_or(input_kind);
    let same = ref_path == input;

    let invalid = |msg: String| std::io::Error::new(std::io::ErrorKind::InvalidInput, msg);
    let sparsify = opts.mst || opts.knn.is_some();
    if sparsify {
        let option = sparsify_option_label(opts.mst, opts.knn);
        let mode = &opts.mode;
        // Python's rendering of the list, as upstream prints it.
        let modes = format!("['{}']", SPARSIFY_STREAMABLE_MODES.join("', '"));
        if !SPARSIFY_STREAMABLE_MODES.contains(&mode.as_str()) {
            return Err(invalid(format!(
                "{option} is only supported with --mode {modes} (modes that \
                 normalize against global matrix maxima cannot be streamed). For '{mode}', run \
                 'seq_dist --mode score --hdf_out out.hdf5' then 'transform_matrix -i out.hdf5 \
                 --mode {mode} {option} --hdf_out pruned.hdf5'."
            )));
        }
        if !same {
            return Err(invalid(format!(
                "{option} requires a square, symmetric comparison (reference must be the same \
                 file as input)."
            )));
        }
        if opts.symmetrize != "none" {
            return Err(invalid(format!(
                "{option} output is always max-symmetric, so --symmetrize {} cannot be applied \
                 on top of it.",
                opts.symmetrize
            )));
        }
    }
    if opts.symmetrize != "none" && !same {
        return Err(invalid(
            "--symmetrize requires a square, symmetric comparison (reference must be the same \
             file as input)."
                .into(),
        ));
    }

    // Resolve the algorithm. An HMM-vs-HMM comparison is always hmmer_compare
    // (mirrors the Python suite, which coerces it with a warning).
    let mut algorithm = parse_algorithm(&opts.algorithm)
        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidInput, e))?;
    if input_kind == InputKind::Hmm
        && ref_kind == InputKind::Hmm
        && algorithm != Algorithm::HmmerCompare
    {
        crate::log::warn(
            "Input and reference are both hmm files, but algorithm is not hmmer_compare. \
             Changing algorithm to hmmer_compare.",
        );
        algorithm = Algorithm::HmmerCompare;
    }

    // Validate the algorithm against the input/reference kinds.
    match algorithm {
        Algorithm::Diamond(_) => {
            if input_kind == InputKind::Hmm || ref_kind == InputKind::Hmm {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "diamond algorithms require sequence (FASTA/GenBank) input and reference; \
                     for HMM files use --algorithm hmmer or hmmer_compare",
                ));
            }
        }
        Algorithm::Hmmer => {
            if input_kind == InputKind::Hmm {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "--algorithm hmmer requires a sequence (FASTA/GenBank) input; \
                     for HMM-vs-HMM use --algorithm hmmer_compare",
                ));
            }
        }
        Algorithm::HmmerCompare => {
            if input_kind != InputKind::Hmm || ref_kind != InputKind::Hmm {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    "--algorithm hmmer_compare requires HMM input and reference",
                ));
            }
        }
    }

    // Score every (input, reference) pair and reduce to one max value per cell,
    // keyed by (row, col) index. The diamond path streams the subprocess output
    // straight into the cell map (no large intermediate table); the hmmer paths
    // score in a rayon `--cpu` pool.
    let (cells, row_index, col_index): (HashMap<(i64, i64), f64>, NameIndex, NameIndex) =
        match algorithm {
            Algorithm::Diamond(sensitivity) => run_diamond(
                input,
                input_kind,
                ref_path,
                ref_kind,
                same,
                sensitivity,
                opts,
            )?,
            _ => crate::parallel::with_threads(opts.cpu, || -> std::io::Result<_> {
                let (results, row_index, col_index): (Vec<CmpResult>, NameIndex, NameIndex) =
                    if algorithm == Algorithm::HmmerCompare {
                        // hmmer_compare: profile-vs-profile Viterbi alignment.
                        let (q_hmms, row_index) = load_hmms(input)?;
                        let bar =
                            Progress::new(opts.progress, q_hmms.len(), "hmmer_compare queries");
                        if same {
                            let results =
                                hmm_compare_scores(&q_hmms, &q_hmms, opts.threshold, &bar)?;
                            let col_index = clone_index(&row_index);
                            (results, row_index, col_index)
                        } else {
                            let (r_hmms, col_index) = load_hmms(ref_path)?;
                            let results =
                                hmm_compare_scores(&q_hmms, &r_hmms, opts.threshold, &bar)?;
                            (results, row_index, col_index)
                        }
                    } else {
                        let input_seqs = load_seqs(input, input_kind)?;
                        if ref_kind == InputKind::Hmm {
                            let (hmms, col_index) = load_hmms(ref_path)?;
                            let bar = Progress::new(opts.progress, hmms.len(), "hmmsearch queries");
                            let results =
                                hmmsearch_scores(&input_seqs.records, &hmms, opts.threshold, &bar)?;
                            (results, input_seqs.index, col_index)
                        } else if same {
                            let col_index = clone_index(&input_seqs.index);
                            let bar = Progress::new(
                                opts.progress,
                                input_seqs.records.len(),
                                "phmmer queries",
                            );
                            let results = phmmer_scores(
                                &input_seqs.records,
                                &input_seqs.records,
                                opts.threshold,
                                &bar,
                            )?;
                            (results, input_seqs.index, col_index)
                        } else {
                            let ref_seqs = load_seqs(ref_path, ref_kind)?;
                            let bar = Progress::new(
                                opts.progress,
                                ref_seqs.records.len(),
                                "phmmer queries",
                            );
                            let results = phmmer_scores(
                                &input_seqs.records,
                                &ref_seqs.records,
                                opts.threshold,
                                &bar,
                            )?;
                            (results, input_seqs.index, ref_seqs.index)
                        }
                    };

                // Max-dedup per (row, col).
                let mut cells: HashMap<(i64, i64), f64> = HashMap::new();
                for r in &results {
                    let (Some(&ri), Some(&ci)) =
                        (row_index.idx.get(&r.query), col_index.idx.get(&r.subject))
                    else {
                        continue;
                    };
                    let v = r.score;
                    let e = cells
                        .entry((ri as i64, ci as i64))
                        .or_insert(f64::NEG_INFINITY);
                    if v > *e {
                        *e = v;
                    }
                }
                Ok((cells, row_index, col_index))
            })?,
        };

    let nrows = row_index.names.len();
    let ncols = col_index.names.len();

    // `--max_hits_per_query`: each row's best hits. Upstream keeps the largest
    // `(score, input, reference)` results on a heap, so of tied scores the
    // reference names that sort last stay. The diamond path already capped targets
    // per query via `--max-target-seqs`.
    let k = match algorithm {
        Algorithm::Diamond(_) => None,
        _ => opts.max_hits_per_query,
    };
    let mut rows_v: Vec<i64> = Vec::new();
    let mut cols_v: Vec<i64> = Vec::new();
    let mut vals_v: Vec<f64> = Vec::new();
    if let Some(k) = k {
        let mut by_row: HashMap<i64, Vec<(i64, f64)>> = HashMap::new();
        for (&(ri, ci), &v) in &cells {
            by_row.entry(ri).or_default().push((ci, v));
        }
        for (ri, mut entries) in by_row {
            let name = |c: i64| &col_index.names[usize::try_from(c).expect("a name index")];
            entries.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| name(b.0).cmp(name(a.0))));
            entries.truncate(k);
            for (ci, v) in entries {
                rows_v.push(ri);
                cols_v.push(ci);
                vals_v.push(v);
            }
        }
    } else {
        for (&(ri, ci), &v) in &cells {
            rows_v.push(ri);
            cols_v.push(ci);
            vals_v.push(v);
        }
    }

    let storage = build_sparse_max(rows_v, cols_v, vals_v, nrows, ncols);
    let mut matrix = DataMatrix {
        rows: row_index.names,
        cols: col_index.names,
        row_lengths: Some(row_index.lens),
        col_lengths: Some(col_index.lens),
        data_type: opts.mode.clone(),
        storage,
    };

    if !sparsify {
        // `bool` cells are 1 before `--symmetrize`, which reconciles raw values.
        if opts.mode == "bool" {
            transform_values(&mut matrix, "bool");
        }
        symmetrize(&mut matrix, &opts.symmetrize).map_err(invalid)?;
        apply_mode(&mut matrix, &opts.mode);
        return Ok(matrix);
    }
    // Prune to MST ∪ OR-symmetric kNN. The raw-score `--threshold` was already
    // applied during scoring, so the pruning runs at lower_bound=0 on the per-edge
    // values (matching the Python streaming path). `bool` selects on the raw scores
    // and keeps the selected cells as 1.
    if opts.mode != "bool" {
        apply_mode(&mut matrix, &opts.mode);
    }
    let include_mst = opts.mst;
    matrix = apply_mst_knn(
        &matrix,
        opts.knn.unwrap_or(0),
        0.0,
        include_mst,
        TreeTies::Streaming,
    );
    if opts.mode == "bool" {
        apply_mode(&mut matrix, "bool");
    }
    Ok(matrix)
}

/// diamond options `seq_dist` sets itself. Overriding one through `--diamond_args` would
/// either break parsing of the result stream or silently contradict a `seq_dist` option,
/// so each is rejected with a pointer to the option that does control it.
pub const RESERVED_DIAMOND_PARAMS: [(&str, &str); 19] = [
    ("-q", "-i/--input"),
    ("--query", "-i/--input"),
    ("-d", "-r/--reference"),
    ("--db", "-r/--reference"),
    (
        "-f",
        "the fixed tabular output format required to parse the result stream",
    ),
    (
        "--outfmt",
        "the fixed tabular output format required to parse the result stream",
    ),
    ("-p", "--cpu"),
    ("--threads", "--cpu"),
    ("-k", "-k"),
    ("--max-target-seqs", "-k"),
    ("--max-hsps", "seq_dist (fixed at 1)"),
    ("--min-score", "--threshold"),
    ("--verbose", "seq_dist (required for progress reporting)"),
    ("--fast", "--algorithm"),
    ("--mid-sensitive", "--algorithm"),
    ("--sensitive", "--algorithm"),
    ("--more-sensitive", "--algorithm"),
    ("--very-sensitive", "--algorithm"),
    ("--ultra-sensitive", "--algorithm"),
];

/// Turn `--diamond_args`, already split like a shell command line, into ordered
/// `(flag, value)` pairs (upstream `parse_diamond_args`). A flag followed by another
/// flag, or by nothing, takes no value. A negative number is a value, not a flag.
pub fn parse_diamond_args(tokens: &[String]) -> Result<Vec<(String, Option<String>)>, String> {
    let is_flag = |t: &str| t.starts_with('-') && !is_number(t);
    let mut out = Vec::new();
    let mut i = 0;
    while i < tokens.len() {
        let flag = &tokens[i];
        if !is_flag(flag) {
            return Err(format!(
                "--diamond_args must be diamond options starting with '-', but got: '{flag}'"
            ));
        }
        if let Some((_, owner)) = RESERVED_DIAMOND_PARAMS.iter().find(|(f, _)| f == flag) {
            return Err(format!(
                "--diamond_args may not set '{flag}', because seq_dist controls it via {owner}."
            ));
        }
        match tokens.get(i + 1) {
            Some(value) if !is_flag(value) => {
                out.push((flag.clone(), Some(value.clone())));
                i += 2;
            }
            _ => {
                out.push((flag.clone(), None));
                i += 1;
            }
        }
    }
    Ok(out)
}

/// Upstream's `_NUMBER_RE` (`-?\d+(\.\d*)?([eE][-+]?\d+)?`), matched whole.
fn is_number(t: &str) -> bool {
    let t = t.strip_prefix('-').unwrap_or(t);
    let (mantissa, exponent) = match t.find(['e', 'E']) {
        Some(i) => (&t[..i], Some(&t[i + 1..])),
        None => (t, None),
    };
    let (int, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    digits(int)
        && (frac.is_empty() || frac.bytes().all(|b| b.is_ascii_digit()))
        && exponent.is_none_or(|e| digits(e.strip_prefix(['-', '+']).unwrap_or(e)))
}

/// All-vs-all searches of at least this many sequences get [`diamond_preflight_warning`].
const PREFLIGHT_SEQUENCE_THRESHOLD: usize = 50_000;

/// Upstream `build_diamond_preflight_warning`: advice for a large all-vs-all diamond
/// search at a sensitivity where diamond uses a single index chunk, whose scratch
/// space can run to terabytes. It only advises; nothing is tuned automatically.
fn diamond_preflight_warning(
    sensitivity: Sensitivity,
    n_sequences: usize,
    total_letters: i64,
    square: bool,
    tmpdir: &Path,
    diamond_args: &[(String, Option<String>)],
) -> Option<String> {
    let (mode, single_chunk) = match sensitivity {
        Sensitivity::VerySensitive => ("vs", true),
        Sensitivity::UltraSensitive => ("us", true),
        _ => ("", false),
    };
    let tuned = diamond_args
        .iter()
        .any(|(f, _)| matches!(f.as_str(), "-b" | "--block-size" | "-c" | "--index-chunks"));
    if !square || n_sequences < PREFLIGHT_SEQUENCE_THRESHOLD || !single_chunk || tuned {
        return None;
    }
    let thousands = |n: u64| {
        let digits = n.to_string();
        let mut out = String::new();
        for (i, c) in digits.chars().enumerate() {
            if i > 0 && (digits.len() - i).is_multiple_of(3) {
                out.push(',');
            }
            out.push(c);
        }
        out
    };
    Some(format!(
        "large all-vs-all diamond search; this can exhaust scratch space.
  {} sequences ({} aa) compared against themselves,
  at --algorithm diamond_{mode}, where diamond uses a single index chunk.
  Scratch directory: {}
  Set TMPDIR to place it on another filesystem. diamond unlinks this
  scratch while holding it open, so `du` and `ls` will not show it;
  only the filesystem's free space reflects it.
  Peak scratch can reach the terabyte range for a redundant input, and is
  not tuned automatically because it cannot be predicted from input size.
  To bound it, pass block/index-chunk options through --diamond_args, e.g.:
      --diamond_args=\"-b 0.07 -c 4\"
  A smaller -b lowers peak scratch further; -c splits the reference index
  into that many passes. Neither changes the resulting matrix.
  Lowering --algorithm (diamond_s, diamond_mids) reduces the work most, but
  does change which hits are found.",
        thousands(n_sequences as u64),
        thousands(u64::try_from(total_letters).unwrap_or(0)),
        scratch_directory(tmpdir)
    ))
}

/// `<dir>` plus its free space when it can be read (upstream `_describe_free_space`).
fn scratch_directory(dir: &Path) -> String {
    match describe_free_space(dir) {
        Some(free) => format!("{} ({free})", dir.display()),
        None => dir.display().to_string(),
    }
}

/// Upstream `_describe_free_space`: the free (to this user) and total size of the
/// filesystem holding `path`, as `format_bytes` writes them.
fn describe_free_space(path: &Path) -> Option<String> {
    use super::output_guardrails::format_bytes;
    let free = fs4::available_space(path).ok()?;
    let total = fs4::total_space(path).ok()?;
    Some(format!(
        "{} free of {}",
        format_bytes(free),
        format_bytes(total)
    ))
}

// Substrings diamond writes when a run dies for a reason the caller can act on,
// matched case-insensitively against its stderr (upstream `_DIAMOND_*_PATTERNS`).
const DIAMOND_DISK_PATTERNS: &[&str] = &[
    "no space left on device",
    "error writing to file",
    "write error in",
    "disk full",
    "enospc",
];
const DIAMOND_MEMORY_PATTERNS: &[&str] = &[
    "std::bad_alloc",
    "failed to allocate",
    "out of memory",
    "cannot allocate memory",
    "bad_alloc",
];
const DIAMOND_OPTION_PATTERNS: &[&str] =
    &["invalid option", "unknown option", "unrecognized option"];
const DIAMOND_INPUT_PATTERNS: &[&str] = &[
    "error opening file",
    "no such file or directory",
    "invalid input file format",
    "empty database",
    "error detecting input file format",
    "seems to be empty",
    "invalid character",
    "unrecognized sequence type",
];

const DISK_MITIGATIONS: &[&str] = &[
    "Lower the sensitivity: --algorithm diamond_s (16 seed shapes) or diamond_mids (8), \
     instead of diamond_us (64). This is usually the single largest reduction.",
    "Shrink diamond's query blocks so less scratch is live at once, e.g. \
     --diamond_args=\"-b 0.01 -c 4\". Peak scratch scales roughly with -b.",
    "Put the scratch on a larger filesystem: set TMPDIR, or \
     --diamond_args=\"--tmpdir /path/with/space\".",
    "Consider fewer input sequences (for example dereplicating first); the seed-hit \
     volume grows quadratically with the size of a redundant input.",
];
const MEMORY_MITIGATIONS: &[&str] = &[
    "Shrink diamond's query blocks: --diamond_args=\"-b 0.01 -c 4\".",
    "Lower the sensitivity: --algorithm diamond_s or diamond_mids.",
    "Use fewer threads (--cpu N); diamond allocates per-thread buffers.",
];

/// Upstream `_collapse_stderr`: runs of identical lines become one line with a count
/// (diamond repeats a write error once per thread), keeping the last `max_lines`, each
/// indented four spaces. Empty when there is nothing but blank lines.
fn collapse_stderr(text: &str, max_lines: usize) -> String {
    let mut collapsed: Vec<(&str, usize)> = Vec::new();
    for line in text.lines().map(str::trim_end).filter(|l| !l.is_empty()) {
        match collapsed.last_mut() {
            Some((last, count)) if *last == line => *count += 1,
            _ => collapsed.push((line, 1)),
        }
    }
    let mut rendered: Vec<String> = collapsed
        .iter()
        .map(|&(line, count)| {
            if count > 1 {
                format!("{line} (x{count})")
            } else {
                line.to_string()
            }
        })
        .collect();
    if rendered.len() > max_lines {
        let hidden = rendered.len() - max_lines;
        rendered.drain(..hidden);
        rendered.insert(0, format!("... {hidden} earlier line(s) omitted ..."));
    }
    rendered
        .iter()
        .map(|line| format!("    {line}"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// A process's exit code as Python's `returncode` reports it: the signal number,
/// negated, for a process a signal killed.
fn exit_code(status: std::process::ExitStatus) -> i32 {
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        if let Some(signal) = status.signal() {
            return -signal;
        }
    }
    status.code().unwrap_or(-1)
}

/// Upstream `build_diamond_failure_message`: explain a failed diamond run, suggesting
/// what the caller can change for the causes that are actionable from the command line
/// (scratch disk or memory exhaustion, a rejected `--diamond_args` flag, unreadable
/// input), and always ending with diamond's own stderr.
fn diamond_failure_message(
    stage: &str,
    returncode: i32,
    stderr_text: &str,
    input_fasta: &Path,
    tmpdir: Option<&Path>,
    command: &[String],
    diamond_args: Option<&[(String, Option<String>)]>,
) -> String {
    let haystack = stderr_text.to_lowercase();
    let matches = |patterns: &[&str]| patterns.iter().any(|p| haystack.contains(p));
    let mut lines = vec![format!(
        "diamond {stage} failed (exit code {returncode}) on: {}",
        input_fasta.display()
    )];
    let add_mitigations = |lines: &mut Vec<String>, mitigations: &[&str]| {
        lines.push(String::new());
        lines.push("  Suggested mitigations, roughly most effective first:".into());
        for (number, text) in mitigations.iter().enumerate() {
            lines.push(format!("    {}. {text}", number + 1));
        }
    };

    if matches(DIAMOND_DISK_PATTERNS) {
        lines.push(String::new());
        lines
            .push("  Cause: diamond ran out of disk space writing its seed-search scratch.".into());
        if let Some(dir) = tmpdir {
            lines.push(format!("  Scratch directory: {}", scratch_directory(dir)));
            lines.push(
                "  Note: diamond unlinks these files while holding them open, so they".into(),
            );
            lines.push(
                "        never appear in `du` or `ls` -- only free space reflects them.".into(),
            );
        }
        lines.push("  This happens before diamond emits any results, so --mst/--knn".into());
        lines.push("  streaming cannot reduce it: all seed hits for a query block are".into());
        lines.push("  materialized before that block produces any output.".into());
        add_mitigations(&mut lines, DISK_MITIGATIONS);
    } else if matches!(returncode, -9 | 137) || matches(DIAMOND_MEMORY_PATTERNS) {
        lines.push(String::new());
        if matches!(returncode, -9 | 137) {
            lines.push("  Cause: diamond was killed with SIGKILL, which usually means the".into());
            lines
                .push("         out-of-memory killer stopped it. Check `dmesg` to confirm.".into());
        } else {
            lines.push("  Cause: diamond could not allocate memory.".into());
        }
        add_mitigations(&mut lines, MEMORY_MITIGATIONS);
    } else if matches(DIAMOND_OPTION_PATTERNS) {
        lines.push(String::new());
        lines.push("  Cause: diamond rejected one of its command line options.".into());
        match diamond_args.filter(|args| !args.is_empty()) {
            Some(args) => {
                let rendered: Vec<String> = args
                    .iter()
                    .map(|(flag, value)| match value {
                        Some(v) => format!("{flag} {v}"),
                        None => flag.clone(),
                    })
                    .collect();
                lines.push(format!(
                    "  Options passed via --diamond_args: {}",
                    rendered.join(" ")
                ));
                lines.push(
                    "  Check these against `diamond blastp --help`; --diamond_args is forwarded as-is."
                        .into(),
                );
            }
            None => lines.push(
                "  No --diamond_args were supplied, so this may be a diamond version mismatch."
                    .into(),
            ),
        }
    } else if matches(DIAMOND_INPUT_PATTERNS) {
        lines.push(String::new());
        lines.push("  Cause: diamond could not read an input or database file.".into());
        lines.push("  Check that the file is non-empty, readable, and valid protein FASTA.".into());
    }

    if !command.is_empty() {
        lines.push(String::new());
        lines.push(format!("  Command: {}", command.join(" ")));
    }
    lines.push(String::new());
    lines.push("  diamond stderr:".into());
    let stderr = collapse_stderr(stderr_text, 15);
    lines.push(if stderr.is_empty() {
        "    (no stderr captured)".into()
    } else {
        stderr
    });
    lines.join("\n")
}

/// `program` and its arguments, as one list for [`diamond_failure_message`].
fn command_line(program: &Path, cmd: &Command) -> Vec<String> {
    std::iter::once(program.to_string_lossy().into_owned())
        .chain(cmd.get_args().map(|a| a.to_string_lossy().into_owned()))
        .collect()
}

/// Run DIAMOND `blastp` for the diamond algorithms and reduce the streamed hit
/// table into one max score per (row, col) cell. Mirrors `seq_dist.diamond`:
/// build a DIAMOND db from the reference, then `blastp` the input against it with
/// `--outfmt 6 qseqid sseqid bitscore --algo 0 --max-hsps 1`, parsing the
/// subprocess stdout line by line (no large intermediate file).
#[allow(clippy::too_many_arguments)]
fn run_diamond(
    input: &str,
    input_kind: InputKind,
    ref_path: &str,
    ref_kind: InputKind,
    same: bool,
    sensitivity: Sensitivity,
    opts: &SeqDistOptions,
) -> std::io::Result<DiamondCells> {
    let diamond_bin = opts
        .diamond_path
        .as_ref()
        .map_or_else(find_diamond, PathBuf::from);
    let tmp = TempDir::new("domainatoredux_diamond")?;

    // Normalize input/reference to FASTA whose header first token is the record
    // id, so DIAMOND's `qseqid`/`sseqid` match the name index exactly.
    let input_fasta = tmp.path().join("input.fasta");
    let row_index = stage_diamond_fasta(input, input_kind, &input_fasta)?;

    if let Some(advice) = diamond_preflight_warning(
        sensitivity,
        row_index.names.len(),
        row_index.lens.iter().sum(),
        same,
        tmp.path(),
        &opts.diamond_args,
    ) {
        crate::log::warn(advice);
    }

    let (ref_fasta, col_index) = if same {
        (input_fasta.clone(), clone_index(&row_index))
    } else {
        let ref_fasta = tmp.path().join("ref.fasta");
        let col_index = stage_diamond_fasta(ref_path, ref_kind, &ref_fasta)?;
        (ref_fasta, col_index)
    };

    // Build the reference database (db.dmnd) under the temp dir.
    let dbpath = tmp.path().join("db");
    let mut makedb_cmd = Command::new(&diamond_bin);
    super::external::hide_console(&mut makedb_cmd);
    makedb_cmd
        .arg("makedb")
        .arg("--in")
        .arg(&ref_fasta)
        .arg("-d")
        .arg(&dbpath)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let makedb = makedb_cmd
        .output()
        .map_err(|e| diamond_spawn_error(e, &diamond_bin))?;
    if !makedb.status.success() {
        let output = format!(
            "{}{}",
            String::from_utf8_lossy(&makedb.stderr),
            String::from_utf8_lossy(&makedb.stdout)
        );
        return Err(std::io::Error::other(diamond_failure_message(
            "makedb",
            exit_code(makedb.status),
            &output,
            Path::new(ref_path),
            Some(tmp.path()),
            &command_line(&diamond_bin, &makedb_cmd),
            None,
        )));
    }

    // `--cpu 0` means "all cores"; resolve it to a concrete count for diamond `-p`.
    let threads = crate::parallel::resolve_cpu(opts.cpu);
    // `--max-target-seqs 0` means "report all targets".
    let max_target_seqs = opts.max_hits_per_query.unwrap_or(0);

    let mut cmd = Command::new(&diamond_bin);
    super::external::hide_console(&mut cmd);
    cmd.arg("blastp")
        .arg("-q")
        .arg(&input_fasta)
        .arg("-d")
        .arg(&dbpath)
        .arg("-p")
        .arg(threads.to_string())
        .arg("--outfmt")
        .arg("6")
        .arg("qseqid")
        .arg("sseqid")
        .arg("bitscore")
        .arg("--max-hsps")
        .arg("1")
        .arg("--max-target-seqs")
        .arg(max_target_seqs.to_string());
    if opts.threshold > 0.0 {
        cmd.arg("--min-score").arg(format!("{}", opts.threshold));
    }
    for a in sensitivity_args(sensitivity) {
        cmd.arg(a);
    }
    // Defaults --diamond_args may replace. --tmpdir defaults into the managed temp dir so
    // diamond's unlinked scratch lands beside the db rather than in the cwd.
    let tmpdir = dbpath.parent().map(|p| p.to_path_buf()).unwrap_or_default();
    // Where diamond's scratch actually goes, for the failure message.
    let scratch = opts
        .diamond_args
        .iter()
        .find(|(f, _)| f == "--tmpdir")
        .and_then(|(_, v)| v.as_deref())
        .map_or_else(|| tmpdir.clone(), PathBuf::from);
    for (flag, default) in [
        ("--algo", "0".to_string()),
        ("--tmpdir", tmpdir.to_string_lossy().into_owned()),
    ] {
        if !opts.diamond_args.iter().any(|(f, _)| f == flag) {
            cmd.arg(flag).arg(default);
        }
    }
    for (flag, value) in &opts.diamond_args {
        cmd.arg(flag);
        if let Some(v) = value {
            cmd.arg(v);
        }
    }
    // Echo the command, as Python does, so a failing run can be reproduced by hand.
    crate::log::info(format_args!(
        "Running diamond:\n  {} {}",
        diamond_bin.display(),
        cmd.get_args()
            .map(|a| a.to_string_lossy().into_owned())
            .collect::<Vec<_>>()
            .join(" ")
    ));
    cmd.stdout(Stdio::piped()).stderr(Stdio::piped());

    let mut child = cmd
        .spawn()
        .map_err(|e| diamond_spawn_error(e, &diamond_bin))?;
    let stdout = child.stdout.take().expect("diamond stdout is piped");
    let stderr = child.stderr.take().expect("diamond stderr is piped");
    // Drain stderr on a side thread so a full stderr pipe can't deadlock stdout.
    let stderr_handle = std::thread::spawn(move || {
        let mut buf = String::new();
        let _ = BufReader::new(stderr).read_to_string(&mut buf);
        buf
    });

    // Stream the tab-separated hit table (qseqid, sseqid, bitscore) straight into
    // the per-cell max map.
    let mut cells: HashMap<(i64, i64), f64> = HashMap::new();
    // Diamond reports each query's hits together, in input order, so the bar moves to
    // the current query's position (upstream `_advance_query_progress`).
    let bar = Progress::new(opts.progress, row_index.names.len(), "diamond queries");
    let reader = BufReader::new(stdout);
    for line in reader.lines() {
        let line = line?;
        let mut it = line.split('\t');
        // Require exactly three fields (matches the Python `len(parts) == 3` gate).
        let (Some(q), Some(s), Some(b), None) = (it.next(), it.next(), it.next(), it.next()) else {
            continue;
        };
        if let Some(&ri) = row_index.idx.get(q) {
            bar.advance_to(ri as u64 + 1);
        }
        let Ok(score) = b.trim().parse::<f64>() else {
            continue;
        };
        if score <= opts.threshold {
            continue;
        }
        let (Some(&ri), Some(&ci)) = (row_index.idx.get(q), col_index.idx.get(s)) else {
            continue;
        };
        let v = score;
        let e = cells
            .entry((ri as i64, ci as i64))
            .or_insert(f64::NEG_INFINITY);
        if v > *e {
            *e = v;
        }
    }

    let status = child.wait()?;
    let stderr_text = stderr_handle.join().unwrap_or_default();
    if !status.success() {
        return Err(std::io::Error::other(diamond_failure_message(
            "blastp",
            exit_code(status),
            &stderr_text,
            Path::new(input),
            Some(&scratch),
            &command_line(&diamond_bin, &cmd),
            Some(&opts.diamond_args),
        )));
    }
    // Queries with no hits after the last one reported are done too.
    bar.advance_to(row_index.names.len() as u64);

    Ok((cells, row_index, col_index))
}

/// Locate the `diamond` executable: `$DOMAINATOREDUX_DIAMOND` / `$DIAMOND`, then a
/// bundled `external/diamond/diamond` (searched upward from the running
/// executable and in the current directory), then bare `diamond` on `PATH`.
fn find_diamond() -> PathBuf {
    super::external::DIAMOND.find()
}

/// Turn a "diamond not found" spawn failure into an actionable error.
fn diamond_spawn_error(e: std::io::Error, bin: &Path) -> std::io::Error {
    super::external::spawn_error(
        e,
        bin,
        "Set $DOMAINATOREDUX_DIAMOND to the diamond binary, place it at external/diamond/diamond, \
         or add diamond to PATH.",
    )
}

use super::external::TempDir;

/// A DIAMOND pass result: `(row, col) -> best score` keyed by matrix index,
/// plus the query and reference name indexes those coordinates refer to.
type DiamondCells = (HashMap<(i64, i64), f64>, NameIndex, NameIndex);

#[cfg(test)]
mod tests {
    use super::{load_seqs, parse_diamond_args, InputKind};

    fn words(s: &str) -> Vec<String> {
        s.split_whitespace().map(String::from).collect()
    }

    /// Upstream `build_diamond_preflight_warning`: only a large square search at a
    /// single-index-chunk sensitivity, with no scratch tuning of its own, is warned.
    #[test]
    fn large_all_vs_all_diamond_searches_get_scratch_advice() {
        use super::{diamond_preflight_warning, Sensitivity};
        let dir = std::path::Path::new("/scratch");
        let warn = |s, n, square, args: &[(String, Option<String>)]| {
            diamond_preflight_warning(s, n, 12_345_678, square, dir, args)
        };
        let advice = warn(Sensitivity::UltraSensitive, 50_000, true, &[]).unwrap();
        assert!(
            advice.contains("50,000 sequences (12,345,678 aa)"),
            "{advice}"
        );
        assert!(advice.contains("--algorithm diamond_us"), "{advice}");
        assert!(warn(Sensitivity::UltraSensitive, 49_999, true, &[]).is_none());
        assert!(warn(Sensitivity::UltraSensitive, 50_000, false, &[]).is_none());
        assert!(warn(Sensitivity::Sensitive, 50_000, true, &[]).is_none());
        let tuned = [("-b".to_string(), Some("0.07".to_string()))];
        assert!(warn(Sensitivity::VerySensitive, 50_000, true, &tuned).is_none());
    }

    /// Upstream `test_diamond_failure_message_diagnoses_disk_exhaustion`: the scratch
    /// directory, the actionable mitigations, and repeated lines collapsed to one.
    #[test]
    fn diamond_failure_message_diagnoses_disk_exhaustion() {
        use super::diamond_failure_message;
        let dir = std::env::temp_dir();
        let stderr = format!(
            "Searching alignments... No space left on device\n{}Error: Write error in HitBuffer\n",
            "No space left on device\n".repeat(27)
        );
        let message = diamond_failure_message(
            "blastp",
            1,
            &stderr,
            std::path::Path::new("GT2.fasta"),
            Some(&dir),
            &words("diamond blastp -q GT2.fasta"),
            None,
        );
        assert!(message.contains("ran out of disk space"), "{message}");
        assert!(message.contains(&dir.display().to_string()), "{message}");
        assert!(message.contains(" free of "), "{message}");
        assert!(message.contains("--algorithm diamond_s"), "{message}");
        assert!(
            message.contains("--diamond_args=\"-b 0.01 -c 4\""),
            "{message}"
        );
        assert!(message.contains("TMPDIR"), "{message}");
        assert!(message.contains("streaming cannot reduce it"), "{message}");
        assert!(
            message.contains("No space left on device (x27)"),
            "{message}"
        );
        assert_eq!(message.matches("No space left on device").count(), 2);
        assert!(message.contains("  Command: diamond blastp -q GT2.fasta"));
    }

    /// Upstream `test_diamond_failure_message_diagnoses_memory_and_options` and
    /// `test_diamond_failure_message_falls_back_to_stderr`.
    #[test]
    fn diamond_failure_message_diagnoses_memory_options_and_input() {
        use super::diamond_failure_message;
        let message = |stage, code, stderr: &str, args: Option<&[(String, Option<String>)]>| {
            diamond_failure_message(
                stage,
                code,
                stderr,
                std::path::Path::new("in.fasta"),
                None,
                &[],
                args,
            )
        };
        let killed = message("blastp", -9, "some output\n", None);
        assert!(killed.contains("SIGKILL") && killed.contains("out-of-memory"));
        assert!(killed.contains("--cpu"));
        let alloc = message("blastp", 1, "Error: std::bad_alloc\n", None);
        assert!(alloc.contains("could not allocate memory"));

        let args = [("--no-such-flag".to_string(), Some("1".to_string()))];
        let bad_option = message(
            "blastp",
            1,
            "Error: Invalid option: no-such-flag\n",
            Some(&args),
        );
        assert!(bad_option.contains("rejected one of its command line options"));
        assert!(bad_option.contains("Options passed via --diamond_args: --no-such-flag 1"));
        let version = message("blastp", 1, "Error: Invalid option: x\n", Some(&[]));
        assert!(version.contains("diamond version mismatch"), "{version}");

        let bad_input = message(
            "makedb",
            1,
            "Error: Error detecting input file format. Input file seems to be empty.\n",
            None,
        );
        assert!(bad_input.contains("could not read an input or database file"));
        assert!(bad_input.starts_with("diamond makedb failed (exit code 1) on: in.fasta"));

        let unknown = message("blastp", 3, "Error: something entirely new\n", None);
        assert!(unknown.contains("    Error: something entirely new"));
        assert!(unknown.contains("exit code 3"));
        assert!(!unknown.contains("Suggested mitigations"));
        assert!(message("blastp", 3, "\n\n", None).ends_with("    (no stderr captured)"));
    }

    /// Upstream `_collapse_stderr` keeps the last 15 distinct runs, noting the rest.
    #[test]
    fn long_diamond_stderr_keeps_its_tail() {
        let text: String = (0..20).map(|i| format!("line {i}\n")).collect();
        let collapsed = super::collapse_stderr(&text, 15);
        let lines: Vec<&str> = collapsed.lines().collect();
        assert_eq!(lines.len(), 16);
        assert_eq!(lines[0], "    ... 5 earlier line(s) omitted ...");
        assert_eq!(lines[1], "    line 5");
        assert_eq!(lines[15], "    line 19");
    }

    /// Upstream's `test_parse_diamond_args_*`: a value follows its flag unless it is
    /// itself a flag, a negative number is a value, and options seq_dist sets itself
    /// are refused.
    #[test]
    fn diamond_args_parse_like_upstreams() {
        let parsed = parse_diamond_args(&words("-c 4 -b 0.4 --target-indexed --min-orf -1"));
        let some = |s: &str| Some(s.to_string());
        assert_eq!(
            parsed.unwrap(),
            [
                ("-c".to_string(), some("4")),
                ("-b".to_string(), some("0.4")),
                ("--target-indexed".to_string(), None),
                ("--min-orf".to_string(), some("-1")),
            ]
        );
        assert_eq!(parse_diamond_args(&[]).unwrap(), []);
        assert!(
            parse_diamond_args(&words("--block-size -1.5e3")).unwrap()[0]
                .1
                .is_some()
        );
        for reserved in [
            "--outfmt 6",
            "-p 4",
            "--max-target-seqs 10",
            "--ultra-sensitive",
        ] {
            let err = parse_diamond_args(&words(reserved)).unwrap_err();
            assert!(err.contains("may not set"), "{reserved}: {err}");
        }
        let err = parse_diamond_args(&words("4 -c")).unwrap_err();
        assert!(err.contains("starting with '-'"), "{err}");
    }
    use crate::matrix::{DataMatrix, Storage};
    use crate::tools::build_ssn::{build_ssn, BuildSsnOptions, ViewerOptions};

    #[test]
    fn genbank_matrix_labels_use_locus_not_version() {
        let path = std::env::temp_dir().join(format!("seq_dist_locus_{}.gb", std::process::id()));
        let record = "LOCUS       protein_3:9 6 aa                     UNK 01-JAN-2000\n\
DEFINITION  Example protein.\n\
ACCESSION   protein\n\
VERSION     protein\n\
FEATURES             Location/Qualifiers\n\
ORIGIN\n\
        1 acdefg\n\
//\n";
        std::fs::write(&path, record).unwrap();
        let result = load_seqs(path.to_str().unwrap(), InputKind::Genbank);
        std::fs::remove_file(&path).unwrap();
        let seqs = result.unwrap();
        assert_eq!(seqs.index.names, ["protein_3:9"]);
        assert_eq!(seqs.records[0].0, "protein_3:9");

        let metadata_path = path.with_extension("tsv");
        std::fs::write(&metadata_path, "contig\tdomains\nprotein_3:9\tDUF262\n").unwrap();
        let matrix = DataMatrix {
            rows: seqs.index.names.clone(),
            cols: seqs.index.names,
            row_lengths: None,
            col_lengths: None,
            data_type: "score".to_string(),
            storage: Storage::Dense(vec![0.0]),
        };
        let opts = BuildSsnOptions {
            metadata_files: vec![metadata_path.to_str().unwrap().to_string()],
            viewer: Some(ViewerOptions::default()),
            ..BuildSsnOptions::default()
        };
        let result = build_ssn(&matrix, &opts);
        std::fs::remove_file(&metadata_path).unwrap();
        assert_eq!(
            result.unwrap().bundle.unwrap()["metadata"]["rows"][0][0],
            "DUF262"
        );
    }
}
