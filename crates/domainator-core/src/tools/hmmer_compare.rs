//! `hmmer_compare`: align HMM profiles against reference HMM profiles and report
//! scores (and optionally the alignments), like a slow hhsearch for HMMER3
//! profiles. Mirrors `domainator.hmmer_compare`. Unlike `seq_dist`, the output is
//! a hit *table* (a profile may appear many times), not a square matrix.

use std::cmp::Ordering;
use std::io::{self, Write};

use hmmer_pure_rs::alphabet::AlphabetType;
use hmmer_pure_rs::{Alphabet, Bg, Hmm};

use crate::search::hmm_compare::{
    check_alphabets_match, common_file_alphabet, compare_hmmer, compare_hmmer_aligned,
    mixed_alphabets_message,
};

/// Options for [`hmmer_compare`].
pub struct HmmerCompareOptions {
    /// Report alignments with score `>= min_score` (the unrounded score).
    pub min_score: f64,
    /// Keep at most this many top hits per query (`None` = all).
    pub max_hits_per_query: Option<usize>,
    /// Worker threads (`0` = all available cores).
    pub cpu: usize,
    /// Fail once the outputs would exceed this many bytes (`None` disables).
    pub max_output_bytes: Option<u64>,
}

impl Default for HmmerCompareOptions {
    fn default() -> Self {
        HmmerCompareOptions {
            min_score: 0.0,
            max_hits_per_query: None,
            cpu: 0,
            max_output_bytes: None,
        }
    }
}

/// Round to 2 decimals the way Python's `round(x, 2)` does: ties to **even**,
/// not away from zero (Rust's `f32::round`/`f64::round`).
fn round2(x: f64) -> f64 {
    (x * 100.0).round_ties_even() / 100.0
}

/// One scored (and optionally aligned) hit.
struct Hit {
    query: String,
    reference: String,
    score: f64,
    alignment: Option<String>,
}

/// Compare every query profile against every reference profile (upstream
/// `hmmer_compare.hmmer_compare`). Each hit is a `query reference score` row in
/// `tsv_out` (after a header), and the same row followed by its alignment and a blank
/// line in `alignments_out`; either can be `None`.
///
/// `queries` and `references` hold each file's name and profiles, in order; the
/// reference files must share one alphabet, and each query file must use it too.
pub fn hmmer_compare(
    queries: &[(String, Vec<Hmm>)],
    references: &[(String, Vec<Hmm>)],
    opts: &HmmerCompareOptions,
    mut tsv_out: Option<&mut dyn Write>,
    mut alignments_out: Option<&mut dyn Write>,
) -> io::Result<()> {
    let mut comparer = HmmerComparer::new(
        references,
        opts,
        reborrow(&mut tsv_out),
        alignments_out.is_some(),
    )?;
    for (file, profiles) in queries {
        comparer.compare(
            file,
            profiles,
            reborrow(&mut tsv_out),
            reborrow(&mut alignments_out),
        )?;
    }
    Ok(())
}

/// An optional output, borrowed again for one call.
pub fn reborrow<'s>(out: &'s mut Option<&mut dyn Write>) -> Option<&'s mut dyn Write> {
    match out {
        Some(out) => Some(&mut **out),
        None => None,
    }
}

/// [`hmmer_compare`] a batch of query profiles at a time, so the queries can be
/// streamed: each batch's hits are written before the next is read (upstream writes
/// each query's hits as its worker finishes). Give it the same outputs every time.
pub struct HmmerComparer<'a> {
    references: Vec<&'a Hmm>,
    reference_alphabet: Option<AlphabetType>,
    opts: &'a HmmerCompareOptions,
    aligned: bool,
    written: u64,
    /// The query file being read: its name, alphabet, and first profile's name.
    file: Option<(String, AlphabetType, String)>,
}

impl<'a> HmmerComparer<'a> {
    /// Check the references and write the table's header to `tsv_out`. `aligned`:
    /// whether alignments are to be written.
    pub fn new(
        references: &'a [(String, Vec<Hmm>)],
        opts: &'a HmmerCompareOptions,
        tsv_out: Option<&mut dyn Write>,
        aligned: bool,
    ) -> io::Result<Self> {
        let reference_alphabet = common_file_alphabet(references, "reference").map_err(to_err)?;
        let mut comparer = HmmerComparer {
            references: references.iter().flat_map(|(_, h)| h).collect(),
            reference_alphabet,
            opts,
            aligned,
            written: 0,
            file: None,
        };
        let header = "query\treference\tscore\n";
        if let Some(out) = tsv_out {
            comparer.account(header.len() as u64)?;
            out.write_all(header.as_bytes())?;
        }
        Ok(comparer)
    }

    /// Count `bytes` against `--max_output_gb`.
    fn account(&mut self, bytes: u64) -> io::Result<()> {
        self.written += bytes;
        match self.opts.max_output_bytes {
            Some(max) if self.written > max => Err(io::Error::other(
                crate::tools::output_guardrails::output_limit_message(
                    "hmmer_compare output",
                    self.written,
                    max,
                    &["--max_hits_per_query", "--min_score", "--alignments_out"],
                    None,
                ),
            )),
            _ => Ok(()),
        }
    }

    /// Compare the next `profiles` of the query file `file` and write their hits.
    pub fn compare(
        &mut self,
        file: &str,
        profiles: &[Hmm],
        mut tsv_out: Option<&mut dyn Write>,
        mut alignments_out: Option<&mut dyn Write>,
    ) -> io::Result<()> {
        let Some(first) = profiles.first() else {
            return Ok(()); // no profiles in this file
        };
        if self.file.as_ref().is_none_or(|(name, ..)| name != file) {
            self.file = Some((file.to_string(), first.abc_type, first.name.clone()));
        }
        let (_, alphabet, first_name) = self.file.as_ref().expect("set above");
        let alphabet = *alphabet;
        if let Some(mixed) = profiles.iter().find(|h| h.abc_type != alphabet) {
            return Err(to_err(mixed_alphabets_message(
                "input", first_name, alphabet, mixed,
            )));
        }
        check_alphabets_match(
            Some(alphabet),
            self.reference_alphabet,
            file,
            "hmmer_compare",
        )
        .map_err(to_err)?;
        let bg = Bg::new(&Alphabet::new(alphabet).map_err(|e| to_err(e.to_string()))?);
        // Score each query against all references in parallel; `map` preserves query
        // order so output is identical regardless of thread count.
        let (references, aligned, opts) = (&self.references, self.aligned, self.opts);
        let per_query: Vec<Vec<Hit>> = crate::parallel::with_threads(opts.cpu, || {
            use rayon::prelude::*;
            profiles
                .par_iter()
                .map(|q| query_hits(q, references, &bg, aligned, opts))
                .collect()
        });
        for hit in per_query.into_iter().flatten() {
            let row = format!(
                "{}\t{}\t{:.2}\n",
                hit.query,
                hit.reference,
                round2(hit.score)
            );
            let alignment = hit.alignment.map(|text| format!("{row}{text}\n\n"));
            let tsv_bytes = if tsv_out.is_some() { row.len() } else { 0 };
            self.account((tsv_bytes + alignment.as_ref().map_or(0, String::len)) as u64)?;
            if let Some(out) = tsv_out.as_mut() {
                out.write_all(row.as_bytes())?;
            }
            if let (Some(out), Some(alignment)) = (alignments_out.as_mut(), alignment) {
                out.write_all(alignment.as_bytes())?;
            }
        }
        Ok(())
    }
}

fn to_err(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

/// One query's hits at or above the cutoff, best first (ties by reference name), at
/// most `max_hits_per_query` of them.
fn query_hits(
    query: &Hmm,
    references: &[&Hmm],
    bg: &Bg,
    aligned: bool,
    opts: &HmmerCompareOptions,
) -> Vec<Hit> {
    let mut hits: Vec<Hit> = Vec::new();
    for r in references {
        let (score, alignment) = if aligned {
            let a = compare_hmmer_aligned(query, r, &bg.f);
            (f64::from(a.score), Some(a.text))
        } else {
            (f64::from(compare_hmmer(query, r, &bg.f)), None)
        };
        if score >= opts.min_score {
            hits.push(Hit {
                query: query.name.clone(),
                reference: r.name.clone(),
                score,
                alignment,
            });
        }
    }
    hits.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| a.reference.cmp(&b.reference))
    });
    if let Some(k) = opts.max_hits_per_query {
        hits.truncate(k);
    }
    hits
}
