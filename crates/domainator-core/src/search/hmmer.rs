//! hmmsearch via hmmer-pure-rs: load HMM databases and search profiles against
//! named peptides, producing [`SearchResult`]s (mirrors `domainate.run_search` +
//! `hmmer_hits_to_search_results` for the `hmmsearch` program).

use std::path::Path;

use hmmer_pure_rs::profile::{profile_config, P7_LOCAL};
use hmmer_pure_rs::sequence::Sequence;
use hmmer_pure_rs::{Alphabet, Bg, Hmm, OProfile, Pipeline, Profile, TopHits};
use rayon::prelude::*;

use super::results::SearchResult;

/// phmmer gap-open / gap-extend probabilities (HMMER defaults).
const PHMMER_POPEN: f32 = 0.02;
const PHMMER_PEXTEND: f32 = 0.4;

/// An HMM reference database: a set of profiles searched against protein peptides
/// under a file-stem `name` (the value written into the `database` qualifier).
///
/// The profiles are HMMs whether they came from an `.hmm` file (hmmsearch) or were
/// built from single reference sequences (phmmer). `program` labels which — it is
/// written verbatim into the output `program` qualifier.
pub struct HmmDb {
    pub name: String,
    pub hmms: Vec<Hmm>,
    /// `"hmmsearch"` or `"phmmer"`.
    pub program: String,
    /// Per-hmm reference length override for the output `rlen` qualifier. Empty =
    /// use each profile's `M`. phmmer sets this to the reference sequence length
    /// (which equals `M` for single-seq profiles, but is tracked explicitly to
    /// match Python's `len(reference.sequence)`).
    pub rlen: Vec<i64>,
}

/// Load HMM databases from `.hmm` files (optionally gzipped). `name` is
/// [`crate::io::db_name_from_path`] (`FeSOD_pfam.hmm` and `FeSOD_pfam.hmm.gz`
/// both -> `FeSOD_pfam`). All profiles are searched with `hmmsearch`.
pub fn load_hmm_dbs(files: &[String]) -> std::io::Result<Vec<HmmDb>> {
    let mut out = Vec::new();
    for f in files {
        let path = Path::new(f);
        let hmms = crate::search::hmm_read::read_hmm_file(path).map_err(|e| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                crate::search::hmm_read::error_message(path, &e),
            )
        })?;
        let name = file_stem(f);
        out.push(HmmDb {
            name,
            hmms,
            program: "hmmsearch".to_string(),
            rlen: Vec::new(),
        });
    }
    Ok(out)
}

/// Build a phmmer `HmmDb` from a protein FASTA file: one single-sequence profile
/// per reference sequence (mirrors `read_pyhmmer_peptide_fastas` +
/// `pyhmmer.hmmer.phmmer`). Each profile's `name`/`desc`/`acc` come from the
/// FASTA record, so the output `name` qualifier is the reference sequence id.
pub fn load_phmmer_db(file: &str) -> std::io::Result<HmmDb> {
    let recs = crate::io::fasta::read_fasta_decompressed(file, Some("protein"))?;
    let abc = Alphabet::amino();
    let bg = Bg::new(&abc);
    let mut hmms = Vec::new();
    let mut rlen = Vec::new();
    for rec in &recs {
        // Mirror pyhmmer's easel digitization: keep every alphabet symbol
        // (including a trailing `*` stop, mapped to a residue), drop only
        // whitespace. This is why M includes the stop (Python's rlen = 102, not
        // 101, for a 101-aa + `*` sequence).
        let residues: Vec<u8> = rec
            .seq
            .iter()
            .copied()
            .filter(|b| !b.is_ascii_whitespace())
            .collect();
        let dsq = abc.digitize(&residues);
        let ref_len = dsq.len().saturating_sub(2); // strip the two sentinels
        if ref_len == 0 {
            continue;
        }
        let mut hmm = hmmer_pure_rs::seqmodel::build_single_seq_hmm(
            &fasta_description(&rec.description).0,
            &dsq,
            ref_len,
            &abc,
            &bg,
            PHMMER_POPEN,
            PHMMER_PEXTEND,
        )
        .map_err(super::hmmer_io_error)?;
        // build_single_seq_hmm names the profile after the sequence id; carry the
        // FASTA id/description so the output `name`/`description` match Python.
        let (id, desc) = fasta_description(&rec.description);
        hmm.name = id;
        hmm.desc = desc;
        rlen.push(ref_len as i64);
        hmms.push(hmm);
    }
    Ok(HmmDb {
        name: file_stem(file),
        hmms,
        program: "phmmer".to_string(),
        rlen,
    })
}

fn file_stem(f: &str) -> String {
    crate::io::db_name_from_path(f)
}

/// Split a FASTA title into `(id, description)` the way easel/pyhmmer does: the id
/// is up to the first whitespace, the description is the remainder (`None` when
/// absent, so it renders as `.` in output — matching `reference.description` being
/// `None` for title-only records).
pub fn fasta_description(title: &str) -> (String, Option<String>) {
    match title.split_once(char::is_whitespace) {
        Some((id, rest)) => {
            let rest = rest.trim();
            (
                id.to_string(),
                if rest.is_empty() {
                    None
                } else {
                    Some(rest.to_string())
                },
            )
        }
        None => (title.to_string(), None),
    }
}

/// One domain hit tagged with the target peptide name (`"{contig},{cds}"`).
pub struct NamedHit {
    pub target: String,
    pub result: SearchResult,
}

/// Run every profile in `db` against `peptides` (`(name, residues)`), returning
/// the domains with `min_evalue <= i_evalue <= evalue`. `z` is the E-value search
/// space (domainate's `-Z`). Handles both hmmsearch (`.hmm` profiles) and phmmer
/// (single-seq profiles); the output `program` qualifier is `db.program`.
///
/// The background is configured the way C's `hmmsearch` does it (and the crate's
/// own `subcmd/hmmsearch.rs`): `set_filter` from each profile's composition, then
/// `set_length` to each target's length before it is scored. Skipping either is
/// silent and expensive. Without the filter the bias stage passes everything, the
/// Viterbi stage is skipped and every MSV survivor runs Forward and domain
/// definition (about 250x the C pipeline's work on Pfam). Without the length the
/// null model assumes L = 350, which inflates scores on long CDSs into false
/// positives.
pub fn hmmsearch_db(
    db: &HmmDb,
    peptides: &[(String, Vec<u8>)],
    z: f64,
    evalue: f64,
    min_evalue: f64,
    max_mode: bool,
    parallel_profiles: bool,
) -> std::io::Result<Vec<NamedHit>> {
    // Digitize the targets once, not once per profile. Every profile in a database
    // shares one alphabet, so the first one decides it.
    let Some(first) = db.hmms.first() else {
        return Ok(Vec::new());
    };
    let abc = Alphabet::new(first.abc_type).map_err(super::hmmer_io_error)?;
    let targets: Vec<Sequence> = peptides
        .iter()
        .filter(|(_, pep)| !pep.is_empty())
        .map(|(name, pep)| Sequence::from_digital(name.clone(), abc.digitize(pep)))
        .collect::<Result<_, _>>()
        .map_err(super::hmmer_io_error)?;
    let search_profile = |(hi, hmm): (usize, &Hmm)| -> std::io::Result<Vec<NamedHit>> {
        let mut out = Vec::new();
        let abc = Alphabet::new(hmm.abc_type).map_err(super::hmmer_io_error)?;
        let mut bg = Bg::new(&abc);
        bg.set_filter(hmm.m, &hmm.compo);
        let mut gm = Profile::new(hmm.m, &abc);
        profile_config(hmm, &bg, &mut gm, 400, P7_LOCAL).map_err(super::hmmer_io_error)?;
        let mut om = OProfile::convert(&gm).map_err(super::hmmer_io_error)?;
        let mut pli = Pipeline::new();
        // `--max_mode` (hmmsearch `--max`): skip the MSV/Viterbi/Fwd heuristic
        // filters for maximum sensitivity.
        pli.do_max = max_mode;
        pli.new_model(&gm);
        let mut th = TopHits::new();

        for sq in &targets {
            bg.set_length(sq.n);
            pli.run(&mut gm, &mut om, &bg, hmm, sq, &mut th)
                .map_err(super::hmmer_io_error)?;
        }

        let desc = hmm.desc.clone().unwrap_or_default();
        let acc = hmm.acc.clone().unwrap_or_default();
        let rlen = db.rlen.get(hi).copied().unwrap_or(hmm.m as i64);
        for hit in &th.hits {
            // pyhmmer's `E=evalue` is a per-sequence reporting threshold too: a
            // target whose whole-sequence E-value misses it is never iterated, so
            // none of its domains are emitted however strong one of them is.
            if hit.lnp.exp() * z > evalue {
                continue;
            }
            for dom in &hit.dcl {
                let i_evalue = dom.lnp.exp() * z;
                if !(i_evalue <= evalue && i_evalue >= min_evalue) {
                    continue;
                }
                let (rstart, rend, identity) = match &dom.ad {
                    Some(ad) => {
                        let matches = ad.mline.chars().filter(|c| c.is_ascii_alphabetic()).count();
                        let aln_len = (ad.hmmto as i64 - (ad.hmmfrom as i64 - 1)).max(1);
                        (
                            ad.hmmfrom as i64,
                            ad.hmmto as i64,
                            100.0 * matches as f64 / aln_len as f64,
                        )
                    }
                    None => (0, 0, 0.0),
                };
                out.push(NamedHit {
                    target: hit.name.clone(),
                    result: SearchResult {
                        name: hmm.name.clone(),
                        desc: desc.clone(),
                        acc: acc.clone(),
                        evalue: i_evalue,
                        score: dom.bitscore as f64,
                        start: dom.ienv - 1,
                        end: dom.jenv,
                        database: db.name.clone(),
                        identity,
                        rstart,
                        rend,
                        rlen,
                        program: db.program.clone(),
                        strand: 1,
                        // Structural metrics are absent for sequence backends.
                        ..SearchResult::default()
                    },
                });
            }
        }
        Ok(out)
    };
    let per_profile: Vec<Vec<NamedHit>> = if parallel_profiles {
        db.hmms
            .par_iter()
            .enumerate()
            .map(search_profile)
            .collect::<std::io::Result<_>>()?
    } else {
        db.hmms
            .iter()
            .enumerate()
            .map(search_profile)
            .collect::<std::io::Result<_>>()?
    };
    Ok(per_profile.into_iter().flatten().collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn profile_parallelism_preserves_order_and_hits() {
        let fixture = concat!(env!("CARGO_MANIFEST_DIR"), "/../../test/data/");
        let db = load_hmm_dbs(&[format!("{fixture}FeSOD_pfam.hmm")])
            .unwrap()
            .remove(0);
        let records = crate::io::fasta::read_fasta_decompressed(
            &format!("{fixture}FeSOD_20.fasta"),
            Some("protein"),
        )
        .unwrap();
        let peptides: Vec<_> = records
            .iter()
            .take(4)
            .map(|record| (record.id.clone(), record.seq.clone()))
            .collect();
        let serial = hmmsearch_db(&db, &peptides, 1000.0, 0.001, 0.0, false, false).unwrap();
        let parallel = crate::parallel::with_threads(4, || {
            hmmsearch_db(&db, &peptides, 1000.0, 0.001, 0.0, false, true).unwrap()
        });
        let signature = |hits: Vec<NamedHit>| {
            hits.into_iter()
                .map(|hit| {
                    let feature = hit.result.to_feature("Domainator", "0");
                    (
                        hit.target,
                        feature,
                        hit.result.score.to_bits(),
                        hit.result.evalue.to_bits(),
                        hit.result.identity.to_bits(),
                    )
                })
                .collect::<Vec<_>>()
        };
        assert!(!serial.is_empty());
        assert_eq!(signature(serial), signature(parallel));
    }

    /// `n` residues of a fixed pseudo-random filler (a glibc-style LCG), continuing
    /// from state `x`. The values below came from pyhmmer on the same sequence.
    fn filler(n: usize, mut x: u64) -> (Vec<u8>, u64) {
        const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
        let out = (0..n)
            .map(|_| {
                x = (x * 1103515245 + 12345) % (1 << 31);
                AA[((x >> 16) % 20) as usize]
            })
            .collect();
        (out, x)
    }

    /// A FeSOD buried in 3,000 residues of filler must score as pyhmmer scores it.
    ///
    /// Every fixture protein is a few hundred residues long, close to the 350 the
    /// background assumes until `set_length` is called, so leaving that call out
    /// moved no fixture's score. Here it inflated both domains by ~8.5 bits
    /// (91.8 / 135.5), which on Pfam turned into hundreds of false positives on
    /// long CDSs.
    #[test]
    fn a_long_target_scores_as_pyhmmer_scores_it() {
        let fixture = concat!(env!("CARGO_MANIFEST_DIR"), "/../../test/data/");
        let db = load_hmm_dbs(&[format!("{fixture}FeSOD_pfam.hmm")])
            .unwrap()
            .remove(0);
        let fesod = crate::io::fasta::read_fasta_decompressed(
            &format!("{fixture}FeSOD_20.fasta"),
            Some("protein"),
        )
        .unwrap()
        .remove(0)
        .seq;
        let (head, x) = filler(1500, 1);
        let (tail, _) = filler(1500, x);
        let long = [head.as_slice(), &fesod, &tail].concat();
        let background = [head, tail].concat();

        let hits = hmmsearch_db(
            &db,
            &[
                ("long".to_string(), long),
                ("filler".to_string(), background),
            ],
            1000.0,
            0.001,
            0.0,
            false,
            false,
        )
        .unwrap();
        let mut found: Vec<_> = hits
            .iter()
            .map(|hit| {
                (
                    hit.target.as_str(),
                    hit.result.name.as_str(),
                    format!("{:.1}", hit.result.score),
                    crate::search::results::py_sci(hit.result.evalue),
                    hit.result.start,
                    hit.result.end,
                )
            })
            .collect();
        found.sort();
        let fe_c = "Sod_Fe_C";
        let fe_n = "Sod_Fe_N";
        assert_eq!(
            found,
            [
                ("long", fe_c, "127.0".into(), "1.5e-38".into(), 1591, 1692),
                ("long", fe_n, "83.3".into(), "7.2e-25".into(), 1500, 1586),
            ]
        );
    }
}
