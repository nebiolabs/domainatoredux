//! nhmmer via hmmer-pure-rs: search DNA/RNA profiles against whole nucleotide
//! contigs (both strands), producing [`NamedHit`]s (mirrors `domainate.run_search`
//! for the `nhmmer` program + `nhmmer_hits_to_search_results`).
//!
//! The search is hmmer-pure-rs's [`NucleotideSearcher`], the library form of
//! `nhmmer`, set up as Python's `pyhmmer.hmmer.nhmmer(hmms, seqs, E=evalue,
//! incE=evalue)` runs it: pyhmmer's `LongTargetsPipeline` reads each target in its
//! own windows of `block_length` residues (C nhmmer's `--cpu 0` layout,
//! [`WindowLayout::PerSequence`]), and E-values are computed over the residues
//! searched, both strands counted (`p7_tophits_ComputeNhmmerEvalues`), since no
//! `-Z` is given.

use hmmer_pure_rs::nucleotide_search::{NucleotideSearchOptions, NucleotideSearcher, WindowLayout};
use hmmer_pure_rs::pipeline::Threshold;
use hmmer_pure_rs::sequence::Sequence;
use hmmer_pure_rs::tophits::P7_IS_REPORTED;
use hmmer_pure_rs::Hmm;

use super::hmmer::NamedHit;
use super::results::SearchResult;

/// A nucleotide reference database (DNA/RNA HMMs) searched against whole contigs.
pub struct NuclDb {
    pub name: String,
    pub hmms: Vec<Hmm>,
}

/// Run every profile in `db` against the whole-contig `targets` (`(name,
/// residues)`, both strands), returning domains with `min_evalue <= i_evalue <=
/// evalue`. Target names follow Python's `"{contig_index},contig,{len}"`.
///
/// `max_mode` maps to nhmmer `--max` (all heuristic filters off). Upstream does not
/// pass its `--max_mode` to nhmmer; the port always has.
pub fn nhmmer_db(
    db: &NuclDb,
    targets: &[(String, Vec<u8>)],
    evalue: f64,
    min_evalue: f64,
    max_mode: bool,
) -> std::io::Result<Vec<NamedHit>> {
    let failed = |hmm: &Hmm, e: hmmer_pure_rs::errors::HmmerError| {
        std::io::Error::other(format!(
            "nhmmer search of '{}' from {} failed: {e}",
            hmm.name, db.name
        ))
    };
    let mut out = Vec::new();
    for hmm in &db.hmms {
        let mut options = NucleotideSearchOptions::default();
        options.pipeline.report = Threshold::Evalue(evalue);
        options.pipeline.include = Threshold::Evalue(evalue);
        options.pipeline.max_sensitivity = max_mode;
        options.window_layout = WindowLayout::PerSequence;
        let searcher =
            NucleotideSearcher::with_options(hmm, options).map_err(|e| failed(hmm, e))?;

        let abc = searcher.alphabet();
        let sequences = targets
            .iter()
            .map(|(name, res)| Sequence::from_digital(name.clone(), abc.digitize(res)))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| failed(hmm, e))?;
        let results = searcher.search(&sequences).map_err(|e| failed(hmm, e))?;

        let desc = hmm.desc.clone().unwrap_or_default();
        let acc = hmm.acc.clone().unwrap_or_default();
        let rlen = hmm.m as i64;
        for hit in &results.top_hits().hits {
            if hit.flags & P7_IS_REPORTED == 0 {
                continue;
            }
            // hit.name is the target contig name `"{i},contig,{len}"`.
            let mut parts = hit.name.split(',');
            let contig_len: Option<i64> = parts.nth(2).and_then(|s| s.parse::<i64>().ok());
            for dom in &hit.dcl {
                let i_evalue = dom.lnp.exp();
                if !(i_evalue <= evalue && i_evalue >= min_evalue) {
                    continue;
                }
                // env_from-1 .. env_to; reverse hits swap and set strand -1.
                let mut start = dom.ienv - 1;
                let mut end = dom.jenv;
                let strand: i32;
                if start > end {
                    let (s2, e2) = (end - 1, start + 1);
                    start = s2;
                    end = e2;
                    strand = -1;
                } else {
                    strand = 1;
                }
                if let Some(len) = contig_len {
                    if start >= len {
                        continue;
                    }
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
                        start,
                        end,
                        database: db.name.clone(),
                        identity,
                        rstart,
                        rend,
                        rlen,
                        program: "nhmmer".to_string(),
                        strand,
                        // Structural metrics are absent for sequence backends.
                        ..SearchResult::default()
                    },
                });
            }
        }
    }
    Ok(out)
}
