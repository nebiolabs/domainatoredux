# Drafts for necoli1822/infernox

These are four separate submissions. Nothing has been sent yet. Each patch is described in
`PATCHES.md`, and the code is in this directory (diff against the published 0.2.0).

---

## PR 1: HMM-only pipeline skips the MSV composition-bias filter (F1b)

**Title:** HMM-only pipeline: run the MSV bias filter (F1b) as C does

For a model with no base pairs, or any model under `--hmmonly`, `cmsearch` uses the
HMM-only pipeline. In that pass Infernal runs Filter 1B, the MSV composition-bias window
filter, with F1 as its threshold (Infernal 1.1.5 `cm_pipeline.c`, `pli_p7_filter`):

```c
int    cur_do_msvbias = (pli->cur_pass_idx == PLI_PASS_HMM_ONLY_ANY) ? pli->do_bias_hmmonly : pli->do_msvbias;  /* 2515 */
double cur_F1b        = (pli->cur_pass_idx == PLI_PASS_HMM_ONLY_ANY) ? pli->F1_hmmonly      : pli->F1b;         /* 2521 */
```

`do_bias_hmmonly` is TRUE unless `--hmmmax` or `--hmmnobias` is given. infernox's
`hmmonly_one_strand` passes `None` for `f3_filter_sequence`'s `msvbias` argument, with a
comment saying null2 in domain definition makes the filter unnecessary. It doesn't. Without
the filter nearly every SSV window goes on to Viterbi and Forward, and on low-complexity
sequence those windows produce hits C doesn't report.

**Reproduction** (Rfam 15.1, Staphylococcus phage phiSA012 NC_023573.1, 142 kb):

```
cmfetch Rfam.cm DLEU2_1 > dleu.cm
cmsearch          -Z 0.142094 dleu.cm NC_023573.fa   # 2 hits
infernox-cmsearch -Z 0.142094 dleu.cm NC_023573.fa   # 23 hits
cmsearch --hmmnobias -Z 0.142094 dleu.cm NC_023573.fa   # 23 hits, the same as infernox
```

HMM-only statistics block:

| Stage | C | infernox 0.2.0 | with this PR |
|---|---|---|---|
| SSV | 474 | 474 | 474 |
| MSV bias | 16 | 474 | 16 |
| Viterbi | 8 | 49 | 8 |
| Forward | 2 | 42 | 2 |
| hits | 2 | 23 | 2 |

With the PR, the whole statistics block is identical to C's.

**Change.** The F1b code already exists and is used by the CM pass under `--doF1b`:
`MsvBiasParams`, `std_msvbias_params`, and the F1b block of `f3_filter_sequence`.
- `cm_search.rs`:
  - Add `Thresh::hmm_do_bias`, taken from `HmmonlyFilterCfg::do_bias`.
  - Pass `self.std_msvbias_params(th.hmm_do_bias, th.hmm_f1)` in `hmmonly_one_strand`.
  - Make `hmmonly_pass_stats` report `n_past_msvbias`/`pos_past_msvbias` instead of the SSV
    counts.
- `cm_pipeline.rs`: when F1b drops a window, also clear `surv_f2`/`surv_f2b`. C only sets
  `survAA[stage][i]` once a window reaches that stage. Before this, the Viterbi count
  included windows F1b had dropped. That affects statistics only, and the CM pass under
  `--doF1b` had the same bug.

**Tested.**
- All 42 zero-basepair Rfam families that gave different hits on this phage now match C hit
  for hit. In two hits the last printed E-value digit differs at the same score.
- `--hmmnobias`, `--hmmmax`, and `--hmmonly` on base-paired models match C in hits and
  statistics.

---

## PR 2: `FaithfulConfig::whole_sequence`, search each sequence as one window (pyinfernal mode)

`FaithfulSearcher` reproduces C `cmsearch`, which reads targets with `esl_sqio_ReadWindow`
in `CM_MAX_RESIDUE_COUNT` (100 000) residue chunks with a maxW overlap. pyinfernal, the
Python binding most pipelines use, searches in-memory sequences differently. `_search_loop`
in `cm.pyx` runs `cm_pli_NewSeq` + `cm_Pipeline` once per whole sequence, then once more on
a reverse-complemented copy of the whole sequence. The filter stages score each window, so
on sequences longer than 100 kb the two can report different near-threshold hits.

This PR adds `whole_sequence: bool` to `FaithfulConfig`. It defaults to `false`, so
existing callers and the `cmsearch`/`cmscan` binaries are unchanged. When it is set,
`window_tasks` emits one task per (sequence, strand) with no overlap context, which is
pyinfernal's loop. Coordinates, overlap removal and residue accounting go through the same
code; with `ctx = 0` there is no overlap to subtract.

Motivation: domainatoredux, a Rust port of the domainator suite, has to match the Python
suite's pyinfernal-based results. The test was NC_023573.1 (Staphylococcus phage phiSA12,
142 kb) searched with Rfam 15.1 at E <= 10:
- The windowed search matched C `cmsearch` but differed from pyinfernal in 20 families,
  each with hits near the 100 kb boundary.
- With `whole_sequence` set, all 20 match pyinfernal.

---

## PR 3: SSV filter picks a different diagonal end than HMMER on ties

**Title:** SSV longtarget: break argmax ties in striped order, as HMMER does

When a row of the SSV DP reaches the F1 threshold, `p7_SSVFilter_longtarget` finds the
model position with the row's best score and traces the diagonal back from it. It scans
the row in its striped layout (hmmer 3.4 `msvfilter.c:373-381`) and keeps the first strict
maximum:

```c
for (q = 0; q < Q; q++) {
  u.v = dp[q];
  for (k = 0; k < 16; k++) { // unstripe
    if (u.b[k] >= sc_thresh && u.b[k] > rem_sc && (q+Q*k+1) <= om->M) {
      end = (q+Q*k+1);
      rem_sc = u.b[k];
    } } ... }
```

Lane `z` of vector `q` is model position `q + Q*z + 1`, so on a tie C keeps the position
with the smallest `(q, z)`. `ssv_diagonals` in `cm_pipeline.rs` rescans the row in natural
order and keeps the lowest position. Scores are saturating uint8, so ties are common. A
different end position traces a different diagonal, and ExtendAndMerge turns it into a
different window.

**Reproduction** (Rfam 15.1, NC_023573.1, 142 kb):

```
cmfetch Rfam.cm S16-Flavobacteria > s16.cm
cmsearch          --toponly --notrunc -Z 0.142094 s16.cm NC_023573.fa   # SSV: 1456 windows
infernox-cmsearch --toponly --notrunc -Z 0.142094 s16.cm NC_023573.fa   # SSV: 1469 windows
```

With default options, C reports 9 hits for this family and infernox 0.2.0 reports 12.

**Change.** In `ssv_diagonals`, find `end_k` with C's loop order, with
`Q = p7O_NQB(M) = max(2, (M-1)/16 + 1)`. The same commit rounds `p1`, `nullsc`, `invP`
and the MSV `mu`/`lambda` to `float` before `sc_thresh` is computed, since C holds them in
`float` (`p7_bg.c:191`, `p7_bg_NullOne`, `msvfilter.c:312`, `om->evparam`). That doesn't
change anything on this input, but hmmer-pure-rs found the same difference moving the
threshold's `ceil()` on others. It can go in a separate commit if you prefer.

**Tested.** Six base-paired Rfam families differed from C on this phage: IRES_Tobamo,
S16-Flavobacteria, mir-7616, plasmodium_snoR26, psm_mec_RNA and snoPyro_CD. With the PR
they match C in hits, scores and the whole statistics block. That holds with default
options and with `--toponly --notrunc`, `--nonull3` and `--F1 0.5`. Together with PR 1,
all 48 families that differed on this phage now match C.

---

## PR 4: truncated hit check reads another model's emit map (index panic)

**Title:** cm_dpsearch_trunc: pass the scanned CM's emit map to allow_truncation

`allow_truncation` (C `cm_hit_AllowTruncation`) needs the emit map of the model being
searched (C `cm->emap`). `cm_emap_lpos`/`cm_emap_rpos` take it from a `thread_local!`
cache, `EMAP_CACHE`, that is rebuilt only when `cm.m` changes. Two models with the same
number of states can have different numbers of nodes, and the map is indexed by node. So
when one worker thread searches model B after model A with `A.m == B.m`, B reads A's map:
an out-of-bounds panic if A has fewer nodes, otherwise A's consensus positions. Local
mode doesn't use those positions; glocal (`-g`) uses them to decide which truncated hits
to keep.

**Reproduction.** Rfam 15.1, mir-5897 (RF03761: 256 states, 54 nodes) followed by
SNORD19B (RF01183: 256 states, 83 nodes) in one `.cm` file, searched on one thread with
truncated hits on (`notrunc: false`) against the first 300 bp of Vibrio phage
ICP1_2006_D (HQ641348.1):

```
thread '<unnamed>' panicked at src/cm_dpsearch_trunc.rs:2438:35:
index out of bounds: the len is 54 but the index is 56
```

With all of Rfam 15.1 against the whole 124 kb genome, every multithreaded run panicked
the same way. C `cmsearch` reports no hits for either model on the 300 bp.

**Change.** Remove the cache. `tr_cyk_scan_hb`, `ftr_inside_scan_hb` and `generic_tr_scan`
each build `create_emit_map(cm)` once per call (linear in the node count, small next to
the DP) and pass it through `report_hits_greedily` to `allow_truncation`. No public
signature changes. Passing the map that `cm_search.rs` already builds for
`cp9_seq2bands_trunc` would avoid the rebuild, at the cost of a new parameter on the four
public scanners; happy to do that instead.

**Tested.** The two-model case above no longer panics and gives C's (empty) hit list, and
in the other order each model now reads its own map. All of Rfam 15.1 on the whole
genome completes.
