# Changelog

This project uses its own [SemVer](https://semver.org/) numbering, independent of the
Python `domainator` package. Each entry says which upstream release (and commit) it is at
parity with. How versions are assigned: `docs/development.md`, "Versioning and releases".

## [Unreleased]

Parity: Python domainator 1.0.0-rc.4 @ `5743bce`.

### Fixed

- **nhmmer reports hits cut short by either end of a target.** A nucleotide reference
  whose match runs off the start or end of a contig (a query spanning the junction of a
  tandem repeat, or a contig that starts inside a gene) found nothing there. The SSV
  window around such a hit is clipped at the contig's end, so it is shorter than the
  model, and hmmer-pure-rs dropped every window shorter than the model; C nhmmer and
  pyhmmer have no such gate. Fixed in hmmer-pure-rs, so `domainate`/`domain_search`
  now find these hits, with Python's scores and E-values. This affected contigs of any
  length.
- **Parity on targets longer than one nhmmer window (262,144 residues).** A hit across
  the boundary between two windows is found whole in one window and cut at the boundary
  in the other, and pyhmmer keeps the cut copy in its results, flagged as a duplicate.
  Python domainator annotated that copy as a second, truncated hit; the port never did.
  Fixed upstream (`5743bce`), so both now report what C nhmmer reports. Guarded by new parity rows
  (`extra:nhmmer_long_target`) on a 416,943-residue target.

## [1.0.0-rc.4] - 2026-12-17

Parity: Python domainator 1.0.0-rc.4 @ `3047061`.

### Fixed

- **A reference FASTA's alphabet is judged the way pyhmmer judges it.** `domainate` and
  `domain_search` decide whether a FASTA reference is nucleotide or protein with a port
  of Easel's alphabet guess on its first record, so every file Python accepts is read the
  way Python reads it. Two cases Easel gets wrong are handled: DNA with more than 2% IUPAC
  ambiguity codes is still nucleotide, and every later record is checked too, so a record
  of the other alphabet, or DNA with a stray amino-only letter, is an error naming the
  record instead of a search that silently finds nothing.
- **Standard input is read as bytes.** A header byte that is not UTF-8 no longer fails
  the whole read, and gzip-compressed input on `-` is decompressed, as it is for a file.
- **`domainate` no longer crashes on some `.cm` searches.** The vendored infernox's
  truncated-hit check read a per-thread copy of the model's emit map that was keyed on
  the state count alone, so a model could pick up the map of an earlier model with the
  same number of states but fewer nodes and panic (`index out of bounds`), failing the
  whole run with `infernal search with <db> failed`. All of Rfam 15.1 against Vibrio
  phage ICP1_2006_D failed this way on every run. Each scan now builds the model's own
  map (`vendor/infernox/PATCHES.md`, patch 4). Hits are unchanged where it didn't crash:
  the wrong map's values only matter in glocal mode, which `domainate` doesn't use.
- **`summary_report` no longer needs memory quadratic in distinct domain names.** It
  built a dense domain × domain co-occurrence matrix on every run, even when neither
  `--co_occurrence_count_out` nor `--co_occurrence_fraction_out` asked for it: 5 GB at
  25k names, which multi-database annotation of a metagenome reaches. The counts are
  now kept sparse, domain names are stored once, and the matrix outputs are written a
  row at a time. On a 635 MB annotated GenBank file with 22.7k distinct names, peak
  memory fell from 7.7 GB to 0.65 GB (64 s to 10 s), and with both matrix outputs from
  17.8 GB to 0.63 GB (221 s to 23 s). Every output is byte-identical to before.
- **`--mode bool|norm_score|row_norm_score|efi_score` keeps a sparse matrix sparse.**
  `transform_matrix`, `seq_dist`, `kmer_dist` and `structure_dist` turned the matrix
  into a dense n × n array to apply these modes, even after `--mst`/`--knn` had pruned
  it: 80 GB at 10⁵ labels, for a file that is then written sparse again. Like
  upstream, they now change only the stored values; only the distance modes
  (`score_dist`, `efi_score_dist`) produce a dense matrix. Two small differences from
  before, both now as upstream has them: a row or column with no positive score stays
  empty under `norm_score`/`row_norm_score` instead of being filled with `nan`, and
  `efi_score` adds the two length terms before subtracting them, so a symmetric
  matrix gives an exactly symmetric result.
- **Fewer quadratic loops on large inputs.**
  - `compare_contigs` compares each contig only with the contigs that share a domain
    (or domain pair) with it, instead of with every contig. Without `--genbank_out`,
    it keeps only each record's domain annotations as it reads them, dropping the
    sequence and every other feature.
  - `select_by_cds` and `domain_search` build a contig's feature list once, instead
    of copying every feature (translations included) once per selected CDS.
  - `color_genbank` looks colors up by hash instead of scanning the table once per
    feature.
  - `deduplicate_genbank --algorithm diamond` checks cluster membership by hash
    instead of scanning the cluster.
  - `plot_contigs --color_by` collects the distinct values by hash.
  - `plot_contigs` reads records one at a time and keeps only what the page draws.
- **Less copying of large matrices and records.**
  - A sparse matrix is written as `--dense_text` one row at a time, and the
    `--max_output_gb` check sizes it without making a dense copy.
  - `build_ssn --subset` keeps a sparse matrix sparse.
  - `build_ssn` no longer makes a dense copy of a sparse matrix whose stored rows are
    out of column order.
  - `build_tree` holds one dense copy of the matrix instead of up to four.
  - `build_projection` counts a matrix's nonzero cells without densifying it.
  - `enum_report --by contig`, and `--by cds` on proteins, no longer copy each
    record.
  - `trim_contigs` passes an untouched record through without copying it.
  - `trim_contigs` and `clean_sequences --strip` no longer copy the whole record to
    slice it.
- **Matrices with more than 65,535 labels can be read back.** Every tool that writes an
  `.hdf5` matrix (`transform_matrix`, `seq_dist`, `kmer_dist`, `structure_dist`,
  `compare_contigs`, ...) wrote a file whose row and column labels neither
  domainatoredux nor h5py could read once there were more than 65,535 of them. The fix
  came with moving from a patched copy of `hdf5-pure` 0.20 to the published 0.48, which
  needs no local patches.
- **`format_db --compress` uses `--cpu`.** It compressed on one core and wrote shards
  one after another. Now shards are written in parallel, and each file's BGZF blocks are
  compressed across the threads, as upstream's native compressor does. The output bytes
  are unchanged and do not depend on the thread count. Compression reads the input range
  directly instead of first copying it to a temporary file, and `--log_out` now lists
  outputs skipped as already present (`skipped`), as upstream does.

### Changed

- **hmmer-pure-rs 0.10.** HMMER searches run on hmmer-pure-rs 0.10.0 from the official
  repository (a pinned commit, as 0.10 is not on crates.io yet), replacing a commit of
  0.8 on our fork. It includes the ARM (Apple Silicon) kernels that fork existed for.
  `domainate`'s nucleotide (nhmmer) searches now go through the crate's own nhmmer
  search, windowed as pyhmmer windows it, instead of a copy of its driver kept in this
  port. A malformed model or target is now reported as an error instead of a crash. The
  parity sweep's search outputs are unchanged.
- **Sequence tools stream their records.** Inputs are read one record at a time and each
  record is written as soon as it is made, as upstream's generators do, so a tool's
  memory no longer grows with its input. Only a tool that needs every record at once (a
  global sort, padding, one HTML page) holds them all. `--max_records` stops reading as
  soon as it has enough, and a run that fails partway still leaves no output file.
  `deduplicate_genbank` clusters in one pass over its input and writes in a second.
- **`domainate --batch_size` is honored.** It was accepted and ignored, and every target
  was searched at once. Targets are now searched in batches of that many sequences, as
  upstream does, so a run with protein references computes each `.cm` (and nucleotide
  `.hmm`) search's `Z` from its batch's residue count, as upstream does, rather than the
  whole input's.
- **`matrix_report` and `build_ssn` are much faster, and `build_ssn` no longer needs
  memory proportional to n².** The network's edges are read straight from the sparse
  matrix and sorted once, on all cores, instead of being collected through a hash map
  twice; loading an upper-triangle `.hdf5` file mirrors it in parallel; and `build_ssn`
  no longer makes dense n × n copies of the matrix, nor builds the edge list when no
  XGMML is written. On a 10,086-node network with 33.5M edges, `matrix_report` went from
  45 s to 2.6 s and `build_ssn --html_out` from 9 s to 2.2 s; an 80,000-node network,
  whose dense copies would have needed about 100 GB, now takes 4 s and 2 GB. The outputs
  are byte-identical. `split_by_cluster` shares the clustering that no longer densifies.
- **`--mst`/`--knn` sparsification is much faster and lighter.** `transform_matrix`,
  `seq_dist`, `kmer_dist`, `compare_contigs`, `structure_dist` and `build_ssn --knn`
  computed each pair's score through hash maps over every matrix entry (one of them
  never read) and fully sorted every node's neighbors to keep its best `k`. The scores
  are now computed once, in parallel, and each node's best `k` found by a partial sort.
  On the same network, `transform_matrix --mst --knn 3` went from 65 s and 9.2 GB to
  2.8 s and 2.6 GB. `matrix_report --knn_projection` ranks only each node's best 25
  neighbors too (its stage went from 3.2 s to 0.7 s). The outputs are byte-identical.
- **`.gz`/`.bgz` outputs are compressed on several cores.** Every tool's compressed
  output, and the GUI's install of a reference FASTA, now compresses its BGZF blocks in
  parallel instead of on the thread writing the records, using the tool's `--cpu`
  threads. The bytes are unchanged and do not depend on the thread count. Compression was
  most of the run for pass-through tools: `genbank_to_fasta` writing 100 MB of genomes to
  `.fna.bgz` took 2.7 s and now takes 0.7 s.

### Added

- **`--cpu` on the single-threaded sequence tools** (`select_by_contig`, `select_by_cds`,
  `select_by_coord`, `extract_domains`, `extract_peptides`, `extract_unannotated`,
  `genbank_to_fasta`, `filter_domains`, `trim_contigs`, `sort_contigs`, `color_genbank`,
  `clean_sequences`), setting the threads that compress a `.gz`/`.bgz` output. Upstream's
  versions of these tools have no `--cpu`.

## [1.0.0-rc.3] - 2026-11-04

Parity: Python domainator 1.0.0-rc.3 @ `3f2dc42`.

### Fixed

- **Outputs can be `/dev/null`, `/dev/stderr` or a pipe** (`-o >(gzip > out.gb.gz)`). They
  are written directly; only regular files go through a temporary name and a rename. A
  failed run never removes such an output.
- **`format_db` replaces shards atomically.** Each shard and its `.didx` are written under
  a hidden temporary name and renamed into place, index first, as upstream does. A rebuild
  with `--force` no longer truncates a shard that a running `domain_search` has open, and
  a half-written shard is never picked up by a search.
- **`db_download` succeeds when the filters select no NCBI assemblies**, for example an
  incremental update whose selection is all in `--exclude_accessions_file`. It leaves empty
  outputs and logs "0 assemblies to download" instead of failing after retrying
  `datasets` (fixed upstream too). With `--download_backend datasets` this works without
  `datasets` installed, as upstream's does: the program is looked up only when there is
  something to download.
- **HMM files with a non-numeric MAP value load, as in HMMER.** The value is read as
  HMMER's `atoi` reads it, with a warning naming the file, line and model. Other HMM parse
  errors now give the file, line and model name, and are no longer printed in debug form.
- **Locations with a `<` on the end or a `>` on the start** (`<744..<911`, written by
  upstream 1.0 release candidates for domains on a partial CDS) are read, with the marker
  dropped. They used to become an empty location. Upstream now writes such domains with
  exact ends, as this port always has.
- **`.cm` searches of contigs over 100 kb match upstream.** Each sequence is searched as
  one window, as pyinfernal does, rather than in `cmsearch`'s 100 kb windows, which kept or
  dropped different near-threshold hits. This uses a vendored infernox with one option
  added (`vendor/infernox/`).
- **`.cm` models with no base pairs no longer report extra weak hits.** Infernal searches
  them with its HMM-only pipeline, and that pipeline's composition-bias filter was being
  skipped. On low-complexity sequence this gave many hits that Infernal and upstream don't
  report, for example 23 instead of 2 for Rfam's DLEU2_1 on a 142 kb phage. The fix is in
  the vendored infernox.
- **`.cm` searches now find the same candidate regions as Infernal.** Infernal's first
  filter places each candidate window from the model position that scores best, and
  when several positions tied, the port picked a different one. The windows then
  differed and some weak hits came and went, for example 3 extra hits for Rfam's
  S16-Flavobacteria on a 142 kb phage. On that phage all 48 Rfam families that used to
  disagree now give upstream's hits. The fix is in the vendored infernox.

## [1.0.0-rc.2] - 2026-11-03

Parity: Python domainator 1.0.0-rc.2 @ `0aa79fe`.

### Fixed

- **`genbank_to_fasta` reads its input as GenBank whatever the file is called**, as upstream
  does, so an input staged under a fixed name such as `input_seqs` converts instead of
  failing with "could not detect file type". A `.fasta`/`.fa`/... input is still copied as
  FASTA.
- **`deduplicate_genbank --algorithm cd-hit` finds C cd-hit.** When no `cdhit` (the Rust
  port) is found, `cd-hit` and `cd-hit-est` on `PATH` are used, as upstream uses them, so a
  bioconda environment set up for the Python `domainator` works unchanged. `doctor` shows
  which one was found.

### Changed

- **The `-cuda` builds start on any machine** (#20). They load the CUDA libraries when the
  GPU is first used instead of linking them, so without the driver, cuBLAS or cuRAND they
  run on the CPU and print a warning that names what is missing, instead of failing to
  start. NVRTC is no longer needed. `doctor` lists each CUDA library and whether it was
  found. This uses a vendored candle-core with one line changed (`vendor/candle-core/`).
- **The Linux command-line download runs on glibc 2.28 and newer** (RHEL 8, Ubuntu 20.04
  and later). It is now built in manylinux_2_28. The previous build needed glibc 2.34, and
  on EL9 the loader warned about weak symbols from glibc 2.39.
- **`domainate --foldseek` with several databases runs ProstT5 once**, not once per
  database: the queries' 3Di sequences depend only on the queries, so only `foldseek search`
  repeats per database. Output is unchanged.
- `compare_contigs`' help and its sort-memory error name `--genbank_out` instead of 0.x's
  `-o`, and a non-hdf5 `-o/--hdf_out` now fails with an error that names the path. For
  `compare_contigs`, the error adds that 0.x's `-o` (the sorted GenBank) is `--genbank_out`
  now. This follows upstream `c807588`.

## [1.0.0-rc.1] - 2026-11-02

Parity: Python domainator 1.0.0-rc.2 @ `67bad08`.

- First release under this versioning scheme. The earlier `v0.11.0` tag predates it.
- **The Domainator Viewer** replaces the SSN viewer: one offline page, generated from
  upstream's, for networks, trees and projections, with the same metadata table, editing,
  colors, presets, charts and saved sessions in all three. Its data is a `.dvb` bundle.
  - **`build_ssn --html_out` and `--dvb_out`** write the network for it (with
    `--merge_impact_metric`, `--label_by`, `--categorical` and `--name`), and
    `--xgmml_out` is no longer required. **`build_ssn_viewer` is gone**, as it is upstream.
  - **`build_tree`**, a new tool: a UPGMA tree from a distance or similarity matrix, or a
    Newick tree built elsewhere (`--newick`), written as Newick, as Cytoscape XGMML laid
    out as a rectangular tree, and for the viewer, with an aligned FASTA beside the tree
    (`--msa`).
  - **`build_projection`**, a new tool: a 2D or 3D PCA projection of a matrix's rows, as
    coordinates, XGMML and for the viewer. Upstream's `tsne` and `umap` are not supported
    yet; `--algorithm coords` reads a projection made elsewhere.
  - **`viewer`**, a new tool: the viewer page, opening a bundle or empty.
  - `.dsnv` network bundles are still read, by the viewer, `ssn_navigator` and the
    desktop app, but no longer written.
- **The desktop app** opens `.dvb` and `.dsnv` bundles in one Viewer tab, which can save the
  page as a standalone HTML file, and has a new **Alignment** tab for aligned FASTA
  (`.afa`, or any FASTA file that is an alignment): a residue grid with conservation and
  consensus tracks, row filtering, and export of the selected rows with or without gaps.
  The Tools menu gains Build tree (taking an alignment from the workspace) and Build
  projection, and Build SSN writes a viewer bundle.
- **`enum_report` and `hmmer_report --html_out`** (and `--html_max_height`): upstream's
  new interactive table page, which works offline. It is generated from upstream's own
  page (`scripts/regen_report_shells.py`), so the two write the same file.
- **`summary_report --html_out`**: upstream's new offline page, with a contig length
  histogram that zooms, pans and rebins, sortable domain and co-occurrence tables, and a
  zoomable taxonomy chart. Following NCBI's current ranks, the chart keeps the
  `cellular root` ("cellular organisms") and `acellular root` ("Viruses") nodes beside
  domains, realms and kingdoms; `superkingdom` is gone from NCBI's taxdumps, so ask
  `enum_report` for `taxname:domain` instead.
- **`summary_report -o`** writes upstream's text report, histogram and tables included, so
  it is now the same file `domainator` writes.
- **`matrix_report --html_out` and `--knn_projection`**: upstream's new offline page, with
  clusters and edges by threshold, the split-event chart above a threshold slider, the
  clusters at the chosen threshold, and (with `--knn_projection`) the edges
  `build_ssn --mst --knn k` would keep at that threshold for each `k`. The text report's
  score histogram is now upstream's, so `-o` writes the same file as `domainator`.
- **Infernal covariance models (`.cm`) as references** in `domainate`, `domain_search` and
  `rotate_contigs`: whole contigs are searched on both strands as `cmsearch` does,
  truncated hits at contig ends included, with hits equal to upstream's (coordinates,
  scores and E-values). The search is built in (the infernox crate, a Rust port of
  Infernal 1.1.5), so it needs no Infernal install and runs on Windows.
- **`infernal_build`**, a new tool: builds a CM from an alignment with an external `cmbuild`
  (Infernal's, or infernox's `infernox-cmbuild`) and sets its NAME, ACC and DESC.
- **`plot_contigs`**, a new tool: upstream's contig plot, an offline page that draws each
  contig with its features stacked above it, colored by `--metadata` with `--color_by`.
- **`domain_search` on nucleotide references writes what `domainator` writes**: where a
  contig's search hit and one of its annotations share a start, the hit comes first.
- **`--cds_range` counts protein-coding CDSs only** (`domain_search`, `select_by_cds`):
  hits on a nucleotide reference are never neighbors, though one can be the focus. A
  region used to stop at the next nucleotide hit instead of reaching the next gene.
- **`domainate --foldseek`**: foldseek databases as references, searched by the proteins'
  3Di sequences, which foldseek predicts with its built-in ProstT5 (`--prostt5_weights`,
  `--prostt5_device`, `--foldseek_device`, `--foldseek_path`); needs the foldseek binary
  and `foldseek databases ProstT5`, not PyTorch. Upstream's ESM-2 3B 3Di predictor
  (`--esm2_3di_weights`) is refused. In the desktop app, foldseek databases are added in
  the Databases panel (from any of their files), and the ProstT5 model is a download in
  Reference databases.
- **`find_features`**, a new tool: PROSITE motif matches (`--motif`) on every protein and
  CDS translation as domain annotations, and TMbed's transmembrane regions and signal
  peptides (`--tmbed`, reimplemented on candle: no PyTorch, and Windows too), with
  `--gene_call` and `--partial`. In the desktop app as "Find features (motifs, TMbed)".
  The CLI and app can be built with `--features cuda` (or `metal`) to run TMbed on a GPU.
  The app downloads TMbed's ProtT5 model in Reference databases.
- **The desktop app's External tools** add foldseek (Linux, macOS) and reseek (Linux and
  Windows, on a CPU with AVX-512, which its release binary needs).
- **Building needs Rust 1.94** (was 1.89), for candle 0.11, which runs TMbed.
- **An unclosed `[`, `{` or `(` in a PROSITE motif** makes `enum_report`'s
  `motif_count:` column count nothing, as upstream does, instead of the matches of the
  motif with that character dropped.
- **`split_by_cluster`**, a new tool: one file per cluster of a similarity matrix, from
  GenBank, FASTA, `.hmm` or `.cm` input, with small clusters skipped or pooled and
  optionally each contig centered on its search hit. In the desktop app as "Split by
  cluster".
- **`kmer_dist`**, a new tool: a similarity matrix from exact shared k-mers, with no
  alignment and no external binary. Protein records, CDS translations (calling genes with
  `--gene_call`) or strand-invariant nucleotide k-mers (`--nucleotide_kmers`), scored as
  max containment, min containment or Jaccard, with `--max_hits_per_query`, `--mst` and
  `--knn` as on `seq_dist`. In the desktop app as "K-mer distance".
- **The structure tools**, four new tools on PDB/mmCIF structures through an external
  foldseek or reseek: **`structure_to_genbank`** (a protein record per chain, optionally
  with its 3Di string), **`structure_domainate`** (annotate every chain with the reference
  structures that hit it), **`structure_search`** (select the chains a reference hits)
  and **`structure_dist`** (a similarity or distance matrix, with structural modes such as
  `tmscore` and `lddt_dist` beside `seq_dist`'s). Inputs can be files, directories,
  globs or a prebuilt database (`--db_out` keeps one). In the desktop app under the
  same names, with `.pdb`/`.cif` files recognized in the workspace. A structure file given
  to a sequence tool now says which structure tool to use.
- **`db_download`**, upstream's last unported tool: UniProt (SwissProt, TrEMBL or both) as
  FASTA, or as GenBank with UniProt's annotations as features, and NCBI genome assemblies
  as GenBank, over HTTPS or through the NCBI Datasets CLI (`datasets`, now in `doctor`'s
  list), with upstream's taxonomy, date, accession, `--partial` and `--gene_call` options.
  Genomes are appended in assembly-summary order whatever order their downloads finish
  in. `--uniprot_dir` reads a local UniProt mirror, and an `--ncbi_summary` may name local
  genome directories. In the desktop app as "Download a database".
- **GenBank output matches Biopython in three more places**: `PUBMED` reference lines
  get their three-space indent, an `ORGANISM` of 68 characters is no longer truncated
  (only longer ones are, to 64 and `...`), and `KEYWORDS` and the taxonomy lines no longer
  gain a second `.` when the text already ends with one. A location on another sequence
  (`P68250-2:1`, `AL391218.9:105..208`) is read and written with its reference; it used
  to be read as an empty location.
- **A join whose parts lie on different strands keeps them.** A trans-spliced tRNA's
  `join(308963..309002,complement(380329..380364))` was written back as
  `join(308963..309002,380329..380364)`, putting both parts on the forward strand, by any
  tool that rewrote the record. Found in a real genome (Nanoarchaeum equitans) by
  `db_download --gene_call`.
- **`domain_search --kb_up`/`--kb_down` on a circular contig smaller than the window**
  keeps the window where its padding puts it, as upstream does: `--kb_down 100` around a
  plasmid gene starts the region at that gene. It used to be centered opposite the gene.
- **`domain_search --translate --decoys`** leaves out the CDSs whose best hit is a decoy,
  as region extraction already did; it used to write them.
- **The NCBI taxonomy is downloaded when it is missing**, as `domainator` does, and
  **`--taxonomy_update`** (`domain_search`, `enum_report`, `summary_report`,
  `select_by_cds`, `select_by_contig` and the three extract tools) checks a local
  `taxdump.tar.gz` against NCBI's MD5 and replaces an outdated one. Downloads are checked
  against that MD5 before they replace anything, and runs sharing a database wait for
  each other's download. When `--ncbi_taxonomy_path` holds both, the tarball is now read
  before extracted `.dmp` files, as upstream reads them, so an update is not shadowed by
  older tables.
- **`--progress`** draws a progress bar on `seq_dist` (queries scored, for diamond,
  hmmsearch, phmmer and hmmer_compare alike) and `compare_contigs` (contigs scored), as
  upstream's tqdm bars do, but only when stderr is a terminal and not under `-q`.
  `matrix_report --progress` prints a line as each stage starts, and
  `--profile_stages` each stage's time; both used to be accepted and ignored.
- **Compressed GenBank and FASTA inputs are read** by every tool, gzip or BGZF alike, as
  `domainator` reads them. Most tools used to read such a file as plain text, find no
  records in it, and finish with empty output and no error.
- **`seq_dist` explains a failed diamond run** as `domainator` does: running out of
  scratch disk or memory, a rejected `--diamond_args` option or an unreadable input each
  get a cause and suggested fixes, with diamond's own stderr (repeated lines collapsed)
  and the command to reproduce it. The large-search advisory now shows the scratch
  directory's free space.
- **`hmmer_build --window_beta`** derives a nucleotide profile's MAXL from a tail mass
  as hmmbuild does (`0` gives 4×M), where it used to be refused.
- **`hmmer_build` reads every alignment format hmmbuild does**: Clustal (and MUSCLE-style
  headers), interleaved and sequential PHYLIP, SELEX, A2M and PSI-BLAST, besides Stockholm
  and aligned FASTA, guessed as Easel guesses them (the first line, then the file's suffix
  where the content is ambiguous: `.a2m`, `.phys`, `.pb`). PHYLIP names may hold spaces or
  run into the sequence, and a wider name field is worked out from the data; a space in a
  SELEX sequence is a gap. A compressed alignment is read decompressed. Each format is read
  exactly as `domainator` reads it, so an alignment builds the same profile whatever its
  format.
- **GenBank COMMENT lines are read as Biopython reads them**: without trailing spaces,
  blank lines skipped, and the structured comment split out even when its lines are
  padded, as NCBI pads them. Such a record used to be written back with its structured
  comment inside the free text.
- **One selection contract across the selecting tools**, as upstream 1.0 has it:
  - **Taxonomy filters** (`--include_taxids`, `--exclude_taxids`, `--taxonomy_expr`) are
    on `domain_search`, `select_by_cds`, `select_by_contig`, `extract_domains`,
    `extract_peptides` and `extract_unannotated`, and each judges its own candidate (a
    CDS, an annotation, a record, a hit), never the neighborhood around it. The new
    **`--taxonomy_unknown exclude|include|evaluate|error`** decides what happens to a
    candidate with no taxid the taxonomy knows; it used to slip through filters that
    allowed "unidentified". A criterion taxid the taxonomy lacks is now an error.
    `domain_search` filters each protein, CDS and nucleotide hit, where it used to keep
    or drop whole records.
  - **`domainate` annotates and keeps every record**: its taxonomy filters,
    `--hits_only` and `--no_annotations` are gone; `domain_search` selects.
  - **`--dedup none|id|sequence|sequence_rc`** on `domain_search` (default `none`) and
    `select_by_cds` (default `id`) replaces `--deduplicate`, `--no_deduplicate`,
    `--deduplicate_by_sequence` and `--both_strands`. With `--max_hits`, copies no longer
    use up the top N, and the best-scoring copy is kept.
  - **`--has_search_hit`** selects the `domain_search` hits on `select_by_cds`,
    `select_by_contig`, `extract_peptides`, `extract_domains` and `rotate_contigs`;
    `--annotation_type domainator|domain_search|all` now only says which annotations the
    domain criteria read.
  - **`--invert`** on `select_by_cds` and `extract_peptides` negates the selectors only,
    so a `--strand` restriction still holds; with no selectors it is ignored, with a
    warning.
  - Also new: `extract_peptides --domain_expr`, `select_by_cds --name_field`, and
    `deduplicate_genbank --id` (the same as `--identity`). Renamed: `--keep_name` is
    `--keep_parent_id` on the extract tools, and `extract_unannotated`'s `--min_score`
    and `--min_length` are `--min_annotation_score` and `--min_region_length`.
  - A nucleotide sequence's other strand is its reverse complement only, so
    `deduplicate_genbank --both_strands` no longer merges a sequence with its plain
    complement.
- **`extract_peptides` keeps the contig's DBLINK** on each peptide, as upstream does.
- **`summary_report`'s co-occurrence rows** are in alphabetical order of focus domain.
- **The Domainator Viewer** (upstream's): trees can be rerooted at their midpoint or on a
  selection and their children swapped, nodes and labels take several ordered styles,
  with shapes by category, and views export as an image of the whole view. Bundles are
  `.dvb` version 2; version 1 still opens.
- **A taxid missing from the taxonomy database is warned about**, once per taxid,
  suggesting `--taxonomy_update`; it is still reported as unknown (blank taxonomy).
- **Upstream's 1.0 interface.** Python domainator 1.0 adopted a single `domainator <tool>`
  command, as this port had. The two would clash, so **the executable is now
  `domainatoredux`**, and its tools take **upstream's names and options**:
  `domainatoredux select_by_cds …` accepts exactly what `domainator select_by_cds …`
  does. Options were renamed as in upstream's
  [`MIGRATION.md`](https://github.com/nebiolabs/domainator/blob/version_one/MIGRATION.md),
  every output is an explicit `--<content>_out` option (`-` is stdout), and an output named
  `.gz` is compressed. There are no aliases for the old names.
- **`--config` files are interchangeable with upstream's**: one flat YAML or JSON object
  keyed by option name, report columns as `name:arg` tokens (`taxname:genus`). Options on
  the command line override the file, and every check applies to both. `--print_config`
  writes the resolved configuration in the same format.
- **`domainatoredux describe`** writes upstream's machine-readable manifest of every tool
  and option; it replaces `schema`. A test compares it with upstream's own `describe`, so
  any difference is either deliberate and listed, or a failing test. Also new:
  **`completion`** (shell completion scripts) and **`doctor`** (which external programs
  are installed and which tools need them, plus whether this build can use a GPU: the
  NVIDIA GPUs `nvidia-smi` lists, the CUDA version their driver supports, and whether
  this is a CPU, CUDA or Metal build and can open a device).
- **Errors and messages** go to stderr: errors as one line,
  `domainatoredux <tool>: error: …`, progress at upstream's levels (`-q` for errors only,
  `-v` for detail).
- **New tool, `rotate_contigs`**: rotates circular contigs to start at a chosen domain or
  search hit, reverse-complementing them to put it on the forward strand.
- **New options**: `compare_contigs --genbank_out` writes the contigs sorted by similarity
  (`--linkage`, `--leaf_ordering`, `--name_by_order`); `--symmetrize` on `seq_dist` and
  `transform_matrix`; `--threshold`, and `--mst` with `--knn K` (their union) replacing
  `--mst_knn`; `domain_search --anchor`, and circular `--whole_contig` output; `select_by_contig` length, CDS-count, score and record-count
  filters; `deduplicate_genbank --identity`, `--cluster_tsv_out` and per-program
  `--<program>_path`/`--<program>_args`; `build_ssn --palette_offset`, to color a second
  column without reusing the colors a first one took.
- **SSN viewer** (upstream's, shared by `build_ssn_viewer` and the GUI): a **Zoom** box in
  View Settings that shows and sets the zoom, so two viewers can draw at the same scale; a
  **Start offset** beside the color picker's palette menu, the viewer's `--palette_offset`;
  loading a second bundle no longer briefly draws the first one's layout against it, and a
  saved extraction opens fitted to its own layout instead of the parent's pan and zoom.
- **HDF5 matrices are written in upstream's format 2.0**: always sparse, with a
  symmetric matrix stored as its upper triangle. Format 1.0 files still load.
- **Behavior now matching upstream 1.0**: extracted regions are named `id_first:last`
  (and `id` / `id_rc` for whole contigs); `-e` keeps hits whose E-value equals the
  cutoff; `--max_overlap` rejects only overlaps above the fraction; boolean domain
  expressions bind `~` before `&` before `|`, and a malformed one fails at startup;
  `--cpu 0` uses one thread per physical core; MGnify `FL=0` headers mark fragments.
- **Renamed with the executable:** the app is **Domainatoredux**, its executable and
  release downloads are `domainatoredux-gui`, its workspace
  folder is `.domainatoredux/`, and the environment variables are `DOMAINATOREDUX_*`
  (`DOMAINATOREDUX_DIAMOND`, `_CDHIT`, `_USEARCH`, `_ORPHOS`). The app's identifier
  changed too, so its preferences and recent-workspace list start fresh.
- The app's tool dialogs are built from the same manifest as `describe`, and its Tools
  menu is grouped by upstream's categories.
- **Gene calling.** A new **`gene_call`** tool adds Prodigal-style CDS features to
  nucleotide contigs, in meta mode (the default) or single mode, with a choice of genetic
  code, `--closed` and `--mask`. **`domainate`** and **`domain_search`** now accept
  upstream's `--gene_call all|unannotated`, and its output is byte-identical to the Python
  tool's. Gene calling runs the external GPL program
  [Orphos](https://github.com/FullHuman/orphos), version 0.4.0 or newer. The app's
  **External tools** panel can download it, or you can set `$DOMAINATOREDUX_ORPHOS`. It is
  also in the app's Tools menu as **Gene call**, and as a **Gene calling** option on
  Domainate and Domain search.
- **Export.** The app can copy files out of a workspace: **File → Export…**, or the
  right-click menus of the file table, the folder tree and the Databases panel. Files can be
  exported as they are, gzipped one by one or bundled into a zip. GenBank, FASTA and HMM
  files can also be split so that every record or profile becomes its own file. Existing
  files at the destination are only replaced after you confirm.
- The app runs each Tools-menu job in its own background process, running the same code as
  the `domainator` CLI. **Cancel now stops a running job** (and any diamond, cd-hit or
  usearch it started) and deletes the partial output files the job created or changed. A
  crashing tool no longer takes the app down with it. Jobs wait in a queue, two at a
  time by default (**Preferences → Jobs at once**). Each job's config and full output are
  kept in `.domainatoredux/jobs/<job>/`. Database index builds also run in the background and
  can be canceled. Setting `DOMAINATOREDUX_INPROCESS_JOBS=1` runs jobs inside the app as
  before; that escape hatch will be removed in the next release.
- Because app jobs now go through the CLI, some tools respect options they used to ignore.
  **matrix_report** honors `merge_impact_metric`, `max_merge_events` and `json_out`, and
  **hmmer_report** writes its `json_out` output (it used to write JSON into the TSV path).
  Every tool now uses exactly the CLI's defaults and checks.
- The `domainator-cli` crate is now a library (`domainator_cli::run`) with a thin binary;
  the CLI itself is unchanged.
- `domainatoredux --version`, the GUI About box, the diagnostics blob and job provenance now
  report the upstream version and commit the build is at parity with.
- `.dsnv` bundles record the upstream version in `domainator_version`, matching what the
  Python tool and the viewer write, so the bundle is now identical to Python's field for
  field.
- **Partial features and fragments** (upstream 0.12.0). Every tool that slices a record
  (`select_by_cds` and `domain_search` neighborhoods, `select_by_coord`, `extract_domains`,
  `extract_peptides`, `extract_unannotated`, `trim_contigs`, `clean_sequences --strip`,
  `enum_report --by cds|domain`) now keeps a feature the slice cuts. The feature is
  truncated, and its cut end is marked `<` or `>`. Markers already present on ends that
  were not cut are kept. A cut CDS gets an updated `/codon_start` and a `/translation`
  trimmed to the codons the slice keeps. A cut `Domainator`/`Domain_Search` hit is dropped.
  Before this, cut features were dropped, or truncated and left unmarked.
- `/codon_start` is honored. Domain hits are placed relative to the reading frame, and a
  missing translation is made in that frame. `extract_peptides` maps coordinates in that
  frame. A partial CDS whose `/translation` includes residues encoded off the edge of the
  contig is trimmed to the on-contig residues before it is searched.
- New `--partial include|exclude|only` on `domainate`, `domain_search`, `select_by_cds`,
  `select_by_contig`, `extract_peptides`, `extract_domains`, `enum_report` and
  `summary_report`. It selects by fragment status: a CDS with a `<`/`>` end, or a protein
  record marked as a fragment (a ` (Fragment)` header, a `Flags: Fragment` definition,
  `NON_TER` features, or a spanning partial CDS/Protein feature). `enum_report` gains
  `--fragment` and `--partial_count` columns. `summary_report` reports
  `partial_cdss` and `fragment_proteins`, and the app's Summary tab shows the same two
  counts as **partial CDS** and **fragments** tiles.
- Gene-caller partial codes (`/partial="10"` from prodigal or GeneMark) are converted to `<`/`>`
  markers when a GenBank file is read, and the qualifier is removed. An end within 2 bases
  of the contig edge is extended to the edge, with `/codon_start` updated. A bare
  `/partial` (no value) is kept, and makes its CDS a fragment with unknown missing ends
  (`?`).
- Fixed, found while syncing: header text in GenBank files is wrapped the way Biopython wraps
  it, so lines can now be the full 80 columns. A reverse-strand CDS ending at the last base
  of a contig no longer sorts ahead of every other CDS in `select_by_cds`. Sliced records
  from `trim_contigs` and `clean_sequences --strip` drop header annotations (and so get
  today's date), as every other slice does. `extract_domains` no longer lets a `--domains`
  match skip the `--evalue`/`--score` checks.
