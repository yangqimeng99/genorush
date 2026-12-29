# Changelog

All notable changes to this project are documented here. Format loosely
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

## [0.6.0] - 2026-12-29

This release includes all work since 0.4.0. The 0.5.0 repair milestone
was folded into 0.6.0.

### Fixed

- Preserve every copy of a repeated read ID in both pairing strategies.
  Match occurrences in order and reconcile both input counts with paired
  and orphan records. Report compressed spill bytes.
- Guard against input/output aliases before opening writers. Reject zero
  batches and partition counts. Write valid gzip members for empty results.
- Respect reversed slash markers during layout detection. Detect gzip even
  when the two magic bytes arrive in separate pipe reads.
- Check feature names alongside GFF declarations, stop at embedded FASTA
  and treat local intervals as ranges. Reject duplicate or invalid size
  entries and empty dictionaries. Scan VCF records if declarations are
  missing. Use indexed name lookup while preserving order.

### Added

- **`fastx validate`** checks single, paired and interleaved FASTQ, with
  strict BGZF validation available on files and pipes. Reports read and pair
  counts, total bases, length range, GC and N counts.
- **`gff rename --sync-regions`** updates sequence-region directives and
  embedded FASTA names along with feature sequence IDs.
- **`check ref`** compares complete VCF or BCF REF sequences against FASTA,
  with capped examples and separate error counts. Both new commands support
  text, TSV and JSON summaries and fail on empty input.
- A reproducible Linux benchmark covers both new commands, contig dictionary
  comparison, pairing and spill behavior with independently verified output.
- **`check contigs`**: compares the contigs several files describe, against
  the first of them. A BAM whose contigs are `1, 2, 3` and a VCF whose contigs
  are `chr1, chr2, chr3` are both valid files; tools that join them rarely
  crash, they just find nothing for the contigs they cannot match and report
  it as zero. Unknown names and conflicting lengths fail -- with the naming
  convention named where it can be told, since `chr1 -- the reference calls it
  "1"` is a fix and "not found" is a hunt. A different order is a remark until
  `--require-order`; contigs a file simply does not mention are normal, unless
  that file also used names the reference lacks.

  Reads FASTA/`.fai`, VCF, BCF, SAM, BAM, CRAM, GFF/GTF and BED, headers and
  indexes where available, with scans for annotation and interval inputs,
  unindexed FASTA and VCF lacking contig declarations. Tested against fixtures
  written by samtools and bcftools rather than by hand.
  See `docs/en/contigs.md` / `docs/zh/contigs.md`.
- **`common::contigs`**, the format-reading layer this project has not had
  until now, and the first place it uses `noodles`. VCF, BCF, SAM, BAM and
  CRAM headers are read with `noodles-{vcf,bcf,sam,bam,cram}`; `.fai`,
  `.chrom.sizes`, FASTA, GFF and BED are read directly, because their contig
  names are the first column of a text file and a version-coupled parser for
  `split('\t').next()` would be a cost without a benefit. Adding the five
  crates and using them costs about 0.31 MB of binary (2.19 -> 2.50 MB).
- **`-b/--bgzf`**: writes BGZF rather than ordinary gzip, for any command and
  any output. BGZF is gzip -- anything that reads `.gz` reads it -- but
  written so it can be indexed: members bounded at 64 KiB that record their
  own compressed size, and a final empty block proving the stream is whole.
  Without it, `samtools faidx` on the same content answers *"Cannot index
  files compressed with gzip, please use bgzip"*, and `tabix` says the same
  about a `.vcf.gz`. A file that decompresses perfectly and cannot be indexed
  is a quiet dead end, and the distinction is invisible without a flag for it.

  Implemented over `noodles-bgzf`, whose writer takes its worker count from
  the same `-j` budget as everything else, rather than hand-rolling the
  framing: the EOF block and the per-member size field are exactly the
  details that are easy to get subtly wrong and impossible to notice.
  Verified against htslib on this machine -- `bgzip -t` passes and `samtools
  faidx` indexes the output -- and structurally in the test suite, which has
  no htslib to lean on. Costs about 0.14 MB of binary and five crates, most
  of which (crossbeam, rayon) were already there.

- **`fastx pair`**: matches up two mate files that have drifted out of sync,
  writing the pairs plus, optionally, each side's orphans. Quality control
  breaks pairing silently -- a read dropped from one mate file and kept in the
  other leaves both files well-formed and every position-based tool
  downstream aligning reads to the wrong mates.

  Memory is proportional to the drift rather than to the input. Both files are
  read concurrently and a record is written out and released the moment its
  mate appears, so only records still waiting are held: 44 records on a
  lightly filtered pair, against a whole side when one file is reversed.
  Existing tools index one file wholesale instead -- `seqkit pair` has been
  reported taking ~380 GB of RAM on a 49 GB + 62 GB pair before dying
  (shenwei356/seqkit#305), `repair.sh` needs a JVM and a heap size up front,
  and `fastq-pair` does not read gzip.

  Nothing is declared an orphan before EOF. Flushing early would need both
  files to be in the same relative order, which is exactly what a re-pairing
  tool cannot assume, and a record flushed as an orphan whose mate turns up
  later is silent data loss.

  When the records waiting for mates grow past `--max-memory`, the run
  finishes through a hash-partitioned join on disk: two mates hash to the same
  partition, so no pair is ever split and only one partition is resident at a
  time. Spill files live in a directory under `--temp-dir` (default: the
  working directory) that is removed on every path out, free space is checked
  against the inputs' size before anything is written, and partitions are
  deleted as the join consumes them. `tests/pair_join.rs` requires all three
  regimes to produce the same pairs and the same orphans.
  See `docs/en/pair.md` / `docs/zh/pair.md`.
- `fs4` as a dependency, for the free-space check. Cross-platform disk stats
  have no `std` equivalent, and refusing to start a spill that cannot finish
  is worth one small crate.

## [0.4.0] - 2026-09-11

### Added

- **stdin/stdout support across every command**: any input or output path
  may be `-`. Compressed input needs no flag (gzip is recognised from the
  data, so a pipe carrying `.gz` bytes works), while compressed output on a
  pipe has no extension to infer from and is requested with the new global
  `-z/--gzip`, which forces gzip regardless of the output path. File
  outputs are unaffected: a `.gz` path still compresses on its own, and
  every existing invocation behaves exactly as before.
- **Outputs default to stdout.** `-o` is no longer required: omitting it
  writes to stdout, the same as passing `-o -`, so a command can be dropped
  into a pipeline without naming a destination at all
  (`genorush fastx interleave -i R1.fq.gz -I R2.fq.gz | bwa mem -p ref.fa -`).
  Commands with two outputs default only the first; the second must still
  be a file, since two record streams cannot share one pipe. Existing
  invocations are unaffected -- making a required argument optional cannot
  change what an explicit `-o` already did.
- Refusal to write gzip-compressed output to a terminal. Now that outputs
  default to stdout, a forgotten redirect is easy, and binary on a terminal
  is never the goal. Plain text to a terminal stays allowed: that is how
  looking at a few records works.
- Refusal of the two stdio combinations that cannot work: more than one
  input given as `-` (each would get an arbitrary half of the same stdin)
  and more than one output given as `-` (two record streams interleaved
  into one pipe). Both used to be expressible and would have produced
  plausible-looking garbage.
- **`fastx deinterleave --layout by-suffix`**: routes every record by the
  `/1` or `/2` marker in its own header, ignoring position entirely. This
  covers merged files that are neither interleaved nor a two-half
  concatenation. The case that prompted it, `SRR17458599.fastq.gz`
  (14.76 GB, 399,065,686 records), is laid out as three runs -- 24,174,089
  R2 records, then all 199,532,843 R1 records, then the remaining
  175,358,754 R2 records -- with a globally sequential read numbering that
  gives the two mates of a pair *different* ids (`@SRR17458599.1 1/2` is
  mated to `@SRR17458599.24174090 24174090/1`). No positional rule splits
  that file and no id comparison pairs it up; the per-record marker is the
  only information available, which is why the shell `awk` pipelines in
  circulation handle such files when a positional splitter cannot. Single
  pass, O(1) memory. Verified byte-identical to the `awk` pipeline it
  replaces. See `docs/en/interleave.md` / `docs/zh/interleave.md`.
- `common::fastq::Mate` and `FastqRecord::mate_suffix()`: reads a `/1` or
  `/2` marker from anywhere in a header (followed by whitespace or
  end-of-header), not just off the end of the first token as `base_id()`
  does -- required for SRA-style headers where the marker sits in a second
  field. Modern Illumina `1:N:0:` fields are deliberately not treated as
  markers.
- Parity tests for `rename` (`tests/rename_parity.rs`, 14 cases). The
  commands claim byte-for-byte identical output to the Python script they
  replace, and that claim rested on a comparison done once by hand. Outputs
  generated by the original script are now committed under
  `tests/data/rename/`, over inputs that exercise every rule in the
  contract -- including the ones that look like bugs and are kept anyway: a
  dropped sequence description, a single-column GFF line coming out with a
  trailing tab, whitespace trimmed off both ends of every line.
- CLI integration tests (`tests/cli_pipes.rs`, 24 cases) covering the pipe
  behaviour above: every stdin/stdout path checked byte-for-byte against the
  equivalent file-based run, the defaulted outputs, each refused stdio
  combination, and a reader that closes the pipe early. Fixtures and process
  handling are pure Rust so the suite runs on all three CI platforms;
  `flate2` becomes a dev-dependency so the tests build and read gzip
  independently of the code under test.
- Unit tests for `fastx deinterleave`, which previously had none: routing
  for all three splitters, each guard's rejection path, `--no-pair-check`,
  a concat split whose midpoint falls inside a chunk, and the head probe's
  verdicts.

### Changed

- **`rename`'s per-line transforms write into a buffer instead of returning
  a string.** Each line used to become its own `String`, collected into a
  `Vec` and then copied again into the output blocks: one allocation and two
  copies per line. Each rayon task now appends its group of lines straight
  into the byte buffer that `BlockWriter` will compress, so an unchanged line
  is a memcpy and a rewritten one a few appends, with nothing allocated per
  line. Measured on a 311 MB FASTA and a 319 MB GFF, best of nine alternating
  runs with output verified byte-identical each time: plain FASTA 0.77 s ->
  0.58 s (-24%), plain GFF 0.90 s -> 0.57 s (-36%), and 8-10% off the gzip
  paths where compression dominates. Peak RSS on the plain FASTA case fell
  from 59 MB to 35 MB.

  A `Cow<str>` return type was tried first and rejected on measurement: it
  removes the allocation only for lines that pass through unchanged, so on a
  GFF whose seqids are all in the mapping -- every line rewritten, which is
  the ordinary case -- it came out ~11% slower than the `String` version it
  replaced. Recorded in `docs/*/rename.md` so the idea is not re-tried.
- **`fastx cat`'s duplicate check no longer keeps a path per read.** It kept
  `HashMap<u64, (PathBuf, u64)>` so the error could name where an ID was
  first seen, which meant a `to_path_buf()` allocation for every read, all of
  them retained. Measured on 2,000,000 reads, the check cost 154 bytes per
  read over the same run with `--allow-duplicate-ids` -- about 42 GB
  extrapolated to a 30x bovine WGS sample, on a machine where that is an OOM
  rather than a slow run. Keeping only the hashes in a `HashSet<u64>` brings
  it to 28 bytes per read (~7.4 GB extrapolated) and makes the check faster
  as well: 0.92 s versus 1.05 s on that fixture, against a 0.84 s floor with
  the check off. The gain is the lost allocation, a much smaller table, and
  hashing each key once -- the new `common::hash::BuildIdHasher` takes the
  FNV value as given instead of running SipHash over it again, applying
  splitmix64's finalizer so the table still sees well-distributed bits.
- The first-seen position is recovered by re-reading the inputs when a
  repeat is found, a pass only ever taken when the command is about to stop.
  It also makes the check exact: a 64-bit FNV collision between two
  different IDs used to abort the run, and is now told apart from a real
  duplicate and allowed through. When the inputs cannot be re-read (one is
  stdin), the duplicate is still reported, without the earlier position.
- `fastx cat` reports record positions 1-based, like every other command.
  They came from a 0-based index and were printed raw, so a user told
  "record #1" would go and look at the second record.
- `io_utils::open_reader` detects gzip by *peeking* the first two bytes
  (`BufRead::fill_buf`) instead of reading and seeking back. A pipe cannot
  seek, and peeking works identically on files, so there is one code path
  rather than two. `BlockWriter` now holds a boxed `Write` so the same
  batching and parallel compression serve files and stdout alike; blocks are
  hundreds of KB and up, so the one dynamic call per block is not
  measurable. Benchmarked against the previous build on file-to-file work
  (rename plain and gzip, sample at two rates, rescue, deinterleave):
  every case within ±1% on best-of-9 timings, with byte-identical output.
- **`fastx deinterleave --layout auto` reads the input once**, on a pipe or
  a file. The probe used to re-open the input and start over; the records it
  consumed are now replayed from a small buffer into the same stream. The
  layouts that genuinely need two passes (`--layout concat`, and `auto`'s
  fallback scan when the head is inconclusive) are refused on stdin with a
  message naming the single-pass alternatives.
- A downstream that stops reading (`... -o - | head`) now ends the run
  cleanly instead of surfacing `BrokenPipe` as a command failure, which
  would otherwise trip `set -o pipefail` in any wrapping script. Every
  other error keeps its previous message and non-zero exit.
- **`fastx deinterleave --layout auto` now probes the head of the file**
  (4096 records) to choose a strategy, instead of always reading the entire
  input to hash every `base_id()` into memory first. That scan cost 5
  minutes and 3.05 GiB of RSS on the file above -- only to report that
  neither positional hypothesis held. It remains as a fallback for the one
  case that still needs it: files whose records carry no mate markers and
  whose mates share ids. Probing decides but does not prove, so each
  splitter now re-checks its own assumption while writing (see below); the
  trade is that a violation is caught after some output has been written
  rather than before any is, in exchange for not reading multi-gigabyte
  inputs twice.
- **The splitters now verify the layout they were told to use.** Previously
  an explicit `--layout` was trusted blindly, and on a file like the one
  above `--layout concat` produced a complete, plausible-looking, silently
  mate-swapped pair of outputs while `--layout interleaved` produced
  garbage -- both exiting 0. Now `interleaved` requires the two records of
  each pair to share a base id, `concat` requires the marked records within
  each half to agree and the two halves to differ, and either failure names
  the offending record and points at the mode that would handle the file.
  `--no-pair-check` opts out.
- `fastx deinterleave` reports an error when R1 and R2 end up with
  different record counts. Positional splits get equal counts for free;
  `by-suffix` cannot, and unequal counts mean the outputs (written in full)
  can't be treated as positionally paired downstream.
- `--layout concat` warns when the first half of the input is R2 and the
  second is R1, since `--out1` then holds the R2 reads.
- An empty input is now an error for every `--layout`, not just `auto`;
  the explicit modes used to exit 0 after writing two empty files.

## [0.3.0] - 2026-08-11

### Added

- `fastx interleave`: merge R1/R2 into a single standard interleaved FASTQ.
- `fastx deinterleave`: split a merged FASTQ back into R1/R2, auto-detecting
  whether the input is properly interleaved (`R1,R2,R1,R2,...`) or a naive
  `cat R1 R2`-style concatenation (all R1 records, then all R2) -- these
  are different byte layouts, not the same format, and a splitter that
  assumes one and gets the other silently fabricates broken pairs.
  Refuses to guess when neither hypothesis holds cleanly; `--layout` skips
  detection when the layout is already known. See
  `docs/en/interleave.md` / `docs/zh/interleave.md`.
- `fastx cat`: concatenate FASTQ files from repeated sequencing runs of the
  same sample (multiple lanes/flowcells), hashing every read ID as it
  streams through and aborting with the specific files/positions involved
  if a duplicate turns up -- catches the realistic failure mode (the same
  file accidentally included twice) that plain `cat` has no way to detect.
  Paired-end mode also re-verifies R1/R2 pairing within each source file
  pair. See `docs/en/cat.md` / `docs/zh/cat.md`.
- `common::hash`: a small, dependency-free FNV-1a hash, shared by
  `deinterleave`'s layout detection and `cat`'s duplicate-ID check for
  comparing read IDs across huge inputs without keeping every ID string in
  memory.
- `common::fastq::format_into_blocks` (moved out of `fastx sample`,
  unchanged behavior) is now shared by every command that buffers a batch
  of records for parallel-compressed `BlockWriter` output.

### Changed

- Release workflow no longer builds `macos-x86_64` (Intel, the `macos-13`
  runner): GitHub's shared runner pool for that specific image queued the
  job for 5+ minutes on two consecutive releases while every other
  platform (including `macos-latest`/arm64) started within seconds. Only
  Apple Silicon macOS binaries are published now; the v0.2.0 release may
  still end up with a bonus Intel build if that already-queued job
  eventually completes, but future releases won't wait on it.
- **`fastx rename`/`gff rename`/`fastx rescue` gzip output is now
  compressed in parallel** via `io_utils::BlockWriter`, closing the same
  single-threaded-compression gap found and fixed in `fastx sample`
  (v0.2.0) but never propagated to these three pre-existing commands --
  `-j` previously had no effect on their write side at all. `rescue` also
  gained `--chunk-records` (buffers confirmed-good records in batches
  instead of writing one at a time) as part of this migration, and no
  longer needs the explicit `drop(writer)` workaround for the
  `std::process::exit`-skips-destructors hazard documented in
  `docs/en/rescue.md` -- `BlockWriter` finishes each gzip member
  synchronously within `write_blocks` rather than deferring to `Drop`, so
  the hazard doesn't apply to it.
- **`fastx deinterleave` now reads via `common::fastq::spawn_reader`**
  (a background thread decompressing/parsing into a channel) instead of
  `io_utils::open_reader` directly, matching every other multi-file
  command. For `split_interleaved`/`split_concat` this is a real fix: the
  reader thread now keeps decompressing the next chunk while the current
  chunk's parallel compression runs, instead of the main thread sitting
  idle during compression. For `detect_layout`/`count_records` it's
  mainly a consistency/code-simplification change -- those two functions
  do so little non-reading work that the wall-clock benefit is negligible,
  since decompression was already the sole bottleneck either way.
- `io_utils::open_writer`/`write_lines` removed (dead code once the above
  three commands migrated off them).
- Every subcommand's `--help` (long form) now states a recommended
  `-j/--threads` value, derived from measuring this machine's actual
  single-thread decompression throughput (~159 MB/s) against gzip
  compression throughput at increasing thread counts (~12 MB/s at `-j 1`
  scaling to ~56 MB/s at `-j 8`, ~77 MB/s at `-j 12`, with sharply
  diminishing returns past `-j 8`). Since decompression is hard-capped at
  1-2 threads regardless of `-j` (a single gzip stream can't be
  parallelized) but compression scales with it, the useful ceiling is
  command-specific: `-j 8` for commands where write volume is close to
  read volume (`rename`/`gff rename`/`rescue`/`interleave`/`deinterleave`/
  `cat`, where compression remains the bottleneck even at high thread
  counts on the hardware measured), `-j 1-2` for `fastx sample` at
  typical light sampling proportions (write volume scales with `-p`/`-n`,
  so less compression work needs fewer threads to stop being the
  bottleneck), `-j 8` for `sample` when keeping most of the input.
  Exact numbers are hardware-dependent; the qualitative shape (capped
  read side, command-dependent write-side ceiling) is not.

## [0.2.0] - 2026-08-09

### Added

- `fastx rescue`: recovers the leading run of clean, well-formed FASTQ
  records (or read pairs) from a truncated/corrupted file, e.g. an
  interrupted download. Stops cleanly at the first read error, R1/R2
  count mismatch, or ID mismatch instead of erroring out, and reports
  the outcome via exit code (`0` = fully clean, `3` = partial rescue,
  `1` = nothing salvageable). See `docs/en/rescue.md` /
  `docs/zh/rescue.md`.
- `CONTRIBUTORS.md`.

### Changed

- **`-j/--threads` now defaults to `1`** instead of all logical cores,
  so parallelism is opt-in (`-j 0` for all cores, or `-j N`).
- **`fastx sample` gzip output is now compressed in parallel**
  (`io_utils::BlockWriter`, a multi-member gzip writer in the same
  spirit as `pigz`), scaling with `-j`. Fixes a real-world case where
  `-j` had no measurable effect on a 57+59 GB paired FASTQ dataset —
  root cause was single-threaded output compression alternating with
  (non-overlapping) input decompression as two non-concurrent phases.
  Benchmarked at a 4.1x wall-clock speedup (`-j 8` vs `-j 1`) on a
  compression-heavy synthetic workload; output is byte-identical
  regardless of thread count. See `docs/en/sample.md` /
  `docs/zh/sample.md` for the full writeup.
- `fastx sample`'s concurrent-mate-reading and pairing logic
  (`spawn_reader`, `PairStep`/`recv_pair_step`) moved into
  `common::fastq` so `fastx rescue` can reuse the same mechanism with
  the opposite error-handling policy (bail-on-desync vs.
  stop-and-keep-what-you-have).
- Project description broadened from "genomics/transcriptomics" to
  "bioinformatics" throughout `Cargo.toml`, `README.md`/`README.zh.md`,
  and `main.rs` — this is a general-purpose toolkit, not limited to
  those two subfields.
- Release workflow no longer builds a glibc Linux target: it links
  against the build runner's glibc version and fails to run on older
  systems with `GLIBC_2.XX not found`. Only the fully static `musl`
  build (verified with `ldd`: "statically linked") is shipped for
  Linux now — four platforms per release, not five.

### Fixed

- Release workflow's default `GITHUB_TOKEN` lacked `contents: write`
  permission, so the first tagged release build's asset-upload step
  failed with a 403 on every platform even though all five builds
  (including the since-removed glibc target) had already succeeded.

## [0.1.0] - 2026-08-09

Initial release.

### Added

- `fastx rename` / `gff rename`: reimplements
  [`ChangeChrNameInFaOrGff.py`](https://github.com/yangqimeng99/svlearn-paper-code/blob/main/scripts/ChangeChrNameInFaOrGff.py)
  from the SVLearn paper-code repository, verified byte-identical
  against the original script on FASTA/GFF test cases, with native
  gzip/bgzip support (by content, not extension) and rayon-parallel
  chunked line processing.
- `fastx sample`: FASTQ downsampling by proportion (parallel,
  deterministic SplitMix64-hash-based decisions) or exact count
  (single-pass reservoir sampling, O(k) memory). Paired-end R1/R2 are
  sampled together in one process with structural pairing guarantees
  (matching read counts, matching IDs), instead of relying on two
  separate same-seed `seqkit sample`-style invocations.
- CI (fmt/clippy/build/test across Linux/macOS/Windows) and a
  cross-platform release workflow.
