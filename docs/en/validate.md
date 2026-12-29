# FASTQ inventory with `fastx validate`

Run this before merging, recovering or resampling old reads. The command reads
each input once, writes a small report to stdout and sends diagnostics to stderr.
It never rewrites the input.

```bash
genorush fastx validate -i reads.fq.gz
genorush fastx validate -i R1.fq.gz -I R2.fq.gz --format tsv
genorush fastx validate -i - --interleaved --strict-bgzf --format json
```

## What passes

- A nonempty stream of four-line FASTQ records. Each record needs a nonempty ID
  after `@`, a nonempty printable ASCII sequence, a line beginning with `+` and
  quality bytes in the range 33–126. Sequence and quality lengths must match.
  Wrapped FASTQ is unsupported. No particular nucleotide alphabet or Phred
  offset is assumed.
- In paired mode both streams must end together. Interleaved input must
  alternate R1 and R2. Each pair must share the first ID token after stripping
  a trailing `/1` or `/2`. If present, slash markers and CASAVA fields such as
  `1:N:0:ACGT` must agree with the expected direction. Unmarked IDs are allowed.
  This checks alignment by position. It does not establish global uniqueness.
- Plain and gzip input are detected by content. All gzip members are decoded,
  including their checksums. For BGZF archives, `--strict-bgzf` additionally
  requires BGZF on **every** input, checks each declared block length and
  requires the final EOF block. Interior empty members are legal. Ordinary
  gzip mode alone cannot detect removal of an entire final member.
  See [SAM specification, §4.1](https://samtools.github.io/hts-specs/SAMv1.pdf).

## Reading the result

`--format text` prints vertical key/value pairs. `tsv` emits a header and
one row. `json` emits one object. `reads` counts individual reads across both
ends, `pairs` counts complete pairs (zero in single-end mode), and `bases`,
`min_length` and `max_length` use bases. `gc_bases` counts G plus C and
`n_bases` counts N, ignoring case. Counts avoid a hidden choice of denominator.

Exit 0 means the scan completed successfully. Exit 1 indicates invalid data
or an execution error. CLI parsing errors exit 2. A failed scan stops at the
first problem, with `status=error` and counts for the verified prefix only.
Use the exit code even when no report could be written. For truncated inputs
see [rescue](rescue.md). For reordered mates see [pair](pair.md).
