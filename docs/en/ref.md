# Comparing alleles with `check ref`

Two genome builds can share names and lengths yet differ at a variant. Use
[check contigs](contigs.md) for dictionary compatibility and this command
to compare the actual bases at the sites you intend to reuse.

```bash
genorush check ref genome.fa calls.vcf.gz
genorush check ref -r genome.fa.gz -i calls.bcf --format json
genorush check ref -r genome.fa -i - --max-examples 5 --format tsv
```

FASTA and variants can each be plain or gzip-compressed, including BGZF.
At most one input can use stdin. VCF and BCF are detected by content.
For text VCF, each record must have the expected number of nonempty
columns, including the samples listed in the header. This catches partial
last records even when REF itself is complete.
GenoRush reads the FASTA directly, using the first token in each header,
and rejects duplicate names and empty sequences. It holds all bases in RAM
(about one byte per base plus allocation overhead), ignores any sidecar
index and streams records in any order. Budget several GiB for a mammalian
genome. Sequence names must agree exactly.

Each record counts once, including multiallelic and symbolic sites. Starting
at the 1-based POS, the full REF must agree with the FASTA, case-insensitively.
N matches only N. The padding base of an indel is included. For symbolic
alleles the check covers just REF. It does not infer a span from END or SVLEN,
normalize a variant, compare ALT or validate the genotypes. See the
[VCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf).

## Counts and status

The report has `status` and `records`. Each parsed record contributes to
one counter, in this priority order.

1. `invalid_ref` for a missing REF or characters outside A/C/G/T/N
2. `unknown_contig` for an absent FASTA name
3. `out_of_bounds` for POS zero or a REF extending beyond the sequence
4. `mismatched` for different bases
5. `matched` for agreement

Examples go to stderr. `--max-examples 0` suppresses examples while counting
every record. Output formats are `text`, `tsv` and `json`. A parse or I/O
error stops the scan and counts cover only completed records. Exit 0 requires
at least one record and all records matching. Empty input, discrepancies and
runtime errors exit 1. CLI parsing errors exit 2. Agreement is evidence at
the tested positions only.
