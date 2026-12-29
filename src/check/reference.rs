//! Compare literal REF alleles with the supplied sequence. Reading FASTA
//! directly avoids trusting a stale index from a previous assembly. This
//! also permits arbitrary variant order and gzip input on either side.
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Cursor, Read};
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};
use clap::Args;

use crate::common::report::Format;
use crate::io_utils::{display, ensure_one_stdio_at_most, open_reader, OutputOpts};

#[derive(Args, Debug)]
pub struct RefArgs {
    /// FASTA then VCF/BCF, or supply either path with -r / -i. One may be stdin (-).
    #[arg(value_name="FILE",num_args=0..=2)]
    files: Vec<PathBuf>,

    /// FASTA reference. Loaded once into RAM (about one byte per base).
    #[arg(short = 'r', visible_short_alias = 'f', long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Variant input, detected by content. VCF and BCF, plain or compressed.
    #[arg(short = 'i', long, value_name = "VCF_OR_BCF")]
    input: Option<PathBuf>,

    /// Limit diagnostic examples on stderr. All records are still checked.
    #[arg(long, default_value_t = 10)]
    max_examples: u64,

    /// Summary format on stdout.
    #[arg(long, value_enum, default_value = "text")]
    format: Format,
}

type Genome = HashMap<String, Vec<u8>>;

fn load(path: &Path) -> Result<Genome> {
    let mut reader = open_reader(path)?;
    let mut genome = Genome::new();
    let mut current = None;
    let mut line = Vec::new();
    let mut number = 0u64;
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        number += 1;
        let bytes = line.trim_ascii();
        if bytes.is_empty() {
            continue;
        }
        if let Some(header) = bytes.strip_prefix(b">") {
            let name = std::str::from_utf8(header)?
                .split_ascii_whitespace()
                .next()
                .context("missing FASTA sequence name")?;
            ensure!(
                !genome.contains_key(name),
                "duplicate FASTA sequence {name:?}"
            );
            current = Some(genome.entry(name.to_owned()).or_default());
        } else {
            let seq = current
                .as_deref_mut()
                .context("sequence before first FASTA header")?;
            ensure!(
                bytes.iter().all(u8::is_ascii_alphabetic),
                "invalid FASTA sequence at line {number}"
            );
            seq.extend_from_slice(bytes);
        }
    }
    ensure!(!genome.is_empty(), "empty FASTA reference");
    for (name, bases) in &genome {
        ensure!(!bases.is_empty(), "empty FASTA sequence {name:?}");
    }
    Ok(genome)
}

#[derive(Default)]
struct Counts {
    records: u64,
    matched: u64,
    mismatched: u64,
    unknown: u64,
    outside: u64,
    invalid: u64,
}

fn abbreviated(bases: &[u8]) -> String {
    let end = bases.len().min(40);
    let text = String::from_utf8_lossy(&bases[..end]);
    if end == bases.len() {
        text.into_owned()
    } else {
        format!("{text}... ({} bp)", bases.len())
    }
}

impl Counts {
    fn check(&mut self, genome: &Genome, chrom: &str, pos: usize, allele: &[u8], limit: u64) {
        self.records += 1;
        let example = self.records - self.matched <= limit;
        let diagnostic =
            |reason: &str| eprintln!("record #{} {chrom}:{pos} {reason}", self.records);
        if allele.is_empty()
            || !allele
                .iter()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
        {
            self.invalid += 1;
            if example {
                diagnostic("invalid REF, expected a nonempty A/C/G/T/N sequence");
            }
            return;
        }
        let Some(sequence) = genome.get(chrom) else {
            self.unknown += 1;
            if example {
                diagnostic("unknown contig in FASTA");
            }
            return;
        };
        // POS is 1-based. Check the REF itself, including the anchor of a
        // symbolic ALT. INFO/END and SVLEN do not change this interval.
        let target = pos
            .checked_sub(1)
            .and_then(|start| sequence.get(start..))
            .and_then(|s| s.get(..allele.len()));
        match target {
            None => {
                self.outside += 1;
                if example {
                    diagnostic(&format!(
                        "out of bounds ({} bp REF, {} bp contig)",
                        allele.len(),
                        sequence.len()
                    ));
                }
            }
            Some(bases) if bases.eq_ignore_ascii_case(allele) => self.matched += 1,
            Some(bases) => {
                self.mismatched += 1;
                if example {
                    diagnostic(&format!(
                        "REF mismatch, REF={} FASTA={}",
                        abbreviated(allele),
                        abbreviated(bases)
                    ));
                }
            }
        }
    }
}

fn scan(path: &Path, genome: &Genome, counts: &mut Counts, limit: u64) -> Result<()> {
    let mut stream = open_reader(path)?;
    let mut prefix = Vec::with_capacity(3);
    stream.by_ref().take(3).read_to_end(&mut prefix)?;
    let binary = prefix == b"BCF";
    let input = BufReader::with_capacity(256 * 1024, Cursor::new(prefix).chain(stream));
    if binary {
        // From takes an already decoded stream. new would unwrap BGZF twice.
        let mut reader = noodles_bcf::io::Reader::from(input);
        let header = reader.read_header().context("invalid BCF header")?;
        let names = noodles_vcf::header::StringMaps::try_from(&header)?;
        let mut record = noodles_bcf::Record::default();
        while reader.read_record(&mut record)? != 0 {
            let pos = record
                .variant_start()
                .transpose()?
                .map(usize::from)
                .unwrap_or_default();
            counts.check(
                genome,
                record.reference_sequence_name(&names)?,
                pos,
                record.reference_bases().as_ref(),
                limit,
            );
        }
    } else {
        let mut reader = noodles_vcf::io::Reader::new(input);
        let header = reader.read_header().context("invalid VCF header")?;
        crate::common::vcf::scan(reader.get_mut(), &header, |chrom, pos, allele| {
            counts.check(genome, chrom, pos, allele, limit)
        })?;
    }
    ensure!(counts.records > 0, "no variant records to check");
    Ok(())
}

pub fn run(args: RefArgs, opts: OutputOpts) -> Result<()> {
    let mut files = args.files.iter().map(PathBuf::as_path);
    let reference = args
        .reference
        .as_deref()
        .or_else(|| files.next())
        .context("supply a FASTA reference with -r or as the first path")?;
    let input = args
        .input
        .as_deref()
        .or_else(|| files.next())
        .context("supply a VCF/BCF input with -i or as the second path")?;
    ensure!(files.next().is_none(), "too many input paths");
    ensure_one_stdio_at_most(&[reference, input], "input")?;
    let mut c = Counts::default();
    let result = load(reference)
        .with_context(|| format!("reading FASTA {}", display(reference)))
        .and_then(|genome| {
            scan(input, &genome, &mut c, args.max_examples).with_context(|| {
                format!(
                    "reading variants from {} after {} record(s)",
                    display(input),
                    c.records
                )
            })
        })
        .and_then(|()| {
            if c.records != c.matched {
                bail!(
                    "{} of {} REF alleles failed the reference check",
                    c.records - c.matched,
                    c.records
                );
            }
            Ok(())
        });
    let report = args.format.emit(
        result.is_ok(),
        &[
            ("records", c.records),
            ("matched", c.matched),
            ("mismatched", c.mismatched),
            ("unknown_contig", c.unknown),
            ("out_of_bounds", c.outside),
            ("invalid_ref", c.invalid),
        ],
        opts,
    );
    result.and(report)
}
