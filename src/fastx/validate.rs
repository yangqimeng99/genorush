//! Single-pass FASTQ inventory. A failed run reports only its fully
//! validated prefix, counting a pair only after both records pass.
use std::io::BufRead;
use std::path::{Path, PathBuf};

use anyhow::{bail, ensure, Context, Result};
use clap::Args;

use crate::common::{
    bgzf,
    fastq::{read_fastq_record, FastqRecord, Mate},
    report::Format,
};
use crate::io_utils::{display, ensure_one_stdio_at_most, open_reader, OutputOpts};

#[derive(Args, Debug)]
pub struct ValidateArgs {
    /// Single-end FASTQ or read 1. Use - for stdin. Plain or gzip, including BGZF.
    #[arg(short = 'i', long = "in1", value_name = "FILE")]
    in1: PathBuf,

    /// Read 2 FASTQ. Check counts, normalized IDs and declared mate directions.
    #[arg(
        short = 'I',
        long = "in2",
        value_name = "FILE",
        conflicts_with = "interleaved"
    )]
    in2: Option<PathBuf>,

    /// Check alternating R1 and R2 records from one input.
    #[arg(long)]
    interleaved: bool,

    /// Require BGZF framing, valid block sizes and a final EOF marker on each input.
    #[arg(long)]
    strict_bgzf: bool,

    /// Summary format. A failure reports the validated prefix and exits nonzero.
    #[arg(long, value_enum, default_value = "text")]
    format: Format,
}

#[derive(Default)]
struct Stats {
    reads: u64,
    pairs: u64,
    bases: u64,
    min: u64,
    max: u64,
    gc: u64,
    ns: u64,
}

impl Stats {
    fn add(&mut self, rec: &FastqRecord) {
        let len = rec.seq.len() as u64;
        self.min = if self.reads == 0 {
            len
        } else {
            self.min.min(len)
        };
        self.max = self.max.max(len);
        self.reads += 1;
        self.bases += len;
        for c in rec.seq.bytes() {
            match c.to_ascii_uppercase() {
                b'G' | b'C' => self.gc += 1,
                b'N' => self.ns += 1,
                _ => {}
            }
        }
    }
}

struct Input<'a> {
    path: &'a Path,
    reader: Box<dyn BufRead + Send>,
    records: u64,
}

impl<'a> Input<'a> {
    fn new(path: &'a Path, strict: bool) -> Result<Self> {
        let reader = if strict {
            bgzf::open(path)?
        } else {
            open_reader(path)?
        };
        Ok(Self {
            path,
            reader,
            records: 0,
        })
    }

    fn next(&mut self, expected: Option<Mate>) -> Result<Option<FastqRecord>> {
        let n = self.records + 1;
        let result = (|| -> Result<_> {
            let Some(rec) = read_fastq_record(self.reader.as_mut(), self.records * 4 + 1)? else {
                return Ok(None);
            };
            ensure!(
                !rec.base_id().trim().is_empty()
                    && !rec.header[1..].starts_with(char::is_whitespace),
                "missing read ID"
            );
            ensure!(
                !rec.seq.is_empty() && rec.seq.bytes().all(|c| c.is_ascii_graphic()),
                "empty sequence or non-printable sequence character"
            );
            ensure!(
                rec.qual.bytes().all(|c| c.is_ascii_graphic()),
                "invalid quality byte (expected ASCII 33..126)"
            );
            if let (Some(want), Some(got)) = (expected, rec.declared_mate()?) {
                ensure!(
                    want == got,
                    "mate direction mismatch, expected {want:?}, found {got:?}"
                );
            }
            self.records = n;
            Ok(Some(rec))
        })();
        result.with_context(|| format!("{} at record #{n}", display(self.path)))
    }
}

fn scan(args: &ValidateArgs, stats: &mut Stats) -> Result<()> {
    let mut a = Input::new(&args.in1, args.strict_bgzf)?;
    let mut b = args
        .in2
        .as_deref()
        .map(|p| Input::new(p, args.strict_bgzf))
        .transpose()?;
    let paired = b.is_some() || args.interleaved;
    if !paired {
        while let Some(rec) = a.next(None)? {
            stats.add(&rec);
        }
    } else {
        loop {
            let a_rec = a.next(Some(Mate::R1))?;
            let b_rec = match &mut b {
                Some(b) => b.next(Some(Mate::R2))?,
                None if a_rec.is_some() => a.next(Some(Mate::R2))?,
                None => None,
            };
            let pair = stats.pairs + 1;
            match (a_rec, b_rec) {
                (None, None) => break,
                (Some(left), Some(right)) => {
                    ensure!(
                        left.base_id() == right.base_id(),
                        "read ID mismatch at pair #{pair}: {:?} vs {:?}",
                        left.base_id(),
                        right.base_id()
                    );
                    stats.add(&left);
                    stats.add(&right);
                    stats.pairs += 1;
                }
                _ => bail!("different numbers of reads at pair #{pair} (missing mate)"),
            }
        }
    }
    ensure!(stats.reads > 0, "empty FASTQ input");
    Ok(())
}

pub fn run(args: ValidateArgs, opts: OutputOpts) -> Result<()> {
    if let Some(p) = &args.in2 {
        ensure_one_stdio_at_most(&[&args.in1, p], "input")?;
    }
    let mut s = Stats::default();
    let result = scan(&args, &mut s);
    let report = args.format.emit(
        result.is_ok(),
        &[
            ("reads", s.reads),
            ("pairs", s.pairs),
            ("bases", s.bases),
            ("min_length", s.min),
            ("max_length", s.max),
            ("gc_bases", s.gc),
            ("n_bases", s.ns),
        ],
        opts,
    );
    result.and(report)
}
