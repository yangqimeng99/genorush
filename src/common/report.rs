//! Small, machine-readable summaries. Only static keys and integer counts
//! go into the report. Filenames and failure details go to stderr.

use crate::io_utils::{write_report, OutputOpts};
use anyhow::Result;
use clap::ValueEnum;

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum Format {
    Text,
    Tsv,
    Json,
}

impl Format {
    pub fn emit(self, ok: bool, counts: &[(&'static str, u64)], opts: OutputOpts) -> Result<()> {
        let status = if ok { "ok" } else { "error" };
        let text = match self {
            Self::Text => {
                let mut text = format!("status\t{status}\n");
                for (name, n) in counts {
                    text.push_str(&format!("{name}\t{n}\n"));
                }
                text
            }
            Self::Tsv => {
                let mut keys = String::from("status");
                let mut values = status.to_owned();
                for (name, n) in counts {
                    keys.push_str(&format!("\t{name}"));
                    values.push_str(&format!("\t{n}"));
                }
                format!("{keys}\n{values}\n")
            }
            Self::Json => {
                let mut text = format!("{{\"status\":\"{status}\"");
                for (name, n) in counts {
                    text.push_str(&format!(",\"{name}\":{n}"));
                }
                text.push_str("}\n");
                text
            }
        };
        write_report(text, opts)
    }
}
