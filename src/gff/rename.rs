use std::collections::HashMap;

use anyhow::Result;
use clap::Args;

use crate::common::rename::{self, RenameCommonArgs};
use crate::io_utils::OutputOpts;

#[derive(Args, Debug)]
pub struct RenameArgs {
    #[command(flatten)]
    common: RenameCommonArgs,

    /// Also rename sequence-region directives and embedded FASTA headers.
    #[arg(long)]
    sync_regions: bool,
}

fn gff_line(line: &str, dict: &HashMap<String, String>, out: &mut Vec<u8>) {
    if line.starts_with('#') {
        out.extend_from_slice(line.as_bytes());
        return;
    }
    let mut fields = line.splitn(2, '\t');
    let seqid = fields.next().unwrap_or("");
    match dict.get(seqid) {
        // Always emit the tab even when `rest` is empty: matches the
        // original Python script's `'\t'.join(...)` behavior exactly, so
        // byte-for-byte output parity holds on malformed/short lines too.
        Some(new_name) => {
            out.extend_from_slice(new_name.as_bytes());
            out.push(b'\t');
            out.extend_from_slice(fields.next().unwrap_or("").as_bytes());
        }
        // A seqid that is not in the mapping leaves the line untouched.
        None => out.extend_from_slice(line.as_bytes()),
    }
}

pub fn run(args: RenameArgs, opts: OutputOpts) -> Result<()> {
    rename::run(
        &args.common,
        |line, dict, out| {
            if args.sync_regions {
                let tail = line
                    .strip_prefix("##sequence-region")
                    .filter(|rest| rest.starts_with(char::is_whitespace))
                    .or_else(|| line.strip_prefix('>'));
                if let Some(rest) = tail {
                    let rest = rest.trim_start();
                    let name = rest.split_whitespace().next().unwrap_or("");
                    if let Some(new) = dict.get(name) {
                        let offset = line.len() - rest.len();
                        out.extend_from_slice(&line.as_bytes()[..offset]);
                        out.extend_from_slice(new.as_bytes());
                        out.extend_from_slice(&rest.as_bytes()[name.len()..]);
                        return;
                    }
                }
                // Embedded sequence lines must not be treated as short features.
                if !line.contains('\t') {
                    out.extend_from_slice(line.as_bytes());
                    return;
                }
            }
            gff_line(line, dict, out)
        },
        opts,
    )
}
