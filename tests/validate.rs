mod common;
use common::*;

const R1: &[u8] = b"@a/1\nAcGn\n+\nIIII\n";
const R2: &[u8] = b"@a 2:N:0:AT\nat\n+\n!~\n";

fn validate(extra: &[&str], raw: &[u8]) -> std::process::Output {
    let mut args = vec!["fastx", "validate", "-i", "-"];
    args.extend_from_slice(extra);
    run_with_stdin(&args, raw)
}

#[test]
fn summarize_single_paired_and_interleaved_fastq() {
    let single = validate(&["--format", "json"], R1);
    assert_ok(&single);
    assert_eq!(single.stdout,b"{\"status\":\"ok\",\"reads\":1,\"pairs\":0,\"bases\":4,\"min_length\":4,\"max_length\":4,\"gc_bases\":2,\"n_bases\":1}\n");
    let p = scratch("inventory").join("r2");
    write(&p, &gzip(R2));
    let both = validate(&["-I", p.to_str().unwrap(), "--format", "tsv"], R1);
    assert_ok(&both);
    assert_eq!(both.stdout,b"status\treads\tpairs\tbases\tmin_length\tmax_length\tgc_bases\tn_bases\nok\t2\t1\t6\t2\t4\t2\t1\n");
    let merged = validate(
        &["--interleaved", "--format", "tsv", "-z"],
        &[gzip(R1), gzip(R2)].concat(),
    );
    assert_ok(&merged);
    assert_eq!(gunzip(&merged.stdout), both.stdout);
}

#[test]
fn rejects_empty_malformed_and_invalid_quality() {
    for (bytes, reason) in [
        ("", "empty FASTQ"),
        ("@\nA\n+\nI\n", "missing read ID"),
        ("@ x\nA\n+\nI\n", "missing read ID"),
        ("@read\n\n+\n\n", "empty sequence"),
        ("@x\nA\n+\n \n", "quality byte"),
        ("@x\nAC\n+\nI\n", "sequence length"),
        ("@x\nA\n+\n", "missing quality"),
        ("@x\nA\nx\nI\n", "expected '+'"),
        ("x\nA\n+\nI\n", "header"),
        ("@x/1 2:N:0:AG\nA\n+\nI\n", "conflicting mate markers"),
    ] {
        let out = validate(&[], bytes.as_bytes());
        assert_refused(&out, reason);
        assert!(out.stdout.starts_with(b"status\terror\n"));
    }
}

#[test]
fn failed_pairs_are_excluded_from_valid_prefix() {
    for (bytes, reason) in [
        ([R1, R2, R1].concat(), "missing mate"),
        ([R1, R2, R1, b"@b/2\nC\n+\nI\n"].concat(), "ID mismatch"),
        ([R1, R2, R2, R1].concat(), "mate direction"),
        ([R1, R2, R1, R1].concat(), "mate direction"),
    ] {
        let out = validate(&["--interleaved", "--format", "json"], &bytes);
        assert_refused(&out, reason);
        assert!(out
            .stdout
            .starts_with(b"{\"status\":\"error\",\"reads\":2,\"pairs\":1,"));
    }
    let p = scratch("validate_counts").join("short.fq");
    write(&p, R2);
    assert_refused(
        &validate(&["-I", p.to_str().unwrap()], &[R1, R1].concat()),
        "pair #2",
    );
    assert_refused(&validate(&["-I", "-"], R1), "only one stdin");
}

#[test]
fn detects_corrupt_gzip_members_and_truncated_trailers() {
    let mut z = gzip(R1);
    let n = z.len();
    z[n - 8] ^= 1;
    for bytes in [
        z,
        gzip(R1)[..n - 3].to_vec(),
        [gzip(R1), vec![31, 139, 8]].concat(),
    ] {
        let out = validate(&[], &bytes);
        assert!(!out.status.success());
        assert!(out.stdout.starts_with(b"status\terror"));
    }
}

#[test]
fn strict_bgzf_checks_blocks_crc_and_final_marker_on_pipes() {
    let reads = R1.repeat(5000);
    let encoded = run_with_stdin(
        &["fastx", "cat", "--r1", "-", "--allow-duplicate-ids", "-b"],
        &reads,
    );
    assert_ok(&encoded);
    let raw = encoded.stdout;
    let strict = ["--strict-bgzf"];
    assert_ok(&validate(&strict, &raw));
    assert_ok(&validate(
        &strict,
        &[raw.as_slice(), raw.as_slice()].concat(),
    ));
    assert_refused(&validate(&strict, &raw[..raw.len() - 28]), "EOF marker");
    assert!(!validate(&strict, &raw[..raw.len() - 1]).status.success());
    assert_refused(&validate(&strict, &gzip(R1)), "BGZF");
    for pos in [12, 16, raw.len() - 36] {
        let mut bytes = raw.clone();
        bytes[pos] ^= 1;
        assert!(!validate(&strict, &bytes).status.success());
    }
}
