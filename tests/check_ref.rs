mod common;
use common::*;

const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

#[test]
fn a_matching_prefix_cannot_hide_a_truncated_final_record() {
    let p = scratch("cut_vcf").join("ref.fa");
    write(&p, b">1\nA\n");
    let args = ["check", "ref", p.to_str().unwrap(), "-"];
    let short = format!("{HEADER}1\t1\t.\tA");
    assert_refused(
        &run_with_stdin(&args, short.as_bytes()),
        "expected 8 columns",
    );
    let samples = format!(
        "{}\tFORMAT\ts1\ts2\n1\t1\t.\tA\tC\t.\t.\t.\tGT\t0/1",
        HEADER.trim_end()
    );
    assert_refused(
        &run_with_stdin(&args, samples.as_bytes()),
        "expected 11 columns",
    );
    assert_ok(&run_with_stdin(&args, format!("{samples}\t1/1").as_bytes()));
}

#[test]
fn position_one_last_base_wrapped_ref_indels_and_symbolic_anchors() {
    let dir = scratch("ref_match");
    let path = dir.join("renamed");
    write(&path, &gzip(b">1 description\r\nac\r\nGTN\r\n>2\r\nT\r\n"));
    let vcf=format!("{HEADER}2\t1\t.\tt\tC\t.\t.\t.\n1\t1\t.\tA\tC,G\t.\t.\t.\n1\t2\t.\tCGT\tC\t.\t.\t.\n1\t5\t.\tN\t<DEL>\t.\t.\tEND=99\n1\t3\t.\tG\tGA\t.\t.\t.\n");
    let out = run_with_stdin(
        &[
            "check",
            "ref",
            path.to_str().unwrap(),
            "-",
            "--format",
            "tsv",
        ],
        &gzip(vcf.as_bytes()),
    );
    assert_ok(&out);
    assert_eq!(out.stdout,b"status\trecords\tmatched\tmismatched\tunknown_contig\tout_of_bounds\tinvalid_ref\nok\t5\t5\t0\t0\t0\t0\n");
}

#[test]
fn classify_every_failure_even_when_examples_are_capped() {
    let path = scratch("wrong_ref").join("test.vcf");
    let vcf=format!("{HEADER}1\t1\t.\tC\tA\t.\t.\t.\n1\t1\t.\tAC\tA\t.\t.\t.\n1\t1\t.\tN\tA\t.\t.\t.\nX\t2\t.\tAC\tA\t.\t.\t.\n1\t0\t.\tA\tG\t.\t.\t.\n1\t2\t.\tCG\tC\t.\t.\t.\n1\t1\t.\t.\tC\t.\t.\t.\n");
    write(&path, vcf.as_bytes());
    let out = run_with_stdin(
        &[
            "check",
            "ref",
            "-f",
            "-",
            "-i",
            path.to_str().unwrap(),
            "--format",
            "json",
            "--max-examples",
            "1",
        ],
        b">1\nAC\n",
    );
    assert_refused(&out, "REF mismatch");
    assert_eq!(
        String::from_utf8_lossy(&out.stderr)
            .matches("record #")
            .count(),
        1
    );
    assert_eq!(out.stdout,b"{\"status\":\"error\",\"records\":7,\"matched\":1,\"mismatched\":2,\"unknown_contig\":1,\"out_of_bounds\":2,\"invalid_ref\":1}\n");
}

#[test]
fn vcf_and_bcftools_bcf_give_identical_summaries_even_on_stdin() {
    let path = scratch("bcf_ref").join("ref.fa");
    write(&path, format!(">1\n{}\n", "A".repeat(2000)).as_bytes());
    let args = ["check", "ref", "-r", path.to_str().unwrap(), "-"];
    let a = run_with_stdin(&args, &read(&data("contigs/calls.vcf")));
    let b = run_with_stdin(&args, &read(&data("contigs/calls.bcf")));
    assert_ok(&a);
    assert_ok(&b);
    assert_eq!(a.stdout, b.stdout);
    assert!(String::from_utf8_lossy(&a.stdout).contains("matched\t1\n"));
    let bad = scratch("bcf_ref").join("changed.fa");
    write(&bad, format!(">1\n{}\n", "C".repeat(2000)).as_bytes());
    assert_refused(
        &run_with_stdin(
            &["check", "ref", bad.to_str().unwrap(), "-"],
            &read(&data("contigs/calls.bcf")),
        ),
        "REF mismatch",
    );
}

#[test]
fn reject_invalid_references_and_missing_or_corrupt_records() {
    let dir = scratch("ref_bad_input");
    let p = dir.join("bad.fa");
    for (i, bad) in ["", ">1\n", ">1\nA\n>1\nC\n", "ACT", ">1\nA C\n"]
        .iter()
        .enumerate()
    {
        let r = dir.join(format!("{i}.fa"));
        write(&r, bad.as_bytes());
        assert_refused(
            &run_with_stdin(
                &["check", "ref", r.to_str().unwrap(), "-"],
                HEADER.as_bytes(),
            ),
            "reading FASTA",
        );
    }
    write(&p, b">1\nACGT\n");
    let args = ["check", "ref", p.to_str().unwrap(), "-"];
    assert_refused(
        &run_with_stdin(&args, HEADER.as_bytes()),
        "no variant records",
    );
    for body in ["1\t1\t.\tA\n", "1\tbad\t.\tA\tG\t.\t.\t.\n"] {
        assert!(!run_with_stdin(&args, format!("{HEADER}{body}").as_bytes())
            .status
            .success());
    }
    let mut gz = gzip(format!("{HEADER}1\t1\t.\tA\tG\t.\t.\t.\n").as_bytes());
    gz.truncate(gz.len() - 4);
    assert!(!run_with_stdin(&args, &gz).status.success());
    assert_refused(&run(&["check", "ref", "-", "-"]), "only one stdin");
}
