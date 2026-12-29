mod common;
use common::*;
use std::path::Path;

fn arg(p: &Path) -> &str {
    p.to_str().unwrap()
}

#[test]
fn synchronize_gff_regions_and_embedded_fasta_without_changing_comments() {
    let dir = scratch("sync_regions");
    let names = dir.join("map.tsv");
    write(&names, b"chr1 1\nother ACGT\n");
    let raw=b"##gff-version 3\n##sequence-region  1 1 4\n# 1\n1\tsrc\tgene\t1\t4\t.\t+\t.\tID=1\n##FASTA\n>1 description\nACGT\n";
    let out = run_with_stdin(
        &[
            "gff",
            "rename",
            "-",
            "-n",
            arg(&names),
            "--sync-regions",
            "--chunk-lines",
            "2",
        ],
        raw,
    );
    assert_ok(&out);
    assert_eq!(out.stdout,b"##gff-version 3\n##sequence-region  chr1 1 4\n# 1\nchr1\tsrc\tgene\t1\t4\t.\t+\t.\tID=1\n##FASTA\n>chr1 description\nACGT\n");
}

#[test]
fn resolve_every_output_before_opening_any() {
    let dir = scratch("aliases");
    let source = dir.join("source.fq");
    let out = dir.join("keep.fq");
    let body = b"@A/1\nG\n+\nI\n";
    write(&source, body);
    write(&out, b"existing");
    let alias = dir.join(".").join("source.fq");
    assert_refused(
        &run(&[
            "fastx",
            "deinterleave",
            "-i",
            arg(&source),
            "-o",
            arg(&out),
            "-O",
            arg(&alias),
        ]),
        "same file",
    );
    assert_refused(
        &run(&[
            "fastx",
            "pair",
            "-i",
            arg(&source),
            "-I",
            "-",
            "-o",
            arg(&out),
            "-O",
            arg(&out),
        ]),
        "same file",
    );
    let new = dir.join("new.fq");
    assert_refused(
        &run(&[
            "fastx",
            "deinterleave",
            "-i",
            "-",
            "-o",
            arg(&new),
            "-O",
            arg(&dir.join(".").join("new.fq")),
        ]),
        "same file",
    );
    assert!(!new.exists());
    assert_eq!(read(&source), body);
    assert_eq!(read(&out), b"existing");
}

#[cfg(unix)]
#[test]
fn reject_hard_links_and_symbolic_links() {
    let dir = scratch("linked_outputs");
    let p = dir.join("a");
    write(&p, b"original");
    let symlink = dir.join(format!("sym-{}", std::process::id()));
    let link = dir.join(format!("link-{}", std::process::id()));
    if !symlink.exists() {
        std::os::unix::fs::symlink(&p, &symlink).unwrap();
    }
    if !link.exists() {
        std::fs::hard_link(&p, &link).unwrap();
    }
    for alias in [&symlink, &link] {
        assert_refused(
            &run(&["fastx", "cat", "--r1", arg(&p), "-o", arg(alias)]),
            "same file",
        );
        assert_eq!(read(&p), b"original");
    }
}

#[test]
fn headerless_dictionary_fallback_handles_old_vcfs_and_compressed_reports() {
    let dir = scratch("fallback");
    let r = dir.join("old.fa");
    let q = dir.join("old.vcf.gz");
    write(&r, b">1\nACGT\n");
    write(&q,&gzip(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\t.\tA\tC\t.\t.\t.\n"));
    let out = run(&["check", "contigs", arg(&r), arg(&q), "-b"]);
    assert_ok(&out);
    assert!(String::from_utf8_lossy(&gunzip(&out.stdout)).contains("All files agree"));
    assert!(String::from_utf8_lossy(&out.stderr).contains("scanning VCF"));
    let missing = dir.join("missing.fa");
    write(&dir.join("missing.fa.fai"), b"1\t4\t3\t4\t5\n");
    assert_refused(
        &run(&["check", "contigs", arg(&missing), arg(&q)]),
        "cannot open FASTA",
    );
}

#[test]
fn repeated_names_keep_fifo_pairs_and_orphans_across_spill() {
    for (label, budget) in [("memory", "1M"), ("spill", "512")] {
        let dir = scratch(&format!("fifo_{label}"));
        let [a, b, c, d, e, f] = ["a", "b", "c", "d", "e", "f"].map(|n| dir.join(n));
        write(
            &a,
            b"@B/1\nA\n+\nI\n@C/1\nA\n+\nI\n@A/1\nG\n+\nI\n@A/1\nT\n+\nI\n",
        );
        write(
            &b,
            b"@D/2\nA\n+\nI\n@E/2\nA\n+\nI\n@A/2\nC\n+\nI\n@A/2\nA\n+\nI\n",
        );
        let result = run(&[
            "fastx",
            "pair",
            "-i",
            arg(&a),
            "-I",
            arg(&b),
            "-o",
            arg(&c),
            "-O",
            arg(&d),
            "-u",
            arg(&e),
            "-U",
            arg(&f),
            "--max-memory",
            budget,
            "--partitions",
            "16",
        ]);
        assert_ok(&result);
        assert_eq!(
            String::from_utf8_lossy(&result.stderr).contains("spilling to"),
            label == "spill"
        );
        assert_eq!(read(&c), b"@A/1\nG\n+\nI\n@A/1\nT\n+\nI\n");
        assert_eq!(read(&d), b"@A/2\nC\n+\nI\n@A/2\nA\n+\nI\n");
        for p in [&e, &f] {
            assert_eq!(read(p).iter().filter(|&&b| b == b'@').count(), 2);
        }
    }
}

#[test]
fn outstanding_duplicates_preserve_the_first_match_and_extra_orphan() {
    let dir = scratch("dup_orphan");
    let [a, b, p, u] = ["a", "b", "p", "u"].map(|n| dir.join(n));
    write(&a, b"@A/1\nG\n+\nI\n@A/1\nT\n+\nI\n");
    write(&b, b"@B/2\nC\n+\nI\n@A/2\nA\n+\nI\n");
    let result = run(&[
        "fastx",
        "pair",
        "-i",
        arg(&a),
        "-I",
        arg(&b),
        "-O",
        arg(&p),
        "-u",
        arg(&u),
    ]);
    assert_ok(&result);
    assert_eq!(result.stdout, b"@A/1\nG\n+\nI\n");
    assert_eq!(read(&u), b"@A/1\nT\n+\nI\n");
}

#[test]
fn zero_sized_batches_and_partitions_are_rejected() {
    let dir = scratch("zeros");
    let path = dir.join("p");
    for args in [
        vec!["fastx", "cat", "--r1", "-", "--chunk-records", "0"],
        vec![
            "fastx",
            "interleave",
            "-i",
            "-",
            "-I",
            arg(&path),
            "--chunk-records",
            "0",
        ],
        vec!["fastx", "rescue", "-i", "-", "--chunk-records", "0"],
        vec![
            "fastx",
            "pair",
            "-i",
            "-",
            "-I",
            arg(&path),
            "-O",
            "out",
            "--partitions",
            "0",
        ],
    ] {
        assert_refused(&run(&args), args[args.len() - 2]);
    }
}

#[test]
fn empty_gzip_output_still_contains_a_member() {
    let out = run_with_stdin(&["fastx", "cat", "--r1", "-", "-z"], b"");
    assert_ok(&out);
    assert!(is_gzip(&out.stdout));
    assert!(gunzip(&out.stdout).is_empty());
}

#[test]
fn auto_does_not_label_r2_as_r1() {
    let p = scratch("reverse_suffix").join("r2");
    let out = run_with_stdin(
        &["fastx", "deinterleave", "-i", "-", "-O", arg(&p)],
        b"@A/2\nC\n+\nI\n@A/1\nA\n+\nI\n",
    );
    assert_ok(&out);
    assert_eq!(out.stdout, b"@A/1\nA\n+\nI\n");
    assert_eq!(read(&p), b"@A/2\nC\n+\nI\n");
}

#[test]
fn contig_checks_detect_insufficient_evidence_and_inconsistent_gff() {
    let dir = scratch("dictionary");
    let r = dir.join("ref.sizes");
    write(&r, b"1\t100\n");
    for (name,bytes) in [
        ("bad.sizes","1\tbad\n"),("dup.sizes","1\t100\n1\t100\n"),
        ("empty.bed",""),("stale.gff3","##sequence-region 1 1 100\nchr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\n"),
        ("missing.vcf","##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchrX\t1\t.\tA\tC\t.\t.\t.\n")
    ]{
        let q=dir.join(name);
        write(&q,bytes.as_bytes());
        assert!(!run(&["check","contigs",arg(&r),arg(&q)]).status.success(),"{name}");
    }
    let q = dir.join("local.gff3");
    write(
        &q,
        b"##sequence-region 1 40 50\n1\tsrc\tgene\t40\t50\t.\t+\t.\tID=g1\n",
    );
    assert_ok(&run(&["check", "contigs", arg(&r), arg(&q)]));
    let q = dir.join("inline.gff3");
    write(
        &q,
        b"1\tsrc\tgene\t1\t4\t.\t+\t.\tID=g1\n##FASTA\n>1\nACGT\n",
    );
    assert_ok(&run(&["check", "contigs", arg(&r), arg(&q)]));
}
