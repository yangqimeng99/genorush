"""Reproducible Linux benchmark. Python >=3.9, GNU time, no Python packages."""
import argparse
from collections import Counter
from datetime import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import re
import resource
import statistics
import subprocess
import tempfile
import time


def stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def log(*args):
    print(stamp(), *args, flush=True)


def require(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data, scratch):
    # Only complete, verified runs get a checkpoint. Never replace old results.
    with tempfile.NamedTemporaryFile(mode="w", dir=scratch) as tmp:
        json.dump(data, tmp, sort_keys=True, indent=2)
        tmp.write("\n")
        tmp.flush()
        os.link(tmp.name, path)


def generate(work, n):
    rng = random.Random(42)
    dna = b"ACGT" * 64
    counts = Counter()
    left, right = [], []
    for mate, records in [(1, left), (2, right)]:
        for i in range(1, n + 1):
            seq = rng.randbytes(150).translate(dna)
            records.append(b"@r%d/%d\n%s\n+\n%s\n" % (i, mate, seq, b"I" * 150))
            counts["gc_bases"] += seq.count(b"G") + seq.count(b"C")
    for name, records in [("1", left), ("2", right),
                          ("a", [r for i, r in enumerate(left, 1) if i % 7]),
                          ("b", [r for i, r in enumerate(right, 1) if i % 5][::-1])]:
        with (work / (name + ".gz")).open("xb") as f:
            f.write(gzip.compress(b"".join(records), compresslevel=1, mtime=0))
    for name in ["x.sizes", "y.sizes"]:
        with (work / name).open("x") as f:
            for i in range(8000):
                print(f"ctg{i:06d}\t5000", file=f)
    ref = rng.randbytes(4 * n).translate(dna)
    with (work / "ref.fa").open("xb") as f:
        f.write(b">1\n")
        for i in range(0, len(ref), 60):
            f.write(ref[i:i+60] + b"\n")
    with (work / "calls.vcf").open("xb") as f:
        f.write(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for i in range(2 * n):
            base = ref[2*i:2*i+1]
            alt = b"A" if base != b"A" else b"T"
            f.write(b"1\t%d\t.\t%s\t%s\t.\t.\t.\n" % (2*i+1, base, alt))
    return left, right, counts["gc_bases"]


def verify_pair(work, truth):
    left, right, _ = truth
    n = len(left)
    a = {i for i in range(1, n + 1) if i % 7}
    b = {i for i in range(1, n + 1) if i % 5}
    expected = [a & b, a & b, a - b, b - a]
    orders = []
    for name, ids, records in zip(["p1", "p2", "u1", "u2"], expected,
                                  [left, right, left, right]):
        order = []
        with gzip.open(work / (name + ".gz"), "rb") as f:
            for header in f:
                i = int(header[2:].split(b"/")[0])
                body = header + f.readline() + f.readline() + f.readline()
                require(1 <= i <= n and body == records[i-1], f"{name} read {i} changed")
                order.append(i)
        require(len(order) == len(ids) and set(order) == ids, f"bad {name} membership")
        orders.append(order)
    require(orders[0] == orders[1], "paired output out of sync")


def run_case(exe, case, args, data, truth):
    n = args.pairs
    actions = {
        "validate": ["fastx", "validate", "-i", data / "1.gz", "-I", data / "2.gz",
                     "--format", "json"],
        "ref": ["check", "ref", data / "ref.fa", data / "calls.vcf", "--format", "json"],
        "contigs": ["check", "contigs", data / "x.sizes", data / "y.sizes"],
    }
    with tempfile.TemporaryDirectory(dir=data) as dest:
        work = Path(dest)
        if case.startswith("pair"):
            action = ["fastx", "pair", "-i", data / "a.gz", "-I", data / "b.gz",
                      "-o", "p1.gz", "-O", "p2.gz", "-u", "u1.gz", "-U", "u2.gz",
                      "--chunk-records", "4096", "--partitions", "64",
                      "--max-memory", "2M" if case == "pair_spill" else "256M"]
        else:
            action = actions[case]
        cmd = ["time", "-f", "%M", "-o", "rss", exe, "-j", str(args.threads), *action]
        start = time.perf_counter()
        p = subprocess.run(cmd, cwd=work, capture_output=True, timeout=300,
                           env=dict(os.environ, RUST_LOG="info", OMP_NUM_THREADS="1"))
        seconds = time.perf_counter() - start
        log_text = p.stderr.decode()
        require(p.returncode == 0, log_text)
        spilled = 0
        if case.startswith("pair"):
            verify_pair(work, truth)
            size = re.search(r"(\d+) compressed bytes spilled", log_text)
            spilled = int(size.group(1)) if size else 0
            require((spilled > 0) == (case == "pair_spill"), "unexpected join strategy")
            require(not list(work.glob("genorush-pair-*")), "spill directory left behind")
        elif case == "contigs":
            require(b"All files agree" in p.stdout and p.stdout.count(b"8000") >= 2,
                    "incorrect contig comparison")
        elif case == "validate":
            require(json.loads(p.stdout) == dict(status="ok", reads=2*n, pairs=n, bases=300*n,
                    min_length=150, max_length=150, n_bases=0, gc_bases=truth[2]), "wrong counts")
        else:
            result = json.loads(p.stdout)
            require(result["status"] == "ok" and result["matched"] == result["records"] == 2*n,
                    "wrong REF counts")
        return dict(verified=True, seconds=seconds, peak_kib=int((work / "rss").read_text()),
                    compressed_spill_bytes=spilled, timestamp=stamp())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--baseline", type=Path, help="optional pre-index GenoRush for check contigs")
    ap.add_argument("--pairs", type=int, default=50000)
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()
    require(20000 <= args.pairs <= 150000 and 1 <= args.threads <= 8 and args.rounds > 0,
            "use 20000..150000 pairs, 1..8 workers and positive rounds")
    limit = 4 << 30
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    cap = min(x for x in [soft, hard, limit] if x != resource.RLIM_INFINITY)
    resource.setrlimit(resource.RLIMIT_AS, (cap, hard))
    exe = args.binary.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    cases = [(k, k, exe) for k in ("validate", "ref", "pair_memory", "pair_spill", "contigs")]
    if args.baseline:
        cases.append(("baseline_contigs", "contigs", args.baseline.resolve(strict=True)))
    config = dict(pairs=args.pairs, threads=args.threads, sha256=fingerprint(exe),
                  baseline=fingerprint(args.baseline) if args.baseline else None,
                  script=fingerprint(Path(__file__)), seed=42)
    manifest = out / "manifest.json"
    with tempfile.TemporaryDirectory(dir=out) as staging:
        data = Path(staging)
        if manifest.exists():
            require(json.loads(manifest.read_text()) == config, "settings changed, use a new output")
        else:
            save(manifest, config, data)
        log("generating deterministic data", config)
        truth = generate(data, args.pairs)
        rows = {name: [] for name, _, _ in cases}
        for rep in range(1, args.rounds + 1):
            for name, case, binary in (cases if rep % 2 else reversed(cases)):
                path = out / f"{name}-{rep}.json"
                if path.exists():
                    result = json.loads(path.read_text())
                    require(result["verified"] and result["config"] == config and
                            result["name"] == name and result["round"] == rep, "bad checkpoint")
                else:
                    result = run_case(binary, case, args, data, truth)
                    result.update(config=config, name=name, round=rep)
                    save(path, result, data)
                    log("verified", name, rep, round(result["seconds"], 6))
                rows[name].append(result)
    print("case\trounds\tmedian_seconds\tmin_seconds\tmax_rss_KiB\tmax_spill_bytes")
    for name, runs in rows.items():
        secs = [r["seconds"] for r in runs]
        print(name, len(runs), f"{statistics.median(secs):.6f}", f"{min(secs):.6f}",
              max(r["peak_kib"] for r in runs), max(r["compressed_spill_bytes"] for r in runs),
              sep="\t")


if __name__ == "__main__":
    main()
