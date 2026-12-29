# Reproducible benchmark · 可复现基准测试

Run on Linux with Python 3.9 or newer and GNU time on PATH. The generator uses
only the Python standard library. Build a release binary and use a new result
directory for each configuration.

```bash
cargo build --release --locked
python3 benchmarks/run.py target/release/genorush target/bench-060 --pairs 50000 --threads 2 --rounds 9
```

To compare contig lookup with the pre-index implementation, build commit
`21a2ae5` in a separate checkout with the same compiler and profile. Add
`--baseline "$BASELINE_BINARY"` to the Python command with a fresh output
directory. The old binary must already support `check contigs`. It is only
run for that case. The script alternates the case order between rounds.

## Workloads and checks

| Case | Input at default scale | Verification outside the timer |
|---|---|---|
| validate | 50,000 aligned 150 bp pairs, two gzip inputs | Counts, lengths, GC and N compared to generation totals |
| ref | 200,000 bp wrapped FASTA, 100,000 matching single-base VCF rows | Every record matched |
| pair_memory | Omit R1 indices divisible by 7 and R2 indices divisible by 5, reverse R2 | Compare every byte, set membership and mate alignment, require in-memory join |
| pair_spill | Same input, 2 MiB waiting budget instead of 256 MiB | Same checks, require disk join and cleanup |
| contigs | Two identical dictionaries of 8,000 contigs | Both counts and a successful comparison |

Seed 42 generates synthetic A/C/G/T bases, unique numeric IDs and constant
quality. Indices start at 1. Pair runs use 64 partitions, batches of 4,096 and
four separate gzip outputs. The workloads are synthetic and the reference case
is deliberately small. They measure regression on this workload. Full genomes,
long reads, different quality entropy and other storage devices need their own
measurements.

The table reports elapsed seconds including startup and I/O, maximum child
RSS in KiB from GNU time and the largest sum of compressed partition sizes
in bytes. The latter excludes filesystem overhead and final outputs. No
cache eviction or warm-up is assumed. The script limits virtual memory to
4 GiB per process or a lower inherited limit. Each verified run gets its own
JSON checkpoint. Repeating the same command resumes completed runs without
overwriting them. Changing the executable, script, baseline or settings
requires another results directory. Increasing the round count is supported.

## Example run for 0.6.0

Linux x86-64, Rust 1.98.1, release profile, Python 3.13.5, two workers,
50,000 source pairs, nine rounds on a shared host. All 54 case runs passed
verification. Times include the GNU time wrapper and process startup.
The values are workload-specific and small timings are sensitive to host load.

| Case | Median ms | Minimum ms | Maximum RSS KiB | Compressed spill bytes |
|---|---:|---:|---:|---:|
| validate | 131.455 | 130.209 | 4,416 | 0 |
| ref | 11.479 | 10.766 | 4,276 | 0 |
| pair_memory | 552.992 | 490.339 | 44,768 | 0 |
| pair_spill | 1,143.659 | 1,023.247 | 29,964 | 5,067,312 |
| contigs | 6.723 | 6.297 | 6,616 | 0 |
| baseline_contigs (21a2ae5) | 375.930 | 368.471 | 5,028 | 0 |

## 中文说明

在 Linux 上用 Python 3.9 以上版本和 GNU time 运行。输入全部由固定种子 42 生成。
合成数据覆盖双端盘点、逐位点核对、失步读段的内存和落盘配对，以及大量序列名称比较。
每轮交换执行顺序。可选旧版只对比 contig 查询，基线与候选需要使用相同编译环境。

程序单独校验输出，计时包括进程启动和读写，排除数据生成与校验。表中依次为轮数、
耗时中位数和最小值（秒）、最大进程常驻内存（KiB）、最大分区压缩字节总量。
等待记录预算和进程内存分开统计。真实数据的质量分布、长度和磁盘速度会影响结果。

每轮通过后保存 JSON 检查点。相同参数再次执行时复用已核实的结果，可增加轮数。
更改程序、基线或输入参数时另选结果位置。仅在本地 Linux 运行此基准。
