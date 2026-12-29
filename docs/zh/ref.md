# 用 `check ref` 核对变异参考序列

两个组装即使序列名称和长度相同，也可能在变异位置上有差异。先用
[check contigs](contigs.md) 核对字典，再用本命令逐条核对实际碱基。

```bash
genorush check ref genome.fa calls.vcf.gz
genorush check ref -r genome.fa.gz -i calls.bcf --format json
genorush check ref -r genome.fa -i - --max-examples 5 --format tsv
```

支持明文、gzip 和 BGZF，最多一路通过标准输入读取。按内容区分 VCF 和 BCF。
文本 VCF 按表头核对必需列和样本列数量，拒绝空字段，防止末行在 REF 后截断仍通过。
直接读取 FASTA，以标题的首个字段为序列名，拒绝重名或空序列。忽略旧索引，把参考
序列保存在内存中，每个碱基约一字节，另有内存分配开销。哺乳动物全基因组要预留数 GiB。
变异可以乱序，序列名需要精确匹配。

每行只计一次，包括多等位和符号型 ALT。从 1 起算的 POS 开始，按 REF 全长逐碱基
比较，忽略大小写，N 仅匹配 N。插入和删除要包含锚碱基。符号型变异只检查 REF，
不根据 END 或 SVLEN 延伸范围，不做规范化，也不判断 ALT 或基因型是否正确。
见 [VCF 规范](https://samtools.github.io/hts-specs/VCFv4.5.pdf)。

## 统计口径

汇总包含状态 `status` 和已解析总记录数 `records`。按下面的优先级，每条记录只进一类。

1. `invalid_ref` 表示 REF 缺失或含 A/C/G/T/N 以外的字符。
2. `unknown_contig` 表示 FASTA 中缺少对应序列。
3. `out_of_bounds` 表示 POS 为 0 或 REF 范围越界。
4. `mismatched` 表示参考碱基不同。
5. `matched` 表示完整匹配。

默认在标准错误列举前 10 个异常，`--max-examples 0` 只汇总，仍检查全部记录。
支持 `text`、`tsv` 和 `json` 报告。解析或读取错误会中断检查，此时只统计已完成的记录。
至少一条且全部匹配才返回 0。空输入、发现差异或运行错误返回 1，命令行解析错误返回 2。
结果只代表被核查的位置，不能据此证明参考全基因组完全相同。
