# 用 `fastx validate` 盘点 FASTQ

整理旧数据时，可以在合并、恢复或抽样前运行一次。每个输入只读一遍，汇总写到标准输出，
诊断信息写到标准错误。程序不改写输入。

```bash
genorush fastx validate -i reads.fq.gz
genorush fastx validate -i R1.fq.gz -I R2.fq.gz --format tsv
genorush fastx validate -i - --interleaved --strict-bgzf --format json
```

## 检查范围

- 要求非空、每条读段四行。第一行以 `@` 开头且有 ID，第二行序列非空，第三行以
  `+` 开头。序列和质量行都只接受 ASCII 33–126，长度必须一致。暂不支持多行折叠，
  不限定核苷酸字母表或 Phred 编码偏移。
- 双端输入要同时读完，交错输入要按 R1、R2 交替。按空白分隔取首个 ID，去掉尾部
  `/1` 或 `/2` 后逐对比较。有方向标记时会检查斜杠后缀和 `1:N:0:ACGT` 等 CASAVA
  字段是否与所属端相符。允许没有方向标记。此处只检查逐位置配对，不检查全局 ID 唯一性。
- 自动识别明文和 gzip，检查各压缩成员及校验值。普通解压无法发现整个末尾成员丢失。
  `--strict-bgzf` 要求每个输入都是 BGZF，逐块核对声明大小，并验证末尾 EOF 标记。
  支持中间有空块的拼接数据。见 [SAM 规范第 4.1 节](https://samtools.github.io/hts-specs/SAMv1.pdf)。

## 如何读报告

默认 `text` 每项一行，`tsv` 含表头及一行结果，`json` 输出一个对象。
`reads` 为所有单条读段的总数，`pairs` 为完整读段对数，单端模式为 0。
`bases` 为总碱基数，`min_length` 和 `max_length` 为最短、最长读长，单位 bp。
`gc_bases` 计 G 和 C，`n_bases` 计 N，均忽略大小写，便于批量汇总后按需计算比例。

退出码 0 表示通过，1 表示数据或运行错误，命令行解析错误返回 2。遇到首个问题会停止，
失败报告中 `status=error`，计数只覆盖已经通过的完整记录或完整读段对。若报告无法写出，
仍需依靠退出码识别失败。截断时参见[恢复](rescue.md)，顺序打乱时参见[配对](pair.md)。
