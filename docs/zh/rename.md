# `fastx rename` / `gff rename`：设计与实现原理

对应源码：`src/common/rename.rs`、`src/fastx/rename.rs`、`src/fastx/mod.rs`、`src/gff/rename.rs`、`src/gff/mod.rs`、`src/io_utils.rs`。

## 来源

这个命令是对 SVLearn 论文代码仓库中
[`ChangeChrNameInFaOrGff.py`](https://github.com/yangqimeng99/svlearn-paper-code/blob/main/scripts/ChangeChrNameInFaOrGff.py)
的重写：给定一张两列的映射表（`新名字  旧名字`），把 FASTA 或 GFF 文件里的染色体
/contig/序列名替换掉。这是个很小的工具，但几乎是所有比较基因组学/SV 流程的常见
第一步（把 `NC_019458.2` 这类 accession 名字对齐成 `1`、`2`、`X` 这类简短展示名），
所以它被选作本项目整体架构的参考实现。

## 命令形态

```
genorush fastx rename <FILE> -n <NAME_MAP> -o <OUTPUT>
genorush gff   rename <FILE> -n <NAME_MAP> -o <OUTPUT>
```

原始 Python 脚本用一对 `--fa`/`--gff` 标志来选择格式。这里格式信息被编码进了
**类别**（`fastx` 还是 `gff`）本身：两个很薄的叶子命令（`fastx::rename`、
`gff::rename`）各自提供一个逐行转换闭包，共用同一套引擎
（`common::rename::run`）。这是本项目里以后所有 `<类别> <动作>` 命令都会遵循的
模板——直接看 `src/fastx/mod.rs` / `src/gff/mod.rs` 就能看到这个模式：一个类别
模块持有一个 `clap::Subcommand` 枚举和一个 `run()` 分发函数；每个叶子命令单独
一个文件，可复用的逻辑都放进 `common::`。

## 行为约定（从 Python 脚本移植，已逐字节校验一致）

映射文件（`-n/--name`）：每行两列，用空白分隔，格式为 `新名字 旧名字`，整体读入
一个 `HashMap<旧名字, 新名字>`。

FASTA 转换逻辑：对于以 `>` 开头的 header 行，取第一个以空白分隔的 token，去掉开头
的 `>`，去映射表里查。查到了就写 `>{新名字}`——**注意第一个 token 之后的序列描述
信息会被丢弃**，这是完全照搬原脚本 `line.split()[0][1:]` 的行为（这个设计本身
是否合理见仁见智，但这里追求的是和被替代工具逐字节一致，而不是重新设计）。查不
到就写 `>{旧名字}`（同样丢弃描述信息）。非 header 行原样透传（经过下面说的 trim
处理）。

GFF 转换逻辑：注释行（`#...`）原样透传。数据行按第一个 tab 切分；如果第一列在
映射表里，整行重写为 `{新名字}\t{剩余部分}`。**即使剩余部分为空（行本身不完整/
格式有问题），也总是写成 `{新名字}\t{剩余部分}` 这个形式**——因为这正是 Python
的 `'\t'.join(LineList[1:])` 在 `LineList` 只有一个元素时的结果：一个空字符串，
前面还是带着那个 tab。`src/gff/rename.rs` 里特意保留了这个怪癖并加了注释说明
原因，免得以后有人把它当 bug "修掉"，反而破坏了行为一致性。

每一行在处理前都会用 `.trim()`（两端）处理一次，对应 Python 的 `line.strip()`。
这意味着序列行开头的空白、CRLF 文件的行尾 `\r` 都会被去掉——这也是继承自原脚本
的行为，不是新加的设计。

### GFF3 序列声明

GFF3 含 `##sequence-region` 或内嵌 FASTA 时，可给 `gff rename` 加
`--sync-regions`。程序使用同一张映射表更新指令中的序列名和 FASTA 标题 ID。
除原有首尾去空白处理外，保留坐标、属性、标题描述和序列行。默认仍兼容原脚本。
改名后可用 [check contigs](contigs.md) 与新参考对照。

## 本实现刻意偏离原脚本的地方

原脚本有一个静默 bug 和一个平台可移植性问题，没必要照搬：

1. **`--fa` 和 `--gff` 都不传**：Python 脚本会读入输入文件，但两个 `if` 分支都
   不会触发，于是静默生成一个空输出文件。`common::rename` 从设计上就不存在这种
   歧义——**类别**（`fastx` 还是 `gff`）本身就是格式选择器，不存在"格式未指定"
   这种状态。

2. **靠 `less` 支持 gzip**：原脚本用的是
   `os.popen(f'less {input}').readlines()`。这种方式只有在机器上的 `less` 配了
   `lesspipe` 时才能透明解压 `.gz`，是一条用未转义文件名拼出来的 shell 命令（对
   刻意构造的路径存在注入风险），而且在 Windows 上根本不存在这套机制。
   `io_utils::open_reader` 改成读取文件头两个字节判断 gzip magic number
   （`1f 8b`），如果匹配就用 `flate2::read::MultiGzDecoder` 包一层——用
   `Multi` 而不是普通的 `GzDecoder`，是因为 bgzip 压缩的参考基因组文件本质上是
   合法的**多 member 拼接** gzip 流，用单 member 解码器会在第一个 block 后悄悄
   截断。判断依据是内容而不是扩展名，所以一个没有 `.gz` 后缀但实际是 gzip 的流
   照样能正常处理。输出路径以 `.gz` 结尾时会自动 gzip 压缩——这是原脚本完全没有
   的功能（`click.File('w')` 只会写纯文本）。

## 并行处理模型

这里的逐行转换是天然可并行的：每一行输出只依赖它自己对应的输入行，以及那份
只读、共享的映射表——不依赖相邻行，也没有任何跨行状态。`common::rename::run`
直接利用了这一点：

1. 一次读入最多 `--chunk-lines`（默认 200,000）行，存进 `Vec<String>`。
2. 把这批行按线程数切成若干**连续**的组，每个 rayon 任务把自己那组转换后的
   内容直接追加进一个属于自己的字节缓冲区。`rayon` 的 `collect` 无论内部怎么
   把任务切给各个线程，最终都会保持和输入一致的顺序，所以这些缓冲区回来时
   就是有序的，不需要额外的重排步骤。
3. 这些缓冲区直接就是 `BlockWriter` 拿去并行压缩的"块"，重复直到文件读完。

第 2 步是和"显而易见的写法"分道扬镳的地方。那种写法是：把每一行转换成一个
`String`，收集起来，再拼接——每行分配一次，每行拷贝两次。写进属于任务自己的
缓冲区，则是**每组**才分配一次：不需要改的行就是一次 `memcpy`，需要改的行也
不过是几次追加。中间还试过返回 `Cow<str>`，这条路值得记下来作为反面教材——它
只能让"原样透传"的行省掉分配，所以在一份 seqid 全都在映射表里的 GFF 上（每行
都要重写），实测比它取代的 `String` 版本还**慢了约 11%**。缓冲区方案在两个方向
上都赢，因为它根本不关心这一行有没有变。

transform 的签名也由此而来：`Fn(&str, &HashMap<..>, &mut Vec<u8>)`，而不是返回
一行内容。是没那么好看，但这也是 `fastx/rename.rs` 和 `gff/rename.rs` 里那些
格式相关代码追加字节而不是拼字符串的原因。

分块存在的理由只有一个：**限定内存占用**。一份全基因组 FASTA 可能有几千万行；
不分块的话要么整份文件都得放进内存里的 `Vec<String>`，要么就得承受一个完全流式
并行迭代器带来的复杂度。分块是个简单的折中方案——峰值内存是
`O(chunk_lines)`，跟文件大小无关，而只要块足够大，`rayon` 每个任务的调度开销
相对逐行处理的实际工作量就可以忽略不计。

`-j/--threads`（`src/main.rs` 里的全局参数）在程序启动时设置一次 `rayon` 全局
线程池大小；默认值 `0` 表示"用满所有逻辑核心"，这也是 `rayon` 自身的默认行为。

### gzip 输出也是并行的

上面并行化的是**转换**这一步——计算每行输出的具体内容。写出这部分内容，如果
目标路径以 `.gz` 结尾，是另一个独立的问题，不特意处理的话会有自己的单线程
瓶颈——这是在 `fastx sample` 上踩坑之后才发现的（完整经过见
`docs/zh/sample.md` 里 `BlockWriter` 那一节——一份 57+59 GB 的真实数据集，
`-j` 实测完全不起作用，因为压缩不管开多少线程都只在一个线程上跑）。
`common::rename::run` 出于同样的原因迁移到了 `io_utils::BlockWriter`：每一批
转换完的行会按 `rayon::current_num_threads()` 切成若干组
（`lines_into_blocks`，见 `common/rename.rs`），并行压缩成各自独立的 gzip
member，而不是持续写进同一个长期存活的 `GzEncoder`。对明文输出来说这个改动
没有影响（没有压缩这一步可以并行）；但对大型参考基因组的 gzip 输出来说，
现在 `-j` 在写出这一侧也是真正在干活的，不只是转换那一侧。

## 实测结果

用真实的 Python 脚本（不是重新推导它的逻辑，而是实际拉取并执行了这个脚本）在
带描述信息的 FASTA、带注释行和未匹配 contig 的 GFF、以及 gzip 输入输出等场景
下做了对比：所有测试场景输出都逐字节一致（`diff` 无差异）。这个对比不再是
一次性的了——`tests/rename_parity.rs` 会拿二进制的输出和该脚本产出的、提交在
`tests/data/rename/` 下的结果做比对，输入覆盖了上面契约里的每一条规则。

在一份 112MB、190 万行的合成 FASTA（29 条染色体）上，Python 脚本耗时约 5.9 秒，
本工具远低于 1 秒——这个差距主要来自 Python 的 `os.popen`/`less` 子进程开销和
解释器逐行处理的成本，而不是改名逻辑本身。

从"每行一个 `String`"改成"每任务一个缓冲区"（见上）的收益，在一份 311MB、
510 万行的 FASTA 和一份 319MB、500 万行的 GFF 上实测，两个版本交替运行 9 次取
最小值，每次都校验过输出逐字节一致：

| | 改造前 | 改造后 | |
|---|---|---|---|
| FASTA，明文 → 明文 | 0.77 s | 0.58 s | −24% |
| FASTA，明文 → gzip | 3.74 s | 3.38 s | −10% |
| FASTA，gzip → gzip | 4.24 s | 3.90 s | −8% |
| GFF，明文 → 明文 | 0.90 s | 0.57 s | −36% |
| GFF，每一行的 seqid 都要重写 | 0.89 s | 0.59 s | −33% |
| GFF，没有任何 seqid 在映射表里 | 0.86 s | 0.62 s | −27% |

明文 FASTA 这一场景的峰值内存也从 59 MB 降到 35 MB——中间那层 `Vec<String>`
没有了。gzip 那几行变化较小是因为压缩本身占了大头；反过来说，它们之所以还能
动，正是因为逐行处理这部分缩得足够多。

## 如何扩展这个模式

要新增一个类似 `<类别> rename` 的命令：

1. 如果转换逻辑是逐行、无状态的（就像这里一样），把它写成
   `Fn(&str, &HashMap<String, String>, &mut Vec<u8>)`——把结果追加进给定的
   缓冲区，而不是返回新的一行（如果共享状态不是名字映射表，可以进一步泛化
   `common::rename::run` 的签名），然后直接复用
   `common::rename::run`——具体写法可参考 `src/fastx/rename.rs` 和
   `src/gff/rename.rs`，大约 15 行代码。
2. 如果转换需要的是记录级别（而不是行级别）的结构——比如任何要处理完整
   FASTA/FASTQ 记录的场景——参考 `docs/zh/sample.md`：`common::fastq` 建模了
   4 行一组的 FASTQ 记录，同样的"分块 + `rayon::par_iter`"策略可以用在记录粒度
   上。
