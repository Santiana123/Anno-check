# Anno-check

**用 RNA-seq 和 Iso-Seq 证据批量审核植物基因结构。** Linux 命令行生成校正后的 GFF3、逐位点证据表和离线审核页。可选的 Codex Skill 使用同一套程序，能解释证据冲突、协助手调外显子，并把人工决定应用到注释。

[下载 v1.3.0](https://github.com/Santiana123/Anno-check/releases/tag/v1.3.0) · [快速安装](#快速安装) · [反复误判案例](docs/review-cases.md) · [真实案例](#四个真实案例) · [数据与判据](docs/methods.md) · [安装 Skill](#安装-skill) · [English guide](docs/english.md)

![Anno-check 人工审核界面，显示七组 RNA 覆盖、FLNC、前后结构及精确剪接支持](docs/images/review.png)

蓝色为对照，绿色为当前模型。粗块表示 CDS，细块表示 UTR。RNA 轨道默认共用纵轴。取消勾选可以分别缩放各组织。左侧显示可见区间的分箱峰值。图中案例来自实际审核，坐标已平移，样本和基因已匿名。下方的运行示例使用独立合成数据。

## 反复校正后，哪里还容易出错？

**同一条剪接链，短 CDS 却得了更高的分。** 一个负链案例的 11 个外显子和终止位点完全相同。把起点移到内部，CDS 从 1,404 bp 变成 558 bp，部分弱连接也随之退出编码区评分。新版将这种同框截短单列提示，留给人工判断。

![同框内部起始导致 CDS 截短，蓝色为旧候选，绿色为核定的完整读框](docs/images/internal-start.png)

另一个案例中，同一个 1,842 bp CDS 后面多挂了 5 个外显子。把邻基因一起放进窗口后，两个模型可以分别保留。[查看两例的判据、原始计数和边界图](docs/review-cases.md)。

## 先判断新外显子有没有足够支持

v1.2 的新运行会将原注释与每条候选并排比较。先看**外显子命中率和局部峰召回率**。前者低，常见于多画了一段低覆盖 UTR。后者低，需要检查漏掉的外显子、邻基因或其他异构体。再展开逐组织计数，核对新增区、CDS 和剪接两侧的深度。Iso-Seq 覆盖充分时与 RNA-seq 各占一半，浅测序时自动降低 Iso-Seq 权重。只有相近且通过初筛的结构才优先比较 CDS 长度。

![合成示例中原模型与候选的覆盖分母和组织证据](docs/images/quality.png)

[评分、分流和已知限制](docs/methods.md#逐碱基比较)。旧审计没有逐碱基统计，需从 BAM 重新运行才能使用新评分。更新前先导出投票，用原审计应用，再将已确认的 ID 放入保护名单。不同运行之间方案编号可能变化。

## 已经有旧版结果？直接更新审核页

安装 v1.3.0 后，使用原来的 audit.json 即可离线重建页面和分组表。无需 BAM。新目录 rebuilt 应为空，原来的投票表可在新页面导入。

~~~bash
anno-check view --audit audit/audit.json --out rebuilt
~~~

**先看 priority.tsv**。新版默认打开优先队列，顶部单列全部未决数。审批仍按原运行编号与原始输入核验。view 只对旧候选分组。若需重新计算边界或启用保守模式，请在新目录执行 run。

| 分组 | 处理方式 |
|---|---|
| 自动采纳 | 检查 operations.tsv 的 auto 动作。重叠退回的候选进入优先队列 |
| 优先人工复核 | priority.tsv 包含有较强跨接和编码区证据的结构变化、需要核对的人工版本和写出冲突等 |
| 低优先级抽查 | sample.tsv 中按组织、深度、类型抽查，特别关注竞争剪接 |
| 建议保留原状 | retain.tsv 包含受保护模型、无可选结构、弱支持保留内含子等。仍可回查证据 |

后三组相加等于本轮全部未决项。分组不替用户投票。明确指定保护的 ID 在 scan.tsv 单列。详见[分组和保守模式](docs/methods.md#四级分流与保守模式)。

![新版分组导航与剪接证据，使用合成示例](docs/images/triage.png)

## 快速安装

建议 Linux 或 Windows 的 WSL2，Python 3.11 及以上。终端环境需有 git、pip、venv。也可以下载 [源码 ZIP](https://github.com/Santiana123/Anno-check/archive/refs/heads/main.zip) 解压，进入项目根目录。

~~~bash
git clone https://github.com/Santiana123/Anno-check.git
cd Anno-check
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
anno-check --version
~~~

### 三分钟示例

在仓库根目录创建两条已注释基因、一处未注释转录区及索引齐全的合成 BAM。每次运行请使用新的输出目录。

~~~bash
python tests/demo.py demo
anno-check run --ref demo/ref.fa --gff demo/genes.gff3 \
  --iso demo/iso.bam --rna leaf=demo/leaf.bam \
  --rna flower=demo/flower.bam --novel --out example
cat example/summary.json
python tests/check.py
~~~

预期有 2 项自动调整、1 项待人工复核。第一条的 UTR 延长，CDS 仍为 399 bp。第二条的 CDS 从 399 增至 519 bp。未注释转录区等待选择。重复运行时更换 example 目录名。

### 运行自己的数据

使用同一组装版本的参考 FASTA、GFF3、已比对的 FLNC BAM 和至少一份 RNA-seq BAM。所有 BAM 都需按坐标排序和建立索引。示例中的 leaf、flower 可以替换为组织或时期名。生物学重复可按组织预先合并。未安装 GSAman 也可以运行。

~~~bash
anno-check run --ref genome.fa --gff genes.gff3 \
  --iso aligned.flnc.bam \
  --rna leaf=leaf.bam --rna flower=flower.bam \
  --min-cds 150 --novel --threads 2 --out audit
~~~

可选 `--conservative` 增加双端同一分子、外延连续性、原剪接链比较和 CDS 保护条件。可选 `--protect protected.txt` 接收需要原样保留的转录本 ID，每行一个，不加表头。它们不参与候选写入，ID 拼写错误会中止。

可追加 `--gsaman genes.gff3.gsaman.GxfDb` 只读对照 GSAman 的 GXF 数据库，也可以传入导出的标准 GFF3。请确认使用的是含实际人工修改的文件。有些同名 .gsaman 文本仅保存初始导入内容。

首次建议追加 `--region Chr2:100000-200000 --review-only`，查看小范围结果。区域选项限制扫描范围，输出仍保留完整注释。默认假定 FLNC 的比对方向与转录方向一致，反向文库可用 `--flip-iso`。

## 人工复核与导出

1. 双击 audit/review.html 打开离线页面。远程服务器只需下载这一个 HTML 即可查看。点击过滤器“待人工复核”，用左右键切换位点，双击轨道居中放大，按住左键拖动平移。普通滚轮翻页，Ctrl 加滚轮向上缩小、向下放大。黄虚线保留最后一个坐标。
2. 查看外显子是否贴合峰形，比较主剪接与竞争剪接的片段数，核对跨完整 CDS 的长读数。选择方案后点“采用方案 #编号”，或选“保留原状”“待复核”。
   默认自动跳到当前筛选中下一条未手动处理的待复核项。取消勾选“自动下一项”即可停留。手动选择“待复核”仍计入未决总数。
3. 如需手动校正，展开“坐标与手工校正”，输入如 `101-230,401-920` 的 1-based 闭区间。反链也按基因组坐标升序。修改外显子后，若需重新预测读框，清空 CDS 栏，再按“记录手工坐标”。
4. 点“导出复核表”，将文件复制到服务器并命名为 votes.tsv。浏览器暂存独立于文件，换浏览器前先导出。

~~~bash
anno-check apply --ref genome.fa --gff genes.gff3 \
  --audit audit/audit.json --decisions votes.tsv --out curated
~~~

apply 校验运行编号、输入文件摘要、父子层级、坐标、CDS 连续性与 phase。它不需要重新扫描 BAM。**使用原始输入 GFF3**。未投票项沿用本次运行的默认决定。想逐项批准可在首次 run 时指定 --review-only。

| 文件 | 用途 |
|---|---|
| final.gff3 | 本次已应用结果，原有未修改、无表达和受保护模型保留 |
| coding.cds.fa / coding.pep.fa | 完整且达到长度要求的编码序列及蛋白，长度包含终止密码子，蛋白去掉末尾星号 |
| qc.tsv / summary.json | 全部转录本的读框状态、汇总和 GFF3 摘要 |
| duplicate_cds.tsv | 全文件跨基因同链 CDS 坐标完全相同的组，含未改动邻居。结合 ID 和 UTR 核查后决定是否归档 |
| quality.tsv / libraries.tsv | 原注释与每个候选的覆盖指标、逐轨道命中 bp 和轨道顺序 |
| triage.tsv / priority.tsv / sample.tsv / retain.tsv | 首选分组总表和三份互斥未决清单，不能直接当作投票表 |
| needs_review.tsv / operations.tsv | 待审记录、逐项决定及生效坐标 |
| scan.tsv / candidates.tsv / junctions.tsv | 扫描范围、各备选结构、分组织剪接片段数 |
| audit.json / review.html | 用于回写的证据包、可单独打开的交互页 |
| manual_comparison.tsv | 提供 GSAman 数据时的人工差异 |

## 四个真实案例

### 1　UTR 延长

正链 3′ 端向右延长 69 bp。1,278 条 FLNC 具有相同剪接链，其中 161 条到达新右端。CDS 仍为 2,784 bp。看蓝绿两条轨道的最右端。

![UTR 延长前后](docs/images/utr.png)

### 2　UTR 剪接

两端的 UTR 增加了剪接结构。60 条长读支持所选整链，54 条覆盖完整 CDS。1,830 bp 编码区不变。

![UTR 剪接前后](docs/images/splice.png)

### 3　负链 CDS 延长

按负链拼接后重找起始密码子。CDS 从 1,485 bp 延至 1,707 bp，增加 222 bp，保留原终止位置。注意负链 5′ 端朝右。

![负链 CDS 延长](docs/images/cds.png)

### 4　更长读框为什么被退回

12 条 FLNC 具有相同剪接链，只有 1 条真正跨过外延段中的 234 bp 读框。审核者退回到 147 bp 模型，按本项目 150 bp 下限归档。该例说明需要分别统计整链、端点与跨 CDS 支持。

![越界方案与退回模型](docs/images/boundary.png)

这些图记录了人工选择与真实覆盖情况。命令行的独立启发式规则不能保证复现所有人工判断。参数、局限和建议验证方式见 [方法说明](docs/methods.md)。

## 安装 Skill

在项目根目录执行下列命令。脚本将技能和同版本程序一起复制到本机 Codex 技能目录。已有同名技能时先将旧版移至技能目录外备份，再安装。只升级 CLI 不会更新 Skill 附带的程序。也可在 [Releases](https://github.com/Santiana123/Anno-check/releases) 下载独立 Skill 压缩包，解压后将整个 anno-check 文件夹放入 ~/.codex/skills/。

~~~bash
python install_skill.py
~~~

重新打开 Codex 会话后可直接提出需求。

> $anno-check 请检查 audit 目录，按影响 CDS、竞争剪接、端点证据不足分组，先展示最值得人工复核的例子。

> $anno-check 用我导出的 votes.tsv 生成新 GFF3，检查所有 Parent、phase 和翻译，保留未批准的原模型。

只在本地查看结果可直接打开 HTML。若云端代理可以访问获准的 audit.json，也能重建独立审核页。原始 BAM、数据库和 GFF3 可以留在计算服务器。请把数据访问权限限制在授权范围内。项目本身不向外上传数据，不要求模型 API 密钥。
