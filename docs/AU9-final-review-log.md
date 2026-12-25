# AU9 终稿审核日志

## 终稿文件

- 本地最终 GFF3：`D:/Codex/AU9_优先复核已审/AU9.final.gff3`
- 同目录同时保留 `final.cds.fa`、`final.pep.fa`、`qc.tsv`、`scores.tsv`、`overlap.tsv`、`duplicate_cds.tsv`、`vs.RefAnno.tsv` 和 `review_history.json`
- 终稿 SHA-256：`84146ad86ca60dc6160af430d22da72f998eae315e9e9e02b3e518b9a25de5c6`
- 原始 RefAnno 固定为 `D:/博士研究/1. Pangenome/人工矫正注释/AU9.gff3`

## 结果摘要

- 转录本总数：21,560
- 通过当前序列 QC：21,560
- CDS 小于 150 bp：0
- 重复 CDS：0
- 相对原始 RefAnno 的变化：UTR 调整 3,656，CDS 调整 489，移出 94，链向变化 8，新增 61
- 本轮明确写回的人工决定：20 条
- 未处理待决定：0 条
- 审核日志来源：`C:/Users/91983/Desktop/Anno-check.recheck.notes.tsv`

## 判别规则

- 原始 RefAnno 是唯一固定比较基准，历史确认不会永久锁定结构。
- RNA-Seq 负责主要剪接位点和方向判断。Iso-Seq 辅助完整链、长内含子和 UTR 端点。
- CDS 先于外显子和 UTR 判定。候选需要通过序列检查，CDS 至少 150 bp，并优先满足编码剪接、峰覆盖和原 CDS 保留条件。
- UTR 两端分别检查，不能只延伸一侧。延伸必须受同链证据、RNA 连续覆盖和邻基因边界约束。
- 同向 CDS–CDS、UTR–CDS 和外显子重叠分别记录。反向模型不能仅凭证据不足删除。
- 低分、竞争剪接、链向冲突和同向重叠进入人工复核。无表达不能作为删除基因的理由。

## 页面与软件

本版本使用 SunUp 终审后的审核界面。页面常驻上下游基因、结构方向箭头、RefAnno/当前稿/候选结构、逐组织 RNA 覆盖、FLNC 轨道、精确剪接计数和 CDS/外显子/UTR 分数。双击轨道居中放大，按住左键拖动，Ctrl 加滚轮缩放，普通滚轮滚动页面。审核页面只保存本机意见，导出 TSV 后再用命令行回写 GFF3。

## 复现命令

```bash
anno-check recheck --ref genome.fa --gff original.RefAnno.gff3 \
  --draft previous.reviewed.gff3 --iso aligned.flnc.bam \
  --rna leaf=leaf.bam --rna flower=flower.bam --out audit
anno-check settle --ref genome.fa --gff original.RefAnno.gff3 \
  --draft previous.reviewed.gff3 --audit audit/recheck.json \
  --decisions Anno-check.recheck.notes.tsv --out curated
```

该 AU9 文件是本地数据集的终稿导出。仓库不上传原始 BAM、参考基因组或完整 AU9 GFF3 数据。
