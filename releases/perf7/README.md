# IsoPrep 0.2.0rc3+perf.7

此版本将 BAM 的 QNAME 恢复为原始 read ID。每条比对记录都带有 `CB:Z` 和 `UR:Z` 辅助标签。提供有效细胞映射时，还会写入 `DB:Z`。例如，`demo_1_1` 的三个标签值分别是 `ACGTACGTAATGCATGCACC`、`AACCGGTTAC` 和 `demo_alpha`。

## WDL

使用本目录的 [IsoPrepAnalysis.wdl](IsoPrepAnalysis.wdl) 和 [输入模板](IsoPrepAnalysis.inputs.example.json)，将 `IsoPrepAnalysis.IsoPrepWheel` 设为本目录的 [perf.7 wheel](isoprep-0.2.0rc3%2Bperf.7-py3-none-any.whl)。工作流校验 wheel 的 SHA-256 后离线安装，沿用 `dawang02/isoflora:0.1.2` 镜像。旧版 WDL 固定了旧包的校验值。

输入仍使用原始 FASTQ 分片、参考 FASTA、细胞条码表 `WhiteFile` 和有效细胞表 `ValidFile`。多个样本共用参考时，可用 [BuildIsoPrepIndex.wdl](BuildIsoPrepIndex.wdl) 和[建索引模板](BuildIsoPrepIndex.inputs.example.json)生成索引，再按[复用模板](IsoPrepAnalysis.indexed.example.json)填写 `MapIndex` 和 `MapManifest`。

## 命令行

在已安装 IsoPrep 运行依赖的环境中，进入本目录执行以下命令。没有有效细胞表时可以省略 `--valid-list`，此时 BAM 中没有 `DB`。

```bash
sha256sum -c SHA256SUMS
python -m pip install --no-index --no-deps ./isoprep-0.2.0rc3+perf.7-py3-none-any.whl
isoprep --fastqs reads.fastq.gz --sample demo --ref reference.fa \
  --whitelist barcode10bp.txt --valid-list valid.cell.tsv --workdir work
```

## 下游读取

将 `work/demo/01.data/demo.bam` 直接传给 IsoFlora 的 `BamFile`。用 pysam 时，从 `read.query_name` 取 read ID，用 `read.get_tag("CB")` 和 `read.get_tag("UR")` 取条码和原始 UMI。先用 `read.has_tag("DB")` 检查可选标签。

中间 cDNA FASTQ 保留 FASTQ+ 名称。IsoPrep 在 minimap2 输出和坐标排序之间流式转换标签，保留比对字段和原有辅助标签。旧版已生成的 BAM 仍可直接交给 IsoFlora。
