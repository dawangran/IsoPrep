# IsoPrep 0.2.0rc3+perf.6

从同一个文库的一个或多个 FASTQ 生成带条码的 BAM、BAI 和 QC。要继续定量可直接使用整合包中的 `wdl/IsoFloraAnalysis.wdl`，无需先单独跑一遍 IsoPrep。不同文库分开提交。

## 只做预处理

1. 在本目录复制[普通输入模板](IsoPrepAnalysis.inputs.example.json)为 `inputs.json`，填入原始 FASTQ、参考 FASTA 和两份细胞表。镜像内置 C4 的 10 bp 条码白名单。`WhiteFile` 为带表头的 CSV，首列为细胞名，末列为分号分隔的 20 bp 条码。`ValidFile` 的第一列列出保留的细胞名。
2. 将 `IsoPrepAnalysis.IsoPrepWheel` 指向[配套 wheel](isoprep-0.2.0rc3%2Bperf.6-py3-none-any.whl)。[工作流](IsoPrepAnalysis.wdl) 使用 `dawang02/isoflora:0.1.2`，核对 SHA-256 后离线加载 perf.6。镜像本身保持原版。
3. 建议保持 `includeTemp=false`，在解包的 `resultFile` 中查看 `01.data/<SampleID>/01.data/` 下的 BAM、BAI 和 QC。

```bash
sha256sum -c SHA256SUMS
miniwdl run IsoPrepAnalysis.wdl -i inputs.json -o outputs.json
```

## 同一 FASTA 反复使用

准备[建索引输入](BuildIsoPrepIndex.inputs.example.json)，另存为 `reference.json`。使用相同镜像和 wheel 运行一次 [BuildIsoPrepIndex.wdl](BuildIsoPrepIndex.wdl)。

```bash
miniwdl run BuildIsoPrepIndex.wdl -i reference.json -o reference.outputs.json
```

按[复用模板](IsoPrepAnalysis.indexed.example.json)将两个输出分别填到 `IsoPrepAnalysis.MapIndex` 和 `IsoPrepAnalysis.MapManifest`，继续提供相同的 `Ref`。请保存这两个输出文件，并确保后续任务可以读取。使用整合包时，从本目录也可以自动填入这两个字段。

```bash
python3 ../wdl/with_index.py inputs.json reference.outputs.json > indexed.inputs.json
miniwdl run IsoPrepAnalysis.wdl -i indexed.inputs.json -o outputs.json
```

只使用可信索引。程序会核对 FASTA、索引文件大小与 SHA-256、索引头、minimap2 版本和 `-x splice -k14 -w5` 参数。更换参考文件或 minimap2 版本后重新建索引。只跑一次且手上没有索引时，使用普通输入模板即可。

## 本地命令行

在已有 pysam、cutadapt、TSOclip、samtools 和 minimap2 的环境运行。单独安装可选依赖 `isal>=1.8.0` 能加速条码阶段，当前 WDL 镜像已包含该依赖。示例使用持久化目录自动建索引和复用，替换输入路径后执行。

```bash
python -m pip install --no-index --no-deps ./isoprep-0.2.0rc3+perf.6-py3-none-any.whl
isoprep --fastqs input/part39.fastq.gz input/part40.fastq.gz \
  --sample S1 --ref input/mouse.fa --whitelist input/barcode10bp.txt \
  --fulllength all --resolve-supported-ties --threads 8 --workdir work \
  --index-cache shared-index
```

也可用 `isoprep-index --ref input/mouse.fa --out-dir reference --threads 8` 单独生成索引。随后将上述 `--index-cache shared-index` 换成 `--map-index reference/genome.mmi`。默认在同一目录查找 `genome.mmi.json`，可用 `--map-manifest` 指定单独路径。

## 执行方式

- 保留原始 FASTQ 分片，按分片取独立条码证据。8 核和至少两个分片时默认并发处理两片，各用 4 线程，随后用一次 minimap2 和坐标排序完成合并比对。命令行显式指定 `--procs` 时，`--threads` 表示每片的线程数。
- 精简模式下，每片至少两个线程并使用支持标准输入的 Hamming TSOclip 时，可通过 `--stream-orientation` 将 cutadapt 输出直接传给 TSOclip。配套 WDL 默认开启 `StreamOrientation`。保留中间文件或使用 legacy 模式时仍走分片比对路径。
- 采用 ISA-L 加速 gzip 读写，减少条码候选唯一时的重复计算。保持校正规则、阈值和 UMI 判定不变。未安装 ISA-L 时仍可使用原有的 gzip 处理方式。

## 性能与一致性

在同一 Linux AMD64 Docker 镜像上用 8 个逻辑核进行两组测试。每组各跑两轮，第二轮调换执行顺序，表中为两轮平均耗时。两行比较的是不同步骤，提速倍数不能相乘。[每轮数据和校验结果](benchmark.json)

| 测试范围 | 对照 | 加速后 | 耗时减少 |
| --- | ---: | ---: | ---: |
| 第 40 分片条码建库、扫描、尾部审计 | perf.5 用时 93.07 秒 | perf.6 用时 48.51 秒 | 47.88% |
| 24,000 条原始读段到 BAM、BAI 和 QC | perf.6 每次现场建索引 96.53 秒 | perf.6 复用索引 50.30 秒 | 47.89% |

- 条码测试使用 E13_1E 第 40 分片完成定向后的全部 1,990,678 条读段，临时文件在内存盘。分配 CB 的读段为 1,137,857 条，输出 cDNA 1,025,562 条。四次运行的条码表、cDNA、尾部审计表和两份汇总均与原始基准的内容摘要一致。计时不含接头处理、基因组比对和事后摘要核对。
- 端到端抽样使用第 39 和 40 分片各前 12,000 条原始读段及完整小鼠 GRCm39 参考。使用 `--fulllength all --resolve-supported-ties --threads 8 --stream-orientation`。计时包括容器启动和复用时的完整性校验，不含 wheel 安装、WDL 排队、文件传输和后续定量。四次运行和此前的 perf.5 抽样在参考序列字典、11,148 条 BAM 正文及顺序、QC、layout QC 和解压后的尾部审计表上完全一致。BAM 头部的命令记录可有差异。
- 单独建索引耗时 138.09 秒，文件约 9.50 GB。按这次抽样的平均耗时估算，约复用三次可抵消首次建索引的耗时。共享存储读写、任务间传输和文库大小都会影响实际收益。这次没有跑完整文库的端到端对照。
- 本机和容器内均通过 62 项单元测试。Docker 与 miniwdl 验证了独立预处理、建索引、复用索引和普通 FASTQ、BAM 模式。相同长度但序列不同的参考被拒绝。合成定量样例的 54 个矩阵相关文件解压后与前版一致。
