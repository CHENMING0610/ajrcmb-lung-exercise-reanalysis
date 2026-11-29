# 肺单细胞参考中的 Cyp4b1 和 Fads1

## 结果

- 四个大鼠 Ctrl 单位及三位人供者中，两个基因的上皮 pseudobulk CPM 全部高于淋巴。大鼠 Cyp4b1 的最高谱系分别为上皮及间充质，各占 2/4，CYP4B1 在人上皮中 3/3 最高。大鼠 Fads1 的最高谱系为内皮（4/4），人 FADS1 的最高谱系为间充质（2/3）或上皮（1/3）。
- 人 25 个细类型的每位供者均至少有 20 细胞。CYP4B1 在三个供者的 AT1 细胞中均为最高，供者中位 1,736 CPM，供者中位检出率 98.3%。纤毛细胞和 Club 细胞也有明确检出，供者中位分别为 680、315 CPM。大鼠 AT1 在四个单位都有检出（603–1,130 CPM，6/14、14/24、9/12、11/13 细胞），其中三个单位低于 20 细胞，所以按既定覆盖标准未参加大鼠细类型排名。
- 大鼠 20 个覆盖达标的细类型里，Cyp4b1 的最高 CPM 分别见于基质成纤维细胞（2/4）和 AT2-a（2/4），前者的 CPM 跨单位波动较大（0–293）。大鼠 Fads1 的最高 CPM 分别见于 gCap ERG 和 gCap，各占 2/4。人 FADS1 的最高 CPM 分别见于周细胞（2/3）和增殖型巨噬细胞（1/3），该次排名按 CPM，谱系内检测比例另列于结果表。
- 固定 PI60 程序的既有淋巴参考评分保持原样。其两物种的跨单位平均值在两种评分下均为正，其中大鼠 log₂ CPM 评分的 1/4 单位略负。Cyp4b1 和 Fads1 位于广义脂质集合并排除在固定 PI 和胆固醇子集之外。结合两基因基线表达相对偏非淋巴，单基因定位和固定 PI 程序的淋巴优先假设各有自己的证据来源。
- Cyp4b1 适合在独立训练肺样本的 AT1、其他上皮及相应对照谱系中直接测量。对 Fads1，大鼠内皮提供明确的候选测量位置，人参考的相对表达分布需要按物种或研究分别解释。两个参考仅提供基线表达背景，细胞组成、处理后的差异表达、调控方向和脂质通量仍缺直接测量。

## 方法和核查

使用 GSE307675 原始 10x 计数矩阵及注释，在同一个作者 Ctrl 单位×谱系或细类型内求和。按照交接包的原始 Ctrl 条码索引逐列核验 H5 条码和特征身份，A/B 属技术通道。四个单位对应作者报告的四只对照动物，分析使用作者解复用的单位标签。人的三个供者来自 Travaglini 10x 手术肺组织。使用归档 UMI 表的两个唯一基因行、逐细胞全基因 library size 和既定注释。按严格一对一正交映射关联大鼠与人基因。

每个生物单位内用目标计数除以同组全部特征计数乘 10⁶ 得 CPM，检测率为目标原始计数大于零的细胞比例。谱系沿用原冻结分组，细类型沿用原标签。达标细类型要求每单位至少 20 个细胞，覆盖不足的结果仍见逐单位表。全谱系分析为大鼠 8,340 细胞及人 60,953 细胞。所有展示权重落在报告的动物单位或供者层，使用单位中位数、范围和排序。收据记录了对既有大鼠 100 列、人 15 列聚合值的重建检查。探索性描述未计算 P 值或 q 值。

大鼠数据来自健康对照，原研究主背景是肺动脉高压。人参考涉及肿瘤未累及的手术肺区和细胞富集，不能用其细胞数估计肺真实的谱系比例。两参考均无耐力训练分组。当前以同源基因、分别按来源做描述，跨来源的 CPM 绝对值不适于直接比较。分组均存在细胞捕获与检出局限。

来源 [Cober 等](https://doi.org/10.1093/cvr/cvaf146)、[GSE307675](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307675)、[Travaglini 等](https://doi.org/10.1038/s41586-020-2922-4)、[Travaglini UCSC Cell Browser 参考](https://cells.ucsc.edu/stanford-czb-hlca/droplet/dataset.json)。

## English text

**Methods.** We aggregated author-annotated lung single-cell counts within each reference unit and lineage or cell type using rat control data from GSE307675 and the Travaglini human lung 10x atlas. Counts per million used the total counts across features in each pseudobulk. For comparisons of fine cell types, we retained author labels with at least 20 cells in every unit of the respective reference. Results were summarized across four rat control units and three human donors as descriptive expression profiles.

**Results.** In two lung single-cell references, epithelial pseudobulk expression exceeded lymphoid expression for both genes in all four rat control units and three human donors. Human CYP4B1 expression was highest in alveolar type 1 cells among the adequately sampled cell types in all three donors. Fads1/FADS1 expression was distributed across lineages, with the highest rat lineage-level abundance in endothelium and the highest human abundance in mesenchyme or epithelium, depending on the donor.

**Discussion.** These cell references prioritize direct measurement of Cyp4b1 in alveolar epithelium and Fads1 in rat endothelium and other expressing lineages. The hypothesized training-associated change in lymphoid PI transcription is based on the broader PI program and requires independent cell-type-resolved training data.

**Figure caption.** Baseline Cyp4b1/CYP4B1 (A, B) and Fads1/FADS1 (C, D) transcript abundance in rat (A, C) and human (B, D) lung reference data. Points represent author-defined rat control units (n = 4) or human donors (n = 3) and line segments mark the median. Expression is the log₂ of one plus target UMIs per million UMIs summed across all features in each unit and lineage. Both references lack a training contrast.

## Run

Dependencies are Python 3.11+ with NumPy, pandas, h5py and matplotlib for plotting.

```bash
python two_gene_cell_reference.py /path/to/AJRCMB_Complete_Handoff /path/to/results
python plot_cell_reference.py /path/to/results/cell_reference_by_unit.tsv /path/to/results/two_gene_reference_figure
```
