[English](README.md) | 中文

# PTM-Align V3.0 — HD-ZIP III 转录锁维持椰子初生加厚分生组织的百年营养生长命运

**单位：** 中国热带农业科学院椰子研究所（CRI-CATAS），海南文昌 571339  
**通讯作者：** 孙程旭（`suncx@catas.cn`）  
**目标期刊：** *Nature Plants*（2026）  
**版本：** V3.0（手稿 V5）

## 核心亮点

- **HD-ZIP III 转录主导**：在椰子初生加厚分生组织（PTM）中，Class III HD-ZIP 转录因子家族累计表达量高达 565,845 TPM，为核心增殖因子 GRF6（271,361 TPM）的 2.1 倍；分化退出指数（DEI）高达 71.4%。
- **花发育程序完全沉默**：全部 11 个经典花器官特征基因（*AP1*、*AP3*、*PI*、*AG*、*SEP1–4*、*FUL*、*LFY*、*SOC1*）均处于完全沉默状态（0 TPM），同时多梳抑制因子 CLF 高表达（31,981 TPM），证实 PTM 对生殖发育程序具有主动转录隔离。
- **五维活动持续时间指纹（ADF）与 PTM-Align 框架**：围绕干细胞维持（SCMI）、增殖（PI）、激素稳态（HHI）、分化退出（DEI）和表观遗传记忆（EMI）五个维度量化分生组织调控平衡，支持跨物种功能对齐与 HD-ZIP III 冗余感知。
- **跨物种保守性验证**：在朱蕉（*Cordyline australis*）单子叶形成层转录组（SRR5257974）中验证了跨越约 1.2 亿年分歧的 HD-ZIP III 保守表达特征。

## 摘要

乔木状单子叶植物缺乏次生维管形成层，却能维持数十至上百年的茎干生长，其分子稳定机制尚不清楚。本研究利用 1,840 万条双端测序读长（SRR24464626）对椰子初生加厚分生组织（PTM）开展靶向转录组定量，发现两个关键分子特征：一是 Class III HD-ZIP 转录因子主导调控格局（累计 565,845 TPM，为核心增殖因子 GRF6 的 2.1 倍）；二是全部 11 个经典花特征基因完全沉默（0 TPM），而 Polycomb 抑制因子 CLF 呈高表达（31,981 TPM）。在朱蕉（*Cordyline australis*）单子叶形成层（SRR5257974）中的跨物种验证进一步证实了 HD-ZIP III 的演化保守性。基于此，我们构建了五维活动持续时间指纹（ADF）与 **PTM-Align** 跨分生组织比较框架，将椰子 PTM 重新定义为受 HD-ZIP III 转录锁保护的专职营养生长底盘，从而帮助棕榈科植物打破被子植物普遍存在的生长–繁殖权衡。

## 仓库目录

| 路径 | 说明 |
|:-----|:-----|
| `ptm_align/` | 核心 Python 工具包（`cli.py`、`core/adf.py`、`core/redundancy.py`、`utils/log.py`） |
| `ptm_align_pipeline.py` | **已弃用存根**——原跨物种演示已删除（见下）；请用 `ptm_align/` 工具包 |
| `config/gene_families.yaml` | 31 个基因符号对照表（非定量面板，见下对账） |
| `tests/test_adf_calc.py` | ADF 指标计算单元测试 |
| `manuscript_V5_final.md` | 论文完整手稿（V5） |
| `docs/Technical_Document_V3.0.md` | 技术文档（V3.0） |
| `docs/Changelog.md` | 版本更新日志 |
| `PTM-Align_技术文档_V2.0.md` | 中文技术文档（V2.0） |
| `PTM-Align_源代码清单_V3.0.txt` | 源代码清单（V3.0） |
| `pyproject.toml` / `requirements.txt` | 项目打包配置与 Python 依赖列表 |

## 安装

```bash
pip install -r requirements.txt
# 或以可编辑模式安装命令行工具：
pip install -e .
```

## 快速开始

```bash
# 用内置转录本 ID 集计算 ADF。data/input_demo/quant.sf 是合成示例文件，
# 仅演示格式，请替换为自己的 quant.sf。
ptm-align \
  --quant data/input_demo/quant.sf \
  --output output/results.json

# 可选：HD-ZIP III 冗余分析，须提供真实成员表
ptm-align \
  --quant data/input_demo/quant.sf \
  --output output/results.json \
  --redundancy --redundancy-members data/input_demo/hdziii_members.csv
```

**ADF 两种口径（不同量，不可互比）。** 文稿 Methods 未给出可复算公式，
此处补全两个定义：

- `detection_index = (检出数/总数) × 100`，检出 = TPM > 0。文稿 V5
  五维值用此口径（如 DEI 71.4 = 5/7 × 100）；`adf_score` 为五维
  detection_index 均值。优点：可由检出计数精确复算、同面板跨样本可比。
  缺点：小模块分辨率粗（PI 仅 2 个基因，只有 0/50/100）、不反映表达量、
  对测序深度在 TPM>0 边界附近敏感。
- `tpm_weighted_index = 检出率 × (模块TPM/总TPM) × 100`，上限 50。
  优点：反映表达量。缺点：被单个高表达基因主导、被上限 50 压缩、
  对面板构成敏感，且永远算不出 50 以上的 detection_index 值。

主指标选 detection_index，理由是可复算与同面板可比性；
tpm_weighted_index 仅作附加字段。两种口径的数值禁止互相比较。
此处 TPM 是定量面板内的份额，不是全转录组 TPM。

**冗余 CI 阈值。** 补偿指数界值 0.8/1.5 为未经校准的经验阈值、
无实验验证，编辑策略建议只能作假说，不能作决策规则。

**自定义配置。** `--config` 必须填 quant.sf `Name` 列中的转录本 ID
（如 `KAG1366459.1`），不能填基因符号；配置 ID 在 quant.sf 中匹配率低于
50% 时程序报错退出，不输出全零结果。仓库内 `config/gene_families.yaml`
是基因符号对照表，对 ID 型 quant.sf 会被拒绝。

**冗余成员表。** `--redundancy` 必须配合 `--redundancy-members <csv>`，
列为 `member,tpm,sequence,mir165_conserved,h3k27me3`（证据列填
true/false）。无内置演示数据；`data/input_demo/` 中的 CSV 仅为合成格式示例。

**跨物种 pipeline 已删除。** `ptm_align_pipeline.py` 原含手写跨物种
ADF 向量（仅椰子为实测，其余 5 个为无出处估计）与第二套不一致的
冗余规则（固定 exposure_rate），已于 2026-12-13 删除，仓库内不再有
看起来像真实结果的编造数据；该文件现为拒绝运行的存根。该脚本的
跨物种距离/聚类（含文稿图 2 距离）仅为 proof-of-concept，不得作
演化证据引用。真实跨物种比较须各物种同面板定量并用上文
`detection_index` 口径重算。

**面板数目对账（70 / 66 / 31——未解决，不得合并成一个数）。**
本仓库出现三个不同的数，指不同对象：(i) **70** 个转录本（49 椰子 +
21 油棕）是文稿 V5 所述靶向参考面板；70 转录本参考序列与
Supplementary Table 1 不在本仓库，此数无法在此核实。(ii) **66** 个
转录本 ID（SCMI 36 + PI 2 + HHI 13 + DEI 7 + EMI 8）是
`ptm_align/core/adf.py` 内置 ID 集，已按代码逐个计数；11 个花特征
基因是否在文稿面板内、70 − 66 缺的 4 个是哪 4 个，均无交代——
**待核实**。(iii) **31** 个基因符号（SCMI 13 + PI 2 + HHI 3 + DEI 7 +
EMI 6）在 `config/gene_families.yaml`，仅为符号对照表，不是定量面板。
引用检出率须注明分母（如 DEI 5/7）；70 转录本清单入仓对账前，
不得引用单一"面板规模"。

**TPM 口径。** 本 README 引用的全部 TPM（如 HD-ZIP III 565,845 TPM、
GRF6 271,361 TPM、CLF 31,981 TPM、花基因 0 TPM）均为**靶向定量
面板内份额**（面板总 TPM = 1,000,000），不是全转录组 TPM。代码中
TPM 分母（`total_tpm`）是所给 quant.sf 全部行的 TPM 之和；对文稿的
靶向面板，该和即面板内份额。全转录组 quant.sf 的 TPM 与文稿数值
不可比。

## 数据获取

- 椰子茎尖转录组：NCBI SRA `SRR24464626`（BioProject `PRJNA970226`）
- 朱蕉单子叶形成层验证数据：NCBI SRA `SRR5257974`
- 参考 CDS：椰子（`GCA_008124465.1`）与油棕（`GCF_000442705.2`）

## 相关研究仓库（中国热科院椰子研究所研究平台）

- [`pbj-abc1k7`](https://github.com/suncx-catas/pbj-abc1k7) — *ABC1K7* 调控椰子驯化防御释放与碳重分配的多组学证据
- [`bmc-endosperm`](https://github.com/suncx-catas/bmc-endosperm) — 椰子胚乳驯化中的转录精简与转录后解偶联
- [`jxb-endo-dev`](https://github.com/suncx-catas/jxb-endo-dev) — 椰子胚乳液态向固态发育转变的多组学解析
- [`fc05-endosperm-atlas`](https://github.com/suncx-catas/fc05-endosperm-atlas) — 椰子液/固胚乳多组织发育代谢图谱
- [`icp-24snp`](https://github.com/suncx-catas/icp-24snp) — 椰子品种工业原料鉴定的 24-SNP 芯片面板
- [`hr01-breeding`](https://github.com/suncx-catas/hr01-breeding) — 椰子育种经验指标简化的正向–反向多组学验证框架

## 引用与许可

Sun C et al. (2026) *PTM-Align V3.0*. https://github.com/suncx-catas/ptm-align  
本项目基于 **MIT License** 开源（见 `LICENSE`）。
