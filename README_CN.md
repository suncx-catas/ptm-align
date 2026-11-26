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
| `ptm_align_pipeline.py` | PTM-Align 端到端分析流程脚本 |
| `config/gene_families.yaml` | 70 个分生组织核心基因家族配置文件 |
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
ptm-align \
  --quant data/input_demo/quant.sf \
  --config config/gene_families.yaml \
  --output output/results.json \
  --redundancy
```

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
本项目基于 **MIT License** 开源。
