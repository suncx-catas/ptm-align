# PTM-Align V3.0 — 技术文档

## 软件概述
植物分生组织跨物种功能对齐与遗传冗余量化系统，用于从RNA-seq数据自动计算五维ADF指纹、跨物种分生组织比对、HD-ZIP III家族内冗余分类与编辑策略推荐。

## 核心算法
ADF 有两种口径，是不同量、不可互比（文稿 Methods 未给可复算公式，此处补全）：
- detection_index = (检出数/总数) × 100，检出 = TPM>0。文稿 V5 五维值用此口径
  （DEI 71.4 = 5/7 × 100）；adf_score 为五维 detection_index 均值。
  优点：可精确复算、同面板跨样本可比；缺点：小模块分辨率粗、不反映表达量、
  对测序深度边界敏感。
- tpm_weighted_index = 检出率 × (模块TPM/总TPM) × 100，上限 50。
  优点：反映表达量；缺点：被单个高表达基因主导、上限压缩、对面板构成敏感。
主指标选 detection_index（可复算 + 同面板可比），tpm_weighted_index 为附加字段。
自定义 config 须填转录本 ID，匹配率 <50% 报错退出；--redundancy 须提供真实
成员表 CSV（member,tpm,sequence,mir165_conserved,h3k27me3），无内置演示数据。
冗余补偿指数 CI 的界值 0.8/1.5 为未经校准的经验阈值、无实验验证，
编辑策略建议仅作假说；CI 分母下限 0.05、CI 上限 10，触发时输出 ci_capped=true。

## 新增功能 (V3.0)
- ADF自动计算（从quant.sf直接读取，不再硬编码）
- Biopython全局蛋白比对（替换字符匹配相似度）
- 补偿指数CI + 置信度（移除无实验支持的exposure_rate）
- CLI命令行入口 `ptm-align --quant --redundancy`
- YAML外置配置文件

## 已知局限性
1. 仅适用于靶向定量面板，全转录组需扩展。面板数目三口径未对清：
   文稿称 70 转录本（49 椰子 + 21 油棕，参考序列与 Supplementary
   Table 1 不在仓，待核实）；代码内置 ID 集实测 66 个（36+2+13+7+8）；
   config 符号表 31 个（13+2+3+7+6，仅对照）。缺 4 个及 11 个花特征
   基因是否在面板内无交代，不得合并引用单一面板规模。
2. 跨物种 pipeline（手写估计向量 + 第二套冗余规则）已于 2026-12-13
   删除，`ptm_align_pipeline.py` 仅为拒绝运行的存根；其距离/聚类
   （含文稿图 2）为 proof-of-concept，不得作演化证据。冗余分析以
   包内 `ptm_align/core/redundancy.py` 为唯一口径。
3. 冗余预测为计算假说，需CRISPR湿实验验证
4. 交叉物种定量受序列分歧限制（~120 Mya以上不适用）
5. TPM 为靶向面板内份额（面板总 TPM=1,000,000），非全转录组 TPM；
   代码分母 total_tpm 为所给 quant.sf 全部行 TPM 之和，输出字段
   tpm_scope 明示此口径。全转录组 quant.sf 的 TPM 与文稿数值不可比。

## 开发单位
中国热带农业科学院椰子研究所 (CRI-CATAS)
