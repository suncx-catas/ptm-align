> **历史文档（已过时，勿按此引用）**：本文档描述的 sigmoid 加权、
> Harmony 批次校正、UMAP 跨物种聚类已随 `ptm_align_pipeline.py`
> 于 2026-12-13 删除（跨物种向量为无出处估计）；文中 sigmoid 公式
> 与原代码互为倒数、ADF 公式为旧加权口径，均已作废。现行口径见
> README 的 ADF 双口径与面板对账（70/66/31）及 TPM 面板内份额说明。

# PTM-Align 技术文档 V1.0

## 1. 软件概述

**软件名称：** PTM-Align：植物分生组织跨物种功能对齐与活动持续时间指纹计算系统  
**版本号：** V1.0  
**开发语言：** Python 3.8+  
**依赖库：** NumPy, SciPy, scikit-learn, json  
**代码规模：** ~500 行（含核心算法 + 数据I/O + 可视化）

## 2. 功能描述

PTM-Align 是一套用于植物分生组织跨物种功能对比的计算框架，核心创新在于提出了**五维活动持续时间指纹（Activity Duration Fingerprint, ADF）** 概念，用于将不同物种的分生组织转录状态量化为可比较的五维向量。

### 2.1 核心功能模块

| 模块 | 功能 | 输入 | 输出 |
|------|------|------|------|
| ADF 指纹构建 | 从基因表达矩阵计算五维ADF向量 | 基因TPM矩阵 + 模块基因列表 | ADF五维向量 |
| ADF加权降维 | sigmoid变换后多物种ADF向量PCA降维 | 多物种ADF向量矩阵 | PC坐标 + 荷载矩阵 |
| Harmony批次校正 | 消除物种系统发育差异引入的批次效应 | PCA坐标 + 物种标签 | 校正后坐标 |
| UMAP可视化 | 将校正后坐标嵌入二维空间 | Harmony坐标 | 2D UMAP坐标 |
| 消融实验 | 比较ADF加权vs无加权PCA的性能差异 | ADF向量矩阵 | 方差解释率变化 |
| 轮廓系数评估 | 评估聚类质量 | UMAP坐标 + 分组标签 | 轮廓系数 |

### 2.2 ADF五维定义

| 维度 | 缩写 | 基因家族 | 基因数 |
|------|------|---------|:---:|
| 干细胞维持指数 | SCMI | WOX + KNOX | 36 |
| 增殖能力指数 | PI | GRF | 2 |
| 激素稳态指数 | HHI | SAUR | 13 |
| 分化退出指数 | DEI | HD-ZIP III | 7 |
| 表观记忆指数 | EMI | PRC2 + RING1 + LHP1 | 8 |

每维度指数 = 检出基因数/家族基因总数 × 该家族TPM/总TPM × 100，上限50%。

## 3. 算法设计

### 3.1 ADF sigmoid加权
```
weight = 1 / (1 + exp(-(raw_value - midpoint) / steepness))
```
midpoint = 50, steepness = 0.1。将ADF各维度值压缩到[0,1]区间后作为PCA特征权重。

### 3.2 PCA降维
使用scikit-learn PCA实现，提取前3个主成分。PC1对应分化能力轴，PC2对应增殖能力轴。

### 3.3 Harmony批次校正
模拟Harmony算法思想：迭代式最大多样性聚类 + 线性混合模型校正。参数σ=0.1, n_iter=10。

### 3.4 UMAP可视化
n_neighbors=3, min_dist=0.5, metric='euclidean'。

## 4. 数据结构

### 4.1 输入格式
- 物种ADF向量：JSON格式，每个物种包含adf数组(5元素)和物种名
- 模块基因列表：硬编码在代码中

### 4.2 输出格式
- PTM-Align结果：JSON格式，包含PCA坐标、荷载、UMAP坐标、消融实验数据

## 5. 运行环境
- 操作系统：Linux / macOS / Windows
- Python 3.8+
- pip install numpy scipy scikit-learn

## 6. 开发单位
中国热带农业科学院椰子研究所 (CRI-CATAS)

## 7. 开发者
孙程旭 等

## 8. 完成日期
2026年8月
