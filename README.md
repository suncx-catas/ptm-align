English | [中文](README_CN.md)

# PTM-Align V3.0 — A HD-ZIP III Transcriptional Lock Governs Century-Scale Vegetative Fate in Coconut Primary Thickening Meristem

**Affiliation:** Coconut Research Institute, Chinese Academy of Tropical Agricultural Sciences (CRI-CATAS), Wenchang, Hainan 571339, China  
**Correspondence:** Chengxu Sun (`suncx@catas.cn`)  
**Target Journal:** *Nature Plants* (2026)  
**Version:** V3.0 (Manuscript V5)

## Highlights

- **HD-ZIP III Transcriptional Dominance:** Class III HD-ZIP transcription factors reach a cumulative expression of 565,845 TPM in coconut primary thickening meristem (PTM)—2.1-fold higher than the core proliferation factor GRF6 (271,361 TPM), with Differentiation Exit Index (DEI) scoring 71.4%.
- **Complete Floral Exclusion:** All 11 canonical floral identity genes (*AP1*, *AP3*, *PI*, *AG*, *SEP1–4*, *FUL*, *LFY*, *SOC1*) are completely silenced (0 TPM), while the Polycomb repressor CLF is actively expressed (31,981 TPM).
- **Five-Dimensional ADF & PTM-Align Framework:** Quantifies meristem regulatory balance across SCMI, PI, HHI, DEI, and EMI, enabling cross-species meristem functional alignment and HD-ZIP III redundancy sensing.
- **Cross-Species Validation:** Targeted validation in *Cordyline australis* monocot cambium (SRR5257974) confirms conserved HD-ZIP III expression across ~120 Mya of monocot divergence.

## Abstract

Arborescent monocots sustain stem growth for decades without secondary vascular cambium, yet the molecular basis of this stability remains unknown. We performed targeted transcriptomic profiling of coconut primary thickening meristem (PTM) using 18.4 million paired-end reads (SRR24464626). Class III HD-ZIP transcription factors dominated the regulatory landscape (565,845 TPM, 2.1-fold higher than GRF6 at 271,361 TPM), while all 11 canonical floral identity genes were completely silenced (0 TPM) alongside active CLF expression (31,981 TPM). Targeted validation in *Cordyline australis* monocot cambium (SRR5257974, 10M reads) confirmed conserved HD-ZIP III expression despite ~120 Mya divergence. We introduce a five-dimensional Activity Duration Fingerprint (ADF) and the **PTM-Align** comparative framework, redefining coconut PTM as a dedicated vegetative chassis insulated from floral developmental programs.

## Contents

| Path | Description |
|:-----|:------------|
| `ptm_align/` | Core Python package (`cli.py`, `core/adf.py`, `core/redundancy.py`, `utils/log.py`) |
| `ptm_align_pipeline.py` | End-to-end PTM-Align analysis pipeline script |
| `config/gene_families.yaml` | Custom 70-transcript meristem gene family configuration |
| `tests/test_adf_calc.py` | Unit tests for ADF calculation |
| `manuscript_V5_final.md` | Full manuscript (V5) |
| `docs/Technical_Document_V3.0.md` | Technical documentation (V3.0) |
| `docs/Changelog.md` | Version changelog |
| `PTM-Align_技术文档_V2.0.md` | Legacy Chinese technical documentation (V2.0) |
| `PTM-Align_源代码清单_V3.0.txt` | Source code inventory (V3.0) |
| `pyproject.toml` / `requirements.txt` | Package metadata and Python dependencies |

## Installation

```bash
pip install -r requirements.txt
# Or install as a package:
pip install -e .
```

## Quick Start

```bash
ptm-align \
  --quant data/input_demo/quant.sf \
  --config config/gene_families.yaml \
  --output output/results.json \
  --redundancy
```

## Data Availability

- Coconut shoot apex RNA-seq: NCBI SRA `SRR24464626` (BioProject `PRJNA970226`)
- *Cordyline australis* monocot cambium validation RNA-seq: NCBI SRA `SRR5257974`
- Reference CDS: *Cocos nucifera* (`GCA_008124465.1`) and *Elaeis guineensis* (`GCF_000442705.2`)

## Related Repositories (CRI-CATAS Coconut Research Platform)

- [`pbj-abc1k7`](https://github.com/suncx-catas/pbj-abc1k7) — Multi-omics evidence linking *ABC1K7* to defense release and carbon reallocation
- [`bmc-endosperm`](https://github.com/suncx-catas/bmc-endosperm) — Transcriptional streamlining and post-transcriptional uncoupling in coconut endosperm
- [`jxb-endo-dev`](https://github.com/suncx-catas/jxb-endo-dev) — Multi-omics dissection of the liquid-to-solid endosperm transition
- [`fc05-endosperm-atlas`](https://github.com/suncx-catas/fc05-endosperm-atlas) — Multi-tissue metabolome atlas of coconut endosperm
- [`icp-24snp`](https://github.com/suncx-catas/icp-24snp) — 24-SNP panel for industrial variety authentication
- [`hr01-breeding`](https://github.com/suncx-catas/hr01-breeding) — Forward–reverse framework for empirical breeding indicator simplification

## Citation & License

Sun C et al. (2026) *PTM-Align V3.0*. https://github.com/suncx-catas/ptm-align  
Licensed under the **MIT License**.
