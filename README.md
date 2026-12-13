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
| `ptm_align_pipeline.py` | **Deprecated stub** — former cross-species demo removed (see below); use the `ptm_align/` package |
| `config/gene_families.yaml` | Gene-symbol reference list (custom configs must use transcript IDs) |
| `data/input_demo/` | Synthetic demo quant.sf + redundancy member CSV (format examples only) |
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
# ADF from a Salmon quant.sf using the built-in transcript-ID sets.
# data/input_demo/quant.sf is a small SYNTHETIC file for format
# demonstration only — replace it with your own quant.sf.
ptm-align \
  --quant data/input_demo/quant.sf \
  --output output/results.json

# Optional HD-ZIP III redundancy analysis from a real member table:
ptm-align \
  --quant data/input_demo/quant.sf \
  --output output/results.json \
  --redundancy --redundancy-members data/input_demo/hdziii_members.csv
```

**ADF definitions (two distinct quantities — not interchangeable).**
The manuscript Methods did not state a reproducible formula, so both
definitions are given here in full:

- `detection_index = (detected / total) x 100`, detected = TPM > 0.
  The manuscript V5 five-dimension values use this definition
  (e.g. DEI 71.4 = 5/7 x 100). `adf_score` is the mean of the five
  detection indices. Strengths: exactly reproducible from detection
  counts, comparable across samples on the same panel. Weaknesses: coarse
  resolution for small modules (PI has 2 genes, so only 0/50/100),
  ignores expression magnitude, sensitive to sequencing depth near the
  TPM > 0 boundary.
- `tpm_weighted_index = (detected/total) x (module TPM / total TPM) x 100`,
  capped at 50. Strengths: reflects expression magnitude. Weaknesses:
  dominated by single highly expressed genes, compressed by the cap,
  sensitive to panel composition, and bounded by 50 so it can never
  reproduce detection-index values above 50.

`adf_score` uses `detection_index` as the primary metric for
reproducibility and cross-sample comparability on a fixed panel;
`tpm_weighted_index` is reported as a supplementary field. Never compare
values across the two definitions. TPM here is the share within the
quantified reference panel, not whole-transcriptome TPM.

**Redundancy CI thresholds.** The compensation-index cut-offs (0.8 / 1.5)
are uncalibrated heuristics with no experimental validation; treat the
editing-strategy recommendation as a hypothesis, not a decision rule.

**Custom config.** `--config` entries must be transcript IDs exactly as
they appear in the quant.sf `Name` column (e.g. `KAG1366459.1`), not gene
symbols. If fewer than half of the configured IDs occur in quant.sf, the
tool exits with an error instead of emitting an all-zero ADF. Note:
`config/gene_families.yaml` in this repo lists gene symbols for reference
and will therefore be rejected against an ID-based quant.sf.

**Redundancy member table.** `--redundancy` requires
`--redundancy-members <csv>` with columns
`member,tpm,sequence,mir165_conserved,h3k27me3` (evidence columns are
true/false). There is no built-in demo dataset; the CSV in
`data/input_demo/` is a synthetic format example only.

**Cross-species pipeline removed.** `ptm_align_pipeline.py` formerly
contained hand-written cross-species ADF vectors (only coconut was
measured; the other five were unsourced estimates) and a second,
inconsistent redundancy rule with fixed exposure rates. Both were
deleted on 2026-12-13 so the repository contains no fabricated data
that looks like real results; the file is now a stub that refuses to
run. Cross-species distances/clustering from that script (including
manuscript Figure 2 distances) are proof-of-concept only and must not
be cited as evolutionary evidence. Real cross-species comparison
requires per-species quantification on the same panel and the
`detection_index` definition above.

**Panel-size reconciliation (70 / 66 / 31 — unresolved, do not merge).**
Three different counts appear in this repository and they refer to
different things: (i) **70** transcripts (49 coconut + 21 oil palm) is
the targeted reference panel stated in the manuscript V5; the
70-transcript reference sequences and Supplementary Table 1 are not in
this repository, so this count cannot be verified here. (ii) **66**
transcript IDs (SCMI 36 + PI 2 + HHI 13 + DEI 7 + EMI 8) is the
built-in ID set in `ptm_align/core/adf.py`, counted directly from the
code; whether the 11 floral identity genes are inside the manuscript
panel, and which 4 transcripts account for the 70 − 66 difference, is
not documented — **pending verification**. (iii) **31** gene symbols
(SCMI 13 + PI 2 + HHI 3 + DEI 7 + EMI 6) in
`config/gene_families.yaml` is a symbol reference list only, not the
quantification panel. Cite detection rates with their denominator
(e.g. DEI 5/7) and do not cite a single "panel size" until the
70-transcript list is deposited and reconciled.

**TPM scope.** Every TPM value quoted in this README (e.g. HD-ZIP III
565,845 TPM, GRF6 271,361 TPM, CLF 31,981 TPM, floral genes 0 TPM) is
a share **within the targeted quantification panel** (panel total =
1,000,000 TPM), not whole-transcriptome TPM. In the code, the TPM
denominator (`total_tpm`) is the sum of TPM over all rows of the
supplied quant.sf; for the manuscript's targeted panel that sum is
panel-internal. TPM values from a whole-transcriptome quant.sf are not
comparable with the manuscript values.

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
Licensed under the **MIT License** (see `LICENSE`).
