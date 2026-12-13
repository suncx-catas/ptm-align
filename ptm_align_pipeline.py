#!/usr/bin/env python3
"""DEPRECATED STUB — cross-species demo pipeline removed 2026-12-13.

This file formerly contained:
  1. Hand-written cross-species ADF vectors for six species/tissues.
     Only the coconut vector was measured; the other five (oil palm,
     sorghum, Dracaena, poplar, Arabidopsis) were unsourced estimates
     with no per-value references, on a scale inconsistent with the
     ADF definitions in ptm_align/core/adf.py.
  2. A second HD-ZIP III redundancy rule (four-class scheme with fixed
     exposure rates 0.95/0.82/0.78/0.65, miR165 absence defaulting to
     conserved) that disagreed with the package implementation.
  3. Sigmoid-weighted PCA labelled "CCA", a home-grown mean-pulling
     iteration labelled "Harmony", and a hard-coded output path.

All of it was deleted so the repository contains no fabricated data
that looks like real results. Distances/clustering formerly produced
by this script (including manuscript Figure 2 distances) are
proof-of-concept only and must not be cited as evolutionary evidence.

Use the maintained package instead:
  - ADF:        ptm_align.core.adf.calculate_adf_from_salmon
                (detection_index primary; see README for definitions,
                panel-size reconciliation 70/66/31, and TPM scope)
  - Redundancy: ptm_align.core.redundancy.classify_hdziii_redundancy
                via `ptm-align --redundancy --redundancy-members <csv>`
                with a real member table.

Real cross-species comparison requires per-species quantification on
the same panel, recomputed under the detection_index definition.
"""
import sys

MESSAGE = (
    "ptm_align_pipeline.py is a deprecated stub: the former cross-species "
    "demo (unsourced estimated ADF vectors + second redundancy rule) was "
    "removed on 2026-12-13. Use the ptm_align package / `ptm-align` CLI "
    "with real quantification data instead. See README."
)


def main():
    print(MESSAGE, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
