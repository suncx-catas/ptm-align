"""PTM-Align — HD-ZIP III Redundancy Sensing

Compensation Index (CI) = (1 - dominant TPM share) / (1 - mean pairwise
protein similarity). The denominator is floored at 0.05 and CI is capped
at CI_CAP so identical sequences cannot blow CI up by two orders of
magnitude; when the cap/floor binds, the report says so (``ci_capped``).
CI thresholds (0.8 / 1.5) are uncalibrated heuristics, not validated
cut-offs.
"""
import numpy as np
import logging
from typing import Dict, List

logger = logging.getLogger(__name__)

CI_CAP = 10.0
SIMILARITY_DENOMINATOR_FLOOR = 0.05

try:
    from Bio import pairwise2
    from Bio.Seq import Seq
    BIOPYTHON = True
except ImportError:
    BIOPYTHON = False
    logger.warning("Biopython not installed. Falling back to character matching.")

def calc_protein_similarity(seq_a: str, seq_b: str) -> float:
    """Protein global alignment similarity, returns 0-1"""
    if not seq_a or not seq_b:
        return 0.0

    if BIOPYTHON:
        alignments = pairwise2.align.globalxx(Seq(seq_a), Seq(seq_b), one_alignment_only=True)
        if not alignments:
            return 0.0
        return alignments[0].score / max(len(seq_a), len(seq_b))
    else:
        matches = sum(1 for a, b in zip(seq_a, seq_b) if a == b)
        return matches / max(len(seq_a), len(seq_b))

def classify_hdziii_redundancy(
    hdziii_members: List[Dict],
    mir165_sites: Dict[str, bool],
    h3k27me3_peaks: Dict[str, bool]
) -> Dict:
    """
    Classify HD-ZIP III family redundancy with Compensation Index.

    Args:
        hdziii_members: [{name, tpm, seq}, ...] — real input data only;
            there is no built-in demo dataset.
        mir165_sites: {name: has_miR165_site}; empty means no evidence
            and earns no confidence points.
        h3k27me3_peaks: {name: has_H3K27me3}

    Raises:
        ValueError: no members, or total TPM <= 0.
    """
    if not hdziii_members:
        raise ValueError(
            "No HD-ZIP III members supplied; redundancy analysis needs a "
            "real member table (see README for the CSV format)."
        )
    total_tpm = sum(m['tpm'] for m in hdziii_members)
    if total_tpm <= 0:
        raise ValueError(
            f"Total member TPM is {total_tpm}; cannot compute TPM shares."
        )
    for m in hdziii_members:
        m['tpm_ratio'] = m['tpm'] / total_tpm
    sorted_members = sorted(hdziii_members, key=lambda x: x['tpm_ratio'], reverse=True)
    dominant = sorted_members[0]

    # Mean pairwise similarity (undefined for a single member)
    sim_values = []
    for i in range(len(sorted_members)):
        for j in range(i + 1, len(sorted_members)):
            s = calc_protein_similarity(
                sorted_members[i].get('seq', ''),
                sorted_members[j].get('seq', '')
            )
            sim_values.append(s)
    avg_sim = float(np.mean(sim_values)) if sim_values else None

    # Compensation Index, floored denominator + hard cap, both flagged.
    ci_capped = False
    if avg_sim is None:
        ci = 0.0
    else:
        denominator = 1 - avg_sim
        if denominator < SIMILARITY_DENOMINATOR_FLOOR:
            denominator = SIMILARITY_DENOMINATOR_FLOOR
            ci_capped = True
        ci = (1 - dominant['tpm_ratio']) / denominator
        if ci > CI_CAP:
            ci = CI_CAP
            ci_capped = True

    # Evidence-weighted confidence. Missing evidence earns nothing:
    # an empty miR165 dict must not count as "all conserved".
    conf = 0.0
    evidence = []
    if avg_sim is not None and avg_sim > 0.85:
        conf += 0.3
        evidence.append(f"Protein pairwise similarity {avg_sim:.2f} > 0.85")
    member_names = {m['name'] for m in hdziii_members}
    if mir165_sites and member_names <= set(mir165_sites) \
            and all(mir165_sites[name] for name in member_names):
        conf += 0.3
        evidence.append("Conserved miR165/166 binding sites across paralogs")
    if dominant['tpm_ratio'] > 0.6:
        conf += 0.2
        evidence.append(f"Single dominant expression ({dominant['tpm_ratio']*100:.0f}% total)")
    if h3k27me3_peaks and any(h3k27me3_peaks.values()):
        conf += 0.2
        evidence.append("H3K27me3 epigenetic marks detected")
    conf = round(min(conf, 1.0), 2)

    # Strategy (thresholds are uncalibrated heuristics)
    if ci > 1.5:
        strategy = "Mandatory multiplex CRISPR (high compensation risk)"
    elif ci > 0.8:
        strategy = "Prioritized multiplex editing (moderate buffering risk)"
    else:
        strategy = "Single-gene knockout feasible (low compensation risk)"

    return {
        "compensation_index": round(ci, 3),
        "ci_capped": ci_capped,
        "prediction_confidence": conf,
        "evidence_support": evidence,
        "recommended_editing_strategy": strategy,
        "dominant_member": dominant['name'],
        "dominant_tpm_ratio": round(dominant['tpm_ratio'], 3),
        "average_similarity": round(avg_sim, 3) if avg_sim is not None else None,
        "caveat": "All in silico predictions require coconut embryogenic callus validation"
    }
