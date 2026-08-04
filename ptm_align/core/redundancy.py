"""PTM-Align V3.0 — HD-ZIP III Redundancy Sensing with Biopython"""
import numpy as np
import logging
from typing import Dict, List, Optional

logger = logging.getLogger(__name__)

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
        matches = sum(1 for a,b in zip(seq_a, seq_b) if a == b)
        return matches / max(len(seq_a), len(seq_b))

def classify_hdziii_redundancy(
    hdziii_members: List[Dict],
    mir165_sites: Dict[str, bool],
    h3k27me3_peaks: Dict[str, bool]
) -> Dict:
    """
    Classify HD-ZIP III family redundancy with Confidence Index.
    
    Args:
        hdziii_members: [{name, tpm, seq}, ...]
        mir165_sites: {name: has_miR165_site}
        h3k27me3_peaks: {name: has_H3K27me3}
    
    Returns:
        dict with compensation_index, confidence, strategy
    """
    total_tpm = sum(m['tpm'] for m in hdziii_members)
    for m in hdziii_members:
        m['tpm_ratio'] = m['tpm'] / total_tpm
    sorted_members = sorted(hdziii_members, key=lambda x: x['tpm_ratio'], reverse=True)
    dominant = sorted_members[0]
    
    # Mean pairwise similarity
    sim_values = []
    for i in range(len(sorted_members)):
        for j in range(i+1, len(sorted_members)):
            s = calc_protein_similarity(
                sorted_members[i].get('seq', ''),
                sorted_members[j].get('seq', '')
            )
            sim_values.append(s)
    avg_sim = np.mean(sim_values) if sim_values else 0.5
    
    # Compensation Index
    ci = ((1 - dominant['tpm_ratio']) / max(0.01, 1 - avg_sim))
    
    # Evidence-weighted confidence
    conf = 0.0
    evidence = []
    if avg_sim > 0.85:
        conf += 0.3
        evidence.append(f"Protein pairwise similarity {avg_sim:.2f} > 0.85")
    if all(mir165_sites.values()):
        conf += 0.3
        evidence.append("Conserved miR165/166 binding sites across paralogs")
    if dominant['tpm_ratio'] > 0.6:
        conf += 0.2
        evidence.append(f"Single dominant expression ({dominant['tpm_ratio']*100:.0f}% total)")
    if any(h3k27me3_peaks.values()):
        conf += 0.2
        evidence.append("H3K27me3 epigenetic marks detected")
    conf = round(min(conf, 1.0), 2)
    
    # Strategy
    if ci > 1.5:
        strategy = "Mandatory multiplex CRISPR (high compensation risk)"
    elif ci > 0.8:
        strategy = "Prioritized multiplex editing (moderate buffering risk)"
    else:
        strategy = "Single-gene knockout feasible (low compensation risk)"
    
    return {
        "compensation_index": round(ci, 3),
        "prediction_confidence": conf,
        "evidence_support": evidence,
        "recommended_editing_strategy": strategy,
        "dominant_member": dominant['name'],
        "dominant_tpm_ratio": round(dominant['tpm_ratio'], 3),
        "average_similarity": round(avg_sim, 3),
        "caveat": "All in silico predictions require coconut embryogenic callus validation"
    }
