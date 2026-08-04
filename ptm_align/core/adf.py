"""PTM-Align V3.0 — ADF Fingerprint Computation
Strictly follows manuscript formula:
Index = (Detected/Total) * (Module_TPM/Global_TPM) * 100, capped at 50%
"""
import pandas as pd
import numpy as np
import logging
from pathlib import Path
import yaml

logger = logging.getLogger(__name__)

def load_gene_sets(config_path=None):
    """Load gene family definitions from YAML or use defaults."""
    if config_path and Path(config_path).exists():
        with open(config_path) as f:
            cfg = yaml.safe_load(f)
        return cfg['gene_modules']
    # Built-in defaults (coconut PTM 70-gene panel)
    return {
        'SCMI': ['KAG1327006.1','KAG1327084.1','KAG1327085.1','KAG1327898.1',
                 'KAG1330368.1','KAG1331000.1','KAG1331194.1','KAG1333658.1',
                 'KAG1335314.1','KAG1336684.1','KAG1337745.1','KAG1337889.1',
                 'KAG1337956.1','KAG1338798.1','KAG1338872.1','KAG1339170.1',
                 'KAG1346811.1','KAG1354043.1','KAG1359499.1','KAG1360722.1',
                 'KAG1361082.1','KAG1363195.1','KAG1365714.1','KAG1365765.1',
                 'KAG1367946.1','KAG1371436.1','KAG1371625.1',
                 'EHA8586500.1','EHA8588067.1','EHA8589809.1','EHA8592511.1',
                 'EHA8587240.1','EHA8587241.1','EHA8587242.1','EHA8587243.1','EHA8587244.1'],
        'PI': ['XP_010939362.1','XP_010932423.2'],
        'HHI': ['XP_010908422.1','XP_010928766.1','XP_010927956.1','XP_010923555.1',
                'XP_010921822.1','XP_010920886.1','XP_010918773.1','XP_010910276.1',
                'XP_010908421.1','XP_010907787.1','XP_010906949.1','XP_010905439.1','XP_010903731.1'],
        'DEI': ['KAG1366459.1','KAG1353907.1','KAG1361811.1','KAG1335316.1',
                'KAG1346931.1','KAG1362252.1','KAG1342453.1'],
        'EMI': ['KAG1359060.1','KAG1363191.1','KAG1368369.1','KAG1326627.1',
                'KAG1328214.1','KAG1334139.1','KAG1340533.1','KAG1352673.1'],
    }

def calculate_adf_from_salmon(quant_sf_path, gene_sets=None, config_path=None):
    """
    Compute 5-dimensional ADF fingerprint from Salmon quant.sf.
    
    Formula: Index = (Detected/Total) × (Module_TPM/Global_TPM) × 100, cap=50
    
    Args:
        quant_sf_path: Path to Salmon quant.sf
        gene_sets: Dict of module_name → gene_id_list (overrides config)
        config_path: Path to gene_families.yaml
        
    Returns:
        dict with 'adf_vector', 'module_details', 'total_tpm', 'adf_score'
    """
    if gene_sets is None:
        gene_sets = load_gene_sets(config_path)
    
    df = pd.read_csv(quant_sf_path, sep='\t')
    total_tpm = df['TPM'].sum()
    
    adf_vector = []
    module_details = {}
    
    for module_name, gene_list in gene_sets.items():
        subset = df[df['Name'].isin(gene_list)]
        detected = int((subset['TPM'] > 0).sum())
        total_genes = len(gene_list)
        module_tpm = float(subset['TPM'].sum())
        
        gene_ratio = detected / total_genes
        tpm_ratio = module_tpm / total_tpm
        raw_index = gene_ratio * tpm_ratio * 100
        capped_index = min(raw_index, 50.0)
        
        adf_vector.append(capped_index)
        module_details[module_name] = {
            'detected': detected,
            'total': total_genes,
            'tpm': module_tpm,
            'index': round(capped_index, 2),
            'gene_ratio': round(gene_ratio, 4),
            'tpm_ratio': round(tpm_ratio, 6)
        }
        
        logger.info(f"{module_name}: detected={detected}/{total_genes}, "
                   f"gene_ratio={gene_ratio:.4f}, tpm_ratio={tpm_ratio:.6f}, "
                   f"index={capped_index:.2f}")
    
    adf_score = np.mean(adf_vector)
    
    return {
        'adf_vector': np.array(adf_vector),
        'module_details': module_details,
        'total_tpm': float(total_tpm),
        'adf_score': round(adf_score, 2)
    }
