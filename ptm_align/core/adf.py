"""PTM-Align — ADF Fingerprint Computation

Two distinct quantities are reported; they are NOT interchangeable and
must never be compared with each other:

    detection_index    = (Detected / Total) x 100
    tpm_weighted_index = (Detected/Total) x (Module_TPM/Global_TPM) x 100,
                         capped at 50
    adf_score          = mean of the five detection_index values

The manuscript V5 five-dimension values (e.g. DEI 71.4 = 5/7 x 100)
correspond to detection_index. adf_score uses detection_index as the
primary metric because it is exactly reproducible from detection counts
and comparable across samples quantified on the same panel; its weakness
is low resolution (coarse steps for small modules) and sensitivity to
sequencing depth near the TPM>0 boundary. tpm_weighted_index adds
expression magnitude but is dominated by single highly expressed genes,
compressed by the cap of 50, and sensitive to panel composition; it is
reported as a supplementary field only. See README for the full
comparison.

Detection is defined as TPM > 0 in the Salmon quant.sf. Note TPM here is
the share within the quantified reference panel, not whole-transcriptome TPM.
"""
import pandas as pd
import numpy as np
import logging
from pathlib import Path
import yaml

logger = logging.getLogger(__name__)

# Minimum fraction of configured IDs that must be present in quant.sf.
# Below this, the config almost certainly uses gene symbols while quant.sf
# uses transcript IDs (or vice versa); fail loudly instead of emitting zeros.
MIN_MATCH_RATE = 0.5


def load_gene_sets(config_path=None):
    """Load gene family definitions from YAML or use built-in defaults.

    Config entries must be transcript IDs exactly as they appear in the
    quant.sf ``Name`` column (e.g. KAG1366459.1), not gene symbols.
    A non-existent config path is an error, never a silent fallback.
    """
    if config_path is not None:
        path = Path(config_path)
        if not path.exists():
            raise FileNotFoundError(
                f"Config file not found: {config_path}. "
                "Refusing to silently fall back to the built-in gene sets."
            )
        with open(path) as f:
            cfg = yaml.safe_load(f)
        if not cfg or 'gene_modules' not in cfg:
            raise ValueError(
                f"Config {config_path} has no 'gene_modules' section."
            )
        return cfg['gene_modules']
    # Built-in defaults: 66 transcript IDs (SCMI 36 + PI 2 + HHI 13 +
    # DEI 7 + EMI 8), counted from the lists below. NOTE: the
    # manuscript states a 70-transcript panel (49 coconut + 21 oil
    # palm); the 70-transcript list is not in this repo and the
    # 70 - 66 difference is undocumented (pending verification).
    # config/gene_families.yaml lists 31 gene symbols, a different
    # reference list. Do not merge these counts. See README
    # 'Panel-size reconciliation'.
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

    Primary index: detection_index = (Detected/Total) x 100 (the quantity
    behind the manuscript V5 values). Each module also reports
    ``tpm_weighted_index``; the two are not interchangeable and the
    latter is not part of adf_score.

    Raises:
        FileNotFoundError: config_path given but missing.
        ValueError: quant.sf lacks required columns, total TPM is zero,
            a module is empty, or fewer than MIN_MATCH_RATE of the
            configured IDs are present in quant.sf (ID/symbol mismatch).

    Returns:
        dict with 'adf_vector', 'module_details', 'total_tpm', 'adf_score',
        'match_rate', 'tpm_scope', 'index_definition'
    """
    if gene_sets is None:
        gene_sets = load_gene_sets(config_path)
    if not gene_sets:
        raise ValueError("Gene sets are empty; nothing to compute.")

    df = pd.read_csv(quant_sf_path, sep='\t')
    missing = {'Name', 'TPM'} - set(df.columns)
    if missing:
        raise ValueError(
            f"quant.sf {quant_sf_path} is missing required column(s): "
            f"{sorted(missing)} (found: {list(df.columns)})."
        )
    # Collapse duplicate transcript rows so detected can never exceed total.
    df = df.groupby('Name', as_index=False)['TPM'].sum()
    total_tpm = float(df['TPM'].sum())
    if total_tpm <= 0:
        raise ValueError(
            f"quant.sf {quant_sf_path} has total TPM = {total_tpm}; "
            "cannot compute ADF from an empty quantification."
        )

    # Match-rate guard: configured IDs must actually occur in quant.sf.
    quant_names = set(df['Name'])
    configured = [g for genes in gene_sets.values() for g in dict.fromkeys(genes)]
    if not configured:
        raise ValueError("Gene sets contain no IDs; nothing to compute.")
    matched = sum(1 for g in configured if g in quant_names)
    match_rate = matched / len(configured)
    if match_rate < MIN_MATCH_RATE:
        raise ValueError(
            f"Only {matched}/{len(configured)} configured IDs "
            f"({match_rate:.0%}) are present in {quant_sf_path}. "
            "This usually means the config lists gene symbols (e.g. WOX1) "
            "while quant.sf uses transcript IDs (e.g. KAG1366459.1), or the "
            "quantification used a different reference. Config entries must "
            "be transcript IDs exactly as in the quant.sf Name column. "
            "Refusing to emit an all-zero ADF."
        )

    adf_vector = []
    module_details = {}

    for module_name, gene_list in gene_sets.items():
        unique_genes = list(dict.fromkeys(gene_list))
        total_genes = len(unique_genes)
        if total_genes == 0:
            raise ValueError(f"Module {module_name} has no genes configured.")
        subset = df[df['Name'].isin(unique_genes)]
        detected = int((subset['TPM'] > 0).sum())
        module_tpm = float(subset['TPM'].sum())

        gene_ratio = detected / total_genes
        tpm_ratio = module_tpm / total_tpm
        # Primary: detection-rate index (manuscript definition), 0-100.
        index = gene_ratio * 100
        # Supplementary only: TPM-weighted variant, capped at 50.
        tpm_weighted_index = min(gene_ratio * tpm_ratio * 100, 50.0)

        adf_vector.append(index)
        module_details[module_name] = {
            'detected': detected,
            'total': total_genes,
            'tpm': module_tpm,
            'detection_index': round(index, 2),
            'tpm_weighted_index': round(tpm_weighted_index, 2),
            'gene_ratio': round(gene_ratio, 4),
            'tpm_ratio': round(tpm_ratio, 6)
        }

        logger.info(f"{module_name}: detected={detected}/{total_genes}, "
                   f"detection_index={index:.2f}, "
                   f"tpm_weighted_index={tpm_weighted_index:.2f}")

    adf_score = float(np.mean(adf_vector))

    return {
        'adf_vector': np.array(adf_vector),
        'module_details': module_details,
        'total_tpm': total_tpm,
        'adf_score': round(adf_score, 2),
        'match_rate': round(match_rate, 4),
        'tpm_scope': (
            'TPM denominator (total_tpm) is the sum of TPM over all '
            'rows of the supplied quant.sf. For the manuscript '
            'targeted panel this is a panel-internal share (panel '
            'total = 1,000,000 TPM), NOT whole-transcriptome TPM; '
            'values from a whole-transcriptome quant.sf are not '
            'comparable with manuscript TPM values.'
        ),
        'index_definition': (
            'detection_index = detected/total x 100 (manuscript V5 values use '
            'this); tpm_weighted_index = detection rate x TPM share x 100 '
            'capped at 50, supplementary only; the two are not comparable'
        ),
    }
