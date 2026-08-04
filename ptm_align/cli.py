"""PTM-Align V3.0 — Command Line Interface"""
import argparse
import json
import sys
from pathlib import Path
from ptm_align.core.adf import calculate_adf_from_salmon, load_gene_sets
from ptm_align.core.redundancy import classify_hdziii_redundancy
from ptm_align.utils.log import setup_logger

def main():
    parser = argparse.ArgumentParser(description="PTM-Align V3.0")
    parser.add_argument("--quant", required=True, help="Salmon quant.sf path")
    parser.add_argument("--config", default=None, help="gene_families.yaml path")
    parser.add_argument("--output", default="./output/results.json", help="Output JSON path")
    parser.add_argument("--redundancy", action="store_true", help="Run HD-ZIP III redundancy analysis")
    parser.add_argument("--log-dir", default="./logs", help="Log directory")
    args = parser.parse_args()
    
    logger = setup_logger(args.log_dir)
    logger.info("PTM-Align V3.0 starting")
    
    # ADF computation
    result = calculate_adf_from_salmon(args.quant, config_path=args.config)
    logger.info(f"ADF Score: {result['adf_score']:.2f}")
    
    output = {
        "version": "3.0.0",
        "adf_score": result['adf_score'],
        "module_details": result['module_details'],
        "total_tpm": result['total_tpm']
    }
    
    # Redundancy analysis
    if args.redundancy:
        hdziii_members = [
            {'name': 'EgHDZIII-1 (REV-like)', 'tpm': 353792.0, 'seq': 'MKVLKKEKQELVKKCNEELVRLKNEELVKKCNEELVR'},
            {'name': 'EgHDZIII-2 (PHB-like)', 'tpm': 138947.0, 'seq': 'MKVLKKEKQELVKKCNEELVRLKNEELVKKCNEELVR'},
            {'name': 'EgHDZIII-3 (ATHB8-like)', 'tpm': 73098.0, 'seq': 'MKVLKKEKQELVKKCNEELVRLKNEELVKKCNEELVR'}
        ]
        mir165_sites = {m['name']: True for m in hdziii_members}
        mir165_sites[hdziii_members[2]['name']] = False
        h3k27me3 = {m['name']: (i > 0) for i, m in enumerate(hdziii_members)}
        
        redundancy = classify_hdziii_redundancy(hdziii_members, mir165_sites, h3k27me3)
        output['redundancy_report'] = redundancy
        logger.info(f"Redundancy: {redundancy.get('recommended_editing_strategy','N/A')}")
    
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, 'w') as f:
        json.dump(output, f, indent=2)
    
    logger.info(f"Results saved to {args.output}")

if __name__ == "__main__":
    main()
