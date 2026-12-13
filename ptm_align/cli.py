"""PTM-Align — Command Line Interface"""
import argparse
import csv
import json
import sys
from pathlib import Path
from ptm_align.core.adf import calculate_adf_from_salmon
from ptm_align.core.redundancy import classify_hdziii_redundancy
from ptm_align.utils.log import setup_logger


def _parse_bool(value, field, member):
    v = str(value).strip().lower()
    if v in ("true", "1", "yes", "y"):
        return True
    if v in ("false", "0", "no", "n", ""):
        return False
    raise ValueError(
        f"Member {member!r}: field {field} must be true/false, got {value!r}."
    )


def load_redundancy_members(csv_path):
    """Load a real HD-ZIP III member table.

    CSV columns: member,tpm,sequence,mir165_conserved,h3k27me3
    ``sequence`` may be empty (similarity then counts as 0 for pairs
    involving that member); the two evidence columns are true/false.
    """
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(f"Redundancy member table not found: {csv_path}")
    members, mir165_sites, h3k27me3 = [], {}, {}
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        required = {"member", "tpm", "sequence", "mir165_conserved", "h3k27me3"}
        if reader.fieldnames is None or not required <= set(reader.fieldnames):
            raise ValueError(
                f"Member table {csv_path} must have columns "
                f"{sorted(required)} (found: {reader.fieldnames})."
            )
        for row in reader:
            name = (row["member"] or "").strip()
            if not name:
                continue
            try:
                tpm = float(row["tpm"])
            except (TypeError, ValueError):
                raise ValueError(f"Member {name!r}: tpm is not a number: {row['tpm']!r}")
            members.append({
                "name": name,
                "tpm": tpm,
                "seq": (row["sequence"] or "").strip(),
            })
            mir165_sites[name] = _parse_bool(row["mir165_conserved"], "mir165_conserved", name)
            h3k27me3[name] = _parse_bool(row["h3k27me3"], "h3k27me3", name)
    if not members:
        raise ValueError(f"Member table {csv_path} contains no members.")
    return members, mir165_sites, h3k27me3


def main():
    parser = argparse.ArgumentParser(description="PTM-Align")
    parser.add_argument("--quant", required=True, help="Salmon quant.sf path")
    parser.add_argument("--config", default=None,
                        help="gene_families.yaml path (entries must be transcript IDs "
                             "as in quant.sf, not gene symbols; default: built-in ID sets)")
    parser.add_argument("--output", default="./output/results.json", help="Output JSON path")
    parser.add_argument("--redundancy", action="store_true",
                        help="Run HD-ZIP III redundancy analysis (requires --redundancy-members)")
    parser.add_argument("--redundancy-members", default=None,
                        help="CSV member table: member,tpm,sequence,mir165_conserved,h3k27me3")
    parser.add_argument("--log-dir", default="./logs", help="Log directory")
    args = parser.parse_args()

    logger = setup_logger(args.log_dir)
    logger.info("PTM-Align starting")

    if args.redundancy and not args.redundancy_members:
        parser.error(
            "--redundancy requires --redundancy-members <csv> with a real "
            "member table (member,tpm,sequence,mir165_conserved,h3k27me3). "
            "There is no built-in demo dataset."
        )

    # ADF computation
    try:
        result = calculate_adf_from_salmon(args.quant, config_path=args.config)
    except (FileNotFoundError, ValueError) as e:
        logger.error(str(e))
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    logger.info(f"ADF Score (detection-rate): {result['adf_score']:.2f}")

    output = {
        "version": "3.0.0",
        "adf_score": result['adf_score'],
        "index_definition": result['index_definition'],
        "match_rate": result['match_rate'],
        "tpm_scope": result['tpm_scope'],
        "module_details": result['module_details'],
        "total_tpm": result['total_tpm']
    }

    # Redundancy analysis from the user-supplied member table only
    if args.redundancy:
        try:
            members, mir165_sites, h3k27me3 = load_redundancy_members(args.redundancy_members)
            redundancy = classify_hdziii_redundancy(members, mir165_sites, h3k27me3)
        except (FileNotFoundError, ValueError) as e:
            logger.error(str(e))
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)
        output['redundancy_report'] = redundancy
        logger.info(f"Redundancy: {redundancy.get('recommended_editing_strategy', 'N/A')}")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, 'w') as f:
        json.dump(output, f, indent=2)

    logger.info(f"Results saved to {args.output}")

if __name__ == "__main__":
    main()
