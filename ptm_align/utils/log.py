"""PTM-Align — Logger Utility"""
import logging
from pathlib import Path

def setup_logger(log_dir="logs"):
    Path(log_dir).mkdir(exist_ok=True)
    logger = logging.getLogger("ptm_align")
    logger.setLevel(logging.INFO)
    
    fmt = logging.Formatter("%(asctime)s | %(levelname)-8s | %(message)s")
    
    # Console
    ch = logging.StreamHandler()
    ch.setFormatter(fmt)
    logger.addHandler(ch)
    
    # File
    fh = logging.FileHandler(Path(log_dir) / "run.log")
    fh.setFormatter(fmt)
    logger.addHandler(fh)
    
    return logger
