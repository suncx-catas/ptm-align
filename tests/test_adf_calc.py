"""Smoke test for ADF calculation (detection-rate definition).

Run from the repository root:  python tests/test_adf_calc.py
Uses the synthetic demo quant.sf in data/input_demo/ (format demo only,
not real quantification data).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ptm_align.core.adf import calculate_adf_from_salmon

demo = Path(__file__).resolve().parent.parent / "data" / "input_demo" / "quant.sf"
result = calculate_adf_from_salmon(str(demo))
assert len(result['adf_vector']) == 5
assert 0 < result['adf_score'] <= 100
for detail in result['module_details'].values():
    assert abs(detail['detection_index'] - detail['detected'] / detail['total'] * 100) < 0.01
print("ADF test passed:", result['adf_score'])
