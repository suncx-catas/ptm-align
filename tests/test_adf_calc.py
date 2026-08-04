"""Smoke test for ADF calculation"""
import sys
sys.path.insert(0, '.')
from ptm_align.core.adf import calculate_adf_from_salmon
result = calculate_adf_from_salmon('../data/input_demo/quant.sf')
assert len(result['adf_vector']) == 5
assert 0 < result['adf_score'] < 100
print("✅ ADF test passed")
