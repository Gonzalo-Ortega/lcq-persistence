"""
pytest: the checks against GAP need SageMath with the GAP packages nq and
polycyclic (see README.md). Without SageMath they are not collected, and
pytest runs the pure Python tests of tests/ alone.
"""

import importlib.util

if importlib.util.find_spec('sage') is None:
    collect_ignore_glob = ['test_*.py']
