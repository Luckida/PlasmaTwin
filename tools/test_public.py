"""Run the offline subset that needs no external atomic or chemical banks."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]
CASES = (
    "tests_source_bundle", "tests_mixture", "tests_physics_revision",
    "tests_dark_ionization", "tests_refactor_hotpaths",
    "tests_spatial.InternalPhotons", "tests_spatial.ParticleSources",
)

if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromNames(CASES)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    raise SystemExit(0 if result.wasSuccessful() else 1)
