"""Cross-engine energy and force tests; skipped unless LAMMPS and GROMACS are available.

Set LAMMPS_EXE and GMX_EXE if the executables are not ``lmp`` and ``gmx`` on PATH.
"""

import logging
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import engine_validation  # noqa: E402
import lammps_to_gro  # noqa: E402

LAMMPS, GMX = engine_validation.find_engines()


@unittest.skipUnless(LAMMPS and GMX, "requires LAMMPS (LAMMPS_EXE) and GROMACS (GMX_EXE)")
class EngineEnergyTests(unittest.TestCase):
    def setUp(self):
        level = lammps_to_gro.logger.level
        lammps_to_gro.logger.setLevel(logging.ERROR)
        self.addCleanup(lammps_to_gro.logger.setLevel, level)

    def test_every_term_matches_lammps(self):
        for name, case in engine_validation.CASES.items():
            with self.subTest(case=name):
                result = engine_validation.run_case(case, LAMMPS, GMX)
                reference, converted = result.reference, result.converted
                for term, expected in reference.items():
                    # .gro rounding moves the near-zero MOF-5 torsion terms by ~0.2 kJ/mol.
                    absolute = 0.25 if name.startswith("mof5") else 0.05
                    relative = 0.003
                    if term == "Improper" and case.distort:
                        relative = 0.05  # small-angle approximation
                    self.assertAlmostEqual(
                        converted[term], expected, msg=term,
                        delta=max(absolute, relative * abs(expected)),
                    )

    def test_mof5_energy_difference_comes_from_coordinate_rounding(self):
        result = engine_validation.run_case(
            engine_validation.MOF5, LAMMPS, GMX, unrounded=True)
        self.assertAlmostEqual(
            result.converted["Potential"], result.reference["Potential"], delta=0.5)

    def test_forces_match_lammps(self):
        # Largest allowed RMS difference relative to the RMS LAMMPS force.
        limits = {
            "mof5-distorted": 0.0015,  # small-angle improper approximation
            "mof5-distorted-all0": 0.0025,  # one improper angle, not averaged over permutations
            "silica": 0.005,  # relaxed structure with large cancelling terms
        }
        for name, case in engine_validation.CASES.items():
            with self.subTest(case=name):
                result = engine_validation.run_case(case, LAMMPS, GMX, rounded=True)
                rms, error, _ = result.force_error()
                self.assertLess(error / rms, limits.get(name, 0.001))


if __name__ == "__main__":
    unittest.main()
