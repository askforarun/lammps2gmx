import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import lammps_to_gro


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "lammps_to_gro.py"


class ResidueBlockTests(unittest.TestCase):
    def test_normalize_blocks_requires_counts(self):
        with self.assertRaisesRegex(ValueError, "residue_block_counts is required"):
            lammps_to_gro.normalize_blocks((90,), ("ETH",))

    def test_expand_residue_blocks_repeats_compact_definition(self):
        sizes, names, counts = lammps_to_gro.normalize_blocks(
            (21, 12, 9),
            ("ASP", "BEN", "ETH"),
            (1, 2, 5),
        )
        expanded_sizes, expanded_names = lammps_to_gro.expand_residue_blocks(
            sizes,
            names,
            counts,
        )

        self.assertEqual(expanded_sizes, (21, 12, 12, 9, 9, 9, 9, 9))
        self.assertEqual(
            expanded_names,
            ("ASP", "BEN", "BEN", "ETH", "ETH", "ETH", "ETH", "ETH"),
        )

    def test_validate_residue_assignment_rejects_truncated_repeat_pattern(self):
        with self.assertRaisesRegex(ValueError, "full number of residue patterns"):
            lammps_to_gro.validate_residue_assignment(90, (50,), ("MON",), repeat=True)

    def test_build_residue_assignment_repeats_full_pattern(self):
        assignment = lammps_to_gro.build_residue_assignment(
            84,
            (21, 12, 9),
            ("ASP", "BEN", "ETH"),
            repeat=True,
        )

        expected = {
            1: (1, "ASP", 1),
            21: (1, "ASP", 21),
            22: (2, "BEN", 1),
            33: (2, "BEN", 12),
            34: (3, "ETH", 1),
            42: (3, "ETH", 9),
            43: (4, "ASP", 1),
            63: (4, "ASP", 21),
            64: (5, "BEN", 1),
            75: (5, "BEN", 12),
            76: (6, "ETH", 1),
            84: (6, "ETH", 9),
        }

        for atom_id, residue in expected.items():
            self.assertEqual(assignment[atom_id], residue)

    def test_build_residue_assignment_rejects_partial_repeat_cycle(self):
        with self.assertRaisesRegex(ValueError, "whole-number count of full residue patterns"):
            lammps_to_gro.build_residue_assignment(
                90,
                (50,),
                ("MON",),
                repeat=True,
            )


class CliResidueAssignmentTests(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            cwd=REPO_ROOT,
            text=True,
            capture_output=True,
        )

    def test_cli_requires_residue_counts(self):
        result = self.run_cli(
            "--infile",
            "multi_ethanol_data.lammps",
            "--residue-sizes",
            "90",
            "--residue-names",
            "ETH",
        )

        self.assertEqual(result.returncode, 3)
        self.assertIn("--residue-counts", result.stderr)

    def test_cli_rejects_truncated_repeat_pattern(self):
        result = self.run_cli(
            "--infile",
            "multi_ethanol_data.lammps",
            "--residue-sizes",
            "50",
            "--residue-counts",
            "1",
            "--residue-names",
            "MON",
            "--repeat",
        )

        self.assertEqual(result.returncode, 3)
        self.assertIn("full number of residue patterns", result.stdout)

    def test_cli_accepts_valid_counts_and_writes_outputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            result = self.run_cli(
                "--infile",
                "multi_ethanol_data.lammps",
                "--molecule",
                "ETHANOL",
                "--system",
                "POLYMER",
                "--residue-sizes",
                "90",
                "--residue-counts",
                "1",
                "--residue-names",
                "ETH",
                "--gro-out",
                str(outdir / "system.gro"),
                "--forcefield-out",
                str(outdir / "forcefield.itp"),
                "--itp-out",
                str(outdir / "ETHANOL.itp"),
                "--topol-out",
                str(outdir / "topol.top"),
            )

            self.assertEqual(result.returncode, 0, msg=result.stdout + result.stderr)
            self.assertTrue((outdir / "system.gro").exists())
            self.assertTrue((outdir / "forcefield.itp").exists())
            self.assertTrue((outdir / "ETHANOL.itp").exists())
            self.assertTrue((outdir / "topol.top").exists())


if __name__ == "__main__":
    unittest.main()
