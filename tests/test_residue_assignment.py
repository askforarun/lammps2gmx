import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import lammps_to_gro
from energy_validation import compare_energy_components


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "lammps_to_gro.py"


class ResidueBlockTests(unittest.TestCase):
    def test_energy_validation_accepts_absolute_or_relative_tolerance(self):
        report = compare_energy_components(
            {"Bond": 100.0, "Coulomb": -1000.0},
            {"Bond": 100.5, "Coulomb": -1001.0},
            absolute_tolerance=0.6,
            relative_tolerance=0.002,
        )
        self.assertTrue(report.passed)
        self.assertAlmostEqual(
            report.as_dict()["components"][0]["difference"], 0.5
        )

    def test_energy_validation_fails_on_missing_component(self):
        report = compare_energy_components(
            {"Bond": 10.0, "Angle": 20.0},
            {"Bond": 10.0},
            required_components=("Bond", "Angle"),
        )
        self.assertFalse(report.passed)
        angle = [item for item in report.components if item.name == "Angle"][0]
        self.assertFalse(angle.passed)

    def test_forcefield_profiles_define_uff_and_interface_defaults(self):
        self.assertEqual(
            lammps_to_gro.forcefield_profile_defaults("uff"),
            (1, 3, "yes", 1.0, 0.0),
        )
        self.assertEqual(
            lammps_to_gro.forcefield_profile_defaults("interface"),
            (1, 3, "yes", 1.0, 1.0),
        )
        self.assertEqual(
            lammps_to_gro.forcefield_profile_defaults("oplsua"),
            (1, 3, "yes", 0.5, 0.5),
        )
        self.assertEqual(
            lammps_to_gro.forcefield_profile_defaults("glycam"),
            (1, 2, "yes", 1.0, 1.0),
        )

    def test_forcefield_profiles_reject_unknown_names(self):
        with self.assertRaisesRegex(ValueError, "Supported profiles"):
            lammps_to_gro.forcefield_profile_defaults("unknown")

    def test_make_unique_atom_name_appends_atom_serial(self):
        self.assertEqual(lammps_to_gro.make_unique_atom_name("C", 1), "C1")
        self.assertEqual(lammps_to_gro.make_unique_atom_name("CL", 12), "CL12")
        self.assertEqual(lammps_to_gro.make_unique_atom_name("ATOM", 123), "AT123")

    def test_build_residue_local_atom_names_restarts_per_residue(self):
        atoms = [
            (1, 1, 1, 0.0, 0.0, 0.0, 0.0),
            (2, 1, 1, 0.0, 0.0, 0.0, 0.0),
            (3, 1, 2, 0.0, 0.0, 0.0, 0.0),
            (4, 1, 1, 0.0, 0.0, 0.0, 0.0),
        ]
        res_assign = {
            1: (1, "ETH", 1),
            2: (1, "ETH", 2),
            3: (1, "ETH", 3),
            4: (2, "ETH", 1),
        }
        type_name_map = {1: "c1", 2: "h1"}
        element_map = {"c1": "C", "h1": "H"}

        atom_names = lammps_to_gro.build_residue_local_atom_names(
            atoms,
            res_assign,
            type_name_map,
            element_map,
        )

        self.assertEqual(atom_names[1], "C1")
        self.assertEqual(atom_names[2], "C2")
        self.assertEqual(atom_names[3], "H1")
        self.assertEqual(atom_names[4], "C1")

    def test_detect_element_from_mass_rejects_unknown_mass(self):
        with self.assertRaisesRegex(
            ValueError,
            "Provide explicit type_name_map and element_map",
        ):
            lammps_to_gro.detect_element_from_mass(2.5)

    def test_detect_element_from_mass_rejects_ambiguous_mass(self):
        with patch.object(
            lammps_to_gro,
            "MASS_TO_ELEMENT",
            [
                (10.0, 11.0, "X"),
                (10.5, 11.5, "Y"),
            ],
        ):
            with self.assertRaisesRegex(ValueError, "Ambiguous element inference"):
                lammps_to_gro.detect_element_from_mass(10.75)

    def test_auto_generate_type_maps_includes_atom_type_context_on_failure(self):
        with self.assertRaisesRegex(ValueError, "atom type 7"):
            lammps_to_gro.auto_generate_type_maps({7: 2.5})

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


class OutputNamingTests(unittest.TestCase):
    def test_generated_itp_and_gro_atom_names_are_unique_within_each_residue(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            gro_path = outdir / "system.gro"
            itp_path = outdir / "ETHANOL.itp"

            lammps_to_gro.build_gromacs_itps_and_gro_from_lammps(
                infile=str(REPO_ROOT / "multi_ethanol_data.lammps"),
                molecule_name="ETHANOL",
                system_name="POLYMER",
                residue_block_sizes=(9,),
                residue_block_counts=(10,),
                residue_block_names=("ETH",),
                gro_outfile=str(gro_path),
                forcefield_outfile=str(outdir / "forcefield.itp"),
                itp_outfile=str(itp_path),
                topol_outfile=str(outdir / "topol.top"),
                write_sorted_infile_copy=False,
            )

            gro_lines = gro_path.read_text().splitlines()
            first_residue_names = [line[5:10].strip() for line in gro_lines[2:11]]
            first_atom_names = [line[10:15].strip() for line in gro_lines[2:11]]
            second_atom_names = [line[10:15].strip() for line in gro_lines[11:20]]

            self.assertEqual(set(first_residue_names), {"ETH"})
            self.assertEqual(len(first_atom_names), len(set(first_atom_names)))
            self.assertEqual(first_atom_names[0], "C1")
            self.assertEqual(second_atom_names[0], "C1")

            itp_lines = itp_path.read_text().splitlines()
            atoms_header_idx = itp_lines.index("[ atoms ]")
            bonds_header_idx = itp_lines.index("[ bonds ]")
            atoms_lines = [
                line for line in itp_lines[atoms_header_idx + 2:bonds_header_idx]
                if line.strip()
            ]
            first_itp_atom_names = [line.split()[4] for line in atoms_lines[:9]]
            second_itp_atom_names = [line.split()[4] for line in atoms_lines[9:18]]

            self.assertEqual(len(first_itp_atom_names), len(set(first_itp_atom_names)))
            self.assertEqual(first_itp_atom_names[0], "C1")
            self.assertEqual(second_itp_atom_names[0], "C1")


if __name__ == "__main__":
    unittest.main()
