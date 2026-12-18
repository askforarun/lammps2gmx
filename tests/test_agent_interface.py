"""Tests for --inspect and --json."""

import contextlib
import io
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

import lammps_to_gro  # noqa: E402


class AgentInterfaceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.addCleanup(lammps_to_gro.logger.setLevel, lammps_to_gro.logger.level)

    def copy(self, name):
        return Path(shutil.copy(REPO_ROOT / name, self.root))

    def run_cli(self, *argv):
        """Return (exit code, parsed stdout); fails if stdout is not one JSON value."""
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as stop:
                lammps_to_gro.main([str(value) for value in argv])
        return stop.exception.code, json.loads(stdout.getvalue())

    def convert(self, data, report, *extra):
        out = [value for option, name in (("--gro-out", "a.gro"), ("--itp-out", "a.itp"),
                                          ("--topol-out", "a.top"), ("--forcefield-out", "ff.itp"))
               for value in (option, self.root / name)]
        suggested = report["suggested"]
        return self.run_cli(
            "--infile", data, "--json", "--residue-sizes", *suggested["residue_sizes"],
            "--residue-counts", *suggested["residue_counts"],
            "--residue-names", *(f"R{i}" for i in range(len(suggested["residue_sizes"]))),
            "--dihedral-funct", suggested["dihedral_funct"],
            *(["--repeat"] if suggested["repeat"] else []), *out, *extra)

    def test_inspect_suggestions_convert_and_leave_no_files(self):
        for name, sizes, counts, repeat, funct in (
            ("multi_ethanol_data.lammps", [9], [10], False, 1),
            ("mixed_abc_data_replicate.lammps", [21, 12, 9], [1, 1, 1], True, 1),
            ("data.benzene", [12], [1], False, 3),  # unlabelled OPLS dihedrals
        ):
            with self.subTest(file=name):
                data = self.copy(name)
                before = sorted(self.root.iterdir())
                code, report = self.run_cli("--infile", data, "--inspect")
                self.assertEqual((code, report["convertible"], report["error"]), (0, True, None))
                self.assertEqual(sorted(self.root.iterdir()), before)
                self.assertEqual(report["suggested"], {
                    "residue_sizes": sizes, "residue_counts": counts, "repeat": repeat,
                    "dihedral_funct": funct})
                code, result = self.convert(data, report, "--forcefield-profile", "opls")
                self.assertEqual((code, result["status"]), (0, "ok"))
                for path in result["outputs"].values():
                    self.assertTrue(Path(path).is_file(), path)

    def test_inspect_explains_a_file_that_cannot_be_converted(self):
        data = self.copy("multi_ethanol_data.lammps")
        data.write_text("\n".join(data.read_text().splitlines()[:-5]) + "\n")
        code, report = self.run_cli("--infile", data, "--inspect")
        self.assertEqual((code, report["convertible"]), (3, False))
        self.assertIn("the header declares 120 dihedrals", report["error"])

    def test_every_failure_is_json_with_the_documented_exit_code(self):
        data = self.copy("multi_ethanol_data.lammps")
        residues = ("--residue-sizes", 9, "--residue-counts", 10, "--residue-names", "ETH")
        for argv, expected, message in (
            (("--infile", self.root / "none", "--inspect"), 2, "none"),
            (("--infile", data, "--json", *residues), 3, "--forcefield-profile is required"),
            (("--infile", data, "--json"), 3, "--residue-sizes"),
            (("--infile", data, "--json", "--forcefield-profile", "x", *residues), 3, "invalid choice"),
        ):
            with self.subTest(argv=argv):
                code, result = self.run_cli(*argv)
                self.assertEqual((code, result["status"], result["exit_code"]),
                                 (expected, "error", expected))
                self.assertIn(message, result["message"])

    def test_inspect_does_not_choose_a_profile(self):
        _, report = self.run_cli("--infile", self.copy("data.benzene"), "--inspect")
        self.assertIn("do not guess", report["must_supply"]["forcefield_profile"])
        self.assertNotIn("forcefield_profile", report["suggested"])
        self.assertEqual(report["profiles"]["oplsua"],
                         {"mix": "geometric", "lj_14": 0.125, "coul_14": 0.5})

    def test_split_molecules_have_no_suggested_layout(self):
        self.assertIsNone(lammps_to_gro._molecule_layout([(1, 1, 1), (2, 2, 1), (3, 1, 1)]))
        self.assertEqual(
            lammps_to_gro._molecule_layout([(1, 1, 1), (2, 1, 2), (3, 2, 1), (4, 2, 2), (5, 3, 1)]),
            {"residue_sizes": [2, 1], "residue_counts": [2, 1], "repeat": False})
        irregular = [(atom, atom, atom) for atom in range(1, 30)]
        self.assertIsNone(lammps_to_gro._molecule_layout(irregular))


if __name__ == "__main__":
    unittest.main()
