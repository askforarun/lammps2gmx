import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import lammps2gmx
from energy_validation import compare_energy_components


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "lammps2gmx.py"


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

    def test_forcefield_profiles_define_interface_variants(self):
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("uff"),
            (1, 3, "yes", 1.0, 1.0),
        )
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("interface"),
            (1, 2, "yes", 1.0, 1.0),
        )
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("interface-cvff"),
            (1, 3, "yes", 1.0, 1.0),
        )
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("oplsua"),
            (1, 3, "yes", 0.125, 0.5),
        )
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("glycam"),
            (1, 2, "yes", 1.0, 1.0),
        )
        self.assertEqual(
            lammps2gmx.forcefield_profile_defaults("opls"),
            (1, 3, "yes", 0.5, 0.5),
        )

    def test_fourier_angle_uses_exact_gromacs_function_two_mapping(self):
        k, theta0 = lammps2gmx.fourier_to_gromos_exact(10.0, 0.34375, 0.375, 0.28125)
        self.assertAlmostEqual(k, 4.0 * 10.0 * 0.28125 * 4.184)
        self.assertAlmostEqual(theta0, 109.4712206345, places=6)

    def test_fourier_angle_accepts_coefficients_rounded_in_the_file(self):
        for degrees in (104.51, 109.47, 111.2, 116.16, 125.35, 147.0):
            cosine = math.cos(math.radians(degrees))
            c2 = 1.0 / (4.0 * math.sin(math.radians(degrees)) ** 2)
            exact = (c2 * (2.0 * cosine ** 2 + 1.0), -4.0 * c2 * cosine, c2)
            for digits in (5, 6):
                with self.subTest(angle=degrees, digits=digits):
                    k, theta0 = lammps2gmx.fourier_to_gromos_exact(
                        100.0, *(round(value, digits) for value in exact)
                    )
                    self.assertAlmostEqual(theta0, degrees, delta=0.01)
                    self.assertAlmostEqual(k, 400.0 * c2 * 4.184, delta=0.05)

    def test_fourier_angle_does_not_drop_small_terms(self):
        with self.assertRaisesRegex(ValueError, "C2 is zero"):
            lammps2gmx.fourier_to_gromos_exact(1000.0, 0.0, 9.0e-5, 0.0)

    def test_fourier_angle_rejects_small_but_real_mismatch(self):
        with self.assertRaisesRegex(ValueError, "not exactly representable"):
            lammps2gmx.fourier_to_gromos_exact(1.0, 0.34475, 0.375, 0.28125)

    def test_fourier_angle_rejects_nonrepresentable_coefficients(self):
        with self.assertRaisesRegex(ValueError, "not exactly representable"):
            lammps2gmx.fourier_to_gromos_exact(1.0, 0.2, 1.0, 1.0)

    def test_uff_fourier_improper_uses_validated_harmonic_correction(self):
        phi, force_constant = lammps2gmx.fourier_improper_to_harmonic(
            2.0, 1.0, -1.0, 0.0
        )
        self.assertEqual(phi, 0.0)
        self.assertAlmostEqual(force_constant, 2.25 * 2.0 * 4.184)

    def test_uff_fourier_improper_honours_all_flag(self):
        self.assertEqual(
            lammps2gmx.harmonic_improper_atoms(1, 2, 3, 4, 0), [(1, 2, 3, 4)]
        )
        self.assertEqual(
            lammps2gmx.harmonic_improper_atoms(1, 2, 3, 4, 1),
            [(1, 2, 3, 4), (1, 3, 4, 2), (1, 4, 2, 3)],
        )

    def test_fourier_improper_rejects_nonrepresentable_constant(self):
        with self.assertRaisesRegex(ValueError, "Unsupported Fourier improper"):
            lammps2gmx.fourier_improper_to_harmonic(1.0, 2.0, 1.0, 0.0)

    def test_explicit_pair_combination_rules(self):
        arithmetic = lammps2gmx.combine_pair_lj_parameters(
            (0.2, 1.0), (0.4, 4.0), 2
        )
        geometric = lammps2gmx.combine_pair_lj_parameters(
            (0.2, 1.0), (0.4, 4.0), 3
        )
        self.assertAlmostEqual(arithmetic[0], 0.3)
        self.assertAlmostEqual(arithmetic[1], 2.0)
        self.assertAlmostEqual(geometric[0], (0.2 * 0.4) ** 0.5)
        self.assertAlmostEqual(geometric[1], 2.0)

    def test_forcefield_profiles_reject_unknown_names(self):
        with self.assertRaisesRegex(ValueError, "Supported profiles"):
            lammps2gmx.forcefield_profile_defaults("unknown")

    def test_make_unique_atom_name_appends_atom_serial(self):
        self.assertEqual(lammps2gmx.make_unique_atom_name("C", 1), "C1")
        self.assertEqual(lammps2gmx.make_unique_atom_name("CL", 12), "CL12")
        self.assertEqual(lammps2gmx.make_unique_atom_name("ATOM", 123), "AT123")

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

        atom_names = lammps2gmx.build_residue_local_atom_names(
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
            lammps2gmx.detect_element_from_mass(2.5)

    def test_united_atom_masses_are_not_misclassified_as_elements(self):
        for mass in (14.027, 16.043):
            with self.assertRaisesRegex(ValueError, "Cannot infer an element"):
                lammps2gmx.detect_element_from_mass(mass)

    def test_detect_element_from_mass_rejects_ambiguous_mass(self):
        with patch.object(
            lammps2gmx,
            "MASS_TO_ELEMENT",
            [
                (10.0, 11.0, "X"),
                (10.5, 11.5, "Y"),
            ],
        ):
            with self.assertRaisesRegex(ValueError, "Ambiguous element inference"):
                lammps2gmx.detect_element_from_mass(10.75)

    def test_auto_generate_type_maps_includes_atom_type_context_on_failure(self):
        with self.assertRaisesRegex(ValueError, "atom type 7"):
            lammps2gmx.auto_generate_type_maps({7: 2.5})

    def test_normalize_blocks_requires_counts(self):
        with self.assertRaisesRegex(ValueError, "residue_block_counts is required"):
            lammps2gmx.normalize_blocks((90,), ("ETH",))

    def test_expand_residue_blocks_repeats_compact_definition(self):
        sizes, names, counts = lammps2gmx.normalize_blocks(
            (21, 12, 9),
            ("ASP", "BEN", "ETH"),
            (1, 2, 5),
        )
        expanded_sizes, expanded_names = lammps2gmx.expand_residue_blocks(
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
            lammps2gmx.validate_residue_assignment(90, (50,), ("MON",), repeat=True)

    def test_build_residue_assignment_repeats_full_pattern(self):
        assignment = lammps2gmx.build_residue_assignment(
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
            lammps2gmx.build_residue_assignment(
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
            "--forcefield-profile",
            "amber",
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
                "--forcefield-profile",
                "amber",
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


    def convert_ethanol(self, outdir, *extra):
        return self.run_cli(
            "--infile", "multi_ethanol_data.lammps",
            "--residue-sizes", "9",
            "--residue-counts", "10",
            "--residue-names", "ETH",
            "--gro-out", str(outdir / "system.gro"),
            "--forcefield-out", str(outdir / "ff" / "forcefield.itp"),
            "--itp-out", str(outdir / "mol.itp"),
            "--topol-out", str(outdir / "topol.top"),
            *extra,
        )

    def test_cli_includes_are_relative_to_topology(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            (outdir / "ff").mkdir()
            result = self.convert_ethanol(outdir, "--forcefield-profile", "amber")
            self.assertEqual(result.returncode, 0, msg=result.stdout + result.stderr)
            topology = (outdir / "topol.top").read_text()
            self.assertIn('#include "ff/forcefield.itp"', topology)
            self.assertIn('#include "mol.itp"', topology)

    def test_cli_explicit_pairs_apply_fudge_lj(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            (outdir / "ff").mkdir()
            epsilons = {}
            for profile in ("oplsua", "uff"):  # same mixing, fudgeLJ 0.125 and 1.0
                result = self.convert_ethanol(
                    outdir, "--forcefield-profile", profile, "--pairs-funct", "2"
                )
                self.assertEqual(result.returncode, 0, msg=result.stdout + result.stderr)
                pairs = (outdir / "mol.itp").read_text().split("[ pairs ]")[1].split("[")[0]
                rows = [line.split() for line in pairs.splitlines() if line.strip()]
                epsilons[profile] = [float(row[-1]) for row in rows if row[0] != ";"]
            self.assertEqual(len(epsilons["uff"]), 120)
            for scaled, full in zip(epsilons["oplsua"], epsilons["uff"]):
                self.assertAlmostEqual(scaled, 0.125 * full, places=5)

    def test_cli_rejects_invalid_option_combinations(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            (outdir / "ff").mkdir()
            for extra, message in (
                (("--comb-rule", "opls", "--forcefield-profile", "uff"), "cannot be combined"),
                (("--comb-rule", "opls", "--forcefield-profile", "amber"), "cannot be combined"),
                ((), "--forcefield-profile is required"),
                (("--comb-rule", "amber", "--bond-funct", "2"), "--bond-funct only supports 1"),
                (("--comb-rule", "amber", "--angle-funct", "2"), "--angle-funct is only supported"),
            ):
                with self.subTest(extra=extra):
                    result = self.convert_ethanol(outdir, *extra)
                    self.assertEqual(result.returncode, 3)
                    self.assertIn(message, result.stdout)
                    self.assertNotIn("Traceback", result.stderr)


class UnsupportedInputTests(unittest.TestCase):
    """Inputs that cannot be translated must stop, not convert to something else."""

    def convert(self, *replacements, **options):
        text = (REPO_ROOT / "multi_ethanol_data.lammps").read_text()
        for old, new in replacements:
            self.assertIn(old, text)
            text = text.replace(old, new, 1)
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            (outdir / "in.data").write_text(text)
            lammps2gmx.build_gromacs_itps_and_gro_from_lammps(
                infile=str(outdir / "in.data"),
                residue_block_sizes=(9,),
                residue_block_counts=(10,),
                residue_block_names=("ETH",),
                defaults=lammps2gmx.forcefield_profile_defaults("amber"),
                gro_outfile=str(outdir / "system.gro"),
                forcefield_outfile=str(outdir / "forcefield.itp"),
                itp_outfile=str(outdir / "mol.itp"),
                topol_outfile=str(outdir / "topol.top"),
                write_sorted_infile_copy=False,
                **options,
            )
            return (outdir / "mol.itp").read_text()

    def test_unsupported_inputs_are_rejected(self):
        cases = {
            "tilt": ("zlo zhi", "zlo zhi\n5.0 0.0 0.0 xy xz yz", "Triclinic"),
            "units": ("units = real", "units = metal", "units 'metal'"),
            "pair": ("# lj/cut/coul/long", "# buck/coul/long", "'buck/coul/long'"),
            "pair 1-4": ("1 0.1078 3.39771", "1 0.1078 3.39771 0.05 3.3", "expected 3 columns"),
            "bond": ("Bond Coeffs # harmonic", "Bond Coeffs # class2", "'class2'"),
            "bond columns": ("1 228.89 1.5354", "1 1.5354 228.89 0.0 0.0", "expected 3 columns"),
            "angle": ("Angle Coeffs # harmonic", "Angle Coeffs # cosine/squared",
                      "'cosine/squared'"),
            "dihedral": ("Dihedral Coeffs # fourier", "Dihedral Coeffs # opls",
                         "--dihedral-funct 3"),
            "atoms": ("Atoms # full", "Atoms # charge", "'charge'"),
            "missing dihedrals": ("120 dihedrals", "121 dihedrals", "declares 121 dihedrals"),
            "missing bonds": ("80 bonds", "81 bonds", "declares 81 bonds"),
            "pair overrides": ("Bond Coeffs # harmonic",
                               "PairIJ Coeffs # lj/cut\n\n1 2 0.1 3.4\n\nBond Coeffs # harmonic",
                               "'PairIJ Coeffs'"),
            "extra dihedral columns": ("1 1 0.06 3 0\n", "1 1 0.06 3 0 0.25 1 180\n",
                                       "expected 5 columns"),
        }
        for name, (old, new, message) in cases.items():
            with self.subTest(case=name):
                with self.assertRaisesRegex(ValueError, message):
                    self.convert((old, new))

    def test_opls_conversion_rejects_other_dihedral_styles(self):
        with self.assertRaisesRegex(ValueError, "uses 'fourier'"):
            self.convert(dihedral_funct=3)

    def test_ambiguous_integer_dihedral_row_needs_a_label(self):
        for row in ("1 1 3 180 0.0", "1 1 3 2 0", "1 1 2 3 0.5", "1 1 3 2 1", "1 1 3 -60 0"):
            with self.subTest(row=row):
                with self.assertRaisesRegex(ValueError, "Ambiguous Dihedral Coeffs"):
                    lammps2gmx.dihedral_row_style(row.split())
        # Only one style is valid in LAMMPS for these: a charmm weight is at most 1 and
        # its n is a non-negative integer; one fourier term needs a leading 1.
        for row, style in (("1 1 3 2 180", "fourier"), ("1 1 0.5 2 0", "fourier"),
                           ("1 1 -2 3 0", "fourier"), ("1 2 3 180 0.0", "charmm"),
                           ("1 1.0 3 180 0.0", "charmm")):
            with self.subTest(row=row):
                self.assertEqual(lammps2gmx.dihedral_row_style(row.split()), style)

    def test_fourier_angle_constant_offset_is_reported(self):
        self.assertAlmostEqual(
            lammps2gmx.fourier_angle_offset(1000.0, 0.750099, -1.0, 0.25), 0.099 * 4.184
        )
        text = (REPO_ROOT / "multi_ethanol_data.lammps").read_text()
        header = "Angle Coeffs # harmonic"
        old = header + text.split(header)[1].split("Dihedral Coeffs")[0]
        count = len(list(lammps2gmx.iter_data_lines(old.splitlines()[1:])))

        def section(c0):
            rows = "\n".join(f"{i} 1000.0 {c0} -1.0 0.25" for i in range(1, count + 1))
            return f"Angle Coeffs # fourier\n\n{rows}\n\n"

        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert((old, section("0.750099")))
        # 130 angles, 0.099 kcal/mol each
        self.assertIn("53.85 kJ/mol lower", "\n".join(logs.output))
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            lammps2gmx.logger.warning("sentinel")
            self.convert((old, section("0.75")))
        self.assertNotIn("only up to a constant", "\n".join(logs.output))

    def test_function_options_that_grompp_would_reject_are_refused(self):
        for options, message in (
            ({"dihedral_funct": 2}, "--dihedral-funct"),
            ({"improper_funct": 9}, "--improper-funct"),
            ({"pairs_fudge_qq": 0.5}, "requires --pairs-funct 2"),
            ({"pairs_fudge_lj": 0.5}, "requires --pairs-funct 2"),
            ({"pairs_funct": 2, "pairs_fudge_lj": -0.1}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_lj": 1.1}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_lj": float("nan")}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_lj": float("inf")}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_qq": -0.1}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_qq": 1.1}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_qq": float("nan")}, "finite and between 0 and 1"),
            ({"pairs_funct": 2, "pairs_fudge_qq": float("inf")}, "finite and between 0 and 1"),
        ):
            with self.subTest(options=options):
                with self.assertRaisesRegex(ValueError, message):
                    self.convert(**options)

    def test_charge_tolerance_is_adjustable(self):
        old = self.first_atom_row()
        fields = old.split()
        fields[3] = f"{float(fields[3]) + 2e-5:.6f}"
        with self.assertRaisesRegex(RuntimeError, "--charge-tolerance"):
            self.convert((old, " ".join(fields)))
        self.convert((old, " ".join(fields)), total_charge_tolerance=1e-4)

    @staticmethod
    def first_atom_row():
        text = (REPO_ROOT / "multi_ethanol_data.lammps").read_text()
        return text.split("Atoms # full")[1].strip().splitlines()[0]

    def test_velocities_are_reported_as_dropped(self):
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(("Bonds\n", "Velocities\n\n1 0.0 0.0 0.0\n\nBonds\n"))
        self.assertIn("Velocities are not converted", "\n".join(logs.output))

    def test_fourier_improper_all_flag_is_optional(self):
        self.assertIs(lammps2gmx.validate_improper_coeffs(["1 2.0 1.0 -1.0 0.0"]), True)

    def test_geometric_mixing_accepts_zero_epsilon(self):
        sigma, epsilon = lammps2gmx.combine_pair_lj_parameters((0.2, 0.0), (0.45, 1.0), 3)
        self.assertAlmostEqual(sigma, 0.3)
        self.assertEqual(epsilon, 0.0)

    def test_zero_tilt_and_accelerated_styles_are_accepted(self):
        self.convert(
            ("zlo zhi", "zlo zhi\n0.0 0.0 0.0 xy xz yz"),
            ("# lj/cut/coul/long", "# lj/cut/coul/long/omp"),
        )

    def test_unlabelled_sections_warn_with_assumed_style(self):
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(("Angle Coeffs # harmonic", "Angle Coeffs"))
        output = "\n".join(logs.output)
        self.assertIn("Angle Coeffs: harmonic (3 columns)", output)
        self.assertNotIn("Bond Coeffs:", output)

    def test_charmm_label_resolves_integer_force_constants(self):
        row = ["1", "1", "3", "180", "0.0"]
        self.assertEqual(lammps2gmx.dihedral_row_style(row, "charmm"), "charmm")
        self.assertIs(
            lammps2gmx.validate_dihedral_coeffs([" ".join(row)], style="charmm"), True
        )

    def test_api_requires_defaults(self):
        with self.assertRaisesRegex(ValueError, "defaults is required"):
            lammps2gmx.build_gromacs_itps_and_gro_from_lammps("unused.data")


class OutputNamingTests(unittest.TestCase):
    def test_generated_itp_and_gro_atom_names_are_unique_within_each_residue(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir = Path(tmpdir)
            gro_path = outdir / "system.gro"
            itp_path = outdir / "ETHANOL.itp"

            lammps2gmx.build_gromacs_itps_and_gro_from_lammps(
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
                defaults=lammps2gmx.forcefield_profile_defaults("amber"),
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
