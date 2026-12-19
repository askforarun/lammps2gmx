"""Tests for reading a LAMMPS input script and checking the nonbonded options."""

import os
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "tests"))

import engine_validation  # noqa: E402
import lammps2gmx  # noqa: E402

HEAD = "units real\npair_style lj/cut/coul/long 10.0\n"


class LammpsInputTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def read(self, text):
        path = self.root / "in.lammps"
        path.write_text(text)
        return lammps2gmx.read_lammps_input(path)

    def factors(self, text):
        settings = self.read(HEAD + text)
        return settings["mix"], settings["special_lj"][2], settings["special_coul"][2]

    def convert(self, case, **options):
        lammps2gmx.build_gromacs_itps_and_gro_from_lammps(**{**dict(
            infile=str(REPO_ROOT / case.data), lammps_input=str(REPO_ROOT / case.lammps_input),
            defaults=lammps2gmx.forcefield_profile_defaults(case.profile),
            forcefield_outfile=str(self.root / "ff.itp"), itp_outfile=str(self.root / "m.itp"),
            topol_outfile=str(self.root / "t.top"), gro_outfile=str(self.root / "s.gro"),
            residue_block_sizes=(case.residues[0],), residue_block_counts=(case.residues[1],),
            residue_block_names=(case.residues[2],), dihedral_funct=case.dihedral_funct,
            write_sorted_infile_copy=False), **options})

    def test_settings_follow_lammps_rules(self):
        for text, expected in (
            ("", ("geometric", 0.0, 0.0)),
            ("special_bonds amber", ("geometric", 0.5, 5 / 6)),
            ("special_bonds lj 0 0 0.5 coul 0 0 0.8333 # AMBER", ("geometric", 0.5, 0.8333)),
            # Each special_bonds command resets the weights it does not set.
            ("special_bonds coul 0 0 1\nspecial_bonds lj 0 0 1", ("geometric", 1.0, 0.0)),
            ("pair_modify tail no &\n  mix arithmetic", ("arithmetic", 0.0, 0.0)),
            # A different pair_style resets the mixing rule; the same one keeps it.
            ("pair_modify mix arithmetic\npair_style lj/cut 9", ("geometric", 0.0, 0.0)),
            ("pair_modify mix arithmetic\npair_style lj/cut/coul/long 9", ("arithmetic", 0.0, 0.0)),
            ("pair_modify mix arithmetic\nrun 0\npair_style lj/cut/coul/long 9\nrun 0",
             ("arithmetic", 0.0, 0.0)),
        ):
            with self.subTest(text=text):
                self.assertEqual(self.factors(text), expected)

    def test_amber_profile_matches_the_lammps_factors(self):
        settings = self.read(HEAD + "special_bonds amber\n")
        profile = lammps2gmx.forcefield_profile_defaults("amber")
        self.assertEqual(profile[3], settings["special_lj"][2])
        self.assertAlmostEqual(profile[4], settings["special_coul"][2], places=7)

    def test_missing_or_reset_special_bonds_warns_but_explicit_zero_does_not(self):
        ethanol = engine_validation.ETHANOL_AMBER
        no_command = self.root / "in.none"
        no_command.write_text(HEAD)
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(ethanol, lammps_input=str(no_command),
                         defaults=lammps2gmx.forcefield_profile_defaults("uff"),
                         pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0)
        self.assertIn("no special_bonds command", "\n".join(logs.output))

        reset = self.root / "in.reset"
        reset.write_text(HEAD + "special_bonds angle yes\n")
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(ethanol, lammps_input=str(reset),
                         defaults=lammps2gmx.forcefield_profile_defaults("uff"),
                         pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0)
        self.assertIn("resets the lj and coul 1-4 factors", "\n".join(logs.output))

        explicit = self.root / "in.explicit"
        explicit.write_text(HEAD + "special_bonds lj/coul 0 0 0\n")
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(ethanol, lammps_input=str(explicit),
                         defaults=lammps2gmx.forcefield_profile_defaults("uff"),
                         pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0)
        self.assertNotIn("special_bonds", "\n".join(logs.output))

        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / ethanol.data, lammps_input=no_command)
        self.assertTrue(any("no special_bonds command" in warning for warning in report["warnings"]))
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / ethanol.data, lammps_input=explicit)
        self.assertFalse(any("special_bonds" in warning for warning in report["warnings"]))

    def test_in_replicate_warns_about_missing_special_bonds(self):
        case = engine_validation.CASES["silica"]
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / case.data,
            lammps_input=REPO_ROOT / "examples/upstream_lmp2gro/case2_silica_q4/in.replicate")
        self.assertTrue(any("no special_bonds command" in warning for warning in report["warnings"]))
        self.assertEqual(report["exact_profiles"], [])
        self.assertEqual(set(report["matching_profiles"]), {"amber", "glycam", "interface"})

    def test_included_files_are_followed(self):
        (self.root / "settings").write_text("pair_modify mix arithmetic\nspecial_bonds amber\n")
        self.assertEqual(self.factors("include settings\n"), ("arithmetic", 0.5, 5 / 6))

    def test_lines_are_split_as_in_lammps(self):
        for text, expected in (
            ('special_bonds "amber"', ("geometric", 0.5, 5 / 6)),
            ("special_bonds 'amber' # comment", ("geometric", 0.5, 5 / 6)),
            ('"special_bonds" """amber"""', ("geometric", 0.5, 5 / 6)),
            ("pair_modify mix arith&\nmetic", ("arithmetic", 0.0, 0.0)),
            ("special_bonds amber # note &\npair_modify mix arithmetic", ("geometric", 0.5, 5 / 6)),
            ('print "a # b"\nprint """\nspecial_bonds amber\n"""', ("geometric", 0.0, 0.0)),
            ("pair_modify shift yes nofdotr mix arithmetic", ("arithmetic", 0.0, 0.0)),
        ):
            with self.subTest(text=text):
                self.assertEqual(self.factors(text + "\n"), expected)

    def test_includes_are_relative_to_the_main_script_or_working_directory(self):
        (self.root / "parts").mkdir()
        (self.root / "parts" / "a").write_text("include parts/b\n")
        (self.root / "parts" / "b").write_text("special_bonds amber\n")
        self.assertEqual(self.factors("include parts/a\n")[1], 0.5)
        with self.assertRaisesRegex(ValueError, "Cannot find 'none'"):
            self.factors("include none\n")

        elsewhere = self.root / "elsewhere"
        elsewhere.mkdir()
        (elsewhere / "settings").write_text("special_bonds amber\n")
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(elsewhere)
        self.assertEqual(self.factors("include settings\n")[1], 0.5)
        (self.root / "settings").write_text("special_bonds charmm\n")
        with self.assertRaisesRegex(ValueError, "two places"):
            self.factors("include settings\n")

    def test_plain_lj_cut_is_refused_for_charged_atoms(self):
        ethanol = engine_validation.ETHANOL_AMBER
        script = self.root / "in.lj"
        text = "units real\npair_style {} 9\npair_modify mix arithmetic\nspecial_bonds amber\n"
        script.write_text(text.format("lj/cut"))
        with self.assertRaisesRegex(ValueError, "ignores charges"):
            self.convert(ethanol, lammps_input=str(script))
        report = lammps2gmx.inspect_lammps_data(REPO_ROOT / ethanol.data, lammps_input=script)
        self.assertFalse(report["convertible"])
        # These styles share their coefficients with the labelled lj/cut/coul/long.
        for style in ("lj/cut/coul/cut", "lj/cut/coul/long"):
            script.write_text(text.format(style))
            self.convert(ethanol, lammps_input=str(script))

        data = self.root / "data"
        data.write_text((REPO_ROOT / ethanol.data).read_text().replace(
            "Pair Coeffs # lj/cut/coul/long", "Pair Coeffs # lj/cut"))
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.convert(ethanol, infile=str(data), lammps_input=None)
        self.assertIn("ignores charges", "\n".join(logs.output))

    def test_uncertain_or_unsupported_scripts_stop(self):
        for text, message in (
            ("pair_style lj/cut 9\n", "units 'lj'"),
            ("units real\n", "no pair_style"),
            (HEAD + "special_bonds lj/coul 0 0 ${x}\n", "uses a variable"),
            (HEAD + "special_bonds lj/coul 0 0.5 1\n", "1-2 and 1-3"),
            (HEAD + "pair_modify mix sixthpower\n", "sixthpower"),
            (HEAD + 'if "$x > 1" then "special_bonds amber"\n', "can change"),
            (HEAD + "run 0\nspecial_bonds amber\nrun 0\n", "between runs"),
            (HEAD + "pair_modify mix\n", "unreadable"),
            (HEAD + "pair_modify\n", "unreadable"),
            (HEAD + "pair_modify pair lj/cut mix arithmetic\n", "Unsupported"),
            ("units real\npair_modify mix arithmetic\n", "before pair_style"),
            (HEAD + 'special_bonds "amber\n', "Cannot read"),
            (HEAD + 'if "1 > 0" then "include other"\n', "can change"),
            (HEAD + "${cmd} amber\n", "can change"),
            (HEAD + "read_restart a.restart\n", "can change"),
            (HEAD + "include ${file}\n", "Cannot follow"),
        ):
            with self.subTest(text=text):
                with self.assertRaisesRegex(ValueError, message):
                    self.read(text)

    def test_dihedral_yes_is_valid_lammps_syntax(self):
        for token in ("yes", "on", "true"):
            with self.subTest(token=token):
                with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
                    settings = self.read(HEAD + f"special_bonds amber dihedral {token}\n")
                self.assertEqual(settings["special_lj"][2], 0.5)
                self.assertEqual(settings["special_coul"][2], 5 / 6)
                self.assertIn(f"special_bonds dihedral {token}'", "\n".join(logs.output))
        for token in ("no", "off", "false"):
            with self.subTest(token=token), self.assertNoLogs(lammps2gmx.logger, "WARNING"):
                self.read(HEAD + f"special_bonds amber dihedral {token}\n")

    def test_angle_yes_warns_but_false_values_do_not(self):
        for token in ("yes", "on", "true"):
            with self.subTest(token=token), self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
                self.read(HEAD + f"special_bonds amber angle {token}\n")
            self.assertIn(f"special_bonds angle {token}'", "\n".join(logs.output))
        for token in ("no", "off", "false"):
            with self.subTest(token=token), self.assertNoLogs(lammps2gmx.logger, "WARNING"):
                self.read(HEAD + f"special_bonds amber angle {token}\n")

    def test_equivalent_graph_keyword_values_do_not_differ_between_runs(self):
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.read(HEAD + "special_bonds amber angle yes\nrun 0\nspecial_bonds amber angle on\nrun 0\n")
        self.assertIn("special_bonds angle yes'", "\n".join(logs.output))

    def test_special_bonds_graph_warnings_use_final_command(self):
        for text in (
            "special_bonds amber dihedral yes\nspecial_bonds amber\n",
            "special_bonds amber dihedral yes dihedral no\n",
        ):
            with self.subTest(text=text), self.assertNoLogs(lammps2gmx.logger, "WARNING"):
                self.read(HEAD + text)

    def test_script_coefficients_produce_a_warning(self):
        with self.assertLogs(lammps2gmx.logger, "WARNING") as logs:
            self.read(HEAD + "pair_coeff 1 2 0.1 3.0\n")
        self.assertIn("pair_coeff", "\n".join(logs.output))

    def test_every_shipped_script_accepts_its_own_profile(self):
        for name in ("ethanol-amber", "ethanol-uff", "ethanol-interface", "ethanol-interface-cvff", "ethanol-oplsua",
                     "benzene-opls", "mof5", "silica", "cellulose"):
            with self.subTest(case=name):
                self.convert(engine_validation.CASES[name])

    def test_silica_has_two_matching_full_geometric_profiles(self):
        case = engine_validation.CASES["silica"]
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / case.data, lammps_input=REPO_ROOT / case.lammps_input)
        self.assertEqual(set(report["matching_profiles"]), {"uff", "interface-cvff"})
        self.assertEqual(set(report["exact_profiles"]), {"uff", "interface-cvff"})

    def test_inspection_distinguishes_exact_and_candidate_profiles(self):
        amber_script = self.root / "amber.in"
        amber_script.write_text(HEAD + "pair_modify mix arithmetic\nspecial_bonds amber\n")
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / engine_validation.ETHANOL_AMBER.data, lammps_input=amber_script)
        self.assertEqual(set(report["matching_profiles"]), {"amber"})
        self.assertEqual(set(report["exact_profiles"]), {"amber"})

        custom = self.root / "custom.in"
        custom.write_text(
            HEAD + "pair_modify mix arithmetic\n"
            "special_bonds lj 0 0 0.25 coul 0 0 0.6\n")
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / engine_validation.ETHANOL_AMBER.data, lammps_input=custom)
        self.assertEqual(set(report["matching_profiles"]), {"amber", "glycam", "interface"})
        self.assertEqual(report["exact_profiles"], [])

        zero = self.root / "zero.in"
        zero.write_text(HEAD)
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / engine_validation.ETHANOL_AMBER.data, lammps_input=zero)
        self.assertEqual(set(report["matching_profiles"]), {"opls", "oplsua", "opls-ua", "uff", "interface-cvff"})
        self.assertEqual(report["exact_profiles"], [])

        uff_zero = self.root / "uff-zero.in"
        uff_zero.write_text(HEAD + "special_bonds lj 0 0 1 coul 0 0 0\n")
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / engine_validation.ETHANOL_AMBER.data, lammps_input=uff_zero)
        self.assertEqual(set(report["matching_profiles"]), {"uff", "interface-cvff"})
        self.assertEqual(report["exact_profiles"], [])

        report = lammps2gmx.inspect_lammps_data(REPO_ROOT / engine_validation.ETHANOL_AMBER.data)
        self.assertIsNone(report["matching_profiles"])
        self.assertIsNone(report["exact_profiles"])

    def test_wrong_options_stop_and_name_the_right_ones(self):
        ethanol = engine_validation.ETHANOL_AMBER
        for options, message in (
            ({"defaults": lammps2gmx.forcefield_profile_defaults("uff")},
             "mixing rule geometric .*1-4 LJ factor 1.0.*Use --forcefield-profile amber"),
            ({"pairs_funct": 2, "pairs_fudge_qq": 0.0}, "amber without --pairs-fudge-qq"),
        ):
            with self.subTest(options=options):
                with self.assertRaisesRegex(ValueError, message):
                    self.convert(ethanol, **options)

    def test_different_coulomb_factor_needs_explicit_pairs(self):
        script = self.root / "in.uff"
        script.write_text(HEAD + "special_bonds lj 0 0 1 coul 0 0 0\n")
        uff = engine_validation.CASES["ethanol-uff"]
        with self.assertRaisesRegex(ValueError, "uff or interface-cvff with --pairs-funct 2 --pairs-fudge-qq 0"):
            self.convert(uff, lammps_input=str(script))
        self.convert(uff, lammps_input=str(script), pairs_funct=2, pairs_fudge_qq=0.0)
        report = lammps2gmx.inspect_lammps_data(REPO_ROOT / uff.data, lammps_input=script)
        self.assertEqual(set(report["matching_profiles"]), {"uff", "interface-cvff"})
        self.assertTrue(report["convertible"], report["error"])
        self.assertEqual(report["suggested"]["pairs_fudge_qq"], 0.0)

    def test_nonprofile_pair_factors_are_suggested_and_convert(self):
        script = self.root / "in.custom"
        script.write_text(
            "units real\n"
            "pair_style lj/cut/coul/long 9\n"
            "pair_modify mix arithmetic\n"
            "special_bonds lj 0 0 0.25 coul 0 0 0.6\n"
        )
        ethanol = engine_validation.ETHANOL_AMBER
        with self.assertRaisesRegex(ValueError, "pairs-fudge-lj 0.25.*pairs-fudge-qq 0.6"):
            self.convert(ethanol, lammps_input=str(script))
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / ethanol.data, lammps_input=script)
        self.assertEqual(set(report["matching_profiles"]), {"amber", "glycam", "interface"})
        self.assertEqual(report["suggested"]["pairs_funct"], 2)
        self.assertEqual(report["suggested"]["pairs_fudge_lj"], 0.25)
        self.assertEqual(report["suggested"]["pairs_fudge_qq"], 0.6)
        self.convert(ethanol, lammps_input=str(script), pairs_funct=2,
                     pairs_fudge_lj=0.25, pairs_fudge_qq=0.6)

    def test_zero_pair_factors_are_suggested(self):
        script = self.root / "in.zero"
        script.write_text("units real\npair_style lj/cut/coul/long 9\n")
        ethanol = engine_validation.ETHANOL_AMBER
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / ethanol.data, lammps_input=script)
        self.assertEqual(set(report["matching_profiles"]), {"opls", "oplsua", "opls-ua", "uff", "interface-cvff"})
        self.assertEqual(report["suggested"]["pairs_fudge_lj"], 0.0)
        self.assertEqual(report["suggested"]["pairs_fudge_qq"], 0.0)
        self.convert(engine_validation.CASES["ethanol-uff"], lammps_input=str(script),
                     pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0)

    def test_pair_override_is_documented_only_when_used(self):
        self.convert(engine_validation.ETHANOL_AMBER)
        self.assertNotIn("Explicit [ pairs ] use", (self.root / "ff.itp").read_text())
        self.convert(engine_validation.ETHANOL_AMBER, lammps_input=None, pairs_funct=2,
                     pairs_fudge_lj=0.0, pairs_fudge_qq=0.0)
        text = (self.root / "ff.itp").read_text()
        self.assertIn("Explicit [ pairs ] use LJ factor 0 and Coulomb factor 0", text)

    def test_coulomb_factor_is_ignored_without_charges(self):
        script = self.root / "in.mof"
        script.write_text("units real\npair_style lj/cut 12\nspecial_bonds lj 0 0 1\n")
        self.convert(engine_validation.MOF5, lammps_input=str(script))
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / engine_validation.MOF5.data, lammps_input=script)
        self.assertFalse(any("resets the coul" in warning for warning in report["warnings"]))

    def test_script_styles_are_checked_and_fill_missing_labels(self):
        benzene = engine_validation.BENZENE
        text = (REPO_ROOT / benzene.lammps_input).read_text()
        script = self.root / "in.bad"
        for old, new, message in (
            ("angle_style harmonic", "angle_style cosine", "Unsupported LAMMPS style 'cosine'"),
            ("dihedral_style opls", "dihedral_style charmm", "data file uses 'charmm'"),
        ):
            with self.subTest(new=new):
                self.assertIn(old, text)
                script.write_text(text.replace(old, new))
                with self.assertRaisesRegex(ValueError, message):
                    self.convert(benzene, lammps_input=str(script))

    def test_inspection_reports_a_script_without_a_matching_profile(self):
        script = self.root / "in.none"
        script.write_text(HEAD)
        report = lammps2gmx.inspect_lammps_data(
            REPO_ROOT / "multi_ethanol_data.lammps", lammps_input=script)
        self.assertTrue(report["convertible"], report["error"])
        self.assertEqual(report["suggested"]["pairs_fudge_lj"], 0.0)
        self.assertEqual(report["suggested"]["pairs_fudge_qq"], 0.0)


if __name__ == "__main__":
    unittest.main()
