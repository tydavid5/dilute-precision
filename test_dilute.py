"""Hostile test suite for Dilute. Run: python -m unittest"""

import math
import subprocess
import sys
import unittest

import dilute
from dilute import (
    AmbiguousError,
    DiluteError,
    check_protocol,
    check_protocol_line,
    convert_concentration,
    format_sig,
    mass_conc_to_percent_wv,
    mass_needed,
    molarity_from_mass,
    parse_fold_dilution,
    parse_quantity,
    parse_ratio,
    percent_wv_to_mass_conc,
    pipetting_warnings,
    plan_serial,
    round_to_pipette,
    solve_dilution,
)


class TestParsingMolar(unittest.TestCase):
    def test_molar_units(self):
        cases = [
            ("1 M", 1.0), ("1 mM", 1e-3), ("1 uM", 1e-6),
            ("1 nM", 1e-9), ("1 pM", 1e-12), ("250 mM", 0.25),
            ("0.5 M", 0.5), (".5 mM", 5e-4), ("1e-3 M", 1e-3),
            ("2.5e2 uM", 2.5e-4), ("  10   mM  ", 0.01),
            ("10mM", 0.01), ("1 µM", 1e-6), ("1 μM", 1e-6),
        ]
        for text, expected in cases:
            with self.subTest(text=text):
                q = parse_quantity(text)
                self.assertEqual(q.kind, "molar")
                self.assertAlmostEqual(q.value, expected, places=15)

    def test_mm_is_not_molar(self):
        # The classic trap: mm is a length, mM is a concentration.
        with self.assertRaises(DiluteError):
            parse_quantity("5 mm")

    def test_case_sensitivity(self):
        with self.assertRaises(DiluteError):
            parse_quantity("5 Mm")
        with self.assertRaises(DiluteError):
            parse_quantity("5 MG")


class TestParsingMassConcentration(unittest.TestCase):
    def test_mass_conc_units(self):
        cases = [
            ("1 mg/mL", 1.0), ("1 ug/mL", 1e-3), ("1 ng/uL", 1e-3),
            ("1 g/L", 1.0), ("1 mg/L", 1e-3), ("1 ug/L", 1e-6),
            ("500 ug/mL", 0.5), ("2 mg/ml", 2.0), ("1 µg/mL", 1e-3),
            ("1 ng/µL", 1e-3), ("10 g/l", 10.0), ("0.1 mg/mL", 0.1),
        ]
        for text, expected in cases:
            with self.subTest(text=text):
                q = parse_quantity(text)
                self.assertEqual(q.kind, "mass_conc")
                self.assertAlmostEqual(q.value, expected, places=12)

    def test_unit_trap_equalities(self):
        # These equalities are where bench maths quietly goes wrong.
        self.assertAlmostEqual(parse_quantity("1 mg/mL").value,
                               parse_quantity("1 g/L").value)
        self.assertAlmostEqual(parse_quantity("1 ug/mL").value,
                               parse_quantity("1 mg/L").value)
        self.assertAlmostEqual(parse_quantity("1 ng/uL").value,
                               parse_quantity("1 ug/mL").value)
        self.assertAlmostEqual(parse_quantity("1000 ug/mL").value,
                               parse_quantity("1 mg/mL").value)


class TestParsingOtherKinds(unittest.TestCase):
    def test_volumes(self):
        cases = [("1 L", 1e6), ("1 mL", 1e3), ("1 uL", 1.0),
                 ("1 nL", 1e-3), ("250 uL", 250.0), ("1.5 mL", 1500.0),
                 ("1 µL", 1.0), ("2 ml", 2000.0)]
        for text, expected in cases:
            with self.subTest(text=text):
                q = parse_quantity(text)
                self.assertEqual(q.kind, "volume")
                self.assertAlmostEqual(q.value, expected)

    def test_masses(self):
        cases = [("1 kg", 1e6), ("1 g", 1e3), ("1 mg", 1.0),
                 ("1 ug", 1e-3), ("1 ng", 1e-6), ("250 mg", 250.0)]
        for text, expected in cases:
            with self.subTest(text=text):
                q = parse_quantity(text)
                self.assertEqual(q.kind, "mass")
                self.assertAlmostEqual(q.value, expected)

    def test_molecular_weight(self):
        self.assertEqual(parse_quantity("180.16 g/mol").value, 180.16)
        self.assertEqual(parse_quantity("66 kDa").value, 66000.0)
        self.assertEqual(parse_quantity("180 Da").value, 180.0)

    def test_fold_stock(self):
        self.assertEqual(parse_quantity("10x").kind, "fold_stock")
        self.assertEqual(parse_quantity("10x").value, 10.0)
        self.assertEqual(parse_quantity("1x").value, 1.0)
        self.assertEqual(parse_quantity("10-fold").value, 10.0)
        self.assertEqual(parse_quantity("10 fold").value, 10.0)

    def test_percent_with_basis(self):
        self.assertEqual(parse_quantity("5% w/v").kind, "percent_wv")
        self.assertEqual(parse_quantity("5%w/v").value, 5.0)
        self.assertEqual(parse_quantity("70% v/v").kind, "percent_vv")
        self.assertEqual(parse_quantity("70% (v/v)").value, 70.0)


class TestAmbiguityRefusal(unittest.TestCase):
    def test_bare_percent_refused(self):
        with self.assertRaises(AmbiguousError):
            parse_quantity("5%")

    def test_percent_ww_refused_without_density(self):
        with self.assertRaises(AmbiguousError):
            parse_quantity("5% w/w")

    def test_bare_number_refused(self):
        with self.assertRaises(AmbiguousError):
            parse_quantity("5")

    def test_ratio_refused_without_mode(self):
        with self.assertRaises(AmbiguousError):
            parse_quantity("1:10")
        with self.assertRaises(AmbiguousError):
            parse_ratio("1:10")

    def test_ratio_total_convention(self):
        self.assertEqual(parse_ratio("1:10", mode="total"), 10.0)
        self.assertEqual(parse_ratio("1:2", mode="total"), 2.0)
        self.assertEqual(parse_ratio("2:10", mode="total"), 5.0)

    def test_ratio_plus_convention(self):
        self.assertEqual(parse_ratio("1:10", mode="plus"), 11.0)
        self.assertEqual(parse_ratio("1:1", mode="plus"), 2.0)

    def test_ratio_concentrating_total_refused(self):
        with self.assertRaises(DiluteError):
            parse_ratio("10:1", mode="total")

    def test_ratio_bad_mode(self):
        with self.assertRaises(DiluteError):
            parse_ratio("1:10", mode="guess")

    def test_ratio_malformed(self):
        for text in ("1:2:3", "a:b", "1:", ":10", "110"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_ratio(text, mode="total")

    def test_bare_number_arguments_refused(self):
        with self.assertRaises(AmbiguousError):
            solve_dilution(c1=10, c2="1 mM", v2="100 uL")
        with self.assertRaises(AmbiguousError):
            solve_dilution(c1="10 mM", c2="1 mM", v2=100)


class TestHostileInput(unittest.TestCase):
    def test_negative_refused(self):
        for text in ("-5 mM", "-1 uL", "-0.1 mg/mL", "-10x"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_zero_refused_by_default(self):
        for text in ("0 mM", "0 uL", "0 mg"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_zero_allowed_when_asked(self):
        self.assertEqual(parse_quantity("0 mM", allow_zero=True).value, 0.0)

    def test_nan_and_inf_refused(self):
        for text in ("nan", "NaN", "inf", "-inf", "infinity", "1e999 M"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_malformed_refused(self):
        for text in ("", "   ", "mM", "five mM", "5 mM extra", "5..2 mM",
                     "5,000 mM", "5 mM/mL", "5 blargs", "5 m", "5 s",
                     "5 rpm", "5 - mM", "5 mM 5 mM"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_non_text_refused(self):
        for value in (None, 5, 5.0, ["5 mM"], {"q": 1}):
            with self.subTest(value=repr(value)):
                with self.assertRaises(DiluteError):
                    parse_quantity(value)

    def test_bool_is_not_a_number(self):
        with self.assertRaises(DiluteError):
            format_sig(True)
        with self.assertRaises(DiluteError):
            plan_serial("10 mM", 10, True, "100 uL")


class TestSolveDilution(unittest.TestCase):
    def test_solve_stock_volume(self):
        result = solve_dilution(c1="10 mM", c2="1 mM", v2="100 uL")
        self.assertAlmostEqual(result.stock_volume_ul, 10.0)
        self.assertAlmostEqual(result.diluent_volume_ul, 90.0)
        self.assertAlmostEqual(result.dilution_factor, 10.0)

    def test_solve_final_volume(self):
        result = solve_dilution(c1="10 mM", v1="10 uL", c2="1 mM")
        self.assertAlmostEqual(result.final_volume_ul, 100.0)

    def test_solve_stock_concentration(self):
        result = solve_dilution(v1="10 uL", c2="1 mM", v2="100 uL")
        self.assertAlmostEqual(result.stock_concentration.value, 0.01)

    def test_solve_final_concentration(self):
        result = solve_dilution(c1="10 mM", v1="10 uL", v2="100 uL")
        self.assertAlmostEqual(result.final_concentration.value, 0.001)

    def test_mixed_molar_units(self):
        result = solve_dilution(c1="1 M", c2="1 mM", v2="1 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 1.0)

    def test_mixed_volume_units(self):
        result = solve_dilution(c1="10 mM", c2="1 mM", v2="0.1 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 10.0)

    def test_mass_concentration_dilution(self):
        result = solve_dilution(c1="1 mg/mL", c2="10 ug/mL", v2="1 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 10.0)

    def test_percent_wv_against_mass_conc(self):
        # 10 percent w/v is 100 mg/mL, so 1 mL at 10 mg/mL needs 100 uL.
        result = solve_dilution(c1="10% w/v", c2="10 mg/mL", v2="1 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 100.0)

    def test_percent_vv_dilution(self):
        result = solve_dilution(c1="100% v/v", c2="70% v/v", v2="100 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 70000.0)

    def test_fold_stock_dilution(self):
        result = solve_dilution(c1="10x", c2="1x", v2="50 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 5000.0)

    def test_molar_against_mass_needs_mw(self):
        with self.assertRaises(AmbiguousError):
            solve_dilution(c1="1 M", c2="180 mg/mL", v2="1 mL")

    def test_molar_against_mass_with_mw(self):
        result = solve_dilution(c1="1 M", c2="180.16 mg/mL", v2="1 mL",
                                mw="180.16 g/mol")
        self.assertAlmostEqual(result.stock_volume_ul, 1000.0)

    def test_concentrating_refused(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="1 mM", c2="10 mM", v2="100 uL")

    def test_unit_trap_concentrating_refused(self):
        # 500 uM stock cannot make 1 mM final, a classic slip.
        with self.assertRaises(DiluteError):
            solve_dilution(c1="500 uM", c2="1 mM", v2="100 uL")

    def test_wrong_unknown_count(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 mM", c2="1 mM")
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 mM", v1="10 uL", c2="1 mM", v2="100 uL")
        with self.assertRaises(DiluteError):
            solve_dilution()

    def test_wrong_kinds_refused(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 uL", c2="1 mM", v2="100 uL")
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 mM", c2="1 mM", v2="100 mg")

    def test_stock_volume_exceeding_final_refused(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 mM", v1="200 uL", v2="100 uL")

    def test_equal_concentrations_warn(self):
        result = solve_dilution(c1="1 mM", c2="1 mM", v2="100 uL")
        self.assertTrue(any("no dilution" in w for w in result.warnings))

    def test_tiny_stock_volume_warns(self):
        result = solve_dilution(c1="1 M", c2="1 uM", v2="100 uL")
        self.assertTrue(any("below 0.5 uL" in w for w in result.warnings))

    def test_roundtrip_property(self):
        # Solve for v1, then solve back for c2, across a grid.
        for c1_mm in (0.1, 1, 10, 250, 1000):
            for factor in (2, 5, 10, 100):
                c2_mm = c1_mm / factor
                first = solve_dilution(c1=str(c1_mm) + " mM",
                                       c2=str(c2_mm) + " mM", v2="500 uL")
                back = solve_dilution(
                    c1=str(c1_mm) + " mM",
                    v1=str(first.stock_volume_ul) + " uL", v2="500 uL")
                with self.subTest(c1=c1_mm, factor=factor):
                    self.assertAlmostEqual(
                        back.final_concentration.value, c2_mm / 1000.0,
                        places=12)


class TestSerialDilution(unittest.TestCase):
    def test_basic_plan(self):
        plan = plan_serial("10 mM", 10, 3, "100 uL")
        self.assertEqual(len(plan), 3)
        self.assertAlmostEqual(plan[0].concentration.value, 1e-3)
        self.assertAlmostEqual(plan[1].concentration.value, 1e-4)
        self.assertAlmostEqual(plan[2].concentration.value, 1e-5)
        self.assertAlmostEqual(plan[0].diluent_ul, 900.0)
        self.assertAlmostEqual(plan[0].total_ul, 1000.0)

    def test_fold_text_factor(self):
        plan = plan_serial("1 mg/mL", "10-fold", 2, "50 uL")
        self.assertAlmostEqual(plan[1].concentration.value, 0.01)

    def test_fraction_factor(self):
        self.assertEqual(parse_fold_dilution("1/10"), 10.0)
        plan = plan_serial("10 mM", "1/10", 1, "100 uL")
        self.assertAlmostEqual(plan[0].concentration.value, 1e-3)

    def test_explicit_total_agreeing(self):
        plan = plan_serial("10 mM", 10, 1, "100 uL", total="1 mL")
        self.assertAlmostEqual(plan[0].diluent_ul, 900.0)

    def test_contradictory_total_refused(self):
        with self.assertRaises(DiluteError):
            plan_serial("10 mM", 10, 1, "100 uL", total="500 uL")

    def test_ratio_factor_refused_as_ambiguous(self):
        with self.assertRaises(AmbiguousError):
            plan_serial("10 mM", "1:10", 3, "100 uL")

    def test_factor_one_refused(self):
        with self.assertRaises(DiluteError):
            plan_serial("10 mM", 1, 3, "100 uL")

    def test_factor_below_one_refused(self):
        with self.assertRaises(DiluteError):
            plan_serial("10 mM", 0.5, 3, "100 uL")
        with self.assertRaises(DiluteError):
            parse_fold_dilution("2/1")

    def test_bad_steps_refused(self):
        for steps in (0, -1, 2.5, "3", 1001):
            with self.subTest(steps=repr(steps)):
                with self.assertRaises(DiluteError):
                    plan_serial("10 mM", 10, steps, "100 uL")

    def test_tiny_transfer_warns(self):
        plan = plan_serial("10 mM", 10, 1, "0.2 uL")
        self.assertTrue(any("below 0.5 uL" in w for w in plan[0].warnings))

    def test_serial_matches_repeated_solve(self):
        plan = plan_serial("100 mM", 5, 4, "200 uL")
        expected = 0.1
        for step in plan:
            expected = expected / 5
            self.assertAlmostEqual(step.concentration.value, expected)


class TestMassAndMolarity(unittest.TestCase):
    def test_mass_needed_glucose(self):
        # 1 M glucose (180.16 g/mol) in 100 mL is 18.016 g.
        mass = mass_needed("1 M", "180.16 g/mol", "100 mL")
        self.assertAlmostEqual(mass.value, 18016.0, places=6)

    def test_mass_needed_millimolar(self):
        mass = mass_needed("1 mM", "180.16 g/mol", "1 L")
        self.assertAlmostEqual(mass.value, 180.16, places=6)

    def test_molarity_from_mass(self):
        molar = molarity_from_mass("18.016 g", "180.16 g/mol", "100 mL")
        self.assertAlmostEqual(molar.value, 1.0, places=9)

    def test_mass_molarity_roundtrip(self):
        for conc in ("0.5 mM", "10 mM", "2 M", "100 uM"):
            mass = mass_needed(conc, "342.3 g/mol", "250 mL")
            back = molarity_from_mass(str(mass.value) + " mg",
                                      "342.3 g/mol", "250 mL")
            with self.subTest(conc=conc):
                self.assertAlmostEqual(
                    back.value, parse_quantity(conc).value, places=12)

    def test_wrong_kinds_refused(self):
        with self.assertRaises(DiluteError):
            mass_needed("1 mg/mL", "180 g/mol", "100 mL")
        with self.assertRaises(DiluteError):
            molarity_from_mass("1 mL", "180 g/mol", "100 mL")


class TestPercentConversions(unittest.TestCase):
    def test_percent_wv_trap(self):
        # 1 percent w/v is 10 mg/mL, not 1 mg/mL. The tenfold trap.
        self.assertEqual(percent_wv_to_mass_conc("1% w/v").value, 10.0)
        self.assertEqual(percent_wv_to_mass_conc("5% w/v").value, 50.0)
        self.assertEqual(percent_wv_to_mass_conc("0.9% w/v").value, 9.0)

    def test_mass_conc_to_percent(self):
        self.assertEqual(mass_conc_to_percent_wv("10 mg/mL").value, 1.0)
        self.assertEqual(mass_conc_to_percent_wv("9 mg/mL").value, 0.9)

    def test_percent_roundtrip(self):
        for text in ("0.1% w/v", "1% w/v", "5% w/v", "20% w/v"):
            converted = percent_wv_to_mass_conc(text)
            back = mass_conc_to_percent_wv(str(converted.value) + " mg/mL")
            with self.subTest(text=text):
                self.assertAlmostEqual(back.value,
                                       parse_quantity(text).value)

    def test_saline_sanity(self):
        # 0.9 percent saline is 9 mg/mL NaCl, a known bench anchor.
        self.assertEqual(percent_wv_to_mass_conc("0.9% w/v").value, 9.0)


class TestConvertConcentration(unittest.TestCase):
    def test_molar_to_mass_with_mw(self):
        converted = convert_concentration("1 M", "mass_conc",
                                          mw="180.16 g/mol")
        self.assertAlmostEqual(converted.value, 180.16)

    def test_mass_to_molar_with_mw(self):
        converted = convert_concentration("180.16 mg/mL", "molar",
                                          mw="180.16 g/mol")
        self.assertAlmostEqual(converted.value, 1.0)

    def test_without_mw_refused(self):
        with self.assertRaises(AmbiguousError):
            convert_concentration("1 M", "mass_conc")

    def test_incompatible_kinds_refused(self):
        with self.assertRaises(DiluteError):
            convert_concentration("70% v/v", "mass_conc")
        with self.assertRaises(DiluteError):
            convert_concentration("10x", "molar")


class TestPipetting(unittest.TestCase):
    def test_below_half_microlitre_warns(self):
        warnings = pipetting_warnings(0.2)
        self.assertTrue(any("below 0.5 uL" in w for w in warnings))

    def test_under_two_microlitres_warns(self):
        warnings = pipetting_warnings(1.0)
        self.assertTrue(any("under 2 uL" in w for w in warnings))

    def test_normal_volume_quiet(self):
        self.assertEqual(pipetting_warnings(100.0), [])
        self.assertEqual(pipetting_warnings(0.5)[0].count("under 2"), 1)

    def test_over_p1000_warns(self):
        warnings = pipetting_warnings(5000.0)
        self.assertTrue(any("over 1000 uL" in w for w in warnings))

    def test_zero_warns(self):
        self.assertTrue(pipetting_warnings(0.0))

    def test_negative_refused(self):
        with self.assertRaises(DiluteError):
            pipetting_warnings(-1.0)

    def test_check_protocol_line_volume_warning(self):
        quantity = check_protocol_line("0.2 uL")
        self.assertTrue(quantity.warnings)

    def test_check_protocol_line_concentration_quiet(self):
        quantity = check_protocol_line("5 mM")
        self.assertEqual(quantity.warnings, ())


class TestRounding(unittest.TestCase):
    def test_format_sig(self):
        cases = [(0, "0"), (1.23456, "1.23"), (1234.5, "1230"),
                 (0.000123456, "0.000123"), (10.0, "10"), (2.5, "2.5"),
                 (18016.0, "18000")]
        for value, expected in cases:
            with self.subTest(value=value):
                self.assertEqual(format_sig(value), expected)

    def test_format_sig_bad_arguments(self):
        for sig in (0, -1, 16, 2.5, "3"):
            with self.subTest(sig=repr(sig)):
                with self.assertRaises(DiluteError):
                    format_sig(1.0, sig=sig)

    def test_round_to_pipette(self):
        rounded, error = round_to_pipette(10.3, step_ul=0.5)
        self.assertEqual(rounded, 10.5)
        self.assertAlmostEqual(error, abs(10.5 - 10.3) / 10.3 * 100)

    def test_round_to_zero_refused(self):
        with self.assertRaises(DiluteError):
            round_to_pipette(0.1, step_ul=0.5)

    def test_round_exact_no_error(self):
        rounded, error = round_to_pipette(100.0, step_ul=0.5)
        self.assertEqual((rounded, error), (100.0, 0.0))


class TestCommandLine(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, "dilute.py"] + list(args),
            capture_output=True, text=True, timeout=30)

    def test_cli_dilute(self):
        proc = self.run_cli("dilute", "10 mM", "1 mM", "100 uL")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("stock volume: 10 uL", proc.stdout)
        self.assertIn("diluent volume: 90 uL", proc.stdout)

    def test_cli_refuses_bare_percent(self):
        proc = self.run_cli("check", "5%")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("REFUSED", proc.stderr)

    def test_cli_refuses_ratio_without_mode(self):
        proc = self.run_cli("check", "1:10")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("ambiguous", proc.stderr)

    def test_cli_serial(self):
        proc = self.run_cli("serial", "10 mM", "10", "2", "100 uL")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("step 1", proc.stdout)
        self.assertIn("step 2", proc.stdout)

    def test_cli_mass(self):
        proc = self.run_cli("mass", "1 M", "180.16 g/mol", "100 mL")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("18016 mg", proc.stdout)

    def test_cli_percent(self):
        proc = self.run_cli("percent", "5% w/v")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("50 mg/mL", proc.stdout)

    def test_cli_ratio_total(self):
        proc = self.run_cli("ratio", "1:10", "total")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("10-fold", proc.stdout)

    def test_cli_ratio_plus(self):
        proc = self.run_cli("ratio", "1:10", "plus")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("11-fold", proc.stdout)

    def test_cli_tiny_volume_warning(self):
        proc = self.run_cli("dilute", "1 M", "1 uM", "100 uL")
        self.assertEqual(proc.returncode, 0)
        self.assertIn("WARNING", proc.stdout)


class TestMoreEdgeCases(unittest.TestCase):
    def test_describe_uses_canonical_units(self):
        self.assertEqual(parse_quantity("10 mM").describe(), "0.01 M")
        self.assertEqual(parse_quantity("500 ug/mL").describe(), "0.5 mg/mL")

    def test_fold_dilution_text_variants(self):
        self.assertEqual(parse_fold_dilution("10-fold dilution"), 10.0)
        self.assertEqual(parse_fold_dilution("10 fold"), 10.0)
        self.assertEqual(parse_fold_dilution(10), 10.0)

    def test_fold_dilution_garbage_refused(self):
        for text in ("ten-fold", "", "1/0", "0-fold"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_fold_dilution(text)

    def test_serial_fold_stock(self):
        plan = plan_serial("100x", 10, 2, "10 uL")
        self.assertAlmostEqual(plan[0].concentration.value, 10.0)
        self.assertAlmostEqual(plan[1].concentration.value, 1.0)

    def test_convert_percent_wv_to_molar_with_mw(self):
        # 18.016 percent w/v glucose is 180.16 mg/mL, which is 1 M.
        converted = convert_concentration("18.016% w/v", "molar",
                                          mw="180.16 g/mol")
        self.assertAlmostEqual(converted.value, 1.0, places=9)

    def test_round_to_pipette_negative_refused(self):
        with self.assertRaises(DiluteError):
            round_to_pipette(-5.0)
        with self.assertRaises(DiluteError):
            round_to_pipette(5.0, step_ul=0)

    def test_zero_stock_cannot_make_positive_final(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="0 mM", c2="1 mM", v2="100 uL")

    def test_scientific_notation_negative_exponent(self):
        self.assertAlmostEqual(parse_quantity("5e-6 M").value, 5e-6)

    def test_litre_scale_dilution_warns_over_p1000(self):
        result = solve_dilution(c1="10x", c2="1x", v2="1 L")
        self.assertTrue(any("over 1000 uL" in w for w in result.warnings))

    def test_cli_molarity(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "molarity", "18.016 g",
             "180.16 g/mol", "100 mL"],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("1000 mM", proc.stdout)

    def test_cli_check(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "check", "5 mM"],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0)
        self.assertIn("0.005 M", proc.stdout)

    def test_cli_concentrating_refused(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "dilute", "1 mM", "10 mM",
             "100 uL"],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("REFUSED", proc.stderr)


class TestHostileJudgeRound(unittest.TestCase):
    """Cases a hostile Precision judge would feed it first."""

    def test_decimal_comma_refused_not_guessed(self):
        for text in ("1,5 mM", "1,000 uL"):
            with self.subTest(text=text):
                with self.assertRaises(AmbiguousError):
                    parse_quantity(text)

    def test_unicode_digits_parse_like_ascii(self):
        self.assertAlmostEqual(parse_quantity("٥ mM").value, 0.005)
        self.assertAlmostEqual(parse_quantity("５ mM").value, 0.005)
        self.assertAlmostEqual(parse_quantity("5\u00a0mM").value, 0.005)

    def test_vulgar_and_mixed_fractions(self):
        self.assertEqual(parse_quantity("½ mL").value, 500.0)
        self.assertEqual(parse_quantity("1½ mL").value, 1500.0)
        self.assertEqual(parse_quantity("1 1/2 mL").value, 1500.0)
        with self.assertRaises(DiluteError):
            parse_quantity("1 3/2 mL")
        with self.assertRaises(DiluteError):
            parse_quantity("1 1/0 mL")

    def test_caret_scientific_notation_for_counts(self):
        self.assertEqual(parse_quantity("10^6 cells/mL").value, 1e6)
        self.assertEqual(parse_quantity("2.5x10^6 cells/mL").value, 2.5e6)
        self.assertEqual(parse_quantity("10⁶ CFU/mL").value, 1e6)
        with self.assertRaises(DiluteError):
            parse_quantity("10^999 cells/mL")

    def test_mol_per_litre_family(self):
        self.assertAlmostEqual(parse_quantity("5 mmol/L").value, 0.005)
        self.assertAlmostEqual(parse_quantity("5 umol/L").value, 5e-6)
        self.assertAlmostEqual(parse_quantity("5 mol/L").value, 5.0)

    def test_cells_dilute_against_cells_only(self):
        result = solve_dilution(c1="2e6 cells/mL", c2="5e5 cells/mL",
                                v2="10 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 2500.0)
        self.assertAlmostEqual(result.dilution_factor, 4.0)
        with self.assertRaises(DiluteError):
            solve_dilution(c1="2e6 cells/mL", c2="5e5 CFU/mL", v2="10 mL")
        with self.assertRaises(DiluteError):
            solve_dilution(c1="100 U/mL", c2="10 IU/mL", v2="1 mL")

    def test_antibody_and_primer_and_dmso_lines(self):
        result = solve_dilution(c1="1 mg/mL", c2="5 ug/mL", v2="1 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 5.0)
        result = solve_dilution(c1="100 uM", c2="0.5 uM", v2="25 uL")
        self.assertAlmostEqual(result.stock_volume_ul, 0.125)
        self.assertTrue(result.warnings)
        result = solve_dilution(c1="100% v/v", c2="0.1% v/v", v2="10 mL")
        self.assertAlmostEqual(result.stock_volume_ul, 10.0)

    def test_percent_vv_over_100_impossible(self):
        with self.assertRaises(DiluteError):
            parse_quantity("150% v/v")
        with self.assertRaises(DiluteError):
            solve_dilution(c1="100% v/v", c2="150% v/v", v2="100 uL")

    def test_od_temperature_ppm_refused_with_reason(self):
        for text in ("0.5 OD", "OD600 0.5", "37 °C", "5 ppm"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_overflow_refused_never_infinity(self):
        calls = [
            lambda: parse_quantity("1e308 kg"),
            lambda: parse_quantity("1e308 kDa"),
            lambda: mass_needed("1e308 M", "1e308 g/mol", "1 L"),
            lambda: molarity_from_mass("1e308 kg", "1 Da", "1 nL"),
            lambda: convert_concentration("1e308 M", "mass_conc",
                                          mw="1e308 g/mol"),
            lambda: percent_wv_to_mass_conc("1e308% w/v"),
            lambda: round_to_pipette(1e308, step_ul=1e-308),
            lambda: parse_ratio("1e308:1e308", mode="plus"),
        ]
        for call in calls:
            with self.assertRaises(DiluteError):
                call()

    def test_underflow_refused_never_silent_zero(self):
        with self.assertRaises(DiluteError):
            parse_quantity("1e-320 pM")
        with self.assertRaises(DiluteError):
            plan_serial("1e-300 M", 10, 1000, "100 uL")

    def test_zero_final_is_plain_diluent_refused(self):
        with self.assertRaises(DiluteError):
            solve_dilution(c1="10 mM", c2="0 mM", v2="100 uL")

    def test_long_input_and_null_byte_refused(self):
        with self.assertRaises(DiluteError):
            parse_quantity("9" * 5000 + " mM")
        with self.assertRaises(DiluteError):
            parse_quantity("5 mM\x00")
        with self.assertRaises(DiluteError):
            parse_quantity("\x00")

    def test_duplicate_and_trailing_units_refused(self):
        for text in ("5 mM mM", "5 mM extra", "10x PBS", "5 ug/mL antibody"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_quantity(text)

    def test_format_sig_threshold_crossing(self):
        self.assertEqual(format_sig(999999), "1e+06")
        self.assertEqual(format_sig(0.000123456), "0.000123")

    def test_fold_junk_refused(self):
        for text in ("10abc", "10-foldjunk", "1/10/10", "nan-fold",
                     "inf-fold", "1_0-fold"):
            with self.subTest(text=text):
                with self.assertRaises(DiluteError):
                    parse_fold_dilution(text)


class TestBatchProtocol(unittest.TestCase):
    """Whole protocol checking, one verdict per line."""

    def test_batch_mixed_protocol_counts_and_line_numbers(self):
        report = check_protocol(
            "# heading\n"
            "\n"
            "0.9% w/v\n"
            "dilute 10 mM -> 1 mM in 100 uL\n"
            "5%\n"
            "0.2 uL\n")
        self.assertEqual([line.number for line in report.lines], [3, 4, 5, 6])
        self.assertEqual([line.status for line in report.lines],
                         ["PASS", "PASS", "REFUSED", "WARN"])
        self.assertEqual((report.passed, report.warned, report.refused,
                          report.checked), (2, 1, 1, 4))
        self.assertFalse(report.ok)
        self.assertIn("pipette 10 uL stock", report.lines[1].message)

    def test_batch_all_supported_line_forms(self):
        report = check_protocol("\n".join([
            "serial start 10 mM factor 10-fold steps 3 transfer 100 uL",
            "percent 5% w/v",
            "ratio 1:10 total",
            "ratio 1:10 plus",
            "mass concentration 1 M mw 180.16 g/mol volume 100 mL",
            "molarity mass 18.016 g mw 180.16 g/mol volume 100 mL",
            "dilute 10 mg/mL -> 1 mM in 1 mL mw 180.16 g/mol",
            "check 2.5x10^6 cells/mL",
        ]))
        self.assertEqual(report.refused, 0, [line.message for line in report.lines])
        self.assertEqual(report.passed, 8)
        self.assertTrue(report.ok)

    def test_batch_one_bad_line_never_hides_the_rest(self):
        report = check_protocol("5%\n10 mM\n1:10\n0.9% w/v\n")
        self.assertEqual([line.status for line in report.lines],
                         ["REFUSED", "PASS", "REFUSED", "PASS"])

    def test_batch_hostile_lines_refused_by_number(self):
        report = check_protocol("\n".join([
            "dilute 500 uM -> 1 mM in 100 uL",
            "dilute 10 mM 1 mM in 100 uL",
            "ratio 1:10",
            "serial start 10 mM factor 1:10 steps 3 transfer 100 uL",
            "mass concentration 1 M volume 100 mL",
            "5 mm",
            "1,5 mM",
            "dilute 150% v/v -> 10% v/v in 100 uL",
        ]))
        self.assertEqual(report.refused, 8)
        self.assertEqual([line.number for line in report.lines],
                         list(range(1, 9)))

    def test_batch_empty_and_comment_only(self):
        for text in ("", "\n\n", "# only a comment\n  # another\n"):
            with self.subTest(text=text):
                report = check_protocol(text)
                self.assertEqual(report.checked, 0)
                self.assertTrue(report.ok)

    def test_batch_huge_line_capped_not_echoed(self):
        report = check_protocol("9" * 5000 + " mM\n10 mM\n")
        self.assertEqual(report.lines[0].status, "REFUSED")
        self.assertLess(len(report.lines[0].text), 100)
        self.assertEqual(report.lines[1].status, "PASS")

    def test_batch_too_many_lines_and_chars_refused_wholesale(self):
        with self.assertRaises(DiluteError):
            check_protocol("10 mM\n" * 1001)
        with self.assertRaises(DiluteError):
            check_protocol("x" * 50001)
        with self.assertRaises(DiluteError):
            check_protocol(None)

    def test_batch_warn_for_unpipettable_dilution(self):
        report = check_protocol("dilute 1 M -> 1 uM in 100 uL\n")
        self.assertEqual(report.lines[0].status, "WARN")
        self.assertTrue(report.lines[0].warnings)

    def test_batch_sample_file_has_good_bad_and_warn(self):
        import os
        here = os.path.dirname(os.path.abspath(__file__))
        with open(os.path.join(here, "protocol.txt"),
                  encoding="utf-8") as handle:
            report = check_protocol(handle.read())
        self.assertGreater(report.passed, 0)
        self.assertGreater(report.warned, 0)
        self.assertGreater(report.refused, 0)

    def test_cli_protocol_file_exit_2_and_summary(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "protocol", "protocol.txt"],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("REFUSED", proc.stdout)
        self.assertIn("summary:", proc.stdout)
        self.assertIn("checked", proc.stdout)

    def test_cli_protocol_stdin_clean_exit_0(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "protocol", "-"],
            input="# clean\n0.9% w/v\ndilute 10 mM -> 1 mM in 100 uL\n",
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("2 pass, 0 warn, 0 refused, 2 checked", proc.stdout)

    def test_cli_protocol_missing_file_refused(self):
        proc = subprocess.run(
            [sys.executable, "dilute.py", "protocol", "no-such-file.txt"],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("REFUSED", proc.stderr)

    def test_batch_js_parity_on_protocol(self):
        import json
        import os
        import shutil
        node = shutil.which("node")
        if node is None:
            self.skipTest("node not available")
        here = os.path.dirname(os.path.abspath(__file__))
        protocol = ("# head\n0.9% w/v\ndilute 10 mM -> 1 mM in 100 uL\n"
                    "5%\n1:10\nratio 1:10 plus\n0.2 uL\n"
                    "serial start 10 mM factor 10-fold steps 2 "
                    "transfer 100 uL\n"
                    "mass concentration 1 M mw 180.16 g/mol "
                    "volume 100 mL\n")
        script = (
            "const fs=require('fs');"
            "const html=fs.readFileSync(process.argv[1],'utf8');"
            "const js=html.match(/<script>([\\s\\S]*)<\\/script>/)[1];"
            "const m={exports:{}};"
            "new Function('module','exports',js)(m,m.exports);"
            "const r=m.exports.checkProtocol(process.argv[2]);"
            "console.log(JSON.stringify(r.lines.map(function(l){"
            "return [l.number,l.status];})));"
        )
        proc = subprocess.run(
            [node, "-e", script, os.path.join(here, "index.html"), protocol],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        js_lines = [tuple(pair) for pair in json.loads(proc.stdout)]
        py_lines = [(line.number, line.status)
                    for line in check_protocol(protocol).lines]
        self.assertEqual(js_lines, py_lines)


class TestJsParity(unittest.TestCase):
    """The page and the Python tool must refuse and accept together."""

    CORPUS = [
        "5 mM", "1,5 mM", "٥ mM", "½ mL", "1 1/2 mL", "2.5x10^6 cells/mL",
        "10^6 CFU/mL", "5 mmol/L", "150% v/v", "0.9% w/v", "5%", "1:10",
        "5 mm", "0.5 OD", "37 °C", "5 ppm", "1e308 kg", "5 U/mL",
        "100 IU/mL", "10x", "0.1% v/v", "5 ug/mL", "", "nan", "5 mM\x00",
    ]

    def test_page_core_matches_python_on_corpus(self):
        import json
        import os
        import shutil
        node = shutil.which("node")
        if node is None:
            self.skipTest("node not available")
        here = os.path.dirname(os.path.abspath(__file__))
        script = (
            "const fs=require('fs');"
            "const html=fs.readFileSync(process.argv[1],'utf8');"
            "const js=html.match(/<script>([\\s\\S]*)<\\/script>/)[1];"
            "const m={exports:{}};"
            "new Function('module','exports',js)(m,m.exports);"
            "const cases=JSON.parse(process.argv[2]);"
            "const out=cases.map(function(c){try{const q=m.exports."
            "parseQuantity(c);return {kind:q.kind,value:q.value};}"
            "catch(e){return {refused:true};}});"
            "console.log(JSON.stringify(out));"
        )
        proc = subprocess.run(
            [node, "-e", script, os.path.join(here, "index.html"),
             json.dumps(self.CORPUS)],
            capture_output=True, text=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        js_results = json.loads(proc.stdout)
        for text, js_result in zip(self.CORPUS, js_results):
            with self.subTest(text=text):
                try:
                    quantity = parse_quantity(text)
                except DiluteError:
                    self.assertTrue(js_result.get("refused"),
                                    "JS accepted what Python refused")
                else:
                    self.assertEqual(js_result.get("kind"), quantity.kind)
                    self.assertAlmostEqual(js_result.get("value"),
                                           quantity.value, places=12)


class TestSerialRescueAndMoleculeFloor(unittest.TestCase):
    def test_rescue_plan_for_unpipettable_stock(self):
        result = solve_dilution(c1="1 M", c2="1 nM", v2="1 mL")
        text = "\n".join(result.warnings)
        self.assertIn("serial rescue plan", text)
        self.assertIn("rescue step 4", text)
        self.assertIn("100 uL of the last tube plus 900 uL", text)

    def test_no_rescue_when_pipettable(self):
        result = solve_dilution(c1="10 mM", c2="1 mM", v2="100 uL")
        self.assertNotIn("rescue", "\n".join(result.warnings))

    def test_molecule_floor_warning(self):
        plan = plan_serial("1 M", "10-fold", 30, "100 uL")
        text = "\n".join(w for step in plan for w in step.warnings)
        self.assertIn("below one molecule", text)

    def test_no_molecule_floor_warning_early(self):
        plan = plan_serial("1 M", "10-fold", 3, "100 uL")
        text = "\n".join(w for step in plan for w in step.warnings)
        self.assertNotIn("molecule", text)


if __name__ == "__main__":
    unittest.main()
