"""Dilute, a lab dilution and concentration checker.

The point is refusal. A protocol line that is impossible, ambiguous, or
outside pipetting reality should fail loudly here, before it fails quietly
at the bench. Python standard library only.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from dataclasses import dataclass, field


class DiluteError(ValueError):
    """Any input Dilute refuses to guess about."""


class AmbiguousError(DiluteError):
    """Input with more than one common meaning. The caller must choose."""


# Canonical bases: molar concentration in mol per litre (M), mass
# concentration in mg per mL, volume in microlitres (uL), mass in mg,
# molecular weight in g per mol, fold stock as a plain multiple (x).

MOLAR_TO_M = {
    "M": 1.0,
    "mM": 1e-3,
    "uM": 1e-6,
    "nM": 1e-9,
    "pM": 1e-12,
}

MASS_TO_MG = {
    "kg": 1e6,
    "g": 1e3,
    "mg": 1.0,
    "ug": 1e-3,
    "ng": 1e-6,
    "pg": 1e-9,
}

VOLUME_TO_UL = {
    "L": 1e6,
    "mL": 1e3,
    "uL": 1.0,
    "nL": 1e-3,
}

# Micro sign variants seen in copied protocols. Both map to plain u.
MICRO_VARIANTS = ("µ", "μ")

NUMBER = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
QUANTITY_RE = re.compile(r"^\s*(" + NUMBER + r")\s*(.*?)\s*$")
MAX_INPUT_CHARS = 200

MOL_PER_LITRE_TO_M = {
    "mol/L": 1.0,
    "mmol/L": 1e-3,
    "umol/L": 1e-6,
    "nmol/L": 1e-9,
    "pmol/L": 1e-12,
}

# Count concentrations dilute only against their own kind. Cells and
# colony forming units are not interchangeable, and neither are enzyme
# units and international units, so each gets its own kind.
COUNT_KINDS = {
    "cells": "cell_conc",
    "cell": "cell_conc",
    "CFU": "cfu_conc",
    "cfu": "cfu_conc",
    "U": "activity_conc",
    "IU": "iu_conc",
}

VULGAR_FRACTIONS = {
    "\u00bd": 0.5, "\u00bc": 0.25, "\u00be": 0.75,
    "\u2153": 1 / 3, "\u2154": 2 / 3, "\u215b": 0.125,
    "\u215c": 0.375, "\u215d": 0.625, "\u215e": 0.875,
    "\u2155": 0.2, "\u2156": 0.4, "\u2157": 0.6, "\u2158": 0.8,
    "\u2159": 1 / 6, "\u215a": 5 / 6,
}

SUPERSCRIPT_DIGITS = {
    "\u2070": "0", "\u00b9": "1", "\u00b2": "2", "\u00b3": "3",
    "\u2074": "4", "\u2075": "5", "\u2076": "6", "\u2077": "7",
    "\u2078": "8", "\u2079": "9", "\u207b": "-",
}


def _short(text) -> str:
    """Truncated repr, so a hostile megabyte input stays out of logs."""
    shown = repr(text)
    if len(shown) > 80:
        shown = shown[:77] + "..."
    return shown


def _normalise_text(text: str) -> str:
    """Fold copied protocol typography into plain ASCII digits.

    Arabic Indic, Devanagari and fullwidth digits, vulgar fractions,
    superscript exponents and non breaking spaces all appear in copied
    protocols. They mean the same numbers, so they parse the same.
    """
    out = []
    for char in text:
        code = ord(char)
        folded = None
        for base in (0x0660, 0x06F0, 0x0966, 0xFF10):
            if base <= code <= base + 9:
                folded = str(code - base)
                break
        if folded is not None:
            out.append(folded)
        elif char in ("\u00a0", "\u2009", "\u202f", "\u2007"):
            out.append(" ")
        elif char == "\u00d7":
            out.append("x")
        else:
            out.append(char)
    text = "".join(out)
    # Superscript exponent after 10, for example 10 with superscript 6.
    text = re.sub(
        r"10([\u2070\u00b9\u00b2\u00b3\u2074-\u2079\u207b]+)",
        lambda m: "10^" + "".join(SUPERSCRIPT_DIGITS[c] for c in m.group(1)),
        text,
    )
    # Vulgar fraction, alone or after a whole number, for example 1 and
    # a half written as one glyph pair.
    def vulgar(match):
        whole = match.group(1)
        value = VULGAR_FRACTIONS[match.group(2)]
        if whole:
            value += int(whole)
        return repr(value)
    text = re.sub(r"([0-9]+)?([" + "".join(VULGAR_FRACTIONS) + r"])",
                  vulgar, text)
    return text


def _guard_input(text, what: str = "quantity") -> str:
    if not isinstance(text, str):
        raise DiluteError(what + " must be text, got " + _short(text))
    if len(text) > MAX_INPUT_CHARS:
        raise DiluteError(
            what + " is " + str(len(text)) + " characters, over the "
            + str(MAX_INPUT_CHARS) + " character limit. Refused rather "
            "than parsed, a protocol quantity is never that long."
        )
    for char in text:
        if ord(char) < 32 and char not in "\t\n\r":
            raise DiluteError(
                what + " contains a control character (code "
                + str(ord(char)) + "), refused"
            )
        if ord(char) == 127:
            raise DiluteError(what + " contains a control character, refused")
    return _normalise_text(text)


def _finite_result(value: float, what: str) -> float:
    """Computed values must stay physical. Overflow is a refusal."""
    if math.isnan(value):
        raise DiluteError(what + " came out as NaN, refused")
    if math.isinf(value):
        raise DiluteError(
            what + " overflowed past the largest representable number. "
            "The inputs are outside physical range, refused rather than "
            "reported as infinity."
        )
    if value == 0:
        raise DiluteError(
            what + " underflowed to zero. The inputs are outside physical "
            "range, refused rather than reported as zero."
        )
    if value < 0:
        raise DiluteError(what + " came out negative, refused")
    return value


def _normalise_unit(unit: str) -> str:
    unit = unit.strip()
    for micro in MICRO_VARIANTS:
        unit = unit.replace(micro, "u")
    unit = unit.replace(" ", "")
    # Litre spelling variants. Case matters elsewhere: mM is not M, and
    # mg is not Mg, so only the litre letter is folded.
    unit = unit.replace("ml", "mL").replace("ul", "uL").replace("nl", "nL")
    if unit.endswith("/l"):
        unit = unit[:-2] + "/L"
    if unit == "l":
        unit = "L"
    return unit


def _check_number(value: float, what: str, allow_zero: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise DiluteError(what + " must be a number, got " + repr(value))
    value = float(value)
    if math.isnan(value):
        raise DiluteError(what + " is NaN, which is not a physical quantity")
    if math.isinf(value):
        raise DiluteError(what + " is infinite, which is not a physical quantity")
    if value < 0:
        raise DiluteError(what + " is negative (" + repr(value) + "), refused")
    if value == 0 and not allow_zero:
        raise DiluteError(what + " is zero, refused where a positive value is required")
    return value


@dataclass(frozen=True)
class Quantity:
    """A parsed quantity in canonical units.

    kind is one of molar, mass_conc, percent_wv, percent_vv, fold_stock,
    volume, mass, molecular_weight.
    value is in the canonical base for that kind. For percent kinds the
    value is the percent number itself, so 5 means 5 percent.
    """

    kind: str
    value: float
    original: str = ""
    warnings: tuple = field(default=())

    def describe(self) -> str:
        labels = {
            "molar": "M",
            "mass_conc": "mg/mL",
            "cell_conc": "cells/mL",
            "cfu_conc": "CFU/mL",
            "activity_conc": "U/mL",
            "iu_conc": "IU/mL",
            "percent_wv": "% w/v",
            "percent_vv": "% v/v",
            "fold_stock": "x",
            "volume": "uL",
            "mass": "mg",
            "molecular_weight": "g/mol",
        }
        return format_sig(self.value) + " " + labels[self.kind]


def parse_quantity(text, allow_zero: bool = False) -> Quantity:
    """Parse a messy protocol quantity, or refuse with a clear reason."""
    raw = _guard_input(text).strip()
    if not raw:
        raise DiluteError("empty quantity, nothing to parse")
    if "," in raw:
        raise AmbiguousError(
            _short(text) + " contains a comma. A comma can be a decimal "
            "mark (1,5) or a thousands separator (1,000), and guessing "
            "wrong is a thousandfold error. Write a dot for decimals "
            "and no separator for thousands."
        )
    lowered = raw.lower()
    if lowered in ("nan", "+nan", "-nan", "inf", "+inf", "-inf",
                   "infinity", "+infinity", "-infinity"):
        raise DiluteError(_short(text) + " is not a physical quantity")
    if ":" in raw:
        raise AmbiguousError(
            "ratio " + _short(text) + " is ambiguous: 1:10 can mean 1 part in "
            "10 parts total, or 1 part plus 10 parts diluent (1 in 11). "
            "Say which convention with parse_ratio(text, mode) where mode "
            "is 'total' or 'plus'."
        )
    # Caret scientific notation, common for cell counts: 10^6 cells/mL
    # and 2.5x10^6 cells/mL. The exponent must be a whole number.
    caret = re.match(
        r"^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+))\s*[x*]\s*10\^"
        r"([+-]?[0-9]+)\s*(.*?)\s*$", raw)
    bare_caret = None
    if not caret:
        bare_caret = re.match(r"^10\^([+-]?[0-9]+)\s*(.*?)\s*$", raw)
    mixed = None
    if not caret and not bare_caret:
        mixed = re.match(
            r"^([0-9]+)\s+([0-9]+)/([0-9]+)\s+(.*?)\s*$", raw)
    if caret or bare_caret or mixed:
        if caret:
            mantissa = float(caret.group(1))
            exponent = int(caret.group(2))
            unit_text = caret.group(3)
            if abs(exponent) > 308:
                raise DiluteError(
                    "exponent in " + _short(text) + " is outside physical "
                    "range, refused")
            number = mantissa * (10.0 ** exponent)
        elif bare_caret:
            exponent = int(bare_caret.group(1))
            unit_text = bare_caret.group(2)
            if abs(exponent) > 308:
                raise DiluteError(
                    "exponent in " + _short(text) + " is outside physical "
                    "range, refused")
            number = 10.0 ** exponent
        else:
            whole = int(mixed.group(1))
            numerator = int(mixed.group(2))
            denominator = int(mixed.group(3))
            unit_text = mixed.group(4)
            if denominator == 0:
                raise DiluteError(
                    "mixed fraction in " + _short(text)
                    + " divides by zero, refused")
            if numerator >= denominator:
                raise AmbiguousError(
                    "mixed fraction in " + _short(text) + " has a part "
                    "larger than one whole. Write it as a decimal so "
                    "there is no doubt.")
            number = whole + numerator / denominator
        _check_number(number, "quantity " + _short(text),
                      allow_zero=allow_zero)
        if number == 0 and not allow_zero:
            raise DiluteError("quantity " + _short(text) + " is zero")
        unit = _normalise_unit(unit_text)
        return _quantity_from_unit(number, unit, unit_text, raw, text,
                                   allow_zero)
    match = QUANTITY_RE.match(raw)
    if not match:
        if re.match(r"(?i:^od\s*[0-9]*\b)", raw):
            raise AmbiguousError(
                _short(text) + " is an optical density reading. OD is "
                "not a concentration without a calibration curve for "
                "this organism and instrument, so it cannot be diluted "
                "on paper. Convert it to cells/mL or CFU/mL first.")
        raise DiluteError("cannot parse quantity " + _short(text))
    number_text, unit_text = match.group(1), match.group(2)
    try:
        number = float(number_text)
    except ValueError:
        raise DiluteError("cannot parse number in " + _short(text))
    _check_number(number, "quantity " + _short(text), allow_zero=allow_zero)
    unit = _normalise_unit(unit_text)
    return _quantity_from_unit(number, unit, unit_text, raw, text,
                               allow_zero)


def _make(kind, value, raw, source_number=None):
    """Build a Quantity, refusing overflow and silent underflow."""
    if math.isnan(value) or math.isinf(value):
        raise DiluteError(
            "quantity " + _short(raw) + " overflowed in canonical units. "
            "Outside physical range, refused rather than reported as "
            "infinity.")
    if value == 0 and source_number not in (None, 0, 0.0):
        raise DiluteError(
            "quantity " + _short(raw) + " underflowed to zero in "
            "canonical units. Outside physical range, refused rather "
            "than reported as zero.")
    if kind == "percent_vv" and value > 100:
        raise DiluteError(
            _short(raw) + " is over 100 percent v/v. A liquid cannot be "
            "more than all of itself, check for a unit trap.")
    return Quantity(kind, value, raw)


def _quantity_from_unit(number, unit, unit_text, raw, text, allow_zero):

    if unit == "":
        raise AmbiguousError(
            "bare number " + _short(text) + " has no unit. A concentration, "
            "volume, or mass without a unit is a guess, refused."
        )
    if unit in MOLAR_TO_M:
        return _make("molar", number * MOLAR_TO_M[unit], raw, number)
    if unit in VOLUME_TO_UL:
        return _make("volume", number * VOLUME_TO_UL[unit], raw, number)
    if unit in MASS_TO_MG:
        return _make("mass", number * MASS_TO_MG[unit], raw, number)
    if unit in ("g/mol", "Da"):
        return _make("molecular_weight", number, raw, number)
    if unit == "kDa":
        return _make("molecular_weight", number * 1000.0, raw, number)
    if unit in ("x", "X"):
        return _make("fold_stock", number, raw, number)
    if unit in ("fold", "-fold"):
        return _make("fold_stock", number, raw, number)
    if unit == "%":
        raise AmbiguousError(
            _short(text) + " gives a percent with no basis. Percent can be "
            "w/v (grams per 100 mL), v/v (mL per 100 mL), or w/w (grams "
            "per 100 g), and they are different solutions. Write the "
            "basis, for example '5% w/v'."
        )
    if unit in ("%w/v", "%(w/v)"):
        return _make("percent_wv", number, raw, number)
    if unit in ("%v/v", "%(v/v)"):
        return _make("percent_vv", number, raw, number)
    if unit in ("%w/w", "%(w/w)"):
        raise AmbiguousError(
            _short(text) + " is percent w/w. Converting it to a volume based "
            "concentration needs the solution density, which was not "
            "given. Supply density, or restate as w/v."
        )
    if unit in MOL_PER_LITRE_TO_M:
        return _make("molar", number * MOL_PER_LITRE_TO_M[unit], raw, number)
    if unit in ("OD", "OD600", "AU", "od", "od600"):
        raise AmbiguousError(
            _short(text) + " is an optical density reading. OD is not a "
            "concentration without a calibration curve for this organism "
            "and instrument, so it cannot be diluted on paper. Convert "
            "it to cells/mL or CFU/mL first.")
    if unit in ("\u00b0C", "C", "\u00b0F", "F", "K", "celsius"):
        raise DiluteError(
            _short(text) + " is a temperature, not a concentration, "
            "volume, or mass. Dilute does not check incubation lines.")
    if unit in ("ppm", "ppb", "ppt"):
        raise AmbiguousError(
            _short(text) + " uses " + unit + " with no basis. Parts per "
            "million can be mass per mass or mass per volume, and they "
            "differ by density. Restate as mg/L or percent w/v.")
    if "/" in unit:
        top, _, bottom = unit.partition("/")
        if top in COUNT_KINDS and bottom in VOLUME_TO_UL:
            per_ml = number / (VOLUME_TO_UL[bottom] / 1000.0)
            return _make(COUNT_KINDS[top], per_ml, raw, number)
        if top in MASS_TO_MG and bottom in VOLUME_TO_UL:
            # mg per mL is the canonical mass concentration.
            mg = number * MASS_TO_MG[top]
            ml = VOLUME_TO_UL[bottom] / 1000.0
            return _make("mass_conc", mg / ml, raw, number)
        raise DiluteError(
            "unknown compound unit " + repr(unit_text) + " in " + _short(text)
        )
    raise DiluteError("unknown unit " + repr(unit_text) + " in " + _short(text))


def parse_ratio(text, mode=None) -> float:
    """Return the dilution factor for a ratio like 1:10.

    mode 'total' means 1 part in 10 parts total, factor 10.
    mode 'plus' means 1 part plus 10 parts diluent, factor 11.
    Without a mode this refuses, because both conventions are in use.
    """
    text = _guard_input(text, "ratio")
    if ":" not in text:
        raise DiluteError("ratio must look like '1:10', got " + _short(text))
    if "," in text:
        raise AmbiguousError(
            "ratio " + _short(text) + " contains a comma, which can be a "
            "decimal mark or a separator. Write decimals with a dot.")
    parts = text.strip().split(":")
    if len(parts) != 2:
        raise DiluteError("ratio must have exactly two parts, got " + _short(text))
    if not all(re.fullmatch(NUMBER, part.strip()) for part in parts):
        raise DiluteError("ratio parts must be numbers, got " + _short(text))
    try:
        left = float(parts[0].strip())
        right = float(parts[1].strip())
    except ValueError:
        raise DiluteError("ratio parts must be numbers, got " + _short(text))
    _check_number(left, "ratio left part")
    _check_number(right, "ratio right part")
    if mode is None:
        raise AmbiguousError(
            "ratio " + _short(text) + " is ambiguous: it can mean " + str(left)
            + " part in " + str(right) + " parts total, or " + str(left)
            + " part plus " + str(right) + " parts diluent. Pass mode "
            "'total' or 'plus'."
        )
    if mode == "total":
        if right < left:
            raise DiluteError(
                "ratio " + repr(text) + " with mode 'total' would concentrate, "
                "not dilute: the total is smaller than the part taken."
            )
        return _finite_result(right / left, "ratio factor")
    if mode == "plus":
        return _finite_result((left + right) / left, "ratio factor")
    raise DiluteError("ratio mode must be 'total' or 'plus', got " + repr(mode))


def parse_fold_dilution(text) -> float:
    """Parse '10-fold', '10 fold', or '1/10' into a dilution factor."""
    if isinstance(text, (int, float)):
        return _check_number(text, "dilution factor")
    if not isinstance(text, str):
        raise DiluteError("dilution factor must be text or a number")
    text = _guard_input(text, "dilution factor")
    if "," in text:
        raise AmbiguousError(
            "dilution factor " + _short(text) + " contains a comma, "
            "which can be a decimal mark or a separator. Write decimals "
            "with a dot.")
    raw = text.strip().lower()
    raw = raw.replace("dilution", "").strip()
    if raw.endswith("-fold"):
        raw = raw[:-5].strip()
    elif raw.endswith("fold"):
        raw = raw[:-4].strip()
    if "/" in raw:
        top, _, bottom = raw.partition("/")
        if not (re.fullmatch(NUMBER, top.strip())
                and re.fullmatch(NUMBER, bottom.strip())):
            raise DiluteError("cannot parse fold dilution " + _short(text))
        numerator = float(top.strip())
        denominator = float(bottom.strip())
        _check_number(numerator, "fold dilution numerator")
        _check_number(denominator, "fold dilution denominator")
        factor = denominator / numerator
    else:
        if not re.fullmatch(NUMBER, raw):
            raise DiluteError("cannot parse fold dilution " + _short(text))
        factor = float(raw)
    _finite_result(factor, "dilution factor")
    if factor < 1:
        raise DiluteError(
            "dilution factor " + repr(factor) + " is below 1, that is a "
            "concentration step, not a dilution"
        )
    return factor


def _as_quantity(value, expected_kinds, what, allow_zero=False) -> Quantity:
    if isinstance(value, Quantity):
        quantity = value
        _check_number(quantity.value, what, allow_zero=allow_zero)
    elif isinstance(value, str):
        quantity = parse_quantity(value, allow_zero=allow_zero)
    elif isinstance(value, (int, float)):
        raise AmbiguousError(
            what + " was given as a bare number " + repr(value) + " with no "
            "unit. Pass text with a unit, for example '5 mM' or '100 uL'."
        )
    else:
        raise DiluteError(what + " must be text with a unit, got " + repr(value))
    if quantity.kind not in expected_kinds:
        raise DiluteError(
            what + " must be " + " or ".join(expected_kinds) + ", got "
            + quantity.kind + " from " + repr(quantity.original)
        )
    return quantity


CONCENTRATION_KINDS = ("molar", "mass_conc", "percent_wv", "percent_vv",
                       "fold_stock", "cell_conc", "cfu_conc",
                       "activity_conc", "iu_conc")


def _concentration_in(quantity: Quantity, target_kind: str, mw=None) -> float:
    """Convert a concentration quantity into target_kind canonical value."""
    if quantity.kind == target_kind:
        if math.isnan(quantity.value) or math.isinf(quantity.value):
            raise DiluteError("converted concentration overflowed, refused")
        return quantity.value
    # Percent w/v and mass concentration convert directly.
    # 1 percent w/v is 1 g per 100 mL, which is 10 mg per mL.
    if quantity.kind == "percent_wv" and target_kind == "mass_conc":
        return _finite_result(quantity.value * 10.0, "converted concentration")
    if quantity.kind == "mass_conc" and target_kind == "percent_wv":
        return _finite_result(quantity.value / 10.0, "converted concentration")
    # Molar and mass concentration need a molecular weight.
    if {quantity.kind, target_kind} <= {"molar", "mass_conc", "percent_wv"}:
        if mw is None:
            raise AmbiguousError(
                "converting between molar and mass concentration needs a "
                "molecular weight. Pass mw, for example mw='180.16 g/mol'."
            )
        mw_value = _as_quantity(mw, ("molecular_weight",),
                                 "molecular weight").value
        mass_conc = quantity.value
        if quantity.kind == "percent_wv":
            mass_conc = quantity.value * 10.0
        if quantity.kind == "molar":
            # mol/L times g/mol gives g/L, which equals mg/mL.
            mass_conc = quantity.value * mw_value
        if target_kind == "mass_conc":
            return _finite_result(mass_conc, "converted concentration")
        if target_kind == "percent_wv":
            return _finite_result(mass_conc / 10.0,
                                  "converted concentration")
        # target molar: mg/mL equals g/L, divide by g/mol gives mol/L.
        return _finite_result(mass_conc / mw_value,
                              "converted concentration")
    raise DiluteError(
        "cannot convert " + quantity.kind + " to " + target_kind
        + ". Percent v/v, fold stock, cells, CFU and activity units only "
        "dilute against their own kind, they are not interchangeable."
    )


def pipetting_warnings(volume_ul: float, label: str = "volume") -> list:
    """Feasibility warnings for a pipetted volume in microlitres."""
    _check_number(volume_ul, label, allow_zero=True)
    warnings = []
    if volume_ul == 0:
        warnings.append(label + " is 0 uL, nothing is pipetted")
    elif volume_ul < 0.5:
        warnings.append(
            label + " is " + format_sig(volume_ul) + " uL, below 0.5 uL. "
            "Most pipettes cannot deliver this reliably. Dilute the stock "
            "first, or make a larger final volume."
        )
    elif volume_ul < 2.0:
        warnings.append(
            label + " is " + format_sig(volume_ul) + " uL, under 2 uL. "
            "Pipetting error will be large. A pre-dilution is safer."
        )
    if volume_ul > 1000.0:
        warnings.append(
            label + " is " + format_sig(volume_ul) + " uL, over 1000 uL. "
            "That is beyond a standard P1000 in one stroke. Split it or "
            "use a serological pipette."
        )
    return warnings


def serial_rescue(c1_val, c2_val, kind, final_volume_ul):
    """Concrete rescue when one step needs an unpipettable stock volume.

    100-fold steps of 10 uL into 990 uL diluent, then a final step sized
    to the requested final volume. Returns lines, or empty if no rescue
    is needed or the final volume is too small to pipette into.
    """
    if c1_val <= 0 or c2_val <= 0 or c2_val >= c1_val:
        return []
    factor = c1_val / c2_val
    if final_volume_ul / factor >= 0.5:
        return []
    lines = []
    value = c1_val
    remaining = factor
    step = 0
    while remaining > 100:
        step += 1
        value /= 100
        remaining /= 100
        lines.append(
            "rescue step " + str(step) + ": 10 uL into 990 uL diluent, "
            "100-fold, now " + Quantity(kind, value).describe())
        if step > 50:
            return []
    final_transfer = final_volume_ul / remaining
    if final_transfer < 0.5:
        return []
    lines.append(
        "rescue final: " + format_sig(final_transfer) + " uL of the last "
        "tube plus " + format_sig(final_volume_ul - final_transfer)
        + " uL diluent gives " + Quantity(kind, c2_val).describe()
        + " in " + format_sig(final_volume_ul) + " uL")
    return lines


@dataclass
class DilutionResult:
    stock_concentration: Quantity
    final_concentration: Quantity
    stock_volume_ul: float
    final_volume_ul: float
    diluent_volume_ul: float
    dilution_factor: float
    warnings: list = field(default_factory=list)


def solve_dilution(c1=None, v1=None, c2=None, v2=None, mw=None) -> DilutionResult:
    """Solve C1 V1 = C2 V2 for exactly one unknown.

    Concentrations and volumes are text with units, for example
    c1='10 mM', c2='1 mM', v2='100 uL'. Pass None for the unknown.
    """
    given = {"c1": c1, "v1": v1, "c2": c2, "v2": v2}
    missing = [name for name, value in given.items() if value is None]
    if len(missing) != 1:
        raise DiluteError(
            "exactly one of c1, v1, c2, v2 must be unknown (None), got "
            + str(len(missing)) + " unknowns"
        )
    unknown = missing[0]

    c1_q = None if c1 is None else _as_quantity(c1, CONCENTRATION_KINDS,
                                                "stock concentration c1",
                                                allow_zero=True)
    c2_q = None if c2 is None else _as_quantity(c2, CONCENTRATION_KINDS,
                                                "final concentration c2",
                                                allow_zero=True)
    v1_ul = None
    v2_ul = None
    if v1 is not None:
        v1_ul = _as_quantity(v1, ("volume",), "stock volume v1").value
    if v2 is not None:
        v2_ul = _as_quantity(v2, ("volume",), "final volume v2").value

    # Work in one concentration kind: the stock kind if known, else final.
    kind = (c1_q or c2_q).kind
    c1_val = None if c1_q is None else _concentration_in(c1_q, kind, mw)
    c2_val = None if c2_q is None else _concentration_in(c2_q, kind, mw)

    if c1_val is not None and c1_val == 0:
        raise DiluteError("stock concentration is zero, it cannot make a "
                          "positive final concentration")
    if c2_val is not None and c2_val == 0:
        raise DiluteError(
            "final concentration is zero. That is plain diluent, the "
            "dilution factor is undefined, refused rather than reported "
            "as infinity.")
    if unknown == "v1":
        if c1_val == 0:
            raise DiluteError("stock concentration is zero, it cannot make "
                              "a positive final concentration")
        if c2_val > c1_val:
            raise DiluteError(
                "final concentration is higher than stock. Dilution cannot "
                "concentrate. Check for a unit trap, for example mM "
                "written where M was meant."
            )
        v1_ul = c2_val * v2_ul / c1_val
    elif unknown == "v2":
        if c2_val == 0:
            raise DiluteError("final concentration is zero, final volume is "
                              "undefined for a dilution")
        if c2_val > c1_val:
            raise DiluteError("final concentration is higher than stock. "
                              "Dilution cannot concentrate.")
        v2_ul = c1_val * v1_ul / c2_val
    elif unknown == "c1":
        c1_val = c2_val * v2_ul / v1_ul
        c1_q = Quantity(kind, c1_val, "solved")
    elif unknown == "c2":
        c2_val = c1_val * v1_ul / v2_ul
        c2_q = Quantity(kind, c2_val, "solved")

    _finite_result(v1_ul, "stock volume")
    _finite_result(v2_ul, "final volume")
    _finite_result(c1_val, "stock concentration")
    _finite_result(c2_val, "final concentration")
    if kind == "percent_vv" and (c1_val > 100 or c2_val > 100):
        raise DiluteError(
            "percent v/v over 100 is impossible, a liquid cannot be "
            "more than all of itself")
    if v1_ul > v2_ul:
        raise DiluteError(
            "stock volume " + format_sig(v1_ul) + " uL exceeds final volume "
            + format_sig(v2_ul) + " uL. That cannot fit, check the units."
        )
    diluent = v2_ul - v1_ul
    factor = _finite_result(c1_val / c2_val, "dilution factor")
    warnings = []
    warnings += pipetting_warnings(v1_ul, "stock volume")
    if diluent > 0:
        warnings += pipetting_warnings(diluent, "diluent volume")
    if c2_val == c1_val and c1_val != 0:
        warnings.append("final concentration equals stock, no dilution happens")
    rescue = serial_rescue(c1_val, c2_val, kind, v2_ul)
    if rescue:
        warnings.append("serial rescue plan, pipettable at every step:")
        warnings.extend(rescue)
    return DilutionResult(
        stock_concentration=Quantity(kind, c1_val, (c1_q.original if c1_q else "")),
        final_concentration=Quantity(kind, c2_val, (c2_q.original if c2_q else "")),
        stock_volume_ul=v1_ul,
        final_volume_ul=v2_ul,
        diluent_volume_ul=diluent,
        dilution_factor=factor,
        warnings=warnings,
    )


@dataclass
class SerialStep:
    step: int
    concentration: Quantity
    transfer_ul: float
    diluent_ul: float
    total_ul: float
    warnings: list = field(default_factory=list)


def plan_serial(start, factor, steps, transfer, total=None) -> list:
    """Plan a serial dilution.

    start is a concentration with a unit. factor is the per step dilution
    factor, for example 10 or '10-fold' or '1:10' is refused as ambiguous.
    transfer is the volume moved each step. total is the volume in each
    tube, defaulting to transfer times factor.
    """
    start_q = _as_quantity(start, CONCENTRATION_KINDS, "starting concentration")
    if isinstance(factor, str) and ":" in factor:
        raise AmbiguousError(
            "serial factor " + repr(factor) + " is a ratio and ambiguous. "
            "Use parse_ratio with a mode, or give a fold factor like "
            "'10-fold'."
        )
    factor_value = parse_fold_dilution(factor)
    if factor_value == 1:
        raise DiluteError("serial dilution factor 1 changes nothing")
    if isinstance(steps, bool) or not isinstance(steps, int):
        raise DiluteError("steps must be a whole number, got " + repr(steps))
    if steps < 1 or steps > 1000:
        raise DiluteError("steps must be between 1 and 1000, got " + repr(steps))
    transfer_ul = _as_quantity(transfer, ("volume",), "transfer volume").value
    if total is None:
        total_ul = _finite_result(transfer_ul * factor_value,
                                  "tube total volume")
    else:
        total_ul = _as_quantity(total, ("volume",), "tube total volume").value
        implied = total_ul / transfer_ul
        if not math.isclose(implied, factor_value, rel_tol=1e-9):
            raise DiluteError(
                "transfer " + format_sig(transfer_ul) + " uL into total "
                + format_sig(total_ul) + " uL is a " + format_sig(implied)
                + "-fold dilution, not " + format_sig(factor_value)
                + "-fold. The plan contradicts itself, refused."
            )
    if transfer_ul >= total_ul:
        raise DiluteError("transfer volume must be smaller than tube total")
    diluent_ul = total_ul - transfer_ul
    plan = []
    value = start_q.value
    for index in range(1, steps + 1):
        value = value / factor_value
        if value == 0 or math.isinf(value) or math.isnan(value):
            raise DiluteError(
                "serial plan underflowed to zero at step " + str(index)
                + ". That many steps at this factor is outside physical "
                "range, refused rather than reported as zero.")
        warnings = pipetting_warnings(transfer_ul, "transfer volume")
        warnings += pipetting_warnings(diluent_ul, "diluent volume")
        if start_q.kind == "molar":
            molecules = value * (total_ul / 1e6) * 6.02214076e23
            if molecules < 1:
                warnings.append(
                    "step " + str(index) + " holds about "
                    + format_sig(molecules) + " molecules in the tube, "
                    "below one molecule. This step is past the single "
                    "molecule floor, most tubes hold nothing at all.")
        plan.append(SerialStep(
            step=index,
            concentration=Quantity(start_q.kind, value, "step " + str(index)),
            transfer_ul=transfer_ul,
            diluent_ul=diluent_ul,
            total_ul=total_ul,
            warnings=warnings,
        ))
    return plan


def mass_needed(concentration, molecular_weight, volume) -> Quantity:
    """Mass to weigh for a molar solution. Returns mass in mg."""
    conc = _as_quantity(concentration, ("molar",), "concentration")
    mw = _as_quantity(molecular_weight, ("molecular_weight",),
                      "molecular weight").value
    volume_ul = _as_quantity(volume, ("volume",), "volume").value
    litres = volume_ul / 1e6
    grams = conc.value * litres * mw
    return Quantity("mass",
                    _finite_result(grams * 1000.0, "mass to weigh"),
                    "solved")


def molarity_from_mass(mass, molecular_weight, volume) -> Quantity:
    """Molarity of a weighed mass dissolved in a volume. Returns molar."""
    mass_mg = _as_quantity(mass, ("mass",), "mass").value
    mw = _as_quantity(molecular_weight, ("molecular_weight",),
                      "molecular weight").value
    volume_ul = _as_quantity(volume, ("volume",), "volume").value
    litres = volume_ul / 1e6
    moles = (mass_mg / 1000.0) / mw
    return Quantity("molar",
                    _finite_result(moles / litres, "molarity"),
                    "solved")


def percent_wv_to_mass_conc(percent) -> Quantity:
    """Percent w/v to mg per mL. 1 percent w/v is 10 mg per mL."""
    quantity = _as_quantity(percent, ("percent_wv",), "percent w/v")
    return Quantity("mass_conc",
                    _finite_result(quantity.value * 10.0,
                                   "mass concentration"),
                    quantity.original)


def mass_conc_to_percent_wv(mass_conc) -> Quantity:
    quantity = _as_quantity(mass_conc, ("mass_conc",), "mass concentration")
    return Quantity("percent_wv",
                    _finite_result(quantity.value / 10.0, "percent w/v"),
                    quantity.original)


def convert_concentration(concentration, target_kind, mw=None) -> Quantity:
    quantity = _as_quantity(concentration, CONCENTRATION_KINDS, "concentration")
    if target_kind not in CONCENTRATION_KINDS:
        raise DiluteError("target kind must be a concentration kind, got "
                          + repr(target_kind))
    return Quantity(target_kind,
                    _concentration_in(quantity, target_kind, mw),
                    quantity.original)


def format_sig(value, sig: int = 3) -> str:
    """Format to significant figures, the way a bench notebook would."""
    if isinstance(sig, bool) or not isinstance(sig, int) or sig < 1 or sig > 15:
        raise DiluteError("significant figures must be a whole number 1 to 15")
    value = _check_number(value, "value to format", allow_zero=True)
    if value == 0:
        return "0"
    if value < 0.001 or value >= 1e6:
        return format(value, "." + str(sig) + "g")
    exponent = math.floor(math.log10(value))
    decimals = sig - 1 - exponent
    if decimals >= 0:
        text = format(value, "." + str(decimals) + "f")
        if "." in text:
            text = text.rstrip("0").rstrip(".")
        return text
    rounded = round(value, decimals)
    if rounded >= 1e6:
        return format(value, "." + str(sig) + "g")
    return format(rounded, ".0f")


def round_to_pipette(volume_ul, step_ul=0.5) -> tuple:
    """Round a volume to a pipette step and report the percent error."""
    volume = _check_number(volume_ul, "volume")
    step = _check_number(step_ul, "pipette step")
    ratio = volume / step
    if math.isinf(ratio) or math.isnan(ratio):
        raise DiluteError(
            "volume and pipette step are too far apart to round, "
            "outside physical range, refused")
    rounded = round(ratio) * step
    if math.isinf(rounded) or math.isnan(rounded):
        raise DiluteError("rounded volume overflowed, refused")
    if rounded == 0:
        raise DiluteError(
            "volume " + format_sig(volume) + " uL rounds to zero on a "
            + format_sig(step) + " uL pipette step. Pre-dilute instead."
        )
    error_percent = abs(rounded - volume) / volume * 100.0
    return rounded, error_percent


def check_protocol_line(text) -> Quantity:
    """Parse one protocol quantity and attach pipetting warnings if volume."""
    quantity = parse_quantity(text)
    if quantity.kind == "volume":
        warnings = tuple(pipetting_warnings(quantity.value, "volume"))
        return Quantity(quantity.kind, quantity.value, quantity.original,
                        warnings)
    if quantity.kind == "percent_wv" and quantity.value > 100:
        warnings = ("percent w/v over 100 means over 1 g per mL of "
                    "solution. Possible for a few salts, unusual enough "
                    "to double check the protocol line.",)
        return Quantity(quantity.kind, quantity.value, quantity.original,
                        warnings)
    return quantity

MAX_PROTOCOL_LINES = 1000
MAX_PROTOCOL_CHARS = 50000
MAX_PROTOCOL_LINE_CHARS = 500


@dataclass(frozen=True)
class ProtocolLineResult:
    number: int
    text: str
    status: str
    message: str
    warnings: tuple = field(default=())


@dataclass(frozen=True)
class ProtocolReport:
    lines: tuple = field(default=())

    @property
    def passed(self) -> int:
        return sum(1 for line in self.lines if line.status == "PASS")

    @property
    def warned(self) -> int:
        return sum(1 for line in self.lines if line.status == "WARN")

    @property
    def refused(self) -> int:
        return sum(1 for line in self.lines if line.status == "REFUSED")

    @property
    def checked(self) -> int:
        return len(self.lines)

    @property
    def ok(self) -> bool:
        return self.refused == 0


def _split_keyword_fields(rest, keywords, line):
    """Split 'start 10 mM factor 10-fold' style fields by keyword."""
    pattern = r"(?i)\b(" + "|".join(keywords) + r")\b"
    parts = re.split(pattern, rest)
    # re.split with one group gives [before, key, value, key, value, ...]
    if parts[0].strip():
        raise DiluteError("cannot parse protocol line " + _short(line)
                          + ". Expected fields: " + ", ".join(keywords) + ".")
    fields = {}
    for index in range(1, len(parts), 2):
        key = parts[index].lower()
        value = parts[index + 1].strip() if index + 1 < len(parts) else ""
        if key in fields:
            raise DiluteError("protocol line repeats field '" + key
                              + "', refused rather than guessing which one")
        if not value:
            raise DiluteError("protocol field '" + key + "' has no value")
        fields[key] = value
    missing = [key for key in keywords if key not in fields]
    if missing:
        raise DiluteError("protocol line is missing field(s): "
                          + ", ".join(missing))
    return fields


def _check_one_protocol_line(line):
    """Return (message, warnings) or raise DiluteError."""
    text = line.strip()
    lowered = text.lower()
    if lowered.startswith("check "):
        text = text[6:].strip()
        lowered = text.lower()
    if lowered.startswith("dilute "):
        rest = text[7:].strip()
        arrow = "->" if "->" in rest else ("\u2192" if "\u2192" in rest else None)
        if arrow is None:
            raise DiluteError(
                "dilute line needs an arrow, for example "
                "'dilute 10 mM -> 1 mM in 100 uL'")
        stock, tail = [part.strip() for part in rest.split(arrow, 1)]
        match = re.match(r"(?is)^(.+?)\s+in\s+(.+)$", tail)
        if not match:
            raise DiluteError(
                "dilute line needs a final volume, for example "
                "'dilute 10 mM -> 1 mM in 100 uL'")
        target, volume = match.group(1).strip(), match.group(2).strip()
        mw = None
        mw_match = re.match(r"(?is)^(.+?)\s+mw\s+(.+)$", volume)
        if mw_match:
            volume, mw = mw_match.group(1).strip(), mw_match.group(2).strip()
        result = solve_dilution(c1=stock, c2=target, v2=volume, mw=mw)
        message = ("pipette " + format_sig(result.stock_volume_ul)
                   + " uL stock, add " + format_sig(result.diluent_volume_ul)
                   + " uL diluent, " + format_sig(result.dilution_factor)
                   + "-fold")
        return message, tuple(result.warnings)
    if lowered.startswith("serial "):
        fields = _split_keyword_fields(
            text[7:].strip(), ("start", "factor", "steps", "transfer"), line)
        steps_text = fields["steps"]
        if not re.fullmatch(r"[0-9]+", steps_text):
            raise DiluteError("serial steps must be a whole number, got "
                              + _short(steps_text))
        plan = plan_serial(fields["start"], fields["factor"],
                           int(steps_text), fields["transfer"])
        warnings = []
        for step in plan:
            warnings.extend(step.warnings)
        message = (str(len(plan)) + " tubes, last "
                   + plan[-1].concentration.describe() + ", transfer "
                   + format_sig(plan[0].transfer_ul) + " uL into "
                   + format_sig(plan[0].diluent_ul) + " uL diluent each step")
        return message, tuple(dict.fromkeys(warnings))
    if lowered.startswith("percent "):
        converted = percent_wv_to_mass_conc(text[8:].strip())
        return converted.describe(), ()
    if lowered.startswith("ratio "):
        rest = text[6:].strip()
        match = re.match(r"(?is)^(\S+)(?:\s+(total|plus))?$", rest)
        if not match:
            raise DiluteError(
                "ratio line looks like 'ratio 1:10 total' or "
                "'ratio 1:10 plus'. Without the convention it is refused.")
        factor = parse_ratio(match.group(1),
                             mode=match.group(2).lower() if match.group(2) else None)
        return format_sig(factor) + "-fold dilution", ()
    if lowered.startswith("mass "):
        fields = _split_keyword_fields(
            text[5:].strip(), ("concentration", "mw", "volume"), line)
        mass = mass_needed(fields["concentration"], fields["mw"],
                           fields["volume"])
        return "weigh " + format_sig(mass.value, sig=5) + " mg", ()
    if lowered.startswith("molarity "):
        fields = _split_keyword_fields(
            text[9:].strip(), ("mass", "mw", "volume"), line)
        molar = molarity_from_mass(fields["mass"], fields["mw"],
                                   fields["volume"])
        return format_sig(molar.value * 1000.0) + " mM", ()
    if ":" in text and re.fullmatch(r"[0-9.]+\s*:\s*[0-9.]+", text):
        # Bare ratio quantity line, refused for ambiguity by parse_ratio.
        parse_ratio(text)
    quantity = check_protocol_line(text)
    message = quantity.describe() + " (" + quantity.kind + ")"
    if quantity.kind == "percent_wv":
        message += ", " + format_sig(quantity.value * 10) + " mg/mL"
    return message, tuple(quantity.warnings)


def check_protocol(text) -> ProtocolReport:
    """Check a whole protocol, one instruction per line.

    Blank lines and lines starting with # are skipped. Supported lines:
    a bare quantity (0.9% w/v), dilute 10 mM -> 1 mM in 100 uL,
    serial start 10 mM factor 10-fold steps 3 transfer 100 uL,
    percent 5% w/v, ratio 1:10 total, ratio 1:10 plus,
    mass concentration 1 M mw 180.16 g/mol volume 100 mL, and
    molarity mass 18.016 g mw 180.16 g/mol volume 100 mL.
    Every checked line reports PASS, WARN or REFUSED with its line
    number. One bad line never hides the rest of the protocol.
    """
    if not isinstance(text, str):
        raise DiluteError("protocol must be text, got " + _short(text))
    if len(text) > MAX_PROTOCOL_CHARS:
        raise DiluteError(
            "protocol is " + str(len(text)) + " characters, over the "
            + str(MAX_PROTOCOL_CHARS) + " character limit. Split it and "
            "check it in parts, refused rather than truncated.")
    raw_lines = text.splitlines()
    if len(raw_lines) > MAX_PROTOCOL_LINES:
        raise DiluteError(
            "protocol has " + str(len(raw_lines)) + " lines, over the "
            + str(MAX_PROTOCOL_LINES) + " line limit. Split it and check "
            "it in parts, refused rather than truncated.")
    results = []
    for number, raw in enumerate(raw_lines, start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if len(raw) > MAX_PROTOCOL_LINE_CHARS:
            results.append(ProtocolLineResult(
                number, line[:80] + "...", "REFUSED",
                "line is " + str(len(raw)) + " characters, over the "
                + str(MAX_PROTOCOL_LINE_CHARS) + " character limit"))
            continue
        try:
            message, warnings = _check_one_protocol_line(line)
        except DiluteError as error:
            results.append(ProtocolLineResult(number, line, "REFUSED",
                                              str(error)))
        else:
            status = "WARN" if warnings else "PASS"
            results.append(ProtocolLineResult(number, line, status,
                                              message, warnings))
    return ProtocolReport(tuple(results))



def _print_warnings(warnings) -> None:
    for warning in warnings:
        print("WARNING: " + warning)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="dilute",
        description="Lab dilution and concentration checker. "
                    "Ambiguous or impossible input is refused loudly.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("check", help="parse and check one quantity")
    p.add_argument("quantity")

    p = sub.add_parser("dilute", help="stock, final, final volume gives volumes")
    p.add_argument("stock")
    p.add_argument("final")
    p.add_argument("final_volume")

    p = sub.add_parser("mass", help="mass to weigh for a molar solution")
    p.add_argument("concentration")
    p.add_argument("molecular_weight")
    p.add_argument("volume")

    p = sub.add_parser("molarity", help="molarity from weighed mass")
    p.add_argument("mass")
    p.add_argument("molecular_weight")
    p.add_argument("volume")

    p = sub.add_parser("serial", help="serial dilution plan")
    p.add_argument("start")
    p.add_argument("factor")
    p.add_argument("steps", type=int)
    p.add_argument("transfer")

    p = sub.add_parser("percent", help="percent w/v to mg per mL")
    p.add_argument("percent")

    p = sub.add_parser("ratio", help="ratio with an explicit convention")
    p.add_argument("ratio")
    p.add_argument("mode", choices=["total", "plus"])

    p = sub.add_parser("protocol",
                       help="check a whole protocol file, one line each")
    p.add_argument("path", help="protocol file path, or - for stdin")

    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            quantity = check_protocol_line(args.quantity)
            print(args.quantity + " = " + quantity.describe()
                  + " (" + quantity.kind + ")")
            _print_warnings(list(quantity.warnings))
        elif args.command == "dilute":
            result = solve_dilution(c1=args.stock, c2=args.final,
                                    v2=args.final_volume)
            print("stock volume: " + format_sig(result.stock_volume_ul) + " uL")
            print("diluent volume: " + format_sig(result.diluent_volume_ul) + " uL")
            print("final volume: " + format_sig(result.final_volume_ul) + " uL")
            print("dilution factor: " + format_sig(result.dilution_factor))
            _print_warnings(result.warnings)
        elif args.command == "mass":
            mass = mass_needed(args.concentration, args.molecular_weight,
                               args.volume)
            print("mass to weigh: " + format_sig(mass.value, sig=5) + " mg")
        elif args.command == "molarity":
            molar = molarity_from_mass(args.mass, args.molecular_weight,
                                       args.volume)
            print("molarity: " + format_sig(molar.value * 1000.0) + " mM")
        elif args.command == "serial":
            plan = plan_serial(args.start, args.factor, args.steps,
                               args.transfer)
            for step in plan:
                print("step " + str(step.step) + ": "
                      + step.concentration.describe() + ", transfer "
                      + format_sig(step.transfer_ul) + " uL into "
                      + format_sig(step.diluent_ul) + " uL diluent")
                _print_warnings(step.warnings)
        elif args.command == "percent":
            converted = percent_wv_to_mass_conc(args.percent)
            print(args.percent + " = " + converted.describe())
        elif args.command == "ratio":
            factor = parse_ratio(args.ratio, mode=args.mode)
            print(args.ratio + " (" + args.mode + ") = "
                  + format_sig(factor) + "-fold dilution")
        elif args.command == "protocol":
            if args.path == "-":
                protocol_text = sys.stdin.read()
            else:
                try:
                    with open(args.path, "r", encoding="utf-8") as handle:
                        protocol_text = handle.read()
                except OSError as error:
                    print("REFUSED: cannot read protocol file "
                          + repr(args.path) + ": " + error.strerror,
                          file=sys.stderr)
                    return 2
                except UnicodeDecodeError:
                    print("REFUSED: protocol file " + repr(args.path)
                          + " is not valid UTF-8 text", file=sys.stderr)
                    return 2
            report = check_protocol(protocol_text)
            for entry in report.lines:
                print("line " + str(entry.number) + " " + entry.status
                      + ": " + entry.text + "  =>  " + entry.message)
                for warning in entry.warnings:
                    print("  WARNING: " + warning)
            print("summary: " + str(report.passed) + " pass, "
                  + str(report.warned) + " warn, "
                  + str(report.refused) + " refused, "
                  + str(report.checked) + " checked")
            if report.refused:
                return 2
    except DiluteError as error:
        print("REFUSED: " + str(error), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
