# Dilute

[![tests](https://github.com/tydavid5/dilute-precision/actions/workflows/tests.yml/badge.svg)](https://github.com/tydavid5/dilute-precision/actions/workflows/tests.yml)

A dilution mistake rarely looks like a mistake, it looks like a normal protocol line, and the experiment fails three days later for a reason nobody can trace.

Dilute is a lab dilution and concentration checker built for the Code Olympics Winter Championship Precision lane. It parses messy protocol quantities, solves dilution maths, plans serial dilutions, and refuses loudly when an instruction is impossible, ambiguous, or outside pipetting reality. Refusal is the feature. A calculator that guesses at "5%" or "1:10" is worse than no calculator, because it turns an unclear protocol into a confident wrong solution.

## Judge path, five minutes

1. Open the live demo below. Open the Protocol tab, load the sample protocol, and watch every line get PASS, WARN or REFUSED with its line number while the interlock trips on the bad lines. Then tap the calibration lines at the bottom, especially "add 5%" and "dilute 1:10".
2. Run `python -m unittest`. One command, no dependencies, 139 tests. One test runs the page core under Node and checks it accepts and refuses exactly what the Python tool does on a hostile corpus.
3. Cheat from the terminal: `python dilute.py check "5%"`, `python dilute.py check "1,5 mM"`, `python dilute.py dilute "150% v/v" "10% v/v" "100 uL"`. Each one refuses with the fix in the message.
4. Read "What it refuses, and why" below. That list is the product.

## Run it

Python 3.10 or newer, standard library only, nothing to install.

```bash
python dilute.py dilute "10 mM" "1 mM" "100 uL"
python dilute.py serial "10 mM" 10 3 "100 uL"
python dilute.py mass "1 M" "180.16 g/mol" "100 mL"
python dilute.py molarity "18.016 g" "180.16 g/mol" "100 mL"
python dilute.py percent "5% w/v"
python dilute.py ratio "1:10" total
python dilute.py check "5 mM"
python dilute.py dilute "2.5x10^6 cells/mL" "5x10^5 cells/mL" "10 mL"
python dilute.py protocol protocol.txt
cat protocol.txt | python dilute.py protocol -
```

Example output:

```text
$ python dilute.py dilute "10 mM" "1 mM" "100 uL"
stock volume: 10 uL
diluent volume: 90 uL
final volume: 100 uL
dilution factor: 10
```

## Batch protocol checking

Paste a whole protocol, one instruction per line, and every line gets a verdict with its line number. One bad line never hides the rest. The sample in protocol.txt deliberately contains warned and refused lines, so it exits 2.

```bash
python dilute.py protocol protocol.txt
```

```text
line 6 PASS: 0.9% w/v  =>  0.9 % w/v (percent_wv), 9 mg/mL
line 7 PASS: dilute 10 mM -> 1 mM in 100 uL  =>  pipette 10 uL stock, add 90 uL diluent, 10-fold
line 15 REFUSED: 5%  =>  '5%' gives a percent with no basis...
summary: 7 pass, 2 warn, 3 refused, 12 checked
```

Supported lines, blank lines and hash comments skipped:

```text
0.9% w/v
dilute 10 mM -> 1 mM in 100 uL
dilute 10 mg/mL -> 1 mM in 1 mL mw 180.16 g/mol
serial start 10 mM factor 10-fold steps 3 transfer 100 uL
percent 5% w/v
ratio 1:10 total
ratio 1:10 plus
mass concentration 1 M mw 180.16 g/mol volume 100 mL
molarity mass 18.016 g mw 180.16 g/mol volume 100 mL
```

Exit code is 2 if any line is refused, else 0, so it drops into a script or a pre-commit check. In Python, check_protocol(text) returns a report with per line status, message and warnings plus pass, warn and refused counts. Caps are loud, never silent truncation: 1000 lines, 50000 characters, 500 characters per line. The live demo Protocol tab runs the same grammar in the page, and a parity test keeps the page and Python verdicts identical on a mixed protocol.

## Live demo

Live demo: https://dilute-precision.vercel.app . You can also open index.html in any browser. It is a single file with no external assets, so it also works offline from a clean checkout. The page mirrors the Python rules for the dilution solver, protocol line checks, and serial plans, and its Protocol tab checks a pasted protocol line by line with a sample button, and its calibration lines at the bottom run the cheat tests in one click, including the bare percent, the ambiguous ratio, concentrating by dilution, cell seeding maths, and the unpipettable volume warning. The 96-well plate fades from stock colour to target colour by the dilution factor, and a refusal trips the red interlock lamp.

## Run the tests

One command, no dependencies:

```bash
python -m unittest
```

The suite covers batch protocol checking, parsing, unit traps, ambiguity refusal, hostile input, overflow and underflow refusal, unicode digits and fractions, decimal commas, cell and CFU counts, dilution solving in every direction, serial plans, mass and molarity roundtrips, percent conversions, pipetting warnings, serial rescue plans, the single molecule floor, rounding, the command line itself, and page to Python parity under Node. Property style roundtrip tests solve a dilution and then solve it backwards across a grid of concentrations and factors, so a solver that is only right in one direction gets caught.

## What it understands

Concentrations: M, mM, uM, nM, pM, mol/L and mmol/L family, mg/mL, ug/mL, ng/uL, g/L, mg/L, percent w/v, percent v/v, fold stock like 10x, cells/mL, CFU/mL, U/mL and IU/mL. Cell counts accept caret notation, 2.5x10^6 cells/mL, and superscript exponents. Micro sign variants, Arabic Indic and fullwidth digits, vulgar fractions like a half, and mixed fractions like 1 1/2 mL from copied protocols are accepted. Cells dilute only against cells, CFU only against CFU, and enzyme units are not international units. Volumes: L, mL, uL, nL. Masses: kg, g, mg, ug, ng. Molecular weight: g/mol, Da, kDa. Fold dilutions: 10-fold, 10 fold, 1/10.

Case matters on purpose. mM is a concentration and mm is a length, so "5 mm" is refused instead of being silently treated as millimolar.

## What it refuses, and why

These are the cheat tests. Each one is a real way bench maths goes wrong.

```text
$ python dilute.py check "5%"
REFUSED: '5%' gives a percent with no basis. Percent can be w/v (grams per 100 mL), v/v (mL per 100 mL), or w/w (grams per 100 g), and they are different solutions. Write the basis, for example '5% w/v'.

$ python dilute.py check "1:10"
REFUSED: ratio '1:10' is ambiguous: 1:10 can mean 1 part in 10 parts total, or 1 part plus 10 parts diluent (1 in 11). Say which convention with parse_ratio(text, mode) where mode is 'total' or 'plus'.

$ python dilute.py dilute "500 uM" "1 mM" "100 uL"
REFUSED: final concentration is higher than stock. Dilution cannot concentrate. Check for a unit trap, for example mM written where M was meant.
```

Also refused: bare numbers with no unit, decimal commas and thousands separators (1,5 and 1,000 are a thousandfold trap), percent w/w without a density, percent v/v over 100, ppm with no basis, OD readings with no calibration curve, temperatures, molar against mass concentration without a molecular weight, cells against CFU, negative, zero, NaN, and infinite quantities, inputs over 200 characters, control characters and null bytes, malformed text, unknown and duplicated units, a stock volume larger than the final volume, a serial plan whose transfer and total contradict the stated factor, a dilution factor below 1, and any result that would overflow to infinity or underflow to a silent zero.

## Pipetting reality

Correct maths can still be unpipettable. Volumes below 0.5 uL warn that most pipettes cannot deliver them reliably and suggest a pre-dilution or a larger final volume. Volumes under 2 uL warn about large pipetting error. Volumes over 1000 uL warn that they exceed a standard P1000 in one stroke. Warnings never change the numbers, they sit next to them where the person pipetting will see them.

```text
$ python dilute.py dilute "1 M" "1 uM" "100 uL"
stock volume: 0.0001 uL
diluent volume: 100 uL
final volume: 100 uL
dilution factor: 1e+06
WARNING: stock volume is 0.0001 uL, below 0.5 uL. Most pipettes cannot deliver this reliably. Dilute the stock first, or make a larger final volume.
```

## Unit traps it gets right

1 mg/mL equals 1 g/L. 1 ug/mL equals 1 mg/L and equals 1 ng/uL. 1 percent w/v equals 10 mg/mL, not 1 mg/mL, so 0.9 percent saline is 9 mg/mL. Each equality has a named test, because these are exactly the conversions people do in their heads at midnight.

## Library use

```python
from dilute import check_protocol, solve_dilution, plan_serial, mass_needed

result = solve_dilution(c1="10 mM", c2="1 mM", v2="100 uL")
print(result.stock_volume_ul, result.diluent_volume_ul, result.warnings)

plan = plan_serial("10 mM", "10-fold", 5, "100 uL")
for step in plan:
    print(step.step, step.concentration.describe())

print(mass_needed("1 M", "180.16 g/mol", "100 mL").value, "mg")

report = check_protocol("0.9% w/v\n5%\n")
for line in report.lines:
    print(line.number, line.status, line.message)
```

solve_dilution accepts exactly one unknown among c1, v1, c2, v2 and solves for it, so the same function answers how much stock, how much final volume, what stock concentration, or what final concentration.

## Decisions

Ambiguity is an error, not a default. Ratios need an explicit convention, percents need a basis, and bare numbers need a unit. The error message always says what to write instead, so refusal teaches the fix.

Canonical units inside, human units outside. Molar concentration is stored as mol per litre, mass concentration as mg per mL, volume as uL, mass as mg. Every conversion happens at parse time in one place, which is what makes the roundtrip tests meaningful.

Warnings are separate from errors. An impossible instruction is refused. A possible but unreliable one, like pipetting 0.2 uL, is answered with a warning attached.

Standard library only. A precision tool that needs a package install before it can check a protocol line will not be there when the protocol line is being checked.

## Limits, stated plainly

Dilute does not handle percent w/w conversions, because they need solution density. It does not convert OD to a count, because that needs a calibration curve. It does not model volume contraction when liquids mix, so percent v/v maths assumes volumes add. It does not know your pipette model, so the 0.5 uL and 1000 uL thresholds are general bench guidance, not a calibration certificate. It checks quantities, not chemistry: it will happily dilute two things that should never meet. Significant figure formatting rounds for display only, internal values stay full precision.

## AI tools disclosure

Built with AI assistance under human direction for Code Olympics Winter Championship, Precision lane. The human chose the lane, the concept, and the guardrail behaviour. AI assistance wrote and tested the code. Every claim in this README is covered by the test suite, and the suite is the proof, not this paragraph.
