"""
build_features.py  -  turn the cleaned MPEA sheet into an Orange-ready feature dataset.

Reads    data/mpea_cleaned_v2.xlsx          sheet MPEA_cleaned   (1,408 rows, 13 columns)
Writes   data/MPEA_features_v1.xlsx         sheets:
             Features            all rows, original columns + 28 element fractions + 9 descriptors
             HV                  rows with a hardness value
             YS                  rows with a yield-strength value (tension and compression)
             UTS_tension         rows with a UTS value measured in tension
             Elong_tension       rows with an elongation value measured in tension
             Element_Constants   the per-element constants used, with their sources
             Feature_Dictionary  what every new column means, how it is computed, where it comes from

Per-element constants come from the Magpie element tables distributed with matminer
(Ward et al. 2016, npj Comput. Mater. 2, 16028), downloaded to data/magpie_raw/.
Pairwise mixing enthalpies come from Takeuchi and Inoue (2005), Mater. Trans. 46, 2817-2829,
as tabulated in data/miedema_enthalpy_pairs_takeuchi2005_raw.tsv.

Run:   python analysis/build_features.py   (works from any folder; paths are found from this file's location)
Only pandas and openpyxl are needed:   pip install pandas openpyxl
It OVERWRITES data/MPEA_features_v1.xlsx. The values it writes are the same every time,
so re-running is safe, but copy the file first if you want to be careful.
"""
import math
import re
from pathlib import Path
import pandas as pd

R = 8.314  # J / (mol K)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"

IN_XLSX = DATA_DIR / "mpea_cleaned_v2.xlsx"
OUT_XLSX = DATA_DIR / "MPEA_features_v1.xlsx"
MAGPIE_DIR = DATA_DIR / "magpie_raw"
MIEDEMA_TSV = DATA_DIR / "miedema_enthalpy_pairs_takeuchi2005_raw.tsv"

# The 28 elements that occur in the cleaned dataset, with atomic numbers.
Z = {"Li": 3, "B": 5, "C": 6, "Mg": 12, "Al": 13, "Si": 14, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23,
     "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Y": 39, "Zr": 40,
     "Nb": 41, "Mo": 42, "Pd": 46, "Sn": 50, "Nd": 60, "Hf": 72, "Ta": 73, "W": 74, "Re": 75}
ELEMENTS = sorted(Z, key=Z.get)

# Elements present in fewer than 20 rows. Kept in the data; flagged so they can be filtered in Orange.
RARE = {"Li", "B", "C", "Mg", "Ca", "Sc", "Y", "Pd", "Sn", "Nd", "Zn", "Re"}

# Guo et al. (2011) J. Appl. Phys. 109, 103505, Table I - used only as a cross-check on the Magpie values.
GUO_2011 = {"Al": (1.432, 1.61, 3), "B": (0.820, 2.04, 3), "C": (0.773, 2.55, 4), "Co": (1.251, 1.88, 9),
            "Cr": (1.249, 1.66, 6), "Fe": (1.241, 1.83, 8), "Mn": (1.350, 1.55, 7), "Mo": (1.363, 2.16, 6),
            "Nb": (1.429, 1.60, 5), "Ni": (1.246, 1.91, 10), "Ta": (1.430, 1.50, 5), "Ti": (1.462, 1.54, 4),
            "V": (1.316, 1.63, 5), "W": (1.367, 2.36, 6)}


# ---------------------------------------------------------------- 1. per-element constants
def magpie(name):
    """Magpie tables are one value per line, line i = element with atomic number i+1."""
    with open(MAGPIE_DIR / f"{name}.table", encoding="utf-8") as f:
        lines = [l.strip() for l in f.read().split("\n")]
    return lambda el: float(lines[Z[el] - 1])


radius_pm = magpie("MiracleRadius")       # metallic radius, picometres
chi = magpie("Electronegativity")         # Pauling scale
ns, np_, nd = magpie("NsValence"), magpie("NpValence"), magpie("NdValence")
tm_k = magpie("MeltingT")                 # kelvin
mass = magpie("AtomicWeight")


def vec(el):
    """Valence electron concentration in the HEA convention (Guo et al. 2011): s + p + d electrons,
    f electrons excluded. Sn is the one exception: its filled 4d shell is treated as core, giving 4,
    which is the value used throughout the HEA literature for p-block elements."""
    if el == "Sn":
        return 4.0
    return ns(el) + np_(el) + nd(el)


CONST = pd.DataFrame({
    "Element": ELEMENTS,
    "Z": [Z[e] for e in ELEMENTS],
    "radius_pm": [radius_pm(e) for e in ELEMENTS],
    "chi_Pauling": [chi(e) for e in ELEMENTS],
    "VEC": [vec(e) for e in ELEMENTS],
    "Tm_K": [tm_k(e) for e in ELEMENTS],
    "atomic_mass": [mass(e) for e in ELEMENTS],
    "Guo2011_radius_A": [GUO_2011[e][0] if e in GUO_2011 else None for e in ELEMENTS],
    "Guo2011_chi": [GUO_2011[e][1] if e in GUO_2011 else None for e in ELEMENTS],
    "Guo2011_VEC": [GUO_2011[e][2] if e in GUO_2011 else None for e in ELEMENTS],
    "rare_in_dataset": [e in RARE for e in ELEMENTS],
})
CONST["radius_vs_Guo_pct"] = (CONST.radius_pm / 100 - CONST.Guo2011_radius_A) / CONST.Guo2011_radius_A * 100

# pairwise Miedema enthalpies, kJ/mol
DH = {}
with open(MIEDEMA_TSV, encoding="utf-8") as f:
    for line in f.read().splitlines()[1:]:
        a, b, h = line.split()
        DH[frozenset((a, b))] = float(h)


# ---------------------------------------------------------------- 2. formula -> atomic fractions
FORMULA_RE = re.compile(r"([A-Z][a-z]?)([0-9]*\.?[0-9]*)")


def fractions(formula):
    """'Al0.5 Co1 Cr1 Fe1 Ni1' -> {'Al': 0.111, 'Co': 0.222, ...}; coefficients are molar ratios."""
    raw = {}
    for el, num in FORMULA_RE.findall(str(formula)):
        if not el:
            continue
        if el not in Z:
            raise ValueError(f"unknown element {el!r} in formula {formula!r}")
        raw[el] = raw.get(el, 0.0) + (float(num) if num else 1.0)
    total = sum(raw.values())
    return {el: v / total for el, v in raw.items()}


# ---------------------------------------------------------------- 3. descriptors
def descriptors(c):
    r_bar = sum(c[e] * radius_pm(e) for e in c)
    chi_bar = sum(c[e] * chi(e) for e in c)
    ds = -R * sum(ci * math.log(ci) for ci in c.values())
    dh = sum(4 * DH[frozenset((a, b))] * c[a] * c[b] for a in c for b in c if a < b)
    tm = sum(c[e] * tm_k(e) for e in c)
    return {
        "n_elements": len(c),
        "dS_mix_J_molK": ds,
        "dH_mix_kJ_mol": dh,
        "delta_pct": 100 * math.sqrt(sum(c[e] * (1 - radius_pm(e) / r_bar) ** 2 for e in c)),
        "VEC": sum(c[e] * vec(e) for e in c),
        "dchi": math.sqrt(sum(c[e] * (chi(e) - chi_bar) ** 2 for e in c)),
        "Tm_mean_K": tm,
        "Omega": (tm * ds / 1000) / abs(dh) if abs(dh) > 1e-9 else float("nan"),
        "rare_element": int(any(e in RARE for e in c)),
    }


# ---------------------------------------------------------------- 4. self-checks on a known alloy
cantor = fractions("Co1 Cr1 Fe1 Mn1 Ni1")
d = descriptors(cantor)
assert abs(d["dS_mix_J_molK"] - R * math.log(5)) < 1e-9, "entropy of an equimolar 5-element alloy must be R ln 5"
assert abs(d["VEC"] - 8.0) < 1e-9, "VEC of CoCrFeMnNi must be exactly 8.0"
assert abs(d["dH_mix_kJ_mol"] - (-4.16)) < 0.05, "dH_mix of CoCrFeMnNi should be about -4.16 kJ/mol"
assert abs(d["dchi"] - 0.138) < 0.005, "dchi of CoCrFeMnNi should be about 0.138"
assert all(abs(vec(e) - GUO_2011[e][2]) < 1e-9 for e in GUO_2011), "VEC must match Guo 2011 Table I on all 14 elements"

# ---------------------------------------------------------------- 5. build the feature table
src = pd.read_excel(IN_XLSX, sheet_name="MPEA_cleaned")
assert len(src) == 1408, f"expected 1,408 rows in MPEA_cleaned, got {len(src)}"

frac_rows, desc_rows = [], []
for formula in src["Formula"]:
    c = fractions(formula)
    assert abs(sum(c.values()) - 1) < 1e-9
    frac_rows.append({f"x_{e}": c.get(e, 0.0) for e in ELEMENTS})
    desc_rows.append(descriptors(c))

feat = pd.concat([src.reset_index(drop=True),
                  pd.DataFrame(frac_rows),
                  pd.DataFrame(desc_rows)], axis=1)
assert feat[["delta_pct", "VEC", "dchi", "Tm_mean_K", "dH_mix_kJ_mol"]].notna().all().all(), "descriptor has NaN"

subsets = {
    "HV": feat[feat.Hardness_HV.notna()],
    "YS": feat[feat.Yield_Strength_MPa.notna()],
    "UTS_tension": feat[feat.UTS_MPa.notna() & (feat.Test_Type == "T")],
    "Elong_tension": feat[feat.Elongation_pct.notna() & (feat.Test_Type == "T")],
}
expected = {"HV": 527, "YS": 1065, "UTS_tension": 302, "Elong_tension": 299}
for k, n in expected.items():
    assert len(subsets[k]) == n, f"{k}: expected {n} rows, got {len(subsets[k])}"

# ---------------------------------------------------------------- 6. feature dictionary
DICT = [
    ("Reference_ID, DOI, Formula", "identifiers from the cleaned sheet", "-", "-", "Orange role: meta"),
    ("Processing_Method, Phase, Test_Type", "categorical inputs from the cleaned sheet", "-", "-",
     "Orange role: feature. Test_Type is 'Unknown' for 270 hardness rows; consider skipping it in the HV model"),
    ("Density_Calc_g_cm3, Test_Temp_C", "numeric inputs from the cleaned sheet", "-", "-",
     "Orange role: feature. Test_Temp_C is blank in 113 rows (mostly hardness); left blank, not imputed"),
    ("Hardness_HV / Yield_Strength_MPa / UTS_MPa / Elongation_pct", "the four targets", "-", "-",
     "Orange role: target, one per sheet. Elong_capped is a flag on compression rows only; meta"),
    ("x_<El>  (28 columns)", "atomic fraction of each element", "coefficient / sum of coefficients",
     "formula string in the cleaned sheet", "sum to 1 in every row; zero where the element is absent"),
    ("n_elements", "number of principal elements", "count of elements in the formula", "-", "3 to 9"),
    ("dS_mix_J_molK", "configurational entropy of mixing", "-R * sum(c_i ln c_i)",
     "Yeh et al. 2004", "equimolar 5-element alloy = R ln 5 = 13.38"),
    ("dH_mix_kJ_mol", "enthalpy of mixing", "sum over pairs of 4 * dH_ij * c_i * c_j",
     "Takeuchi and Inoue 2005 (Miedema model)", "negative favours compound formation"),
    ("delta_pct", "atomic size difference, per cent", "100 * sqrt(sum c_i (1 - r_i / r_bar)^2)",
     "Zhang et al. 2008; radii: Magpie MiracleRadius (Ward et al. 2016)", "solid solutions typically below about 6.6"),
    ("VEC", "valence electron concentration", "sum(c_i * VEC_i)",
     "Guo et al. 2011; per-element values: Magpie s+p+d valence counts", "FCC above 8.0, BCC below 6.87 (Guo 2011)"),
    ("dchi", "electronegativity difference", "sqrt(sum c_i (chi_i - chi_bar)^2)",
     "Pauling chi from Magpie (Ward et al. 2016)", "-"),
    ("Tm_mean_K", "composition-weighted mean melting temperature", "sum(c_i * Tm_i)",
     "Magpie MeltingT (Ward et al. 2016)", "kelvin"),
    ("Omega", "solid-solution stability parameter", "Tm_mean * dS_mix / |dH_mix|",
     "Yang and Zhang 2012", "solid solutions typically above 1.1; NaN if dH_mix is exactly 0"),
    ("rare_element", "1 if the alloy contains any element present in fewer than 20 rows", "-", "-",
     "Li B C Mg Ca Sc Y Pd Sn Nd Zn Re. Use to filter in Orange if these rows behave oddly"),
]
DICT = pd.DataFrame(DICT, columns=["Column", "Meaning", "Formula", "Source", "Notes"])

# ---------------------------------------------------------------- 7. write
with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as xw:
    feat.to_excel(xw, sheet_name="Features", index=False)
    for name, df in subsets.items():
        df.to_excel(xw, sheet_name=name, index=False)
    CONST.to_excel(xw, sheet_name="Element_Constants", index=False)
    DICT.to_excel(xw, sheet_name="Feature_Dictionary", index=False)

# ---------------------------------------------------------------- 8. two sheets for a non-programmer
# How_It_Works: what this script does, in plain English.  Worked_Example: the Cantor alloy computed
# with live Excel formulas, so every descriptor can be checked in Excel without reading any code.
from openpyxl import load_workbook
from openpyxl.styles import Font

wb = load_workbook(OUT_XLSX)
bold = Font(bold=True)

ws = wb.create_sheet("How_It_Works")
steps = [
    ("What build_features.py does, step by step", ""),
    ("", ""),
    ("1", "Reads sheet MPEA_cleaned from mpea_cleaned_v2.xlsx (1,408 rows)."),
    ("2", "Splits each Formula string into elements and numbers, e.g. 'Al0.5 Co1 Cr1 Fe1 Ni1' becomes "
          "Al 0.5, Co 1, Cr 1, Fe 1, Ni 1. A missing number means 1."),
    ("3", "Divides each number by their total, so the fractions add up to 1. These become the 28 x_<El> columns "
          "(zero where an element is absent)."),
    ("4", "Looks up five constants for every element from the Magpie tables (Ward et al. 2016): metallic radius, "
          "Pauling electronegativity, valence electron count (s+p+d), melting temperature, atomic mass. "
          "See sheet Element_Constants."),
    ("5", "Looks up the Miedema mixing enthalpy for every pair of elements from Takeuchi and Inoue (2005)."),
    ("6", "Computes eight descriptors per alloy with the formulas listed in sheet Feature_Dictionary "
          "(n_elements, dS_mix, dH_mix, delta, VEC, dchi, Tm_mean, Omega) and flags alloys containing a rare element."),
    ("7", "Checks itself on the Cantor alloy CoCrFeMnNi: entropy must equal R ln 5, VEC must equal 8.0, "
          "dH_mix must be about -4.16 kJ/mol. Stops with an error if any check fails."),
    ("8", "Writes this workbook: Features (everything), then one sheet per target with only the usable rows "
          "(HV, YS, UTS_tension, Elong_tension), plus the constants, the dictionary, and this explanation."),
    ("", ""),
    ("Why VEC needs care", "Magpie's raw valence count includes 4f electrons, giving Hf 18, Ta 19, W 20, Re 21. "
          "The HEA convention (Guo et al. 2011) counts s, p and d only: Hf 4, Ta 5, W 6, Re 7. The script uses the "
          "s+p+d rule and sets Sn to 4. This matches Guo's Table I on all 14 elements it lists."),
    ("Why one Python script", "Every other step of the project runs in Excel, Orange or Power BI. The pairwise "
          "enthalpy sum needs 378 lookups per alloy, which is impractical in Excel, so this single step is scripted. "
          "Sheet Worked_Example reproduces every descriptor for one alloy with ordinary Excel formulas."),
]
for i, (a, b) in enumerate(steps, start=1):
    ws.cell(row=i, column=1, value=a).font = bold if (a and not a.isdigit()) else Font()
    ws.cell(row=i, column=2, value=b)
ws.column_dimensions["A"].width = 24
ws.column_dimensions["B"].width = 120

ws = wb.create_sheet("Worked_Example")
els = ["Co", "Cr", "Fe", "Mn", "Ni"]
ws.append(["Cantor alloy Co1 Cr1 Fe1 Mn1 Ni1 - every descriptor recomputed with Excel formulas"])
ws["A1"].font = bold
ws.append([])
ws.append(["Element", "fraction c_i", "radius_pm", "chi", "VEC", "Tm_K"])
for c in ws[3]:
    c.font = bold
for e in els:                                                            # rows 4..8
    ws.append([e, 0.2, radius_pm(e), chi(e), vec(e), tm_k(e)])
ws.append([])
ws.append(["Pair", "c_i", "c_j", "dH_ij kJ/mol", "4*dH*ci*cj"])          # row 10
for c in ws[10]:
    c.font = bold
pair_rows = []
for i, a in enumerate(els):                                              # rows 11..20
    for b in els[i + 1:]:
        ws.append([f"{a}-{b}", 0.2, 0.2, DH[frozenset((a, b))], None])
        r = ws.max_row
        ws.cell(row=r, column=5, value=f"=4*D{r}*B{r}*C{r}")
        pair_rows.append(r)
p0, p1 = pair_rows[0], pair_rows[-1]
ws.append([])
ws.append(["Descriptor", "Excel formula result", "Python result", "Formula used"])   # row 22
for c in ws[22]:
    c.font = bold
rows = [
    ("r_bar (mean radius)", "=SUMPRODUCT(B4:B8,C4:C8)", sum(0.2 * radius_pm(e) for e in els), "sum(c_i * r_i)"),
    ("chi_bar", "=SUMPRODUCT(B4:B8,D4:D8)", sum(0.2 * chi(e) for e in els), "sum(c_i * chi_i)"),
    ("dS_mix_J_molK", "=-8.314*SUMPRODUCT(B4:B8,LN(B4:B8))", d["dS_mix_J_molK"], "-R * sum(c_i ln c_i)"),
    ("dH_mix_kJ_mol", f"=SUM(E{p0}:E{p1})", d["dH_mix_kJ_mol"], "sum over pairs of 4 dH_ij c_i c_j"),
    ("delta_pct", "=100*SQRT(SUMPRODUCT(B4:B8,(1-C4:C8/B23)^2))", d["delta_pct"], "100 sqrt(sum c_i (1 - r_i/r_bar)^2)"),
    ("VEC", "=SUMPRODUCT(B4:B8,E4:E8)", d["VEC"], "sum(c_i VEC_i)"),
    ("dchi", "=SQRT(SUMPRODUCT(B4:B8,(D4:D8-B24)^2))", d["dchi"], "sqrt(sum c_i (chi_i - chi_bar)^2)"),
    ("Tm_mean_K", "=SUMPRODUCT(B4:B8,F4:F8)", d["Tm_mean_K"], "sum(c_i Tm_i)"),
    ("Omega", "=B30*B25/1000/ABS(B26)", d["Omega"], "Tm_mean * dS_mix / |dH_mix|"),
]
for name, formula, py, used in rows:
    ws.append([name, formula, round(py, 4), used])
ws.column_dimensions["A"].width = 22
ws.column_dimensions["B"].width = 44
ws.column_dimensions["C"].width = 14
ws.column_dimensions["D"].width = 40
wb.save(OUT_XLSX)

print(f"wrote {OUT_XLSX}")
print(f"  Features       {len(feat):5d} rows x {feat.shape[1]} cols")
for name, df in subsets.items():
    print(f"  {name:14s} {len(df):5d} rows, {df.Formula.nunique():4d} unique formulas")
print("  Cantor alloy check:", {k: round(v, 3) for k, v in d.items()})
ov = CONST.dropna(subset=["Guo2011_radius_A"])
print(f"  Magpie radii vs Guo 2011 on {len(ov)} elements: mean |diff| {ov.radius_vs_Guo_pct.abs().mean():.1f} %, "
      f"max |diff| {ov.radius_vs_Guo_pct.abs().max():.1f} % ({ov.loc[ov.radius_vs_Guo_pct.abs().idxmax(), 'Element']})")
