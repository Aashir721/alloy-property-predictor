# Alloy Property Predictor

Predicting the strength and hardness of **High Entropy Alloys (HEAs)** from their chemical formula and basic processing and test information, using machine learning.

High entropy alloys mix four, five or more metals in large amounts. Testing each new mix in a lab is slow and costly. This project asks a simple question: **if you know the recipe (the formula) and a few basic facts about how the alloy was made and tested, how well can a model predict its properties?**

It predicts four properties:

| Property | Unit | What it means |
|---|---|---|
| Vickers hardness | HV | How hard the surface is |
| Yield strength | MPa | Stress at which the metal starts to bend permanently |
| Ultimate tensile strength (UTS) | MPa | Highest stress before the metal breaks |
| Elongation | % | How much it stretches before breaking |

---

## Results at a glance

Score = **R²** from 10-fold cross-validation (1.0 = perfect, 0 = no better than guessing the average).

| Property | Rows | Linear Regression | kNN | **Random Forest** |
|---|---|---|---|---|
| Vickers hardness | 527 | 0.644 | 0.733 | **0.813** |
| Yield strength | 1,065 | 0.636 | 0.639 | **0.795** |
| UTS | 302 | 0.233 | 0.354 | **0.411** |
| Elongation | 299 | 0.324 | 0.388 | **0.425** |

**In plain words:**
- **Random Forest is the best model** for all four properties.
- **Hardness and yield strength** can be predicted well (R² about 0.8).
- **UTS and elongation** are harder (R² about 0.4). They depend a lot on how the metal was made and processed, and there is much less data for them.

![R² by property and model](figures/fig5_1_r2_by_property.png)

*Predicted vs actual hardness (Random Forest). Points close to the diagonal are good predictions.*

![Predicted vs actual hardness](orange/Hardness_HV/hv_pred_vs_actual.png)

---

## How it works (5 steps)

```
 1. RAW DATA          2. CLEAN             3. FEATURES               4. MODELS             5. RESULTS
 1,545 rows     →     1,408 rows     →     formula → 37 numbers  →   3 models per      →   scores table
 (MPEA dataset)       (Excel)              (Python script)           property (Orange)     + dashboard (Power BI)
```

| Step | Tool | What happens |
|---|---|---|
| 1. Get data | Download | The open MPEA dataset (Borg et al., 2020): 1,545 alloy test results from published papers. |
| 2. Clean | Excel | Short column names, duplicates removed, rows with no property value removed. Every change is written down in the `Cleaning_Log` sheet. |
| 3. Make features | Python | Each formula is turned into numbers a model can use (see below). |
| 4. Train models | Orange Data Mining | Linear Regression (Ridge), kNN (k = 5) and Random Forest (100 trees) for each property. |
| 5. Report | Excel + Power BI | All 24 scores in one table, plus an interactive dashboard. |

### Step 3 in more detail: turning a formula into numbers

Take the formula `Al0.5 Co1 Cr1 Fe1 Ni1`. The script:

1. **Splits it into elements:** Al 0.5, Co 1, Cr 1, Fe 1, Ni 1.
2. **Turns those into fractions** that add up to 1. This gives **28 columns**, one per element (`x_Al`, `x_Co`, ...), with 0 where an element is not present.
3. **Calculates 9 physics descriptors** that metallurgists use for HEAs:

| Descriptor | Meaning |
|---|---|
| `n_elements` | Number of elements in the alloy |
| `dS_mix` | Mixing entropy (how "mixed" the alloy is) |
| `dH_mix` | Mixing enthalpy (do the atoms like to bond with each other?) |
| `delta_pct` | Difference in atom sizes |
| `VEC` | Valence electron concentration (helps tell FCC from BCC structure) |
| `dchi` | Difference in electronegativity |
| `Tm_mean_K` | Average melting temperature |
| `Omega` | Solid-solution stability parameter |
| `rare_element` | 1 if the alloy contains an element that appears in fewer than 20 rows |

### What the models use as input

The models do **not** use the formula alone. They learn from:

- the 28 element fractions and the physics descriptors above
- **phase** (FCC, BCC or other)
- **processing method** (cast, annealed, wrought, powder or other)
- **calculated density**
- **test temperature**
- **test type** (tension or compression), for yield strength only

Phase and processing method are among the highest-ranked inputs in the `*_rank.png` charts.

**Built-in self-check:** before writing anything, the script tests itself on a famous alloy, CoCrFeMnNi (the "Cantor alloy"), where the correct answers are known. If any value is wrong, it stops with an error.

---

## Project structure

```
Alloy Property Predictor/
│
├── data/
│   ├── mpea_dataset_raw.csv              ← original download (1,545 rows)
│   ├── mpea_cleaned_v2.xlsx              ← cleaned data (1,408 rows) + Cleaning_Log sheet
│   ├── MPEA_features_v1.xlsx             ← final feature dataset, the input for the models
│   ├── magpie_raw/                       ← element property tables (radius, melting point, ...)
│   └── miedema_enthalpy_pairs_...tsv     ← mixing-enthalpy values for element pairs
│
├── analysis/
│   ├── build_features.py                 ← the Python script (step 3)
│   ├── MPEA_dashboard.pbix               ← Power BI dashboard
│   └── MPEA_dashboard.pdf                ← dashboard as PDF (no Power BI needed)
│
├── orange/                               ← one folder per property
│   ├── Hardness_HV/
│   ├── Yield strength/
│   ├── Ultimate tensile strength/
│   └── Tensile elongation/
│
├── results/
│   └── model_results.xlsx                ← all 24 scores (4 properties × 3 models × 2 test methods)
│
└── figures/                              ← charts and workflow screenshots
```

Each `orange/` folder contains:

| File | What it is |
|---|---|
| `*.ows` | The Orange workflow (open it in Orange) |
| `*_cross.xlsx` | Scores from 10-fold cross-validation |
| `*_random.xlsx` | Scores from 80/20 random splits, repeated 10 times |
| `*_prediction(s).xlsx` | Predicted vs actual values |
| `*_rank.png` | Which features matter most |
| `*_coefficient(s).png` | Linear Regression weights |
| `*_pred_vs_actual.png` | Predicted vs actual chart |

### Important files

If you only look at five files, look at these:

1. `analysis/build_features.py`: the feature engineering
2. `data/MPEA_features_v1.xlsx`: the dataset the models learn from
3. `orange/Hardness_HV/hs.ows`: an example model workflow
4. `results/model_results.xlsx`: every score in one place
5. `analysis/MPEA_dashboard.pdf`: the visual summary

---

## How to run it

### 1. Python script (rebuild the feature dataset)

You need Python 3 and two packages:

```bash
pip install pandas openpyxl
python analysis/build_features.py
```

It reads `data/mpea_cleaned_v2.xlsx` and writes `data/MPEA_features_v1.xlsx`. The script finds its files by itself, so you can run it from any folder.

> Note: it **overwrites** `data/MPEA_features_v1.xlsx`. The output is the same every time, but make a copy first if you want to be safe.

### 2. Orange workflows (the models)

1. Install [Orange Data Mining](https://orangedatamining.com/) (free).
2. Open a workflow, for example `orange/Hardness_HV/hs.ows`.
3. The workflow was built on another computer, so the **File** widget may say the file is missing. Double-click it, choose `data/MPEA_features_v1.xlsx`, and select the sheet:

| Workflow | Sheet |
|---|---|
| `Hardness_HV/hs.ows` | `HV` |
| `Yield strength/ys.ows` | `YS` |
| `Ultimate tensile strength/uts.ows` | `UTS_tension` |
| `Tensile elongation/elong.ows` | `Elong_tension` |

4. Open **Test and Score** to see the results.

![Orange workflow for hardness](figures/fig3_1_workflow_hs.png)

### 3. Dashboard

Open `analysis/MPEA_dashboard.pbix` in [Power BI Desktop](https://www.microsoft.com/power-platform/products/power-bi/desktop) (free, Windows). The data is saved inside the file. No Power BI? Open `analysis/MPEA_dashboard.pdf`.

---

## Tech stack

| Tool | Used for |
|---|---|
| Excel | Data cleaning and the results table |
| Python (pandas, openpyxl) | Feature engineering |
| Orange Data Mining | Model training and testing |
| Power BI | Dashboard |

---

## Limitations

- **Small data for UTS and elongation** (about 300 rows each), so those scores are less reliable.
- **Processing matters.** Two alloys with the same formula can behave differently depending on how they were made and heat-treated. The models only see a broad processing category, not the full details.
- **Phase must be known.** Phase is an input, so to predict a completely new alloy you would first have to measure or estimate its phase.
- **A paper ID was left in two models.** The yield strength and elongation workflows include `Reference_ID` (the ID number of the source paper) as an input. It is not a property of the alloy and should be excluded in a future version, so treat those two scores with some caution. The yield strength workflow also includes `Elong_capped`, a flag for compression tests that were stopped at 50% strain.
- **Unstable linear model for elongation.** With 80/20 random splits, Linear Regression scored R² = -0.549 for elongation. That is not a bug: with so little data, some random splits are very unlucky. The 10-fold cross-validation score (0.324) is the reliable figure.
- **The same alloy can appear in both training and testing data**, because the dataset has repeated measurements of some alloys. Real performance on completely new alloys may be a little lower.

---

## Data sources

- **MPEA dataset:** Borg, C.K.H. et al. (2020). *Expanded dataset of mechanical properties and observed phases of multi-principal element alloys.* Scientific Data 7, 430. Raw file: [CitrineInformatics/MPEA_dataset](https://github.com/CitrineInformatics/MPEA_dataset)
- **Element properties:** Magpie tables from Ward, L. et al. (2016). *A general-purpose machine learning framework for predicting properties of inorganic materials.* npj Computational Materials 2, 16028.
- **Mixing enthalpies:** Takeuchi, A. and Inoue, A. (2005). Materials Transactions 46, 2817–2829.
- **VEC rule check:** Guo, S. et al. (2011). Journal of Applied Physics 109, 103505.
