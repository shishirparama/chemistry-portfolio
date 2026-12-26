# Chemistry Data Portfolio

Three reproducible, small-scale computational chemistry projects covering analytical chemistry, spectroscopy, and experimental design. The goal is to demonstrate sound quantitative workflows, clear plots, and honest interpretation.

**All input datasets are simulated.** No wet-lab measurements, proprietary formulations, coursework data, or Rust-Oleum data are included. The portfolio demonstrates analysis methods, not completed laboratory experiments or validated product formulations.

## Projects at a glance

| Project | Method | Example result |
|---|---|---|
| HPLC caffeine quantification | External calibration, residual analysis, inverse prediction and uncertainty | 8.162 mg/L predicted from simulated data; approximate 95% interval 7.975–8.350 mg/L |
| UV–Vis mixture analysis | Beer–Lambert model and multicomponent spectral least squares | 18.041 and 11.976 µM estimated, against simulated inputs of 18 and 12 µM |
| Coatings experimental design | Replicated two-level, three-factor screening design | 24 runs across 8 conditions; estimated main and interaction effects |

## 1. HPLC caffeine quantification

**Question:** How can an external calibration curve estimate the concentration of an unknown sample, and how uncertain is that estimate?

Six simulated concentration levels with three replicate peak areas each make an 18-point calibration. Ordinary least squares fits peak area versus concentration. Four unknown-sample replicates are converted by inverse calibration, then an approximate 95% confidence interval is estimated from regression residuals and the repeated signal measurements.

Generated plot: `results/hplc_calibration.png` (created when running the analysis).

- Calibration R²: 0.99951
- Predicted unknown: 8.162 mg/L
- Simulated true value: 8.200 mg/L
- Approximate 95% confidence interval: 7.975–8.350 mg/L

The interval assumes independent, homoscedastic normal signal errors and uses a local inverse-calibration approximation. This is not a validated method, a measurement uncertainty budget, or an LOD/LOQ determination.

## 2. UV–Vis mixture analysis

**Question:** Can two components with overlapping absorption bands be quantified by fitting an entire spectrum?

A Beer–Lambert linear mixture model combines two hypothetical molar absorptivity curves with a path length of 1 cm. A least-squares model estimates the concentrations from 61 simulated absorbance measurements spanning 400–700 nm.

Generated plot: `results/uvvis_mixture.png` (created when running the analysis).

The estimated concentrations are 18.041 µM and 11.976 µM; the simulated true values are 18.000 µM and 12.000 µM. Fit RMSE is 0.00348 absorbance units. The model assumes additivity, known component absorptivities, constant path length, and no chemical reaction or scattering.

## 3. Coatings screening design

**Question:** How can a factorial experiment help distinguish individual effects from interactions in a coatings study?

A simulated 2³ full-factorial design with three replicates per condition uses three coded factors: binder level, pigment level, and drying condition. A regression model includes main effects and two- and three-factor interactions for simulated drying time and adhesion score.

Generated plot: `results/coatings_doe.png` (created when running the analysis).

The high-minus-low effects are twice their coded regression coefficients. In this artificial scenario, the drying-condition factor has a dry-time effect of −24.525 minutes and the binder factor has an adhesion-score effect of +0.902. These values describe **only the constructed simulation**; there are no physical concentrations, experimental protocols or recommendations for real formulations.

## Reproduce the results

Python 3.12 is the tested runtime.

```bash
python -m venv .venv
# macOS / Linux:
source .venv/bin/activate
# Windows (PowerShell): .venv\Scripts\Activate.ps1
pip install -r requirements.txt
python portfolio.py
python -m unittest -v
```

Running the script generates CSV datasets, three plots, and summary JSON with seed 2027; numerical/plot details can differ slightly between dependency versions.

```
portfolio.py           # Dataset generation, modeling, plots and summary
test_portfolio.py      # Sanity checks against simulated ground truth
requirements.txt       # Analysis dependencies
data/                   # Generated CSV datasets
results/                # Figures and numerical results
```

## Further reading

- NIST/SEMATECH, *e-Handbook of Statistical Methods*: https://www.itl.nist.gov/div898/handbook/ — regression, calibration, residual analysis and design of experiments.
- IUPAC, *Compendium of Chemical Terminology (Gold Book)*: https://goldbook.iupac.org/ — absorbance and the Beer–Lambert law.
- SciPy, *Linear regression documentation*: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.linregress.html
- NumPy, *Least-squares documentation*: https://numpy.org/doc/stable/reference/generated/numpy.linalg.lstsq.html

The numerical examples in this portfolio are original simulations, not data from the references.
