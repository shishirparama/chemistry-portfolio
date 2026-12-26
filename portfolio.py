"""Reproducible chemistry data studies using explicitly simulated datasets.

Run: python portfolio.py
All concentrations, absorbances and coating responses are simulated examples,
not experimental measurements or employer data.
"""
from pathlib import Path
import csv
import itertools
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
SEED = 2027

def write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)

def calibration(rng):
    """Simulated caffeine HPLC external calibration and inverse prediction."""
    # Signal model: integrated peak area = slope * concentration + intercept.
    concentration = np.repeat([1, 2.5, 5, 10, 15, 20], 3)
    area = 112.0 * concentration + 14.0 + rng.normal(0, 14, concentration.size)
    unknown_area = 112.0 * 8.2 + 14.0 + rng.normal(0, 14, 4)
    fit = stats.linregress(concentration, area)
    # Standard-error approximation for inverse calibration of the mean signal;
    # independent, homoscedastic normal errors, linear model, local linearization.
    n, m = concentration.size, unknown_area.size
    y_hat = fit.intercept + fit.slope * concentration
    residual_sd = np.sqrt(np.sum((area-y_hat)**2)/(n-2))
    predicted = (unknown_area.mean()-fit.intercept)/fit.slope
    sxx = np.sum((concentration-concentration.mean())**2)
    se = residual_sd/abs(fit.slope) * np.sqrt(1/m + 1/n + (predicted-concentration.mean())**2/sxx)
    half_width = stats.t.ppf(.975,n-2)*se
    write_csv(DATA/"hplc_standards.csv",["concentration_mg_L","peak_area_arb_units"],zip(concentration,area.round(5)))
    write_csv(DATA/"hplc_unknown.csv",["replicate","peak_area_arb_units"],zip(range(1,m+1),unknown_area.round(5)))
    fig, (ax, rx) = plt.subplots(2,1,figsize=(8,6),height_ratios=[3,1],sharex=True)
    x=np.linspace(0,21,100)
    ax.scatter(concentration,area,label="Simulated standards",color="#16697a")
    ax.plot(x,fit.intercept+fit.slope*x,color="#1d3557",label="OLS calibration")
    ax.axvline(predicted,ls="--",color="#b76d25",label=f"Unknown ≈ {predicted:.2f} mg/L")
    ax.set(ylabel="Peak area (a.u.)",title="HPLC calibration · synthetic caffeine data")
    ax.legend(frameon=False,loc="upper left")
    rx.scatter(concentration,area-y_hat,color="#16697a")
    rx.axhline(0,color="#525252",ls=":");rx.set(xlabel="Caffeine concentration (mg/L)",ylabel="Residual")
    fig.tight_layout();fig.savefig(RESULTS/"hplc_calibration.png",dpi=160);plt.close(fig)
    return {"slope_area_per_mg_L":round(fit.slope,3),"intercept_area":round(fit.intercept,3),
            "r_squared":round(fit.rvalue**2,5),"unknown_mg_L":round(predicted,3),
            "approx_95_percent_interval_mg_L":[round(predicted-half_width,3),round(predicted+half_width,3)],
            "simulated_true_unknown_mg_L":8.2}

def uvvis(rng):
    """Two-component UV-Vis mixture via Beer–Lambert and least squares."""
    wavelengths=np.arange(400,701,5)
    # Hypothetical absorptivities (L mol^-1 cm^-1): overlapping broad bands.
    e1=2.1e4*np.exp(-0.5*((wavelengths-480)/31)**2)
    e2=2.4e4*np.exp(-0.5*((wavelengths-545)/36)**2)
    design=np.column_stack([e1,e2]); true_uM=np.array([18.,12.])
    observed=design@(true_uM*1e-6)+rng.normal(0,.003,wavelengths.size)
    coeff,*_=np.linalg.lstsq(design,observed,rcond=None)
    predicted=design@coeff
    rmse=np.sqrt(np.mean((observed-predicted)**2))
    write_csv(DATA/"uvvis_spectra.csv",["wavelength_nm","epsilon_A_L_mol_cm","epsilon_B_L_mol_cm","mixed_absorbance"],zip(wavelengths,e1.round(3),e2.round(3),observed.round(6)))
    fig,ax=plt.subplots(figsize=(8,4.8))
    ax.plot(wavelengths,e1*coeff[0],ls="--",label="Component A",color="#137c8b")
    ax.plot(wavelengths,e2*coeff[1],ls="--",label="Component B",color="#c77d35")
    ax.scatter(wavelengths,observed,s=12,label="Simulated mixture",color="#737373")
    ax.plot(wavelengths,predicted,label="Least-squares fit",color="#23395b",lw=2)
    ax.set(xlabel="Wavelength (nm)",ylabel="Absorbance",title="UV–Vis mixture deconvolution · synthetic spectra")
    ax.legend(frameon=False);fig.tight_layout();fig.savefig(RESULTS/"uvvis_mixture.png",dpi=160);plt.close(fig)
    return {"estimated_A_uM":round(coeff[0]*1e6,3),"estimated_B_uM":round(coeff[1]*1e6,3),
            "simulated_true_A_uM":18.0,"simulated_true_B_uM":12.0,"absorbance_rmse":round(rmse,5),
            "design_condition_number":round(np.linalg.cond(design),3)}

def coatings(rng):
    """Simulated 2^3 screening DOE with triplicates; no physical formulation."""
    levels=np.array(list(itertools.product([-1,1],repeat=3)),dtype=float)
    levels=np.repeat(levels,3,axis=0)
    a,b,c=levels.T
    # Nonphysical coded inputs: A binder level, B pigment level, C drying condition.
    # Artificial responses with known effects, solely for factorial analysis practice.
    dry=52+7*a-5*b-12*c+3*a*c+rng.normal(0,2,24)
    adhesion=3.2+.45*a-.25*b+.10*c+.18*a*b+rng.normal(0,.10,24)
    X=np.column_stack([np.ones(24),a,b,c,a*b,a*c,b*c,a*b*c])
    terms=["intercept","A binder","B pigment","C drying condition","AB","AC","BC","ABC"]
    def fit(y):
        beta=np.linalg.lstsq(X,y,rcond=None)[0]
        err=y-X@beta
        return beta, np.sqrt(np.mean(err**2))
    db,drmse=fit(dry); ab,armse=fit(adhesion)
    write_csv(DATA/"coatings_doe.csv",["binder_coded","pigment_coded","drying_condition_coded","simulated_dry_minutes","simulated_adhesion_score"],zip(a.astype(int),b.astype(int),c.astype(int),dry.round(4),adhesion.round(4)))
    # Coded regression: high-minus-low factorial effects are 2*coefficient.
    fig,axs=plt.subplots(1,2,figsize=(10,4.6))
    for ax,betas,title,unit in zip(axs,[db,ab],["Dry-time effects","Adhesion-score effects"],["minutes","arbitrary score"]):
        effects=2*betas[1:]; y=np.arange(len(effects))
        ax.barh(y,effects,color=np.where(effects>0,"#16697a","#b76d25"))
        ax.set_yticks(y,terms[1:]);ax.invert_yaxis();ax.axvline(0,color="#444")
        ax.set(xlabel=f"High − low effect ({unit})",title=title)
    fig.suptitle("Coatings screening DOE · simulated data only");fig.tight_layout();fig.savefig(RESULTS/"coatings_doe.png",dpi=160);plt.close(fig)
    return {"runs":len(dry),"unique_conditions":len(np.unique(levels,axis=0)),
            "dry_time_effect_minutes":dict(zip(terms[1:],np.round(2*db[1:],3).tolist())),
            "adhesion_effect_score":dict(zip(terms[1:],np.round(2*ab[1:],3).tolist())),
            "dry_time_fit_rmse_minutes":round(drmse,3),"adhesion_fit_rmse_score":round(armse,3)}

def main():
    DATA.mkdir(exist_ok=True); RESULTS.mkdir(exist_ok=True)
    children=np.random.SeedSequence(SEED).spawn(3)
    summary={"data_source":"Synthetic educational examples; no laboratory or employer data",
             "seed":SEED,"hplc":calibration(np.random.default_rng(children[0])),
             "uvvis":uvvis(np.random.default_rng(children[1])),
             "coatings":coatings(np.random.default_rng(children[2]))}
    (RESULTS/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()
