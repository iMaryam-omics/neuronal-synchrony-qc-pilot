"""Simulation-based QC for calcium-trace synchrony; not an epilepsy model."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).parent
N, T, REPS = 32, 600, 100
LEAKAGES = (0., .25, 1.)
# Scenarios: matched control and comparison, each (event sharing, optical drift).
SCENARIOS = {
    "Null / unequal drift": ((0., 0.), (0., .45)),
    "Signal / equal drift": ((0., .45), (.5, .45)),
    "Signal / unequal drift": ((0., 0.), (.5, .45)),
}

def synchrony(traces):
    corr = np.corrcoef(traces)
    return float(corr[np.triu_indices(len(traces), 1)].mean())

def recording(seed, shared, drift_amplitude, leakage):
    rng = np.random.default_rng(seed)
    independent = rng.random((N,T)) < .035
    common = rng.random(T) < .035
    copied = rng.random((N,T)) < shared
    events = np.where(copied, common, independent)
    kernel = np.exp(-np.arange(24)/4)
    clean = np.array([np.convolve(z,kernel)[:T] for z in events])
    baseline = clean + rng.normal(0,.15,(N,T))
    drift = drift_amplitude * np.sin(2*np.pi*np.arange(T)/95+rng.uniform(0,2*np.pi))
    observed = baseline + drift
    # A simulated background ROI can unintentionally include cell fluorescence.
    cellular_mean = clean.mean(0) - clean.mean()
    background = drift + leakage*cellular_mean + rng.normal(0,.10,(4,T)).mean(0)
    design = np.column_stack([np.ones(T), background])
    adjusted = observed - (design @ np.linalg.lstsq(design, observed.T,rcond=None)[0]).T
    return np.array([synchrony(baseline), synchrony(observed), synchrony(adjusted)])

def main():
    rows = []
    for scenario,(a,b) in SCENARIOS.items():
        for leakage in LEAKAGES:
            for seed in range(REPS):
                # Shared random seeds control nuisance variation across simulated conditions.
                ref, comp = recording(seed,*a,leakage), recording(seed,*b,leakage)
                delta = comp-ref
                rows.append([scenario, leakage, seed, *delta, delta[1]-delta[0], delta[2]-delta[0]])
    assert len(rows) == len(SCENARIOS)*len(LEAKAGES)*REPS
    assert np.isfinite(np.array([r[3:] for r in rows])).all()
    # Null has identical underlying biology and independent noise; only drift differs.
    assert max(abs(r[3]) for r in rows if r[0].startswith("Null")) < 1e-12
    # Pre-correction effects are invariant to background leakage.
    for scenario in SCENARIOS:
        d0 = [r[3:5] for r in rows if r[0]==scenario and r[1]==0.]
        for l in LEAKAGES:
            assert np.allclose(d0,[r[3:5] for r in rows if r[0]==scenario and r[1]==l])
    with (OUT/"paired_contrasts.csv").open("w",newline="") as f:
        csv.writer(f).writerows([["scenario","leakage","seed","reference_delta","observed_delta","adjusted_delta","observed_error","adjusted_error"],*rows])
    summary=[]
    for scenario in SCENARIOS:
        for leakage in LEAKAGES:
            x=np.array([r[3:] for r in rows if r[0]==scenario and r[1]==leakage])
            summary.append([scenario,leakage,*x[:,:3].mean(0),*np.abs(x[:,3:]).mean(0)])
    with (OUT/"summary.csv").open("w",newline="") as f:
        csv.writer(f).writerows([["scenario","leakage","mean_reference_delta","mean_observed_delta","mean_adjusted_delta","observed_MAE","adjusted_MAE"],*summary])
    fig,axes=plt.subplots(1,3,figsize=(12,4.2),sharey=True,sharex=True)
    colors=["#446479","#c45d32","#00796b"]
    labels=["Drift-free reference","Observed","Background-adjusted"]
    for ax,scenario in zip(axes,SCENARIOS):
        for j,(color,label) in enumerate(zip(colors,labels)):
            for i,l in enumerate(LEAKAGES):
                x=np.array([r[3+j] for r in rows if r[0]==scenario and r[1]==l])
                y=i+(j-1)*.19
                ax.plot(np.percentile(x,[10,90]),[y,y],color=color,lw=2)
                ax.scatter(x.mean(),y,color=color,s=28,label=label if i==0 else None)
        ax.axvline(0,color="#aaaaaa",ls=":",lw=1)
        ax.set_title(scenario,fontsize=11)
        ax.set_yticks(range(3),["0%","25%","100%"])
        ax.spines[["top","right"]].set_visible(False)
        ax.set_xlabel("Paired change in mean correlation")
    axes[0].set_ylabel("Cell-signal leakage into background\n(relative amplitude in simulation)")
    axes[0].invert_yaxis()
    fig.suptitle("Can calcium-image artifacts bias matched-condition comparisons?",x=.06,ha="left",fontweight="bold")
    handles,leg=axes[0].get_legend_handles_labels()
    fig.legend(handles,leg,loc="lower center",ncol=3,frameon=False)
    fig.tight_layout(rect=(0,.10,1,.92))
    fig.savefig(OUT/"paired_synchrony_qc.png",dpi=180)
    for r in summary: print(r[:2], np.round(r[2:],3))
if __name__=="__main__":
    main()
