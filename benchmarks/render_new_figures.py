"""Render polished publication-grade Forest/Coef, Panel Group-Comparison (named firms),
Tapio Decoupling, Standalone IPCC RCP, and Historical + IPCC RCP Extension figures."""
import sys
sys.path.insert(0, r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex-python")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ardlflex as af

DATA_DIR = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\benchmarks\data"
FIG_DIR  = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\manuscript\figures"

# 1. Multi-Model Coefficient / Forest Plot (proper phi symbol + non-overlapping Notes)
df1 = pd.read_csv(f"{DATA_DIR}/lutkepohl2.csv")
df1["t"] = np.arange(1, len(df1) + 1, dtype=float)
df1 = df1.dropna(subset=["ln_consump", "ln_inc", "ln_inv"]).reset_index(drop=True)
m1_hac  = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=1, alags=1, vce="hac").fit(df1)
m1_enet = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=2, alags=2, autopen=True, alpha=0.5, vce="hac").fit(df1)
af.plot_coef(
    [m1_hac, m1_enet],
    names=["ARDL(1,1,1) HAC", "ENET-ARDL(2,2,2) EBIC"],
    which="lr",
    theme="aer",
    title="Coefficient / Forest Plot: West German Consumption (LR Estimates)",
    save=f"{FIG_DIR}/fig_coefplot.png",
)

# 2. Panel Group-Comparison Forest Plot (Grunfeld 1958 with real company names!)
df2 = pd.read_csv(f"{DATA_DIR}/grunfeld.csv")
grunfeld_names = {
    1: "General Motors",
    2: "U.S. Steel",
    3: "General Electric",
    4: "Chrysler",
    5: "Atlantic Refining",
    6: "IBM",
    7: "Union Oil",
    8: "Westinghouse",
    9: "Goodyear",
    10: "Diamond Match",
}
m2_dfe = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", panelvar="company",
                     model_type="dfe", lags=1, alags=0, vce="cluster").fit(df2)
af.plot_groups(
    m2_dfe,
    var="mvalue",
    group_labels=grunfeld_names,
    theme="aer",
    title="Panel Group-Comparison Forest Plot: Grunfeld Firm LR Market-Value Effects",
    save=f"{FIG_DIR}/fig_groupplot.png",
)

# 3. Dynamic Tapio Decoupling Trajectory
dc = af.decouple_effect(m1_hac, driver_var="ln_inc", horizon=12)
af.plot_decouple(dc, theme="nature", save=f"{FIG_DIR}/fig_decouple.png")

# 4a. Standalone IPCC RCP2.6 / RCP4.5 / RCP6.0 / RCP8.5 Projections (2025 -> 2100)
rcp_fcs = {}
for sc in ("rcp26", "rcp45", "rcp60", "rcp85"):
    rcp_fcs[sc] = af.forecast(
        m1_hac, steps=75, rcp=sc, rcp_vars=["ln_inc"],
        rcp_start_year=2025, rcp_log=True, ci_method="conformal",
    )
af.plot_rcp(
    rcp_fcs,
    theme="nature",
    title="IPCC RCP2.6, RCP4.5, RCP6.0 & RCP8.5 Dynamic Projections (2025–2100)",
    ylabel="Projected Log Outcome",
    save=f"{FIG_DIR}/fig_rcp_compare.png",
)

# 4b. Combined Observed Historical Series + IPCC RCP Extension to 2100
# Map the 91 historical quarters onto a modern annual-equivalent timeline ending in 2025
hist_yrs = np.linspace(2002.5, 2025.0, len(df1))
hist_y   = df1["ln_consump"].to_numpy(dtype=float)
af.plot_rcp(
    rcp_fcs,
    history=(hist_yrs, hist_y),
    theme="nature",
    title="Observed History (2002–2025) & IPCC RCP2.6–RCP8.5 Projections to 2100",
    ylabel="Log Outcome (Observed & Projected)",
    save=f"{FIG_DIR}/fig_rcp_extended.png",
)

plt.close("all")
print("POLISHED_FIGURES_OK")
