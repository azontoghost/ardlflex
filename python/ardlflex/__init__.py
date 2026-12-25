"""
ardlflex -- Flexible Unified Time-Series, Panel, Nonlinear & Spatial ARDL Package
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

from .core import ARDLFlex, ARDLFlexResult
from .diagnostics import (
    uroot,
    bounds_test,
    verify_diagnostics,
    cusum_test,
    cd_test,
    moran_test,
    symmetry_test,
    combined_effects,
    rebound_effect,
    spillover_effect,
    displace_effect,
)
from .forecast import forecast, counterfactual, get_rcp_pathway
from .advanced import (
    decompose_effects,
    decouple_effect,
    policy_effect,
    endog_audit,
    flex_causality,
    shock_screen,
)
from .plotting import (
    plot_multiplier,
    plot_fcast,
    plot_counterfactual,
    plot_regimes,
    plot_rebound,
    plot_spillover,
    plot_displace,
    plot_cusum,
    plot_coef,
    plot_groups,
    plot_decompose,
    plot_decouple,
    plot_rcp,
    export_table,
)

__version__ = "1.0.0"
__author__ = "Samuel Asumadu Sarkodie, Ph.D., Ph.D."
__email__ = "asumadusarkodiesamuel@yahoo.com"

__all__ = [
    "ARDLFlex",
    "ARDLFlexResult",
    "uroot",
    "bounds_test",
    "verify_diagnostics",
    "cusum_test",
    "cd_test",
    "moran_test",
    "symmetry_test",
    "combined_effects",
    "rebound_effect",
    "spillover_effect",
    "displace_effect",
    "forecast",
    "counterfactual",
    "get_rcp_pathway",
    "decompose_effects",
    "decouple_effect",
    "policy_effect",
    "endog_audit",
    "flex_causality",
    "shock_screen",
    "plot_multiplier",
    "plot_fcast",
    "plot_counterfactual",
    "plot_regimes",
    "plot_rebound",
    "plot_spillover",
    "plot_displace",
    "plot_cusum",
    "plot_coef",
    "plot_groups",
    "plot_decompose",
    "plot_decouple",
    "plot_rcp",
    "export_table",
]
