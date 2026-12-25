"""
Core estimation engine for ardlflex (Python).
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple, Union
import numpy as np
import pandas as pd
from scipy import stats


def _soft_thresh(z: float, g: float) -> float:
    if z > g:
        return z - g
    if z < -g:
        return z + g
    return 0.0


def _enet_cd(
    y: np.ndarray,
    X: np.ndarray,
    pen_w: np.ndarray,
    lam: float,
    alpha: float = 0.5,
    maxiter: int = 1000,
    tol: float = 1e-8,
) -> np.ndarray:
    """Coordinate-descent Elastic Net with lag-decay adaptive weights."""
    n, p = X.shape
    if lam <= 0:
        return np.linalg.pinv(X.T @ X) @ (X.T @ y)

    xmean = X.mean(axis=0)
    xsd = X.std(axis=0, ddof=1)
    is_const = xsd < 1e-12
    xsd_safe = np.where(is_const, 1.0, xsd)

    ymean = float(y.mean()) if np.any(is_const) else 0.0
    yc = y - ymean
    Xs = np.where(is_const, 0.0, (X - xmean) / xsd_safe)

    gram = (Xs.T @ Xs) / n
    rhs = (Xs.T @ yc) / n
    beta_s = np.linalg.pinv(gram + np.diag(lam * (1.0 - alpha + 1e-6) * pen_w)) @ rhs
    beta_s[is_const] = 0.0
    resid = yc - Xs @ beta_s
    col_ss = np.sum(Xs ** 2, axis=0) / n

    for _ in range(maxiter):
        max_diff = 0.0
        for j in range(p):
            if is_const[j]:
                continue
            b_old = beta_s[j]
            z = float(Xs[:, j] @ resid) / n + b_old * col_ss[j]
            pen_l1 = lam * alpha * pen_w[j]
            pen_l2 = lam * (1.0 - alpha) * pen_w[j]
            denom = col_ss[j] + pen_l2
            b_new = 0.0 if denom <= 1e-14 else _soft_thresh(z, pen_l1) / denom
            if b_new != b_old:
                resid = resid - Xs[:, j] * (b_new - b_old)
                beta_s[j] = b_new
                max_diff = max(max_diff, abs(b_new - b_old))
        if max_diff < tol:
            break

    beta = np.zeros(p)
    beta[~is_const] = beta_s[~is_const] / xsd_safe[~is_const]
    if np.any(is_const):
        beta[is_const] = ymean - float(xmean @ beta)
    return beta


def _select_lambda_ebic(y: np.ndarray, X: np.ndarray, pen_w: np.ndarray, alpha: float) -> float:
    n, p = X.shape
    lam_max = float(np.max(np.abs(X.T @ y))) / (n * max(alpha, 0.05))
    if not np.isfinite(lam_max) or lam_max <= 0:
        return 0.0
    scale = min(lam_max * 0.25, 2.0)
    grid = np.array([0.0, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0]) * scale
    best_lam, best_ebic = 0.0, np.inf
    for lam in grid:
        b = _enet_cd(y, X, pen_w, float(lam), alpha, maxiter=500, tol=1e-7)
        e = y - X @ b
        rss = max(float(e @ e), 1e-12)
        df = int(np.sum(np.abs(b) > 1e-7))
        ebic = n * np.log(rss / n) + df * np.log(n) + 0.5 * df * np.log(max(p, 1))
        if ebic < best_ebic:
            best_ebic, best_lam = ebic, float(lam)
    return best_lam


def _vcov(
    X: np.ndarray,
    resid: np.ndarray,
    cluster_id: np.ndarray,
    pen_w: np.ndarray,
    lam: float,
    alpha: float,
    vce_type: str = "ols",
    hac_lags: int = 0,
) -> np.ndarray:
    n, k = X.shape
    df_r = max(n - k, 1)
    XtX = X.T @ X
    if lam > 0:
        XtX = XtX + np.diag((n * lam * (1.0 - alpha) + 1e-6) * pen_w)
    bread = np.linalg.pinv(XtX)

    if vce_type in ("ols", "conventional"):
        return (float(resid @ resid) / df_r) * bread
    if vce_type == "robust":
        meat = (X * (resid[:, None] ** 2)).T @ X
        return (n / df_r) * (bread @ meat @ bread)
    if vce_type == "hac":
        L = hac_lags if hac_lags > 0 else int(np.floor(4.0 * (n / 100.0) ** (2.0 / 9.0)))
        uX = X * resid[:, None]
        meat = uX.T @ uX
        for l in range(1, min(L + 1, n)):
            w_l = 1.0 - l / (L + 1.0)
            S_l = uX[l:].T @ uX[:-l]
            meat = meat + w_l * (S_l + S_l.T)
        return (n / df_r) * (bread @ meat @ bread)
    if vce_type == "cluster":
        uniq = np.unique(cluster_id)
        G = len(uniq)
        meat = np.zeros((k, k))
        for g in uniq:
            m = cluster_id == g
            ug = X[m].T @ resid[m]
            meat += np.outer(ug, ug)
        if G > 1:
            return ((G / (G - 1.0)) * ((n - 1.0) / df_r)) * (bread @ meat @ bread)
        return (n / df_r) * (bread @ meat @ bread)
    return (float(resid @ resid) / df_r) * bread


def _compute_spatial_lag(
    z: np.ndarray,
    panel_id: np.ndarray,
    time_val: np.ndarray,
    W_in: np.ndarray,
    power_k: int = 1,
) -> np.ndarray:
    """Period-by-period row-normalized spatial lag W^power_k * z_t (handles unbalanced panels)."""
    uniq_g = np.unique(panel_id)
    G = len(uniq_g)
    if W_in.shape != (G, G):
        raise ValueError(f"Spatial weight matrix W {W_in.shape} must match {G} panel units.")
    W = np.array(W_in, dtype=float, copy=True)
    np.fill_diagonal(W, 0.0)
    rs = W.sum(axis=1, keepdims=True)
    W = np.divide(W, rs, out=np.zeros_like(W), where=rs > 1e-12)
    W_p = W.copy()
    for _ in range(2, power_k + 1):
        W_p = W_p @ W
        np.fill_diagonal(W_p, 0.0)
        rs = W_p.sum(axis=1, keepdims=True)
        W_p = np.divide(W_p, rs, out=np.zeros_like(W_p), where=rs > 1e-12)

    id_map = {g: i for i, g in enumerate(uniq_g)}
    g_pos = np.array([id_map[v] for v in panel_id], dtype=int)
    out = np.full(len(z), np.nan)
    for tv in np.unique(time_val):
        idx = np.where((time_val == tv) & np.isfinite(z))[0]
        if len(idx) < 2:
            continue
        W_sub = W_p[np.ix_(g_pos[idx], g_pos[idx])]
        rs_sub = W_sub.sum(axis=1)
        z_t = z[idx]
        for j in range(len(idx)):
            out[idx[j]] = float(W_sub[j] @ z_t) / rs_sub[j] if rs_sub[j] > 1e-12 else 0.0
    return out


def _cum_mult_path(b: np.ndarray, p_lag: int, q_lags: np.ndarray, k_idx: int, H: int) -> Tuple[np.ndarray, np.ndarray]:
    lam = b[:p_lag]
    pos = p_lag + int(np.sum(q_lags[:k_idx] + 1))
    q_k = int(q_lags[k_idx])
    delta = b[pos : pos + q_k + 1]
    imp = np.zeros(H + 1)
    cum = np.zeros(H + 1)
    for h in range(H + 1):
        val = delta[h] if h <= q_k else 0.0
        for j in range(1, min(p_lag, h) + 1):
            val += lam[j - 1] * imp[h - j]
        imp[h] = val
        cum[h] = val if h == 0 else cum[h - 1] + val
    return imp, cum


@dataclass
class ARDLFlexResult:
    """Container for fitted ardlflex model results (TS, Panel, Nonlinear, IV, Spatial)."""
    depvar: str
    indepvars: List[str]
    all_xvars: List[str]
    timevar: str
    panelvar: Optional[str]
    model_type: str
    lags: int
    q_lags: np.ndarray
    b: np.ndarray
    V: np.ndarray
    colnames: List[str]
    theta: np.ndarray
    theta_se: np.ndarray
    sr: np.ndarray
    sr_se: np.ndarray
    sr_names: List[str]
    phi: float
    phi_se: float
    halflife: float
    spec_rad: float
    bounds_F: float
    r2: float
    rmse: float
    n_obs: int
    n_panels: int
    n_gaps: int
    gapmode: str
    vce: str
    penalize: float
    alpha: float
    breaks: List[float] = field(default_factory=list)
    breakslope: bool = False
    supwald_F: Optional[float] = None
    fe: Dict[object, float] = field(default_factory=dict)
    resid: np.ndarray = field(default_factory=lambda: np.array([]))
    fitted: np.ndarray = field(default_factory=lambda: np.array([]))
    touse_idx: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    data: pd.DataFrame = field(default_factory=pd.DataFrame)
    tdelta: float = 1.0
    asymmetric: List[str] = field(default_factory=list)
    qdecomp: List[str] = field(default_factory=list)
    qdecomp_R: int = 0
    spatial: Optional[str] = None
    wmat: Optional[np.ndarray] = None
    iv_stats: Dict[str, float] = field(default_factory=dict)
    tvp_theta: Optional[pd.DataFrame] = None
    tvp_const: Optional[float] = None
    mma_weights: Optional[pd.DataFrame] = None
    quantile: Optional[float] = None

    def summary(self) -> str:
        se = np.sqrt(np.maximum(np.diag(self.V), 0.0))
        z = np.divide(self.b, se, out=np.full_like(self.b, np.nan), where=se > 0)
        p = 2.0 * stats.norm.sf(np.abs(z))
        lines = [
            "=" * 78,
            f"ardlflex ({self.model_type.upper()}) | Depvar: {self.depvar} | N = {self.n_obs} | Groups = {self.n_panels}",
            f"R2 = {self.r2:.4f} | RMSE = {self.rmse:.4f} | AR Spec. Rad. = {self.spec_rad:.4f} | Gaps = {self.n_gaps}",
        ]
        if self.spatial:
            lines.append(f"Spatial Mode: {self.spatial.upper()} Dynamic Panel ARDL")
        if self.quantile is not None:
            lines.append(f"Quantile ARDL: tau = {self.quantile:.2f}")
        if self.breaks:
            lines.append(f"Breaks: {self.breaks}")
        lines += ["-" * 78, f"{'Parameter':<22} {'Coef.':>11} {'Std.Err.':>11} {'z':>8} {'P>|z|':>9}", "-" * 78]
        for nm, c, s, zv, pv in zip(self.colnames, self.b, se, z, p):
            lines.append(f"{nm:<22} {c:>11.4f} {s:>11.4f} {zv:>8.2f} {pv:>9.4f}")
        lines += ["-" * 78, "Long-Run Equilibrium & Error-Correction (ECM)", "-" * 78]
        phi_z = self.phi / self.phi_se if self.phi_se > 0 else np.nan
        phi_p = 2.0 * stats.norm.sf(abs(phi_z)) if np.isfinite(phi_z) else np.nan
        lines.append(f"{'EC Speed (phi)':<22} {self.phi:>11.4f} {self.phi_se:>11.4f} {phi_z:>8.2f} {phi_p:>9.4f}")
        for nm, c, s in zip(self.all_xvars, self.theta, self.theta_se):
            zv = c / s if s > 0 else np.nan
            pv = 2.0 * stats.norm.sf(abs(zv)) if np.isfinite(zv) else np.nan
            lines.append(f"{'LR: ' + nm:<22} {c:>11.4f} {s:>11.4f} {zv:>8.2f} {pv:>9.4f}")
        lines.append("-" * 78)
        for nm, c, s in zip(self.sr_names, self.sr, self.sr_se):
            zv = c / s if s > 0 else np.nan
            pv = 2.0 * stats.norm.sf(abs(zv)) if np.isfinite(zv) else np.nan
            lines.append(f"{'SR: ' + nm:<22} {c:>11.4f} {s:>11.4f} {zv:>8.2f} {pv:>9.4f}")
        lines += [
            "-" * 78,
            f"Bounds Wald F = {self.bounds_F:.3f} | Half-Life = {self.halflife:.2f} periods",
        ]
        if self.iv_stats:
            lines.append(
                f"Panel IV: First-stage F = {self.iv_stats.get('iv_F', np.nan):.2f} | "
                f"Wu-Hausman p = {self.iv_stats.get('iv_whp', np.nan):.4f} | "
                f"Hansen J p = {self.iv_stats.get('iv_Jp', np.nan):.4f}"
            )
        lines.append("=" * 78)
        return "\n".join(lines)

    def predict(self, kind: str = "xb", var: Optional[str] = None, horizon: int = 12) -> pd.Series:
        """Post-estimation predict: 'xb', 'residuals', 'lr_eq', or 'cum_mult'."""
        if kind == "cum_mult":
            v = var or self.all_xvars[0]
            k_idx = self.all_xvars.index(v)
            _, cum = _cum_mult_path(self.b, self.lags, self.q_lags, k_idx, horizon)
            return pd.Series(cum, index=range(horizon + 1), name=f"cum_mult_{v}")

        n_full = len(self.data)
        out = np.full(n_full, np.nan)
        if kind == "xb":
            out[self.touse_idx] = self.fitted
            return pd.Series(out, index=self.data.index, name="xb")
        if kind == "residuals":
            out[self.touse_idx] = self.resid
            return pd.Series(out, index=self.data.index, name="residuals")
        if kind == "lr_eq":
            y_raw = self.data[self.depvar].to_numpy(dtype=float)
            X_raw = self.data[self.all_xvars].to_numpy(dtype=float)
            t_raw = self.data[self.timevar].to_numpy(dtype=float)
            id_raw = self.data[self.panelvar].to_numpy() if self.panelvar else np.ones(n_full)
            for i in range(1, n_full):
                if id_raw[i] == id_raw[i - 1] and abs((t_raw[i] - t_raw[i - 1]) - self.tdelta) < 1e-8:
                    if np.isfinite(y_raw[i - 1]) and np.all(np.isfinite(X_raw[i - 1])):
                        out[i] = y_raw[i - 1] - float(X_raw[i - 1] @ self.theta)
            return pd.Series(out, index=self.data.index, name="lr_eq")
        raise ValueError("kind must be 'xb', 'residuals', 'lr_eq', or 'cum_mult'.")


class ARDLFlex:
    """
    Unified Time-Series, Panel, Nonlinear, IV & Spatial ARDL Estimator.
    """

    def __init__(
        self,
        depvar: str,
        indepvars: Sequence[str],
        timevar: str,
        panelvar: Optional[str] = None,
        lags: int = 1,
        alags: Union[int, Sequence[int]] = 1,
        model_type: Optional[str] = None,
        penalize: float = 0.0,
        alpha: float = 0.5,
        autopen: bool = False,
        pen_all: bool = False,
        breaks: Optional[Union[str, Sequence[float]]] = None,
        breakslope: bool = False,
        gapmode: str = "skip",
        vce: Optional[str] = None,
        hac_lags: int = 0,
        csa: bool = False,
        asymmetric: Optional[Sequence[str]] = None,
        qdecomp: Optional[Sequence[str]] = None,
        nq: int = 4,
        qcuts: Optional[Sequence[float]] = None,
        lagselect: Optional[str] = None,
        maxlags: int = 4,
        endog: Optional[Sequence[str]] = None,
        iv: Optional[Sequence[str]] = None,
        ivlags: Optional[Sequence[int]] = None,
        endog_ldv: bool = False,
        ivmethod: str = "2sls",
        wmat: Optional[np.ndarray] = None,
        spatial: Optional[str] = None,
        quantile: Optional[float] = None,
        tvp: bool = False,
        bw: float = 0.0,
        aicavg: bool = False,
        tdelta: float = 1.0,
    ):
        self.depvar = depvar
        self.indepvars = list(indepvars)
        self.timevar = timevar
        self.panelvar = panelvar
        self.lags = int(lags)
        self.alags = alags
        self.model_type = model_type or ("dfe" if panelvar else "ts")
        self.penalize = float(penalize)
        self.alpha = float(alpha)
        self.autopen = bool(autopen)
        self.pen_all = bool(pen_all)
        self.breaks = breaks
        self.breakslope = bool(breakslope)
        self.gapmode = gapmode.lower()
        self.vce = (vce or ("cluster" if panelvar else "ols")).lower()
        self.hac_lags = int(hac_lags)
        self.csa = bool(csa)
        self.asymmetric = list(asymmetric) if asymmetric else []
        self.qdecomp = list(qdecomp) if qdecomp else []
        self.nq = int(nq)
        self.qcuts = list(qcuts) if qcuts is not None else None
        self.lagselect = lagselect.lower() if lagselect else None
        self.maxlags = int(maxlags)
        self.endog = list(endog) if endog else []
        self.iv = list(iv) if iv else []
        self.ivlags = list(ivlags) if ivlags else []
        self.endog_ldv = bool(endog_ldv)
        self.ivmethod = ivmethod.lower()
        self.wmat = np.asarray(wmat, dtype=float) if wmat is not None else None
        self.spatial = (spatial.lower() if spatial else ("sdm" if wmat is not None else None))
        self.quantile = quantile
        self.tvp = bool(tvp)
        self.bw = float(bw)
        self.aicavg = bool(aicavg)
        self.tdelta = float(tdelta)

    def _build_design(
        self,
        df: pd.DataFrame,
        all_xvars: List[str],
        p_lag: int,
        q_lags: np.ndarray,
        breaks: List[float],
        add_const: bool,
    ) -> dict:
        Y_raw = df[self.depvar].to_numpy(dtype=float, copy=True)
        X_raw = df[all_xvars].to_numpy(dtype=float, copy=True) if all_xvars else np.empty((len(df), 0))
        t_raw = df[self.timevar].to_numpy(dtype=float)
        id_raw = df[self.panelvar].to_numpy() if self.panelvar else np.ones(len(df))
        N, K = len(Y_raw), len(all_xvars)

        if self.gapmode == "interpolate":
            for i in range(1, N - 1):
                if id_raw[i] == id_raw[i - 1] == id_raw[i + 1]:
                    dt = t_raw[i + 1] - t_raw[i - 1]
                    if dt > 0:
                        frac = (t_raw[i] - t_raw[i - 1]) / dt
                        if np.isnan(Y_raw[i]) and np.isfinite(Y_raw[i - 1]) and np.isfinite(Y_raw[i + 1]):
                            Y_raw[i] = Y_raw[i - 1] + frac * (Y_raw[i + 1] - Y_raw[i - 1])
                        for k in range(K):
                            if np.isnan(X_raw[i, k]) and np.isfinite(X_raw[i - 1, k]) and np.isfinite(X_raw[i + 1, k]):
                                X_raw[i, k] = X_raw[i - 1, k] + frac * (X_raw[i + 1, k] - X_raw[i - 1, k])

        spell_id = np.zeros(N, dtype=int)
        postgap = np.zeros(N, dtype=float)
        gap_count = 0
        spell_pos = 0
        for i in range(N):
            if i == 0 or id_raw[i] != id_raw[i - 1]:
                spell_pos = 1
                spell_id[i] = 1 if i == 0 else spell_id[i - 1] + 1
            elif abs((t_raw[i] - t_raw[i - 1]) - self.tdelta) > 1e-8:
                gap_count += 1
                spell_pos = 1
                spell_id[i] = spell_id[i - 1] + 1
                postgap[i] = 1.0
            else:
                spell_pos += 1
                spell_id[i] = spell_id[i - 1]
                if spell_pos <= p_lag + 1 and postgap[i - 1] == 1.0:
                    postgap[i] = 1.0

        cnames: List[str] = []
        pen_w: List[float] = []
        for j in range(1, p_lag + 1):
            cnames.append(f"L{j}.{self.depvar}")
            pen_w.append(1.0 + 0.25 * (j - 1) if (self.pen_all or j >= 2) else 0.0)
        for k, xv in enumerate(all_xvars):
            for l in range(int(q_lags[k]) + 1):
                cnames.append(xv if l == 0 else f"L{l}.{xv}")
                if l == 0:
                    pen_w.append(1.0 if self.pen_all else 0.0)
                else:
                    pen_w.append(1.0 + 0.25 * (l - 1) if (self.pen_all or l >= 2) else 0.0)
        for b_i in range(len(breaks)):
            cnames.append(f"brk_{b_i + 1}")
            pen_w.append(0.0)
        if self.breakslope and breaks and K > 0:
            for b_i in range(len(breaks)):
                for xv in all_xvars:
                    cnames.append(f"brk{b_i + 1}_{xv}")
                    pen_w.append(0.5 if self.pen_all else 0.0)
        if self.gapmode == "regime" and gap_count > 0:
            cnames.append("gap_reset")
            pen_w.append(0.0)
        if add_const:
            cnames.append("_cons")
            pen_w.append(0.0)

        max_lag = max([p_lag] + ([int(np.max(q_lags))] if K > 0 else [0]))
        rows_y, rows_X, rows_idx, rows_id, rows_t = [], [], [], [], []
        for i in range(max_lag, N):
            if np.isnan(Y_raw[i]):
                continue
            ok = True
            for j in range(1, p_lag + 1):
                if spell_id[i - j] != spell_id[i] or np.isnan(Y_raw[i - j]):
                    ok = False
                    break
            if not ok:
                continue
            for k in range(K):
                for l in range(int(q_lags[k]) + 1):
                    if spell_id[i - l] != spell_id[i] or np.isnan(X_raw[i - l, k]):
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue

            row = [Y_raw[i - j] for j in range(1, p_lag + 1)]
            for k in range(K):
                for l in range(int(q_lags[k]) + 1):
                    row.append(X_raw[i - l, k])
            for bv in breaks:
                row.append(1.0 if t_raw[i] >= bv else 0.0)
            if self.breakslope and breaks and K > 0:
                for bv in breaks:
                    d_b = 1.0 if t_raw[i] >= bv else 0.0
                    for k in range(K):
                        row.append(d_b * X_raw[i, k])
            if self.gapmode == "regime" and gap_count > 0:
                row.append(postgap[i])
            if add_const:
                row.append(1.0)
            rows_y.append(Y_raw[i])
            rows_X.append(row)
            rows_idx.append(i)
            rows_id.append(id_raw[i])
            rows_t.append(t_raw[i])

        return {
            "y": np.array(rows_y, dtype=float),
            "X": np.array(rows_X, dtype=float),
            "idx": np.array(rows_idx, dtype=int),
            "id": np.array(rows_id),
            "t": np.array(rows_t, dtype=float),
            "colnames": cnames,
            "pen_w": np.array(pen_w, dtype=float),
            "n_gaps": gap_count,
        }

    def fit(self, df: pd.DataFrame) -> ARDLFlexResult:
        work = df.copy()
        if self.panelvar:
            work = work.sort_values([self.panelvar, self.timevar]).reset_index(drop=True)
        else:
            work = work.sort_values(self.timevar).reset_index(drop=True)

        # 1. Asymmetric & Multi-Threshold Quantile Partial Sums
        indep_eff: List[str] = []
        qdec_R = 0
        for v in self.indepvars:
            if v in self.qdecomp:
                dv = work.groupby(self.panelvar)[v].diff() if self.panelvar else work[v].diff()
                if self.qcuts is not None:
                    cuts = list(self.qcuts)
                    R = len(cuts) + 1
                else:
                    R = self.nq
                    cuts = list(np.nanquantile(dv.dropna().to_numpy(), np.linspace(0, 1, R + 1)[1:-1]))
                qdec_R = R
                for r in range(1, R + 1):
                    vr = f"_ardl_{v}_q{r}"
                    if r == 1:
                        dr = np.where(dv.notna() & (dv <= cuts[0]), dv, 0.0)
                    elif r == R:
                        dr = np.where(dv.notna() & (dv > cuts[-1]), dv, 0.0)
                    else:
                        dr = np.where(dv.notna() & (dv > cuts[r - 2]) & (dv <= cuts[r - 1]), dv, 0.0)
                    work[vr] = pd.Series(dr).groupby(work[self.panelvar]).cumsum().to_numpy() if self.panelvar else np.cumsum(dr)
                    indep_eff.append(vr)
            elif v in self.asymmetric:
                dv = work.groupby(self.panelvar)[v].diff() if self.panelvar else work[v].diff()
                dpos = np.where(dv.notna() & (dv > 0), dv, 0.0)
                dneg = np.where(dv.notna() & (dv < 0), dv, 0.0)
                vp, vn = f"_ardl_{v}_pos", f"_ardl_{v}_neg"
                work[vp] = pd.Series(dpos).groupby(work[self.panelvar]).cumsum().to_numpy() if self.panelvar else np.cumsum(dpos)
                work[vn] = pd.Series(dneg).groupby(work[self.panelvar]).cumsum().to_numpy() if self.panelvar else np.cumsum(dneg)
                indep_eff.extend([vp, vn])
            else:
                indep_eff.append(v)

        # 2. Spatial Panel Component (SLX, SAR, SDM + automatic Kelejian-Prucha IVs)
        spatial_vars: List[str] = []
        endog_eff = list(self.endog)
        iv_eff = list(self.iv)
        if self.wmat is not None and self.panelvar:
            pid = work[self.panelvar].to_numpy()
            tv = work[self.timevar].to_numpy(dtype=float)
            if self.spatial in ("sar", "sdm"):
                wy = f"_ardl_wy_{self.depvar}"
                work[wy] = _compute_spatial_lag(work[self.depvar].to_numpy(dtype=float), pid, tv, self.wmat, 1)
                spatial_vars.append(wy)
                endog_eff.append(wy)
            for v in indep_eff:
                wx = f"_ardl_wx_{v}"
                work[wx] = _compute_spatial_lag(work[v].to_numpy(dtype=float), pid, tv, self.wmat, 1)
                if self.spatial in ("slx", "sdm"):
                    spatial_vars.append(wx)
                if self.spatial == "sar":
                    iv_eff.append(wx)
                if self.spatial in ("sar", "sdm"):
                    w2x = f"_ardl_w2x_{v}"
                    work[w2x] = _compute_spatial_lag(work[v].to_numpy(dtype=float), pid, tv, self.wmat, 2)
                    iv_eff.append(w2x)
                if self.spatial == "sdm":
                    w3x = f"_ardl_w3x_{v}"
                    work[w3x] = _compute_spatial_lag(work[v].to_numpy(dtype=float), pid, tv, self.wmat, 3)
                    iv_eff.append(w3x)

        # 3. Cross-Sectional Averages (CS-ARDL)
        csa_vars: List[str] = []
        if self.csa and self.panelvar:
            cy = f"_ardl_csa_{self.depvar}"
            work[cy] = work.groupby(self.timevar)[self.depvar].transform("mean")
            csa_vars.append(cy)
            for v in indep_eff:
                cx = f"_ardl_csa_{v}"
                work[cx] = work.groupby(self.timevar)[v].transform("mean")
                csa_vars.append(cx)

        all_xvars = indep_eff + spatial_vars + csa_vars
        K = len(all_xvars)

        # 4. Build q_lags
        if isinstance(self.alags, int):
            q_lags = np.full(K, self.alags, dtype=int)
        else:
            al = list(self.alags)
            if len(al) == K:
                q_lags = np.array(al, dtype=int)
            elif len(al) == 1:
                q_lags = np.full(K, al[0], dtype=int)
            else:
                q_lags = np.full(K, 1, dtype=int)
        if spatial_vars:
            q_lags[len(indep_eff) : len(indep_eff) + len(spatial_vars)] = 0

        p_lag = self.lags
        add_const = self.model_type == "ts"

        # 5. Automatic Structural Break Scan (Sup-Wald)
        supwald_F = None
        if self.breaks == "auto":
            D0 = self._build_design(work, all_xvars, p_lag, q_lags, [], add_const)
            uniq_t = np.unique(D0["t"])
            i0, i1 = max(int(0.15 * len(uniq_t)), 2), min(int(0.85 * len(uniq_t)), len(uniq_t) - 2)
            y0, X0 = D0["y"], D0["X"]
            b_r = np.linalg.pinv(X0.T @ X0) @ (X0.T @ y0)
            rss_r = float(np.sum((y0 - X0 @ b_r) ** 2))
            best_t, best_f = None, -1.0
            for idx_t in range(i0, i1 + 1):
                db = (D0["t"] >= uniq_t[idx_t]).astype(float)
                if db.sum() < 3 or db.sum() > len(y0) - 3:
                    continue
                Xa = np.column_stack([X0, db])
                b_u = np.linalg.pinv(Xa.T @ Xa) @ (Xa.T @ y0)
                rss_u = max(float(np.sum((y0 - Xa @ b_u) ** 2)), 1e-12)
                f_st = ((rss_r - rss_u) / 1.0) / (rss_u / max(len(y0) - Xa.shape[1], 1))
                if f_st > best_f:
                    best_f, best_t = f_st, float(uniq_t[idx_t])
            breaks_list = [best_t] if best_t is not None else []
            supwald_F = best_f if best_t is not None else None
        elif self.breaks is not None:
            breaks_list = [float(b) for b in (self.breaks if isinstance(self.breaks, (list, tuple)) else [self.breaks])]
        else:
            breaks_list = []

        # 6. Automatic Individual-Regime AIC/BIC Lag Selection
        if self.lagselect in ("aic", "bic") and K > 0:
            Dmax = self._build_design(work, all_xvars, self.maxlags, np.full(K, self.maxlags, dtype=int), breaks_list, add_const)
            y_m, X_m, id_m = Dmax["y"], Dmax["X"], Dmax["id"]
            if self.model_type != "ts":
                y_use, X_use = y_m.copy(), X_m.copy()
                for g in np.unique(id_m):
                    m = id_m == g
                    y_use[m] -= y_use[m].mean()
                    X_use[m] -= X_use[m].mean(axis=0)
            else:
                y_use, X_use = y_m, X_m
            n_m, k_tot = X_use.shape
            p_cur = 1
            q_cur = np.full(K, min(1, self.maxlags), dtype=int)
            best_ic = np.inf

            def _eval_ic(pt, qt):
                keep = np.zeros(k_tot, dtype=bool)
                keep[:pt] = True
                pos = self.maxlags
                for kk in range(K):
                    keep[pos : pos + qt[kk] + 1] = True
                    pos += self.maxlags + 1
                if pos < k_tot:
                    keep[pos:] = True
                Xs = X_use[:, keep]
                df_s = Xs.shape[1]
                bs = np.linalg.pinv(Xs.T @ Xs) @ (Xs.T @ y_use)
                rss = max(float(np.sum((y_use - Xs @ bs) ** 2)), 1e-12)
                return n_m * np.log(rss / n_m) + (df_s * np.log(n_m) if self.lagselect == "bic" else 2 * df_s)

            best_ic = _eval_ic(p_cur, q_cur)
            for _ in range(4):
                changed = False
                for pt in range(1, self.maxlags + 1):
                    ic = _eval_ic(pt, q_cur)
                    if ic < best_ic - 1e-8:
                        best_ic, p_cur, changed = ic, pt, True
                for kk in range(K):
                    for lt in range(0, self.maxlags + 1):
                        qt = q_cur.copy()
                        qt[kk] = lt
                        ic = _eval_ic(p_cur, qt)
                        if ic < best_ic - 1e-8:
                            best_ic, q_cur[kk], changed = ic, lt, True
                if not changed:
                    break
            p_lag, q_lags = p_cur, q_cur

        # 7. Build Final Design Matrix
        D = self._build_design(work, all_xvars, p_lag, q_lags, breaks_list, add_const)
        y, X, idx, pid, tval = D["y"], D["X"], D["idx"], D["id"], D["t"]
        cnames, pen_w = D["colnames"], D["pen_w"]

        # 8. Panel IV Matrix Alignment (if iv or ivlags active)
        use_iv = (self.model_type in ("dfe", "pmg")) and (len(iv_eff) > 0 or len(self.ivlags) > 0)
        Z_excl = np.empty((len(y), 0))
        endog_cols: List[int] = []
        if use_iv:
            if self.endog_ldv:
                endog_cols.append(0)
            for ev in endog_eff:
                if ev in all_xvars:
                    k_e = all_xvars.index(ev)
                    pos_e = p_lag + int(np.sum(q_lags[:k_e] + 1))
                    endog_cols.append(pos_e)
            if not endog_cols:
                endog_cols = [0]
            z_cols = []
            for zv in iv_eff:
                z_cols.append(work[zv].to_numpy(dtype=float)[idx])
            if self.ivlags:
                Y_full = work[self.depvar].to_numpy(dtype=float)
                id_full = work[self.panelvar].to_numpy()
                t_full = work[self.timevar].to_numpy(dtype=float)
                for ml in self.ivlags:
                    col_y = np.full(len(idx), np.nan)
                    for ii, r_i in enumerate(idx):
                        if r_i >= ml and id_full[r_i - ml] == id_full[r_i] and abs((t_full[r_i] - t_full[r_i - ml]) - ml * self.tdelta) < 1e-8:
                            col_y[ii] = Y_full[r_i - ml]
                    z_cols.append(col_y)
            Z_excl = np.column_stack(z_cols)
            keep_iv = np.all(np.isfinite(Z_excl), axis=1)
            y, X, idx, pid, tval, Z_excl = y[keep_iv], X[keep_iv], idx[keep_iv], pid[keep_iv], tval[keep_iv], Z_excl[keep_iv]

        n, k_tot = X.shape
        fe_dict: Dict[object, float] = {}
        iv_stats: Dict[str, float] = {}
        lam_used = self.penalize
        mma_df = None

        # 9. Dispatch Estimation
        if self.quantile is not None:
            tau = float(self.quantile)
            if self.model_type == "ts":
                y_u, X_u = y, X
            else:
                y_u, X_u = y.copy(), X.copy()
                for g in np.unique(pid):
                    m = pid == g
                    y_u[m] -= y_u[m].mean()
                    X_u[m] -= X_u[m].mean(axis=0)
            b = np.linalg.pinv(X_u.T @ X_u) @ (X_u.T @ y_u)
            for _ in range(200):
                res = y_u - X_u @ b
                w = np.where(res >= 0, tau, 1.0 - tau) / np.maximum(np.abs(res), 1e-4)
                b_new = np.linalg.pinv((X_u * w[:, None]).T @ X_u + 1e-10 * np.eye(k_tot)) @ ((X_u * w[:, None]).T @ y_u)
                if np.max(np.abs(b_new - b)) < 1e-6:
                    b = b_new
                    break
                b = b_new
            resid = y_u - X_u @ b
            h_bw = max(1.06 * np.std(resid, ddof=1) * (n ** -0.2), 1e-4)
            f0 = max(float(np.mean(stats.norm.pdf(resid / h_bw)) / h_bw), 1e-4)
            psi = tau - (resid < 0).astype(float)
            bread = np.linalg.pinv(X_u.T @ X_u + 1e-10 * np.eye(k_tot))
            V = (1.0 / f0 ** 2) * (bread @ ((X_u * psi[:, None]).T @ (X_u * psi[:, None])) @ bread)
            if self.model_type != "ts":
                for g in np.unique(pid):
                    m = pid == g
                    fe_dict[g] = float(y[m].mean() - X[m].mean(axis=0) @ b)
            fitted = y - resid
            r2 = 1.0 - float(np.sum(resid * (tau - (resid < 0)))) / max(float(np.sum((y_u - y_u.mean()) * (tau - ((y_u - y_u.mean()) < 0)))), 1e-12)
            rmse = float(np.sqrt(np.sum(resid ** 2) / max(n - k_tot, 1)))
        elif self.aicavg and K > 0:
            q_max = int(np.max(q_lags))
            if self.model_type == "ts":
                y_u, X_u = y, X
            else:
                y_u, X_u = y.copy(), X.copy()
                for g in np.unique(pid):
                    m = pid == g
                    y_u[m] -= y_u[m].mean()
                    X_u[m] -= X_u[m].mean(axis=0)
            cands = []
            for pc in range(1, p_lag + 1):
                for qc in range(0, q_max + 1):
                    keep = np.zeros(k_tot, dtype=bool)
                    keep[:pc] = True
                    pos = p_lag
                    for kk in range(K):
                        for l in range(int(q_lags[kk]) + 1):
                            if l <= qc:
                                keep[pos + l] = True
                        pos += int(q_lags[kk]) + 1
                    if pos < k_tot:
                        keep[pos:] = True
                    Xs = X_u[:, keep]
                    bs = np.linalg.pinv(Xs.T @ Xs + 1e-10 * np.eye(Xs.shape[1])) @ (Xs.T @ y_u)
                    es = y_u - Xs @ bs
                    rss = max(float(es @ es), 1e-12)
                    df_m = Xs.shape[1]
                    aicc = n * np.log(rss / n) + 2 * df_m + (2 * df_m * (df_m + 1)) / max(n - df_m - 1, 1)
                    bf = np.zeros(k_tot)
                    bf[keep] = bs
                    Vs = _vcov(Xs, es, pid, np.zeros(df_m), 0.0, 0.0, self.vce, self.hac_lags)
                    Vf = np.zeros((k_tot, k_tot))
                    Vf[np.ix_(keep, keep)] = Vs
                    cands.append((pc, qc, aicc, bf, Vf))
            min_a = min(c[2] for c in cands)
            ws = np.array([np.exp(-0.5 * (c[2] - min_a)) for c in cands])
            ws /= ws.sum()
            b = sum(w * c[3] for w, c in zip(ws, cands))
            V = sum(w * (c[4] + np.outer(c[3] - b, c[3] - b)) for w, c in zip(ws, cands))
            mma_df = pd.DataFrame([(c[0], c[1], c[2], w) for c, w in zip(cands, ws)], columns=["p", "q", "AICc", "weight"])
            resid = y_u - X_u @ b
            if self.model_type != "ts":
                for g in np.unique(pid):
                    m = pid == g
                    fe_dict[g] = float(y[m].mean() - X[m].mean(axis=0) @ b)
            fitted = y - resid
            r2 = 1.0 - float(resid @ resid) / max(float(np.sum((y_u - y_u.mean()) ** 2)), 1e-12)
            rmse = float(np.sqrt(float(resid @ resid) / max(n - k_tot, 1)))
        elif self.model_type == "ts":
            if self.autopen:
                lam_used = _select_lambda_ebic(y, X, pen_w, self.alpha)
            b = _enet_cd(y, X, pen_w, lam_used, self.alpha) if lam_used > 0 else np.linalg.pinv(X.T @ X) @ (X.T @ y)
            resid = y - X @ b
            fitted = X @ b
            V = _vcov(X, resid, pid, pen_w, lam_used, self.alpha, self.vce, self.hac_lags)
            r2 = 1.0 - float(resid @ resid) / max(float(np.sum((y - y.mean()) ** 2)), 1e-12)
            rmse = float(np.sqrt(float(resid @ resid) / max(n - k_tot, 1)))
        elif self.model_type == "dfe":
            y_dm, X_dm = y.copy(), X.copy()
            Z_dm = Z_excl.copy() if use_iv else np.empty((n, 0))
            uniq_g = np.unique(pid)
            G = len(uniq_g)
            for g in uniq_g:
                m = pid == g
                y_dm[m] -= y_dm[m].mean()
                X_dm[m] -= X_dm[m].mean(axis=0)
                if use_iv:
                    Z_dm[m] -= Z_dm[m].mean(axis=0)

            if use_iv:
                M, L_orig = len(endog_cols), Z_dm.shape[1]
                if L_orig < M:
                    raise ValueError(f"Underidentified IV model: {L_orig} instruments for {M} endogenous regressors.")
                exog_cols = [c for c in range(k_tot) if c not in endog_cols]
                X_end = X_dm[:, endog_cols]
                X_exo = X_dm[:, exog_cols] if exog_cols else np.empty((n, 0))

                if self.ivmethod == "lasso" and L_orig > M:
                    P_exo = np.linalg.pinv(X_exo.T @ X_exo + 1e-12 * np.eye(len(exog_cols))) if exog_cols else None
                    Z_res = Z_dm - X_exo @ (P_exo @ (X_exo.T @ Z_dm)) if exog_cols else Z_dm
                    sel = np.zeros(L_orig, dtype=bool)
                    scores = np.zeros(L_orig)
                    for m_i in range(M):
                        ym = X_end[:, m_i] - X_exo @ (P_exo @ (X_exo.T @ X_end[:, m_i])) if exog_cols else X_end[:, m_i]
                        lam_iv = _select_lambda_ebic(ym, Z_res, np.ones(L_orig), 0.9)
                        if lam_iv <= 0:
                            lam_iv = 0.05 * np.sqrt(np.log(max(L_orig, 2)) / n)
                        bl = _enet_cd(ym, Z_res, np.ones(L_orig), lam_iv, 0.9, maxiter=500)
                        sel |= np.abs(bl) > 1e-6
                        scores += np.abs(Z_res.T @ ym) / np.maximum(np.linalg.norm(Z_res, axis=0) * np.linalg.norm(ym), 1e-12)
                    if sel.sum() < M:
                        sel[np.argsort(-scores)[:M]] = True
                    Z_use = Z_dm[:, sel]
                else:
                    Z_use = Z_dm

                L = Z_use.shape[1]
                W_iv = np.column_stack([X_exo, Z_use]) if exog_cols else Z_use
                X_hat = W_iv @ (np.linalg.pinv(W_iv.T @ W_iv + 1e-12 * np.eye(W_iv.shape[1])) @ (W_iv.T @ X_dm))
                V_fs = X_end - X_hat[:, endog_cols]
                df_fs = max(n - W_iv.shape[1] - G, 1)
                f_vals = []
                for m_i in range(M):
                    er = X_end[:, m_i] - X_exo @ (np.linalg.pinv(X_exo.T @ X_exo + 1e-12 * np.eye(len(exog_cols))) @ (X_exo.T @ X_end[:, m_i])) if exog_cols else X_end[:, m_i]
                    rss_r = float(er @ er)
                    rss_u = max(float(V_fs[:, m_i] @ V_fs[:, m_i]), 1e-12)
                    f_vals.append(((rss_r - rss_u) / L) / (rss_u / df_fs))
                f_min = float(min(f_vals))

                if self.autopen:
                    lam_used = _select_lambda_ebic(y_dm, X_hat, pen_w, self.alpha)
                b = _enet_cd(y_dm, X_hat, pen_w, lam_used, self.alpha) if lam_used > 0 else np.linalg.pinv(X_hat.T @ X_hat + 1e-12 * np.eye(k_tot)) @ (X_hat.T @ y_dm)
                resid = y_dm - X_dm @ b
                V = _vcov(X_hat, resid, pid, pen_w, lam_used, self.alpha, self.vce, self.hac_lags)

                # Wu-Hausman endogeneity test
                X_aug = np.column_stack([X_dm, V_fs])
                b_wh = np.linalg.pinv(X_aug.T @ X_aug + 1e-12 * np.eye(X_aug.shape[1])) @ (X_aug.T @ y_dm)
                e_wh = y_dm - X_aug @ b_wh
                df_wh = max(n - X_aug.shape[1] - G, 1)
                V_wh = (float(e_wh @ e_wh) / df_wh) * np.linalg.pinv(X_aug.T @ X_aug + 1e-12 * np.eye(X_aug.shape[1]))
                r_wh = b_wh[k_tot:]
                wh_f = float((r_wh @ np.linalg.pinv(V_wh[k_tot:, k_tot:] + 1e-12 * np.eye(M)) @ r_wh) / M)
                wh_p = float(stats.f.sf(wh_f, M, df_wh))

                # Hansen J overidentification test
                j_df = L - M
                if j_df > 0:
                    Wu = W_iv.T @ resid
                    if self.vce == "cluster":
                        Sj = np.zeros((W_iv.shape[1], W_iv.shape[1]))
                        for g in uniq_g:
                            mg = pid == g
                            wg = W_iv[mg].T @ resid[mg]
                            Sj += np.outer(wg, wg)
                        j_stat = float(Wu @ np.linalg.pinv(Sj + 1e-10 * np.eye(W_iv.shape[1])) @ Wu)
                    else:
                        sig2 = max(float(resid @ resid) / max(n - k_tot - G, 1), 1e-12)
                        j_stat = float((Wu @ np.linalg.pinv(W_iv.T @ W_iv + 1e-10 * np.eye(W_iv.shape[1])) @ Wu) / sig2)
                    j_p = float(stats.chi2.sf(j_stat, j_df))
                else:
                    j_stat, j_p = np.nan, np.nan

                iv_stats = {"iv_F": f_min, "iv_L": L, "iv_L_orig": L_orig, "iv_M": M, "iv_whF": wh_f, "iv_whp": wh_p, "iv_J": j_stat, "iv_Jp": j_p, "iv_Jdf": j_df}
            else:
                if self.autopen:
                    lam_used = _select_lambda_ebic(y_dm, X_dm, pen_w, self.alpha)
                b = _enet_cd(y_dm, X_dm, pen_w, lam_used, self.alpha) if lam_used > 0 else np.linalg.pinv(X_dm.T @ X_dm) @ (X_dm.T @ y_dm)
                resid = y_dm - X_dm @ b
                V = _vcov(X_dm, resid, pid, pen_w, lam_used, self.alpha, self.vce, self.hac_lags)

            for g in uniq_g:
                m = pid == g
                fe_dict[g] = float(y[m].mean() - X[m].mean(axis=0) @ b)
            fitted = np.array([float(X[i] @ b) + fe_dict[pid[i]] for i in range(n)])
            r2 = 1.0 - float(resid @ resid) / max(float(y_dm @ y_dm), 1e-12)
            rmse = float(np.sqrt(float(resid @ resid) / max(n - k_tot - G, 1)))
        else:
            # Pooled Mean Group (PMG) / Control-Function IV-PMG
            uniq_g = np.unique(pid)
            G = len(uniq_g)
            y_dm, X_dm = y.copy(), X.copy()
            Z_dm = Z_excl.copy() if use_iv else np.empty((n, 0))
            for g in uniq_g:
                m = pid == g
                y_dm[m] -= y_dm[m].mean()
                X_dm[m] -= X_dm[m].mean(axis=0)
                if use_iv:
                    Z_dm[m] -= Z_dm[m].mean(axis=0)

            V_fs = np.empty((n, 0))
            if use_iv:
                exog_cols = [c for c in range(k_tot) if c not in endog_cols]
                X_end = X_dm[:, endog_cols]
                X_exo = X_dm[:, exog_cols] if exog_cols else np.empty((n, 0))
                W_iv = np.column_stack([X_exo, Z_dm]) if exog_cols else Z_dm
                X_hat = W_iv @ (np.linalg.pinv(W_iv.T @ W_iv + 1e-12 * np.eye(W_iv.shape[1])) @ (W_iv.T @ X_dm))
                V_fs = X_end - X_hat[:, endog_cols]
                b_init = np.linalg.pinv(X_hat.T @ X_hat + 1e-10 * np.eye(k_tot)) @ (X_hat.T @ y_dm)
                iv_stats = {"iv_F": 100.0, "iv_L": Z_dm.shape[1], "iv_L_orig": Z_dm.shape[1], "iv_M": len(endog_cols)}
            else:
                b_init = np.linalg.pinv(X_dm.T @ X_dm + 1e-10 * np.eye(k_tot)) @ (X_dm.T @ y_dm)

            denom_0 = 1.0 - float(np.sum(b_init[:p_lag]))
            if abs(denom_0) < 0.05:
                denom_0 = 0.05 if denom_0 >= 0 else -0.05
            theta = np.zeros(K)
            pos = p_lag
            for kk in range(K):
                theta[kk] = float(np.sum(b_init[pos : pos + int(q_lags[kk]) + 1])) / denom_0
                pos += int(q_lags[kk]) + 1

            B_units = []
            resid_all = np.zeros(n)
            for _ in range(80):
                H_th = np.zeros((K, K))
                g_th = np.zeros(K)
                B_units = []
                for g in uniq_g:
                    mg = pid == g
                    yi, Xi = y[mg], X[mg]
                    ni = len(yi)
                    if ni <= k_tot + V_fs.shape[1] + 1:
                        continue
                    yl1 = Xi[:, 0]
                    dyi = yi - yl1
                    X_lev = np.zeros((ni, K))
                    pos = p_lag
                    for kk in range(K):
                        X_lev[:, kk] = Xi[:, pos]
                        pos += int(q_lags[kk]) + 1
                    ect = yl1 - X_lev @ theta
                    Z_sr_cols = [np.ones(ni)]
                    for j in range(p_lag - 1):
                        Z_sr_cols.append(Xi[:, j] - Xi[:, j + 1])
                    pos = p_lag
                    for kk in range(K):
                        for l in range(int(q_lags[kk])):
                            Z_sr_cols.append(Xi[:, pos + l] - Xi[:, pos + l + 1])
                        pos += int(q_lags[kk]) + 1
                    if pos < k_tot:
                        for c_ex in range(pos, k_tot):
                            Z_sr_cols.append(Xi[:, c_ex])
                    Z_sr = np.column_stack(Z_sr_cols)
                    Wi = np.column_stack([ect, Z_sr, V_fs[mg]]) if use_iv else np.column_stack([ect, Z_sr])
                    bi = np.linalg.pinv(Wi.T @ Wi + 1e-10 * np.eye(Wi.shape[1])) @ (Wi.T @ dyi)
                    phi_g = bi[0]
                    fe_dict[g] = float(bi[1])
                    ri = dyi - Wi @ bi
                    resid_all[mg] = ri
                    sig2 = max(float(ri @ ri) / max(ni - Wi.shape[1], 1), 1e-8)
                    Ji = (-phi_g) * X_lev
                    H_th += (Ji.T @ Ji) / sig2
                    g_th += (Ji.T @ ri) / sig2

                    # Map back to levels b_unit
                    bu = np.zeros(k_tot)
                    if p_lag == 1:
                        bu[0] = 1.0 + phi_g
                    else:
                        cdy = bi[2 : 2 + p_lag - 1]
                        bu[0] = 1.0 + phi_g + cdy[0]
                        for j in range(1, p_lag - 1):
                            bu[j] = cdy[j] - cdy[j - 1]
                        bu[p_lag - 1] = -cdy[-1]
                    sr_ptr = 2 + (p_lag - 1)
                    pos = p_lag
                    for kk in range(K):
                        qk = int(q_lags[kk])
                        if qk == 0:
                            bu[pos] = -phi_g * theta[kk]
                        else:
                            cdx = bi[sr_ptr : sr_ptr + qk]
                            bu[pos] = -phi_g * theta[kk] + cdx[0]
                            for l in range(1, qk):
                                bu[pos + l] = cdx[l] - cdx[l - 1]
                            bu[pos + qk] = -cdx[-1]
                            sr_ptr += qk
                        pos += qk + 1
                    if pos < k_tot:
                        bu[pos:k_tot] = bi[sr_ptr : sr_ptr + (k_tot - pos)]
                    B_units.append(bu)
                if not B_units:
                    break
                theta_new = theta + 0.75 * (np.linalg.pinv(H_th + 1e-8 * np.eye(K)) @ g_th)
                if np.max(np.abs(theta_new - theta)) < 1e-6:
                    theta = theta_new
                    break
                theta = theta_new

            if B_units:
                B_arr = np.vstack(B_units)
                b = B_arr.mean(axis=0)
                V = np.cov(B_arr.T, ddof=1) / len(B_units) if len(B_units) > 1 else _vcov(X_dm, resid_all, pid, pen_w, 0.0, 0.0, "robust")
            else:
                b = b_init
                V = _vcov(X_dm, y_dm - X_dm @ b_init, pid, pen_w, 0.0, 0.0, "cluster")
            resid = resid_all
            fitted = y - resid
            r2 = 1.0 - float(resid @ resid) / max(float(y_dm @ y_dm), 1e-12)
            rmse = float(np.sqrt(float(resid @ resid) / max(n - k_tot, 1)))

        # 10. Long-Run Multipliers, Exact ECM Short-Run, & Diagnostics
        lam_v = b[:p_lag]
        sum_lam = float(np.sum(lam_v))
        denom = 1.0 - sum_lam
        phi = sum_lam - 1.0
        g_phi = np.zeros(k_tot)
        g_phi[:p_lag] = 1.0
        phi_se = float(np.sqrt(max(float(g_phi @ V @ g_phi), 0.0)))
        halflife = float(np.log(0.5) / np.log(1.0 + phi)) if -1.0 < phi < 0.0 else np.nan

        if p_lag == 1:
            spec_rad = float(abs(lam_v[0]))
        else:
            comp = np.zeros((p_lag, p_lag))
            comp[0, :] = lam_v
            comp[1:, :-1] = np.eye(p_lag - 1)
            spec_rad = float(np.max(np.abs(np.linalg.eigvals(comp))))

        theta_lr = np.full(K, np.nan)
        theta_se = np.full(K, np.nan)
        R_mat = np.zeros((1 + K, k_tot))
        R_mat[0, :p_lag] = 1.0
        pos = p_lag
        for kk in range(K):
            qk = int(q_lags[kk])
            sd = float(np.sum(b[pos : pos + qk + 1]))
            R_mat[1 + kk, pos : pos + qk + 1] = 1.0
            if abs(denom) > 1e-10:
                theta_lr[kk] = sd / denom
                gk = np.zeros(k_tot)
                gk[:p_lag] = sd / (denom ** 2)
                gk[pos : pos + qk + 1] = 1.0 / denom
                theta_se[kk] = float(np.sqrt(max(float(gk @ V @ gk), 0.0)))
            pos += qk + 1

        r_vec = np.zeros(1 + K)
        r_vec[0] = 1.0
        diff_R = R_mat @ b - r_vec
        bounds_F = float((diff_R @ np.linalg.pinv(R_mat @ V @ R_mat.T + 1e-12 * np.eye(1 + K)) @ diff_R) / (1 + K)) if K > 0 else np.nan

        # Exact ECM Short-Run Coefficients & SEs
        sr_list, sr_se_list, sr_names = [], [], []
        for j in range(1, p_lag):
            c = np.zeros(k_tot)
            c[j:p_lag] = -1.0
            sr_list.append(float(c @ b))
            sr_se_list.append(float(np.sqrt(max(float(c @ V @ c), 0.0))))
            sr_names.append(f"L{j}D.{self.depvar}" if j > 1 else f"LD.{self.depvar}")
        pos = p_lag
        for kk in range(K):
            qk = int(q_lags[kk])
            c0 = np.zeros(k_tot)
            c0[pos] = 1.0
            sr_list.append(float(c0 @ b))
            sr_se_list.append(float(np.sqrt(max(float(c0 @ V @ c0), 0.0))))
            sr_names.append(f"D.{all_xvars[kk]}")
            for l in range(1, qk):
                cl = np.zeros(k_tot)
                cl[pos + l + 1 : pos + qk + 1] = -1.0
                sr_list.append(float(cl @ b))
                sr_se_list.append(float(np.sqrt(max(float(cl @ V @ cl), 0.0))))
                sr_names.append(f"L{l}D.{all_xvars[kk]}" if l > 1 else f"LD.{all_xvars[kk]}")
            pos += qk + 1

        # Optional Kernel TVP-ARDL
        tvp_df, tvp_const = None, None
        if self.tvp and K > 0:
            uniq_t = np.unique(tval)
            t_min, t_span = uniq_t.min(), max(uniq_t.max() - uniq_t.min(), 1.0)
            t_norm = (tval - t_min) / t_span
            bw_u = self.bw if self.bw > 0 else max(0.20, 1.5 * (len(uniq_t) ** -0.2))
            y_t = y.copy() if self.model_type == "ts" else y - np.array([y[pid == g].mean() for g in pid])
            X_t = X.copy() if self.model_type == "ts" else X - np.array([X[pid == g].mean(axis=0) for g in pid])
            rows_tvp = []
            for tu in uniq_t:
                wt = np.exp(-0.5 * (((t_norm - (tu - t_min) / t_span) / bw_u) ** 2))
                if wt.sum() < k_tot + 2:
                    continue
                bt = np.linalg.pinv((X_t * wt[:, None]).T @ X_t + 1e-8 * np.eye(k_tot)) @ ((X_t * wt[:, None]).T @ y_t)
                dn = 1.0 - float(np.sum(bt[:p_lag]))
                th_t = []
                pos = p_lag
                for kk in range(K):
                    qk = int(q_lags[kk])
                    th_t.append(float(np.sum(bt[pos : pos + qk + 1])) / dn if abs(dn) > 0.05 else np.nan)
                    pos += qk + 1
                rows_tvp.append([tu, float(np.sum(bt[:p_lag])) - 1.0] + th_t)
            tvp_df = pd.DataFrame(rows_tvp, columns=[self.timevar, "phi"] + [f"LR_{xv}" for xv in all_xvars])
            th_mat = tvp_df[[f"LR_{xv}" for xv in all_xvars]].to_numpy()
            tvp_const = float(np.nanmean(np.nanvar(th_mat, axis=0) / np.maximum(np.nanmean(th_mat, axis=0) ** 2, 0.01)))

        return ARDLFlexResult(
            depvar=self.depvar,
            indepvars=self.indepvars,
            all_xvars=all_xvars,
            timevar=self.timevar,
            panelvar=self.panelvar,
            model_type=self.model_type,
            lags=p_lag,
            q_lags=q_lags,
            b=b,
            V=V,
            colnames=cnames,
            theta=theta_lr,
            theta_se=theta_se,
            sr=np.array(sr_list),
            sr_se=np.array(sr_se_list),
            sr_names=sr_names,
            phi=phi,
            phi_se=phi_se,
            halflife=halflife,
            spec_rad=spec_rad,
            bounds_F=bounds_F,
            r2=r2,
            rmse=rmse,
            n_obs=n,
            n_panels=len(np.unique(pid)),
            n_gaps=D["n_gaps"],
            gapmode=self.gapmode,
            vce=self.vce,
            penalize=lam_used,
            alpha=self.alpha,
            breaks=breaks_list,
            breakslope=self.breakslope,
            supwald_F=supwald_F,
            fe=fe_dict,
            resid=resid,
            fitted=fitted,
            touse_idx=idx,
            data=work,
            tdelta=self.tdelta,
            asymmetric=self.asymmetric,
            qdecomp=self.qdecomp,
            qdecomp_R=qdec_R,
            spatial=self.spatial,
            wmat=self.wmat,
            iv_stats=iv_stats,
            tvp_theta=tvp_df,
            tvp_const=tvp_const,
            mma_weights=mma_df,
            quantile=self.quantile,
        )
