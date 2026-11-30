"""Analysis helpers for the PaperSensors study.

Python port of the MATLAB prototypes in ``matlab/``:

* ``movmean``  -> MATLAB ``movmean(x, 3)`` (centred window, shrinking at the edges)
* ``zscore``   -> MATLAB ``zscore(x)`` (sample standard deviation, N - 1)
* ``cosinor``  -> ``cosinor.m`` + ``CIcalc.m`` (Nelson et al., 1979; Bingham et al., 1982)
* ``fitlm``    -> MATLAB ``fitlm(x, y)`` (simple linear regression y ~ 1 + x)
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import statsmodels.api as sm
from scipy import stats

HOURS = np.arange(24)
OMEGA = 2 * np.pi / 24


def movmean(x, k: int = 3) -> np.ndarray:
    """Centred moving average with a window of ``k`` points, shrinking at the edges."""
    x = np.asarray(x, dtype=float)
    h = k // 2
    return np.array([x[max(0, i - h): i + h + 1].mean() for i in range(len(x))])


def zscore(x) -> np.ndarray:
    """Standardize with the sample standard deviation (as MATLAB's ``zscore``)."""
    x = np.asarray(x, dtype=float)
    return (x - x.mean()) / x.std(ddof=1)


def preprocess(counts, exposure=None, k: int = 3) -> np.ndarray:
    """Pipeline used in the paper: ``zscore(movmean(counts, k) ./ exposure)``."""
    s = movmean(counts, k)
    if exposure is not None:
        s = s / np.asarray(exposure, dtype=float)
    return zscore(s)


@dataclass
class CosinorResult:
    mesor: float
    amplitude: float
    acrophase: float          # radians, model y = M + A cos(w t + phi)
    amplitude_ci: tuple
    acrophase_ci: tuple
    peak_hour: float
    peak_ci: tuple            # clock hours (may wrap around midnight)
    r2: float                 # R^2 of fitlm(model curve, data), as in the MATLAB scripts
    p_fit: float              # p-value of that fitlm F-test
    p_zero_amplitude: float   # zero-amplitude F-test, F(2, n-3) survival function

    def curve(self, t) -> np.ndarray:
        return self.mesor + self.amplitude * np.cos(OMEGA * np.asarray(t, float) + self.acrophase)

    def as_dict(self) -> dict:
        return {
            "Amplitude": self.amplitude,
            "Amp CI low": self.amplitude_ci[0], "Amp CI high": self.amplitude_ci[1],
            "Acrophase (rad)": self.acrophase,
            "Acro CI low": self.acrophase_ci[0], "Acro CI high": self.acrophase_ci[1],
            "Peak": hhmm(self.peak_hour),
            "Peak CI": f"{hhmm(self.peak_ci[0])}–{hhmm(self.peak_ci[1])}",
            "R2": self.r2, "p": self.p_fit,
        }


def cosinor(y, t=HOURS, w: float = OMEGA, alpha: float = 0.05) -> CosinorResult:
    """Single-component cosinor with Bingham confidence limits.

    Note: ``cosinor.m`` prints ``fpdf(F, 2, n-3)`` as the zero-amplitude p-value, which is a
    probability *density*, not a p-value. Here ``p_zero_amplitude`` uses the F survival function.
    """
    y = np.asarray(y, dtype=float).ravel()
    t = np.asarray(t, dtype=float).ravel()
    n = len(y)
    x, z = np.cos(w * t), np.sin(w * t)
    X = np.column_stack([np.ones(n), x, z])
    (M, beta, gamma), *_ = np.linalg.lstsq(X, y, rcond=None)
    A = float(np.hypot(beta, gamma))
    phi = float(np.arctan2(-gamma, beta))
    yhat = X @ np.array([M, beta, gamma])
    rss = float(((y - yhat) ** 2).sum())
    tss = float(((y - y.mean()) ** 2).sum())
    s2 = rss / (n - 3)
    F = ((tss - rss) / 2) / s2
    p0 = float(stats.f.sf(F, 2, n - 3))

    # Joint confidence ellipse of (beta, gamma) -> limits for amplitude and acrophase
    Q = np.array([[((x - x.mean()) ** 2).sum(), ((x - x.mean()) * (z - z.mean())).sum()],
                  [((x - x.mean()) * (z - z.mean())).sum(), ((z - z.mean()) ** 2).sum()]])
    Fc = stats.f.ppf(1 - alpha, 2, n - 3)
    Lc = np.linalg.cholesky(np.linalg.inv(Q) * 2 * s2 * Fc)
    th = np.linspace(0, 2 * np.pi, 20001)
    pts = (Lc @ np.vstack([np.cos(th), np.sin(th)])).T + [beta, gamma]
    d = np.hypot(pts[:, 0], pts[:, 1])
    covers_pole = np.linalg.norm(np.linalg.solve(Lc, [-beta, -gamma])) <= 1
    amp_ci = (0.0 if covers_pole else float(d.min()), float(d.max()))
    dphi = np.angle(np.exp(1j * (np.arctan2(-pts[:, 1], pts[:, 0]) - phi)))
    phi_ci = (phi + float(dphi.min()), phi + float(dphi.max()))
    peak = (-phi / w) % 24
    peak_ci = ((-phi_ci[1] / w) % 24, (-phi_ci[0] / w) % 24)

    fit = fitlm(M + A * np.cos(w * t + phi), y)
    return CosinorResult(M, A, phi, amp_ci, phi_ci, peak, peak_ci, fit["R2"], fit["p"], p0)


def fitlm(x, y) -> dict:
    """Simple linear regression y ~ 1 + x (MATLAB ``fitlm``)."""
    r = sm.OLS(np.asarray(y, float).ravel(), sm.add_constant(np.asarray(x, float).ravel())).fit()
    lo, hi = r.conf_int()[1]
    return {"slope": r.params[1], "slope CI low": lo, "slope CI high": hi,
            "R2": r.rsquared, "p": r.f_pvalue, "n": int(r.nobs)}


def hhmm(h: float) -> str:
    h = h % 24
    m = int(round((h % 1) * 60))
    return f"{(int(h) + m // 60) % 24:02d}:{m % 60:02d}"
