"""Peak timing of sensor alerts relative to the wood-transport accident peak (Table 5, Figure 7).

Run from the repository root:  python src/peak_timing.py
Writes figures/table5_peak_timing.csv and figures/Fig7_peak_timing.png.

Method
------
* Quasi-Poisson cosinor on the raw hourly counts, log(drivers on duty) as offset
  (no offset for the wood-transport accidents, for which no provider-wide roster exists).
  log E[y_t] = b0 + b1 cos(wt) + b2 sin(wt) + log(drivers_t), w = 2*pi/24.
  This weights each series by its number of events; the Pearson dispersion factor phi
  measures over-dispersion and n/phi gives the number of effectively independent events.
* Peak (acrophase) = atan2(b2, b1)/w. Its uncertainty, and that of the lag between each
  sensor peak and the accident peak, comes from 20,000 independent draws of the fitted
  coefficients (multivariate normal with the quasi-Poisson covariance).
* P(later) = share of draws in which the sensor peaks after the accidents.
* Fastest rise = one-hour interval with the largest increase of the 3-point moving average
  of alerts per driver.
"""
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from papersensors import movmean

ROOT = Path(__file__).resolve().parents[1]
W, T = 2 * np.pi / 24, np.arange(24)
NSIM = 20_000


def qp_cosinor(y, exposure=None, seed=0):
    X = sm.add_constant(np.column_stack([np.cos(W * T), np.sin(W * T)]))
    off = None if exposure is None else np.log(np.asarray(exposure, float))
    r = sm.GLM(np.asarray(y, float), X, family=sm.families.Poisson(), offset=off).fit(scale="X2")
    b1, b2 = r.params[1:]
    sim = np.random.default_rng(seed).multivariate_normal(r.params, r.cov_params(), NSIM)
    return dict(n=int(np.sum(y)), phi=float(r.scale), amp=float(np.hypot(b1, b2)),
                peak=float(np.arctan2(b2, b1) / W % 24),
                peak_sim=np.arctan2(sim[:, 2], sim[:, 1]) / W % 24)


def wrap(d):
    return (d + 12) % 24 - 12


def hhmm(h):
    h %= 24
    m = int(round(h * 60)) % 1440
    return f"{m // 60:02d}:{m % 60:02d}"


def main():
    df = pd.read_csv(ROOT / "data" / "hourly_data.csv")
    series = {  # label: (counts, exposure, colour)
        "Wood-transport accidents": (df.wood_accidents, None, "#b03a2e"),
        "A – eye closure": (df.alerts_A_eye_closure_2018 + df.alerts_A_eye_closure_2019, df.drivers_A, "#1b9e77"),
        "B – yawn": (df.alerts_B_yawn, df.drivers_B, "#d95f02"),
        "C – attention": (df.alerts_C_attention, df.drivers_C, "#7570b3"),
        "C – yawn": (df.alerts_C_yawn, df.drivers_C, "#2e6fb0"),
    }
    fit = {k: qp_cosinor(y, e, seed=i + 1) for i, (k, (y, e, _)) in enumerate(series.items())}
    acc = fit["Wood-transport accidents"]
    rows, lags, rise = [], {}, {}
    for k, (y, e, _) in series.items():
        f = fit[k]
        d = wrap(f["peak_sim"] - f["peak"])
        row = {"Series": k, "Events": f["n"], "Overdispersion": max(f["phi"], 1.0),
               "Effective events": round(f["n"] / max(f["phi"], 1.0)),
               "Peak": hhmm(f["peak"]),
               "Peak 95% CI": f"{hhmm(f['peak'] + np.percentile(d, 2.5))}–{hhmm(f['peak'] + np.percentile(d, 97.5))}",
               "Peak/trough ratio": np.exp(2 * f["amp"])}
        if e is not None:
            lag = wrap(f["peak_sim"] - acc["peak_sim"]); lags[k] = lag
            r = movmean(y, 3) / np.asarray(e, float); h = int(np.argmax(np.roll(r, -1) - r)); rise[k] = h + 0.5
            row.update({"Lag vs accident peak (h)": np.median(lag),
                        "Lag 95% CI": f"{np.percentile(lag, 2.5):+.1f} to {np.percentile(lag, 97.5):+.1f}",
                        "P(later)": (lag > 0).mean(), "Fastest rise": f"{h:02d}:00–{(h + 1) % 24:02d}:00"})
        rows.append(row)
    tab = pd.DataFrame(rows)
    later = np.vstack([lags[k] for k in ["A – eye closure", "B – yawn", "C – attention"]]).mean(0)
    print(tab.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    print(f"\nMean lag of the three later-peaking sensors: {np.median(later):.1f} h, P(>0) = {(later > 0).mean():.2f}")
    (ROOT / "figures").mkdir(exist_ok=True)
    tab.to_csv(ROOT / "figures" / "table5_peak_timing.csv", index=False)

    # ---- Figure 7 ----
    fig = plt.figure(figsize=(12.5, 8.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], height_ratios=[1, 0.75])
    ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    X = lambda x: (x - 18) % 24 + 18
    dacc = wrap(acc["peak_sim"] - acc["peak"])
    lo, hi = X(acc["peak"] + np.percentile(dacc, 2.5)), X(acc["peak"] + np.percentile(dacc, 97.5))
    tt = np.linspace(18, 42, 1000)
    ax[0].axvspan(lo, hi, color="#b03a2e", alpha=.07, lw=0)
    for k, (_, _, col) in series.items():
        f, acc_ = fit[k], k.startswith("Wood")
        ax[0].plot(tt, np.exp(f["amp"] * (np.cos(W * (tt - f["peak"])) - 1)), color=col, lw=3.2 if acc_ else 1.8, label=k, zorder=3 if acc_ else 2)
        ax[0].plot([X(f["peak"])] * 2, [0, 1], color=col, ls=":", lw=1.2)
    ax[0].text(X(acc["peak"]), 1.04, f"accidents\n{hhmm(acc['peak'])}", ha="right", va="bottom", fontsize=8, color="#b03a2e")
    ax[0].set(xlim=(18, 42), ylim=(0, 1.12), xticks=range(18, 43, 3), ylabel="Fitted rate (peak = 1)", xlabel="Hour of day")
    ax[0].set_xticklabels([f"{x % 24:02d}:00" for x in range(18, 43, 3)])
    ax[0].legend(frameon=False, fontsize=8.5, loc="lower right"); ax[0].grid(alpha=.25)
    ax[0].set_title("A. Fitted daily curves and peak times", loc="left", fontsize=11)

    order = ["A – eye closure", "C – attention", "B – yawn", "C – yawn"]
    for i, k in enumerate(order):
        col = series[k][2]
        vp = ax[1].violinplot(lags[k], positions=[i], orientation="horizontal", widths=.8, showextrema=False)
        for b in vp["bodies"]: b.set_facecolor(col); b.set_alpha(.45)
        ax[1].plot(np.median(lags[k]), i, "o", color=col, ms=7)
        ax[1].text(9.8, i, f"P(later) = {(lags[k] > 0).mean():.2f}", va="center", ha="right", fontsize=9, bbox=dict(fc="white", ec="none", pad=1))
    ax[1].axvline(0, color="#b03a2e", lw=1.5, ls="--"); ax[1].set_xlim(-6, 10)
    ax[1].set_yticks(range(len(order))); ax[1].set_yticklabels(order); ax[1].grid(alpha=.25, axis="x")
    ax[1].set_xlabel("Sensor peak − accident peak (h)\n← sensor earlier      sensor later →")
    ax[1].set_title("B. Lag of sensor peak behind accident peak", loc="left", fontsize=11)

    a2 = ax[2]
    a2.axvspan(lo, hi, color="#b03a2e", alpha=.07, lw=0); a2.axvline(X(acc["peak"]), color="#b03a2e", lw=2, ls="--")
    a2.text(X(acc["peak"]) + .1, len(order) - .45, f"accident peak {hhmm(acc['peak'])}", color="#b03a2e", fontsize=9)
    for i, k in enumerate(order):
        col, pk = series[k][2], fit[k]["peak"]
        a2.annotate("", xy=(X(pk), i), xytext=(X(rise[k]), i), arrowprops=dict(arrowstyle="->", color=col, lw=2))
        a2.plot(X(rise[k]), i, "^", color=col, ms=10); a2.plot(X(pk), i, "o", color=col, ms=10)
    a2.plot([], [], "^", color="grey", label="fastest rise of alerts"); a2.plot([], [], "o", color="grey", label="peak of alerts")
    a2.legend(frameon=False, fontsize=9, loc="lower right")
    a2.set(yticks=range(len(order)), ylim=(-.6, len(order) - .2), xlim=(20, 32), xticks=range(20, 33), xlabel="Hour of day")
    a2.set_yticklabels(order); a2.set_xticklabels([f"{x % 24:02d}:00" for x in range(20, 33)]); a2.grid(alpha=.25, axis="x")
    a2.set_title("C. Fastest rise and peak of sensor alerts relative to the accident peak", loc="left", fontsize=11)
    plt.tight_layout(); plt.savefig(ROOT / "figures" / "Fig7_peak_timing.png", dpi=300)


if __name__ == "__main__":
    main()
