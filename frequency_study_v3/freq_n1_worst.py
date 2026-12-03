"""
freq_n1_worst.py
ECEN 5407 Project 2 - N-1 frequency stability study, worst cases only

Purpose
-------
For every credible single contingency in the islanded, mostly inverter-based
system, selects the two most critical hours of the year and simulates the
first 10 s after the event:

  Largest loss    the hour in which the contingency removes the most power
  Low headroom    the hour in which the lost power most exceeds the
                  grid-forming storage headroom

Contingencies (built automatically from the inputs):
  * loss of one block of each plant, battery or hydro plant
  * loss of each 138 kV corridor (both circuits, NERC P7)
  * simultaneous trip of all rooftop PV (no ride-through)

A case passes if the frequency nadir stays at or above 59.5 Hz. For failing
cases, the tool reports what would make it pass (minimum grid-forming headroom,
more grid-forming MW, or a second grid-forming unit).

Model
-----
Single-bus aggregate swing equation:

    M * d(df)/dt = P_gfm + P_gov + P_der - P_lost - D * P_load * (df / f0)

    M      = 2 * (H_load * P_load + sum(H_i * S_i, online synchronous units)
                  + H_virtual * S_gfm) / f0
    P_gfm  grid-forming storage: virtual inertia + 1% droop, limited by headroom
    P_gov  governors of online hydro / engines: 5% droop, slow
    P_der  home batteries: IEEE 1547-2018 default frequency-droop, slow

Inputs (one scenario folder, T&D model format)
----------------------------------------------
    timeseries.csv   time, load, one column per source (MW; storage + discharge / - charge)
    sources.csv      name, type, mw, grid_forming, substation; optional units
    corridors.csv    from, to         (optional; enables corridor loss)
    substations.csv  name, kind       (optional; enables corridor loss)

Run
---
    python freq_n1_worst.py                         # default scenario
    python freq_n1_worst.py scenarios/<name>
Results are written to results/<name>/.

Limitations
-----------
Single bus (no network, voltage or angle dynamics), no secondary (AGC) control,
typical literature parameters, hourly-average operating points taken from the
supplied dispatch.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Parameters
# ----------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
DEFAULT_SCENARIO = HERE / "scenarios" / "td_model_2026-12-01"

F0 = 60.0             # nominal frequency (Hz)
UFLS_HZ = 59.5        # design limit for the nadir (Hz)
COLLAPSE_HZ = 55.0    # below this the case is counted as a collapse
T_END = 10.0          # simulated time after the contingency (s)
DT = 0.001            # integration step (s)
PLOT_SECONDS = 3.0

H_LOAD = 0.3          # effective inertia of motor load (s, on load MW)
D_LOAD = 1.5          # load damping (%/%)

GFM_DROOP = 0.01      # grid-forming storage droop
GFM_TAU = 0.02        # s
GFM_H = 3.0           # virtual inertia constant (s, on GFM rating)

SYNC_H = {"hydro": 3.0, "pumped_storage": 3.0, "dispatchable": 1.0}   # s, on unit rating
GOV_DROOP = 0.05
GOV_TAU = 4.0         # s

DER_DROOP = 0.05      # IEEE 1547-2018 default frequency-droop
DER_TAU = 2.2         # s (~5 s to 90%)
DER_DEADBAND = 0.036  # Hz

TYPE_MAP = {
    "solar": "vre", "pv": "vre", "upv": "vre", "wind": "vre",
    "residential_solar": "rooftop", "rooftop": "rooftop", "rooftop_solar": "rooftop",
    "battery": "battery", "bess": "battery", "storage": "battery",
    "pumped storage": "pumped_storage", "pumped_storage": "pumped_storage",
    "pumped_hydro": "pumped_storage", "psh": "pumped_storage", "hydro": "hydro",
    "engine": "dispatchable", "engines": "dispatchable", "rng": "dispatchable",
    "dispatchable": "dispatchable", "geothermal": "dispatchable", "biomass": "dispatchable",
    "home_battery": "home_battery", "home battery": "home_battery",
    "demand_response": "dr", "demand response": "dr",
}


# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------
def yes(v):
    return str(v).strip().lower() in ("yes", "y", "true", "1")


def load_scenario(folder):
    """Hourly time series, source table and (optional) network tables."""
    ts = pd.read_csv(folder / "timeseries.csv")
    ts[ts.columns[0]] = pd.to_datetime(ts[ts.columns[0]])
    ts = ts.set_index(ts.columns[0]).sort_index()
    if ts.index.to_series().diff().median() < pd.Timedelta(minutes=59):
        ts = ts.resample("h").mean().dropna(how="all")

    src = pd.read_csv(folder / "sources.csv")
    src.columns = [c.strip().lower() for c in src.columns]
    src["kind"] = src["type"].str.strip().str.lower().map(TYPE_MAP)
    if src.kind.isna().any():
        raise ValueError(f"Unknown source types: {list(src.type[src.kind.isna()])}")
    for col, default in (("units", 1), ("grid_forming", ""), ("substation", "")):
        if col not in src:
            src[col] = default
    src["units"] = pd.to_numeric(src["units"], errors="coerce").fillna(1).astype(int).clip(lower=1)
    src["gfm"] = src.grid_forming.apply(yes) & (src.kind == "battery")
    missing = [n for n in src.name if n not in ts.columns]
    if missing:
        raise ValueError(f"Sources with no timeseries column: {missing}")

    cor = pd.read_csv(folder / "corridors.csv") if (folder / "corridors.csv").exists() else None
    subs = pd.read_csv(folder / "substations.csv") if (folder / "substations.csv").exists() else None
    return ts, src, cor, subs


def online_units(p, unit, n_units):
    """Number of synchronous units spinning for output p (generating or pumping)."""
    return np.clip(np.where(np.abs(p) > 0.05, np.ceil(np.abs(p) / unit - 1e-9), 0), 0, n_units)


# ----------------------------------------------------------------------------
# Pre-contingency system, every hour
# ----------------------------------------------------------------------------
def system_state(ts, src):
    n = len(ts)
    st = dict(load=ts["load"].values.astype(float), gfm_rating=float(src[src.gfm].mw.sum()),
              gfm_head=np.zeros(n), sync_energy=np.zeros(n), sync_rating=np.zeros(n),
              gov_head=np.zeros(n), der_rating=float(src[src.kind == "home_battery"].mw.sum()),
              der_head=np.zeros(n))
    for _, r in src.iterrows():
        p = ts[r["name"]].values
        if r.gfm:
            st["gfm_head"] += np.clip(r.mw - p, 0, 2 * r.mw)
        if r.kind in SYNC_H:
            unit = r.mw / r.units
            on = online_units(p, unit, r.units)
            st["sync_energy"] += SYNC_H[r.kind] * unit * on
            st["sync_rating"] += unit * on
            st["gov_head"] += np.clip(unit * on - np.clip(p, 0, None), 0, None)
        if r.kind == "home_battery":
            st["der_head"] += np.clip(r.mw - p, 0, None)
    return st


# ----------------------------------------------------------------------------
# Contingency list
# ----------------------------------------------------------------------------
def build_contingencies(ts, src, cor, subs):
    """Each contingency: hourly arrays of the power lost and the capability removed with it."""
    n = len(ts)
    zero = np.zeros(n)
    out = []

    def removed(rows, share=1.0):
        """Capability that leaves the system together with the given sources."""
        r_gfm, h_gfm, e, s, g = 0.0, zero.copy(), zero.copy(), zero.copy(), zero.copy()
        for _, r in rows.iterrows():
            p = ts[r["name"]].values
            if r.gfm:
                r_gfm += r.mw * share
                h_gfm += np.clip(r.mw - p, 0, 2 * r.mw) * share
            if r.kind in SYNC_H:
                unit = r.mw / r.units
                on = online_units(p, unit, r.units)
                k = np.minimum(on, 1) if share < 1 else on      # one unit, or all units
                e += SYNC_H[r.kind] * unit * k
                s += unit * k
                p_unit = np.where(on > 0, p / np.maximum(on, 1), 0)
                g += np.clip(unit * k - np.clip(p_unit * k, 0, None), 0, None)
        return dict(gfm_rating=r_gfm, gfm_head=h_gfm, sync_energy=e, sync_rating=s, gov_head=g)

    # 1. One block of each transmission-connected source
    for i, r in src.iterrows():
        if r.kind in ("rooftop", "home_battery", "dr"):
            continue
        p = ts[r["name"]].values
        unit = r.mw / r.units
        if r.kind in SYNC_H:
            on = online_units(p, unit, r.units)
            trip = np.where(on > 0, p / np.maximum(on, 1), 0)
        else:
            trip = p / r.units
        label = r["name"] + (f" (1 of {r.units} blocks, {unit:.0f} MW)" if r.units > 1 else f" ({r.mw:.0f} MW)")
        out.append(dict(name=label, group="unit", trip=np.clip(trip, 0, None),
                        **removed(src.loc[[i]], share=1.0 / r.units)))

    # 2. Each corridor (both circuits): everything cut off from the load center
    if cor is not None and subs is not None:
        lc = set(subs.name[subs.kind.str.lower() == "load_center"])
        for j, c in cor.iterrows():
            adj = {s: set() for s in subs.name}
            for k, d in cor.iterrows():
                if k != j:
                    adj[d["from"]].add(d["to"]); adj[d["to"]].add(d["from"])
            seen, stack = set(lc), list(lc)
            while stack:
                for nb in adj[stack.pop()]:
                    if nb not in seen:
                        seen.add(nb); stack.append(nb)
            cut = src[src.substation.isin(set(subs.name) - seen)]
            trip = sum((ts[x].clip(lower=0).values for x in cut.name), zero.copy())
            out.append(dict(name=f"Corridor {c['from']}-{c['to']} (both circuits)", group="corridor",
                            trip=trip, **removed(cut)))

    # 3. All rooftop PV at once
    roof = src[src.kind == "rooftop"]
    if len(roof):
        out.append(dict(name="All rooftop PV (no ride-through)", group="rooftop",
                        trip=ts[roof.name].clip(lower=0).sum(axis=1).values, **removed(roof.iloc[0:0])))
    return out


# ----------------------------------------------------------------------------
# Simulation of one case
# ----------------------------------------------------------------------------
def simulate(st, c, h, gfm_head_override=None):
    """Frequency trace (Hz) after contingency c in hour h."""
    L = st["load"][h]
    trip = c["trip"][h]
    R = max(st["gfm_rating"] - c["gfm_rating"], 0.0)
    Hg = max(st["gfm_head"][h] - c["gfm_head"][h], 0.0)
    if gfm_head_override is not None:
        Hg = gfm_head_override
    E = max(st["sync_energy"][h] - c["sync_energy"][h], 0.0)
    S = max(st["sync_rating"][h] - c["sync_rating"][h], 0.0)
    Hgov = max(st["gov_head"][h] - c["gov_head"][h], 0.0)
    Hder = st["der_head"][h]

    m_real = 2.0 * (H_LOAD * L + E) / F0
    m_virt = 2.0 * GFM_H * R / F0
    k_gfm, k_gov, k_der = R / (GFM_DROOP * F0), S / (GOV_DROOP * F0), st["der_rating"] / (DER_DROOP * F0)

    n = int(T_END / DT)
    f = np.full(n + 1, F0)
    df = p_d = p_g = p_h = 0.0
    for k in range(1, n + 1):
        damp = D_LOAD * L * df / F0
        p_d += (min(max(-df * k_gfm, 0.0), Hg) - p_d) * DT / GFM_TAU
        p_g += (min(max(-df * k_gov, 0.0), Hgov) - p_g) * DT / GOV_TAU
        p_h += (min(max(-min(0.0, df + DER_DEADBAND) * k_der, 0.0), Hder) - p_h) * DT / DER_TAU
        base = p_d + p_g + p_h - trip - damp
        dfdt = base / (m_real + m_virt)
        if p_d - m_virt * dfdt > Hg:                    # grid-forming storage out of headroom
            dfdt = (base + Hg - p_d) / max(m_real, 1e-6)
        df += dfdt * DT
        f[k] = F0 + df
        if f[k] < COLLAPSE_HZ:
            f[k:] = np.nan
            break
    return f


def nadir(f):
    return float(np.nanmin(f)) if np.isnan(f).sum() == 0 else COLLAPSE_HZ - 0.01


def fix_needed(st, c, h):
    """What would make a failing case pass, in words."""
    if st["gfm_rating"] - c["gfm_rating"] <= 0:
        return "no grid-forming storage left: add a second grid-forming unit"
    m = min_headroom(st, c, h)
    if np.isnan(m):
        return "headroom alone is not enough: more grid-forming MW or a smaller block"
    return f"keep >= {np.ceil(m * 10) / 10:.1f} MW grid-forming headroom"


def min_headroom(st, c, h):
    """Smallest grid-forming headroom (MW) that keeps the nadir at or above UFLS_HZ."""
    if st["gfm_rating"] - c["gfm_rating"] <= 0:
        return np.nan                                   # no grid-forming storage left
    hi = 2 * st["gfm_rating"]
    if nadir(simulate(st, c, h, hi)) < UFLS_HZ:
        return np.nan                                   # more headroom alone does not fix it
    lo = 0.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if nadir(simulate(st, c, h, mid)) >= UFLS_HZ else (mid, hi)
    return hi


# ----------------------------------------------------------------------------
# Study
# ----------------------------------------------------------------------------
def main(folder):
    folder = Path(folder).resolve()
    out = HERE / "results" / folder.name
    out.mkdir(parents=True, exist_ok=True)
    ts, src, cor, subs = load_scenario(folder)
    st = system_state(ts, src)
    cons = build_contingencies(ts, src, cor, subs)
    print(f"Scenario {folder.name}: {len(ts)} hours, {len(cons)} contingencies, "
          f"grid-forming storage {st['gfm_rating']:.0f} MW")

    rows, traces = [], []
    for c in cons:
        if c["trip"].max() <= 0.05:
            continue
        head_after = np.clip(st["gfm_head"] - c["gfm_head"], 0, None)
        shortfall = np.where(c["trip"] > 0.05, c["trip"] - head_after, -np.inf)
        picks = {"Largest loss": int(np.argmax(c["trip"])), "Low headroom": int(np.argmax(shortfall))}
        for case, h in picks.items():
            if case == "Low headroom" and h == picks["Largest loss"]:
                continue
            f = simulate(st, c, h)
            nd = nadir(f)
            passed = nd >= UFLS_HZ
            rows.append(dict(contingency=c["name"], case=case, hour=str(ts.index[h]),
                             load_mw=round(st["load"][h], 1), loss_mw=round(c["trip"][h], 1),
                             gfm_headroom_mw=round(head_after[h], 1),
                             nadir_hz="collapse" if nd < COLLAPSE_HZ else round(nd, 2),
                             result="PASS" if passed else "FAIL",
                             fix="" if passed else fix_needed(st, c, h)))
            traces.append((c["name"], case, ts.index[h], c["trip"][h], f, nd))
            print(f"  {c['name'][:48]:48s} {case:12s} {ts.index[h]:%b %d %H:%M}  "
                  f"loss {c['trip'][h]:6.1f} MW  headroom {head_after[h]:6.1f} MW  "
                  f"nadir {'collapse' if nd < COLLAPSE_HZ else f'{nd:.2f} Hz'}")

    table = pd.DataFrame(rows)
    table.to_csv(out / "worst_cases.csv", index=False)
    plot_nadirs(traces, out, folder.name)
    plot_traces(traces, out, folder.name)
    print("\n" + table.to_string(index=False))
    print(f"\nResults: {out}")


def plot_nadirs(traces, out, name):
    worst = {}
    for cname, case, t, loss, f, nd in traces:
        if cname not in worst or nd < worst[cname][0]:
            worst[cname] = (nd, case)
    items = sorted(worst.items(), key=lambda x: -x[1][0])
    fig, ax = plt.subplots(figsize=(8, 0.4 * len(items) + 1.3))
    for y, (cname, (nd, case)) in enumerate(items):
        v = max(nd, 57.0)
        ax.barh(y, 60 - v, left=v, color="#c0392b" if nd < UFLS_HZ else "#2e86c1")
        ax.text(v - 0.03, y, "collapse" if nd < COLLAPSE_HZ else f"{nd:.2f}", va="center", ha="right", fontsize=8)
    ax.set_yticks(range(len(items)), [k for k, _ in items], fontsize=8)
    ax.axvline(UFLS_HZ, color="red", ls=":", lw=1.5)
    ax.set_xlim(56.6, 60.05)
    ax.set_xlabel("Worst frequency nadir (Hz)  |  red = below the 59.5 Hz limit")
    ax.set_title(f"N-1 worst cases: {name}", loc="left", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out / "worst_nadir_by_contingency.png", dpi=200); plt.close(fig)


def plot_traces(traces, out, name, n_show=5):
    t = np.arange(int(T_END / DT) + 1) * DT
    big = sorted([x for x in traces if x[1] == "Largest loss"], key=lambda x: -x[3])[:n_show]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    worst = big
    for cname, case, when, loss, f, nd in worst:
        ax.plot(t, f, lw=2, label=f"{cname[:40]}, {when:%b %d %H:%M}, {loss:.0f} MW")
    ax.axhline(UFLS_HZ, color="red", ls=":", lw=1.5, label=f"UFLS limit ({UFLS_HZ} Hz)")
    ax.set_xlim(0, PLOT_SECONDS); ax.set_ylim(57, 60.3)
    ax.set_xlabel("Time after contingency (s)"); ax.set_ylabel("Frequency (Hz)")
    ax.set_title(f"Largest-loss cases, five biggest contingencies: {name}", loc="left", fontsize=10)
    ax.grid(alpha=0.3); ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout(); fig.savefig(out / "largest_loss_traces.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_SCENARIO)
