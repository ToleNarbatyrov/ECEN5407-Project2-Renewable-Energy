"""
freq_n1.py - N-1 frequency stability screening
ECEN 5407 Project 2: 100% renewable islanded utility near San Diego

Question
--------
If any single plant, battery, hydro unit or 138 kV corridor suddenly trips,
does system frequency stay above 59.5 Hz?

How it works
------------
1. Read the hourly dispatch for 2012 (data/timeseries.csv) and the source list.
2. Build the contingency list: every plant/battery/hydro unit, every corridor
   (both circuits lost together), and all rooftop PV tripping at once.
3. For each contingency pick the two worst hours of the year:
     - "Largest loss": the hour it removes the most power
     - "Low headroom": the hour the lost power most exceeds the spare power
       of the grid-forming batteries
4. Simulate the first 10 s after the trip with a single-bus swing equation
   and record the lowest frequency (nadir). Pass if nadir >= 59.5 Hz.

Swing equation
--------------
    M * d(df)/dt = P_gfm + P_gov + P_der - P_lost - D * P_load * df / f0

    M      stored rotating energy: motor load + online hydro/engines
           + virtual inertia of grid-forming batteries
    P_gfm  grid-forming batteries: fast droop, limited by their headroom
    P_gov  hydro and engine governors: slow droop
    P_der  home batteries under IEEE 1547-2018 droop (if listed)
    D      load damping

Run
---
    pip install -r requirements.txt
    python freq_n1.py                                # main study
    python freq_n1.py --gfm "Fallbrook battery"      # only Fallbrook grid-forming

Results are written to results/<run name>/.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------
HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RESULTS = HERE / "results"

F0 = 60.0             # nominal frequency (Hz)
LIMIT_HZ = 59.5       # pass/fail limit for the nadir (under-frequency load shedding)
COLLAPSE_HZ = 55.0    # below this the case is reported as a collapse
T_END = 10.0          # seconds simulated after the trip
DT = 0.001            # time step (s)

H_LOAD = 0.3          # motor-load inertia constant (s, on load MW)
D_LOAD = 1.5          # load damping (% load per % frequency)

GFM_DROOP = 0.01      # grid-forming battery droop (1%)
GFM_LAG = 0.02        # grid-forming response lag (s)
GFM_H = 3.0           # grid-forming virtual inertia (s, on battery MW)

SYNC_H = {"pumped_storage": 3.0, "hydro": 3.0, "engine": 1.0}   # inertia (s) when running
GOV_DROOP = 0.05      # hydro/engine governor droop (5%)
GOV_LAG = 4.0         # governor lag (s)

DER_DROOP = 0.05      # home batteries, IEEE 1547-2018 default droop
DER_LAG = 2.2         # ~5 s to 90% response
DER_DEADBAND = 0.036  # Hz

UNIT_TYPES = ("wind", "solar", "battery", "pumped_storage", "hydro", "engine")


# ----------------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------------
def load_data(gfm_override=None):
    ts = pd.read_csv(DATA / "timeseries.csv", parse_dates=["time"], index_col="time")
    src = pd.read_csv(DATA / "sources.csv")
    src["substation"] = src["substation"].fillna("")
    src["gfm"] = src["grid_forming"].astype(str).str.lower().eq("yes") & src.type.eq("battery")
    if gfm_override:
        unknown = set(gfm_override) - set(src.name)
        if unknown:
            raise SystemExit(f"Unknown source name(s) in --gfm: {sorted(unknown)}")
        src["gfm"] = src.name.isin(gfm_override) & src.type.eq("battery")
    missing = [n for n in src.name if n not in ts.columns]
    if missing:
        raise SystemExit(f"Sources missing from timeseries.csv: {missing}")
    cor = pd.read_csv(DATA / "corridors.csv")
    subs = pd.read_csv(DATA / "substations.csv")
    return ts, src, cor, subs


def units_online(p, unit_mw, n_units):
    """Synchronous units spinning for output p (generating or pumping)."""
    return np.clip(np.where(np.abs(p) > 0.05, np.ceil(np.abs(p) / unit_mw - 1e-9), 0), 0, n_units)


def capability(ts, rows, one_unit=False):
    """Grid-forming headroom, inertia and governor headroom provided by `rows`."""
    n = len(ts)
    cap = dict(gfm_mw=0.0, gfm_head=np.zeros(n), sync_mws=np.zeros(n),
               sync_mw=np.zeros(n), gov_head=np.zeros(n))
    for _, r in rows.iterrows():
        p = ts[r["name"]].values
        share = 1.0 / r.units if one_unit else 1.0
        if r.gfm:
            cap["gfm_mw"] += r.mw * share
            cap["gfm_head"] += np.clip(r.mw - p, 0, 2 * r.mw) * share
        if r.type in SYNC_H:
            unit = r.mw / r.units
            on = units_online(p, unit, r.units)
            k = np.minimum(on, 1) if one_unit else on
            p_unit = np.where(on > 0, p / np.maximum(on, 1), 0)
            cap["sync_mws"] += SYNC_H[r.type] * unit * k
            cap["sync_mw"] += unit * k
            cap["gov_head"] += np.clip(unit * k - np.clip(p_unit * k, 0, None), 0, None)
    return cap


# ----------------------------------------------------------------------------
# Contingencies
# ----------------------------------------------------------------------------
def contingencies(ts, src, cor, subs):
    out = []

    # 1. one unit of each plant, battery, hydro plant or engine
    for i, r in src[src.type.isin(UNIT_TYPES)].iterrows():
        p = ts[r["name"]].values
        unit = r.mw / r.units
        if r.type in SYNC_H:
            on = units_online(p, unit, r.units)
            lost = np.where(on > 0, p / np.maximum(on, 1), 0)
        else:
            lost = p / r.units
        name = r["name"] + (f" (1 of {r.units} units)" if r.units > 1 else "")
        out.append(dict(name=name, lost=np.clip(lost, 0, None),
                        **capability(ts, src.loc[[i]], one_unit=True)))

    # 2. each corridor: everything cut off from the load center trips together
    load_center = set(subs.name[subs.kind == "load_center"])
    for j, c in cor.iterrows():
        links = {s: set() for s in subs.name}
        for k, d in cor.iterrows():
            if k != j:
                links[d["from"]].add(d["to"]); links[d["to"]].add(d["from"])
        connected, stack = set(load_center), list(load_center)
        while stack:
            for nb in links[stack.pop()] - connected:
                connected.add(nb); stack.append(nb)
        cut = src[src.substation.isin(set(subs.name) - connected)]
        lost = ts[cut.name].clip(lower=0).sum(axis=1).values
        out.append(dict(name=f"Corridor {c['from']}-{c['to']}", lost=lost, **capability(ts, cut)))

    # 3. all rooftop PV at once (what IEEE 1547 ride-through prevents)
    roof = src[src.type == "rooftop"]
    if len(roof):
        out.append(dict(name="All rooftop PV", lost=ts[roof.name].clip(lower=0).sum(axis=1).values,
                        **capability(ts, roof.iloc[0:0])))
    return out


# ----------------------------------------------------------------------------
# Simulation of one case
# ----------------------------------------------------------------------------
def simulate(sys_, c, h, gfm_head=None):
    """Frequency trace (Hz) after contingency c in hour h."""
    load = sys_["load"][h]
    lost = c["lost"][h]
    R = max(sys_["gfm_mw"] - c["gfm_mw"], 0.0)
    Hg = max(sys_["gfm_head"][h] - c["gfm_head"][h], 0.0) if gfm_head is None else gfm_head
    E = max(sys_["sync_mws"][h] - c["sync_mws"][h], 0.0)
    S = max(sys_["sync_mw"][h] - c["sync_mw"][h], 0.0)
    Hgov = max(sys_["gov_head"][h] - c["gov_head"][h], 0.0)

    m_real = 2 * (H_LOAD * load + E) / F0          # MW*s/Hz
    m_virt = 2 * GFM_H * R / F0
    k_gfm, k_gov, k_der = R / (GFM_DROOP * F0), S / (GOV_DROOP * F0), sys_["der_mw"] / (DER_DROOP * F0)

    steps = int(T_END / DT)
    f = np.full(steps + 1, F0)
    df = p_gfm = p_gov = p_der = 0.0
    for k in range(1, steps + 1):
        p_gfm += (min(max(-df * k_gfm, 0), Hg) - p_gfm) * DT / GFM_LAG
        p_gov += (min(max(-df * k_gov, 0), Hgov) - p_gov) * DT / GOV_LAG
        p_der += (min(max(-min(0, df + DER_DEADBAND) * k_der, 0), sys_["der_mw"]) - p_der) * DT / DER_LAG
        net = p_gfm + p_gov + p_der - lost - D_LOAD * load * df / F0
        dfdt = net / (m_real + m_virt)
        if p_gfm - m_virt * dfdt > Hg:              # batteries out of headroom: no more virtual inertia
            dfdt = (net + Hg - p_gfm) / max(m_real, 1e-6)
        df += dfdt * DT
        f[k] = F0 + df
        if f[k] < COLLAPSE_HZ:
            f[k:] = np.nan
            break
    return f


def nadir(f):
    return COLLAPSE_HZ - 0.01 if np.isnan(f).any() else float(f.min())


def remedy(sys_, c, h):
    """What would make a failing case pass."""
    if sys_["gfm_mw"] - c["gfm_mw"] <= 0:
        return "no grid-forming battery left: add a second one"
    lo, hi = 0.0, 2 * sys_["gfm_mw"]
    if nadir(simulate(sys_, c, h, hi)) < LIMIT_HZ:
        return "more grid-forming MW or a smaller unit"
    for _ in range(18):                             # bisection on headroom
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if nadir(simulate(sys_, c, h, mid)) >= LIMIT_HZ else (mid, hi)
    return f"keep >= {np.ceil(hi * 10) / 10:.1f} MW grid-forming headroom"


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="N-1 frequency stability screening")
    ap.add_argument("--gfm", nargs="+", metavar="NAME",
                    help="only these batteries are grid-forming (default: as in sources.csv)")
    args = ap.parse_args()

    ts, src, cor, subs = load_data(args.gfm)
    run = "main" if not args.gfm else "gfm_only_" + "_".join(n.split()[0] for n in args.gfm)
    out = RESULTS / run
    out.mkdir(parents=True, exist_ok=True)

    sys_ = dict(load=ts["load"].values, der_mw=float(src[src.type == "home_battery"].mw.sum()),
                **capability(ts, src))
    print(f"{len(ts)} hours | grid-forming batteries: {', '.join(src.name[src.gfm])} "
          f"({sys_['gfm_mw']:.0f} MW)\n")

    rows, traces = [], []
    for c in contingencies(ts, src, cor, subs):
        if c["lost"].max() <= 0.05:
            continue
        head = np.clip(sys_["gfm_head"] - c["gfm_head"], 0, None)
        short = np.where(c["lost"] > 0.05, c["lost"] - head, -np.inf)
        hours = {"Largest loss": int(np.argmax(c["lost"])), "Low headroom": int(np.argmax(short))}
        for case, h in hours.items():
            if case == "Low headroom" and h == hours["Largest loss"]:
                continue
            f = simulate(sys_, c, h)
            nd = nadir(f)
            ok = nd >= LIMIT_HZ
            rows.append(dict(contingency=c["name"], case=case, hour=f"{ts.index[h]:%Y-%m-%d %H:%M}",
                             load_mw=round(sys_["load"][h], 1), lost_mw=round(c["lost"][h], 1),
                             gfm_headroom_mw=round(head[h], 1),
                             nadir_hz="collapse" if nd < COLLAPSE_HZ else round(nd, 2),
                             result="PASS" if ok else "FAIL", remedy="" if ok else remedy(sys_, c, h)))
            traces.append((c["name"], case, ts.index[h], c["lost"][h], f, nd))

    table = pd.DataFrame(rows)
    table.to_csv(out / "worst_cases.csv", index=False)
    plot_nadirs(traces, out, run)
    plot_traces(traces, out, run)

    with pd.option_context("display.width", 200, "display.max_colwidth", 45):
        print(table.drop(columns="remedy").to_string(index=False))
    fails = table[table.result == "FAIL"]
    print(f"\n{len(table)} cases, {len(fails)} below {LIMIT_HZ} Hz")
    for _, r in fails.iterrows():
        print(f"  FAIL  {r.contingency} ({r.case}): {r.remedy}")
    print(f"\nResults written to {out}")


def plot_nadirs(traces, out, run):
    worst = {}
    for name, case, when, lost, f, nd in traces:
        if name not in worst or nd < worst[name]:
            worst[name] = nd
    items = sorted(worst.items(), key=lambda x: -x[1])
    fig, ax = plt.subplots(figsize=(8, 0.38 * len(items) + 1.3))
    for y, (name, nd) in enumerate(items):
        v = max(nd, 57.0)
        ax.barh(y, 60 - v, left=v, color="#c0392b" if nd < LIMIT_HZ else "#2e86c1")
        ax.text(v - 0.03, y, "collapse" if nd < COLLAPSE_HZ else f"{nd:.2f}", va="center", ha="right", fontsize=8)
    ax.set_yticks(range(len(items)), [k for k, _ in items], fontsize=8)
    ax.axvline(LIMIT_HZ, color="red", ls=":", lw=1.5)
    ax.set_xlim(56.6, 60.05)
    ax.set_xlabel(f"Worst frequency nadir (Hz); red = below {LIMIT_HZ} Hz")
    ax.set_title(f"N-1 worst cases ({run})", loc="left", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out / "worst_nadir_by_contingency.png", dpi=200); plt.close(fig)


def plot_traces(traces, out, run, n_show=5):
    t = np.arange(int(T_END / DT) + 1) * DT
    biggest = sorted([x for x in traces if x[1] == "Largest loss"], key=lambda x: -x[3])[:n_show]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for name, case, when, lost, f, nd in biggest:
        ax.plot(t, f, lw=2, label=f"{name}, {when:%b %d %H:%M}, {lost:.0f} MW")
    ax.axhline(LIMIT_HZ, color="red", ls=":", lw=1.5, label=f"Limit ({LIMIT_HZ} Hz)")
    ax.set_xlim(0, 3); ax.set_ylim(57, 60.3)
    ax.set_xlabel("Time after trip (s)"); ax.set_ylabel("Frequency (Hz)")
    ax.set_title(f"Five largest losses ({run})", loc="left", fontsize=10)
    ax.grid(alpha=0.3); ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout(); fig.savefig(out / "largest_loss_traces.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()
