"""
build_new_design.py
Builds a PRELIMINARY scenario of the team's newer resource portfolio from the
project repository, in the T&D model's input format, so freq_n1.py can screen it.

Sources (repository files, as submitted, not rescaled):
  Wind      Kumeyaay and Tule, 99 MW each: WIND Toolkit 2012 5-min wind speed at 100 m,
            turbine power curve from the SAM files, calibrated to SAM net annual energy
  Utility PV  PVWatts "No Battery" profiles (year 1, 30-min), sized by their peak output
  Site BESS   batteries named in the PV+battery files, 2-hour (rough draft)
  Standalone BESS  Escondido, Fallbrook, Gateway, Melrose-Kearny, Nighthawk, Peregrine
            (MW from file names), 4-hour assumed, grid-forming assumed
  Pumped hydro  San Vicente, 500 MW / 4,000 MWh (rough draft), 4 x 125 MW units assumed
  Load, rooftop PV  from the T&D model's timeseries (2012, already aligned)
  Home batteries  30.611 MW (residential BESS model), not dispatched here

Dispatch is a simple hourly rule, not the team's dispatch model:
  surplus -> charge standalone BESS, site BESS, pumped hydro, then curtail
  deficit -> discharge standalone BESS, site BESS, pumped hydro, then unserved

Run
---
    python build_new_design.py <repo folder> <T&D timeseries.csv>
"""

import sys, zlib, re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "scenarios" / "repo_portfolio_2026-12-02_prelim"

WIND = {"Kumeyaay wind": ("322374_32.72_-116.33_2012.csv", "Kumeyaay Wind Farm 32.72_-116.33.sam"),
        "Tule wind": ("323300_32.66_-116.29_2012.csv", "Tule Wind Farm 32.66_-116.29.sam")}
PV = {"Borrego PV": ("Solar Borrego PVWatts No Battery power gen_kw.csv", 50.0),
      "Ramona 1 PV": ("Ramona 1 PVWatts No Battery power gen_kw.csv", 1.0),
      "Ramona 2 PV": ("Ramona 2 PVWatts No Battery power gen_kw.csv", 2.5),
      "Valley Center 1 PV": ("Valley Center 1 PVWatts No Battery power gen_kw.csv", 1.25),
      "Valley Center 2 PV": ("Valley Center 2 PVWatts No Battery power gen_kw.csv", 2.5),
      "SDCWA PV": ("SDCWA PVWatts No Battery power gen_kw.csv", 1.0),
      "SDCCD Miramar PV": ("SDCCD Miramar SD PVWatts No Battery power gen_kw.csv", 0.5),
      "UCSD PV": ("University of California SD PVWatts No Battery power gen_kw.csv", 0.0)}
BESS = {"Gateway BESS": 500, "Nighthawk BESS": 300, "Peregrine BESS": 200,
        "Fallbrook BESS": 70, "Escondido BESS": 30, "Melrose-Kearny BESS": 30}
BESS_HOURS, SITE_BESS_HOURS = 4.0, 2.0
PSH_MW, PSH_MWH, PSH_UNITS = 500.0, 4000.0, 4
ETA_BESS, ETA_PSH = 0.85 ** 0.5, 0.80 ** 0.5     # one-way efficiencies
HOME_BESS_MW = 30.611


def ext80(b):
    se = int.from_bytes(b[0:2], "big"); m = int.from_bytes(b[2:10], "big")
    if se == 0 and m == 0:
        return 0.0
    return (-1 if se & 0x8000 else 1) * m / 2 ** 63 * 2 ** ((se & 0x7FFF) - 16383)


def sam_values(path):
    """Power curve, farm size and net annual energy from a SAM project file."""
    b = zlib.decompress(Path(path).read_bytes()[3:])
    def arr(key):
        s = re.search(re.escape(key) + rb"\xf2", b).end()
        n = int.from_bytes(b[s + 6:s + 10], "little")
        return np.array([ext80(b[s + 10 + 10 * i:s + 20 + 10 * i]) for i in range(n)])
    def num(key):
        s = re.search(re.escape(key) + rb"\xf2\x02\x01", b).end()
        return ext80(b[s + 8:s + 18])
    return dict(ws=arr(b"wind_turbine_powercurve_windspeeds"), kw=arr(b"wind_turbine_powercurve_powerout"),
                farm_kw=num(b"system_capacity"), turbine_kw=num(b"wind_turbine_kw_rating"),
                annual_kwh=num(b"annual_energy"))


def wind_hourly(repo, csv, sam, index):
    s = sam_values(repo / sam)
    d = pd.read_csv(repo / csv, skiprows=1)
    t = pd.to_datetime(dict(year=d.Year, month=d.Month, day=d.Day, hour=d.Hour, minute=d.Minute))
    v = d["wind speed at 100m (m/s)"].values
    per_turbine = np.interp(v, s["ws"], s["kw"], left=0.0, right=0.0)
    per_turbine[v > s["ws"].max()] = 0.0                                # cut-out
    gross = pd.Series(per_turbine * s["farm_kw"] / s["turbine_kw"] / 1000, index=t)
    gross = gross.resample("h").mean().reindex(index)
    gross = gross.fillna(gross.shift(24)).fillna(0.0)                    # missing day: copy previous
    net = gross * (s["annual_kwh"] / 1000 / gross.sum())                 # calibrate to SAM net energy
    return net.clip(upper=s["farm_kw"] / 1000), s["farm_kw"] / 1000


def pv_hourly(repo, csv, index):
    kw = pd.read_csv(repo / csv).iloc[:17520, 1].astype(float).values    # year 1, 30-min
    mw = kw.reshape(-1, 2).mean(axis=1) / 1000                           # 8760 hourly
    base = pd.date_range("2011-01-01", periods=8760, freq="h")           # non-leap year
    s = pd.Series(mw, index=base)
    vals = [s[f"2011-{t.month:02d}-{min(t.day, 28) if t.month == 2 and t.day == 29 else t.day:02d} "
              f"{t.hour:02d}:00"] for t in index]
    return pd.Series(vals, index=index)


def dispatch(net, stores):
    """Greedy hourly dispatch. net = load - generation (MW). Returns per-store MW (+ discharge)."""
    soc = {k: 0.5 * s["mwh"] for k, s in stores.items()}
    out = {k: np.zeros(len(net)) for k in stores}
    curtail = np.zeros(len(net)); unserved = np.zeros(len(net))
    for t, x in enumerate(net):
        if x < 0:                                       # surplus: charge
            need = -x
            for k, s in stores.items():
                p = min(need, s["mw"], (s["mwh"] - soc[k]) / s["eta"])
                soc[k] += p * s["eta"]; out[k][t] = -p; need -= p
            curtail[t] = need
        else:                                           # deficit: discharge
            need = x
            for k, s in stores.items():
                p = min(need, s["mw"], soc[k] * s["eta"])
                soc[k] -= p / s["eta"]; out[k][t] = p; need -= p
            unserved[t] = need
    return out, curtail, unserved


def main(repo, td_ts):
    repo = Path(repo)
    td = pd.read_csv(td_ts, parse_dates=["time"], index_col="time").resample("h").mean()
    idx = td.index
    ts = pd.DataFrame(index=idx)
    ts.index.name = "time"
    ts["load"] = td["load"]
    rows = []

    for name, (csv, sam) in WIND.items():
        ts[name], mw = wind_hourly(repo, csv, sam, idx)
        rows.append(dict(name=name, type="wind", mw=mw, units=1, grid_forming="",
                         notes="SAM power curve on 2012 WIND Toolkit speeds, calibrated to SAM net energy"))
    site_bess_mw = 0.0
    for name, (csv, bat) in PV.items():
        ts[name] = pv_hourly(repo, csv, idx)
        rows.append(dict(name=name, type="solar", mw=round(float(ts[name].max()), 2), units=1, grid_forming="",
                         notes="PVWatts year-1 profile (typical year, mapped to 2012 by date)"))
        site_bess_mw += bat
    ts["Residential solar"] = td["Residential solar"]
    rows.append(dict(name="Residential solar", type="residential_solar", mw=60.0, units=1, grid_forming="",
                     notes="from T&D model timeseries"))

    gen = ts.drop(columns="load").sum(axis=1)
    net = (ts["load"] - gen).values
    stores = {}
    for k, mw in BESS.items():
        stores[k] = dict(mw=mw, mwh=mw * BESS_HOURS, eta=ETA_BESS)
    stores["PV-site BESS"] = dict(mw=site_bess_mw, mwh=site_bess_mw * SITE_BESS_HOURS, eta=ETA_BESS)
    stores["San Vicente pumped hydro"] = dict(mw=PSH_MW, mwh=PSH_MWH, eta=ETA_PSH)
    # standalone BESS act as one fleet, shared pro rata to rating
    fleet = dict(mw=sum(BESS.values()), mwh=sum(BESS.values()) * BESS_HOURS, eta=ETA_BESS)
    order = {"BESS fleet": fleet, "PV-site BESS": stores["PV-site BESS"],
             "San Vicente pumped hydro": stores["San Vicente pumped hydro"]}
    out, curtail, unserved = dispatch(net, order)
    for k, mw in BESS.items():
        ts[k] = out["BESS fleet"] * mw / fleet["mw"]
        rows.append(dict(name=k, type="battery", mw=mw, mwh=mw * BESS_HOURS, units=1, grid_forming="yes",
                         notes="MW from repo file name; 4 h and grid-forming assumed"))
    ts["PV-site BESS"] = out["PV-site BESS"]
    rows.append(dict(name="PV-site BESS", type="battery", mw=site_bess_mw, mwh=site_bess_mw * SITE_BESS_HOURS,
                     units=1, grid_forming="", notes="sum of PV+battery site batteries, 2 h"))
    ts["San Vicente pumped hydro"] = out["San Vicente pumped hydro"]
    rows.append(dict(name="San Vicente pumped hydro", type="pumped storage", mw=PSH_MW, mwh=PSH_MWH,
                     units=PSH_UNITS, grid_forming="", notes="rough draft size; 4 x 125 MW units assumed"))
    ts["Home batteries"] = 0.0
    rows.append(dict(name="Home batteries", type="home_battery", mw=HOME_BESS_MW, units=1, grid_forming="",
                     notes="residential BESS fleet; frequency response only, not dispatched here"))

    OUT.mkdir(parents=True, exist_ok=True)
    ts.round(4).to_csv(OUT / "timeseries.csv")
    pd.DataFrame(rows).to_csv(OUT / "sources.csv", index=False)
    e = lambda s: s.sum() / 1000
    print(f"load {e(ts.load):.1f} GWh, peak {ts.load.max():.1f} MW")
    for n, r in pd.DataFrame(rows).iterrows():
        col = ts[r["name"]]
        print(f"  {r['name']:26s} {r.mw:8.1f} MW  energy {e(col.clip(lower=0)):7.1f} GWh  max {col.max():7.1f}")
    print(f"curtailed {e(pd.Series(curtail)):.1f} GWh, unserved {e(pd.Series(unserved)) * 1000:.1f} MWh "
          f"in {(unserved > 0.01).sum()} h; pumped hydro running {(np.abs(ts['San Vicente pumped hydro']) > 0.05).sum()} h")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
