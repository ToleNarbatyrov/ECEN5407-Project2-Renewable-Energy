# N-1 Frequency Stability Screening

ECEN 5407 Project 2: 100% renewable islanded utility near San Diego

**Question:** if any single plant, battery, hydro unit or transmission corridor suddenly trips, does system frequency stay above **59.5 Hz**?

**Answer for the final design:** yes, provided the utility batteries are grid-forming. The largest loss, the shared wind corridor (165 MW), only pulls frequency down to 59.91 Hz. With only one 70 MW grid-forming battery, 8 contingencies fail.

## Run it

Python 3.10 or newer.

```
pip install -r requirements.txt
python freq_n1.py                              # main study
python freq_n1.py --gfm "Peregrine battery" "Nighthawk battery"   # minimum design: two grid-forming sites
python freq_n1.py --gfm "Fallbrook battery"    # sensitivity: only Fallbrook grid-forming
```

Each run takes a few seconds, prints a table, and writes to `results/<run>/`. Results of all three runs are already included.

## Files

| File | Contents |
| --- | --- |
| `freq_n1.py` | The whole study: settings at the top, then data, contingencies, simulation, plots |
| `data/timeseries.csv` | Team's final hourly dispatch for 2012 (8,784 h): `load` and MW of every source (storage + discharge / - charge) |
| `data/sources.csv` | Each source: type, rating, number of units, grid-forming (yes/no), substation |
| `data/corridors.csv`, `data/substations.csv` | 138 kV corridors from generation substations to the Mission load center |
| `results/main/` | Main study |
| `results/gfm_only_Peregrine_Nighthawk/` | Minimum design: two grid-forming sites (500 MW) |
| `results/gfm_only_Fallbrook/` | Sensitivity with one grid-forming battery |

Each results folder contains:
- `worst_cases.csv`: one row per case, with hour, load, lost MW, grid-forming headroom, nadir, PASS/FAIL and the remedy for failures
- `worst_nadir_by_contingency.png`: the worst nadir of each contingency (red = below 59.5 Hz)
- `largest_loss_traces.png`: frequency in the first 3 s after the five largest losses

## Method

1. **Contingencies:** loss of each plant, battery, hydro unit or engine; loss of each 138 kV corridor with both circuits (NERC TPL-001 category P7), which disconnects everything behind it; and all rooftop PV tripping at once.
2. **Two worst hours per contingency:**
   - *Largest loss:* the hour the contingency removes the most power.
   - *Low headroom:* the hour the lost power most exceeds the grid-forming battery headroom (rating - discharge + charge).
3. **Simulation:** 10 s after the trip, 1 ms steps, single-bus swing equation:

   `M * d(df)/dt = P_gfm + P_gov + P_der - P_lost - D * P_load * df / f0`

| Element | Model |
| --- | --- |
| Grid-forming batteries | 1% droop, 20 ms lag, virtual inertia H = 3 s; limited by headroom |
| Pumped storage, engines | Inertia while running (H = 3 s / 1 s); 5% governor droop, 4 s lag |
| Home batteries (if listed) | IEEE 1547-2018 default droop: 5%, 0.036 Hz deadband, ~5 s |
| Motor load | Inertia H = 0.3 s; damping 1.5% per % |

A case passes if the nadir is at or above 59.5 Hz. For failures, `remedy` gives the minimum grid-forming headroom that would fix it, or says that more grid-forming MW or a second grid-forming battery is needed.

## Results

| Contingency | Lost | All batteries grid-forming | Peregrine + Nighthawk | Fallbrook only |
| --- | --- | --- | --- | --- |
| Wind corridor Boulevard-Mission (both farms) | 165 MW | 59.91 Hz | 59.80 Hz | Collapse |
| Kumeyaay or Tule wind | 82.5 MW | 59.96 Hz | 59.90 Hz | Collapse |
| Fallbrook battery | 63 MW | 59.96 Hz | 59.92 Hz | Collapse (no grid-forming left) |
| Pumped-storage unit | 67 MW | 59.96 Hz | 59.92 Hz | 59.43 Hz |
| Peregrine / Nighthawk / Gateway battery | 62-68 MW | 59.94-59.96 Hz | 59.80-59.93 Hz | 59.43-59.48 Hz |
| All rooftop PV | 50 MW | 59.97 Hz | 59.94 Hz | 59.58 Hz |
| Borrego Springs Solar (own line) | 22 MW | 59.99 Hz | 59.97 Hz | 59.82 Hz |

**Design requirements:**
1. After the largest grid-forming battery trips, the grid-forming batteries left must be at least about 1.2 x the largest single loss, i.e. about 200 MW for the 165 MW wind corridor (each grid-forming MW at 1% droop covers about 0.83 MW within 0.5 Hz). Peregrine + Nighthawk meet this (losing Nighthawk leaves 200 MW); Fallbrook + Peregrine (270 MW) do not, because losing Peregrine leaves only 70 MW.
2. Grid-forming capability in at least two batteries at separate sites.
3. Grid-forming headroom at least equal to the largest online loss in every hour (the final dispatch keeps at least 432 MW with two grid-forming sites, about 1,070 MW with all seven).
4. Rooftop PV and home batteries on IEEE 1547-2018 ride-through.

## Assumptions to confirm

- Battery ratings (Gateway 500, Nighthawk 300, Peregrine 200, Fallbrook 70, Escondido 30, Melrose 20, Kearny 20 MW), pumped storage as 4 x 125 MW units, engines 19 MW.
- All standalone utility batteries are grid-forming.
- Kumeyaay and Tule wind share one corridor to Mission; Borrego Springs Solar has its own line; batteries, pumped storage and engines are on the load-center side.

Change these in `data/*.csv` and rerun.

## Limitations

Single-bus model: no line flows, voltage or angle dynamics, and no secondary (AGC) control. Typical literature parameters; hourly operating points from the dispatch. In practice, the worst cases found here would be confirmed with detailed dynamic simulation (e.g., PSS®E or PowerFactory), and grid-forming controls with electromagnetic-transient tools (PSCAD).
