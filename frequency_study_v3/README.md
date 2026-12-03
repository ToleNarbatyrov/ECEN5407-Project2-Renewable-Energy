# N-1 Frequency Stability Study: Worst Cases

ECEN 5407 Project 2: ancillary services and frequency stability

For every credible single contingency, this tool picks the **two most critical hours of the year** and simulates the first 10 seconds after the event, checking that frequency stays above **59.5 Hz**. It reads the same input files as the T&D model, so it can be rerun whenever the team updates its inputs.

## Quick start

```
python -m pip install numpy pandas matplotlib
python freq_n1_worst.py                                    # T&D model inputs (default)
python freq_n1_worst.py scenarios/repo_portfolio_2026-12-02_prelim
```

Each run takes about 5 seconds and writes to `results/<scenario>/`.

## Method

**Contingencies**, built automatically from the inputs:

| Contingency | Source |
| --- | --- |
| Loss of one block of each plant, battery or hydro plant | `sources.csv` (`units` splits a plant into independently protected blocks) |
| Loss of each 138 kV corridor, both circuits (NERC P7) | `corridors.csv`, `substations.csv`: everything cut off from the load center trips together |
| All rooftop PV trips at once | The event IEEE 1547-2018 ride-through prevents |

**Worst cases**, two per contingency:

| Case | Hour selected |
| --- | --- |
| Largest loss | The hour in which the contingency removes the most power |
| Low headroom | The hour in which the lost power most exceeds the grid-forming storage headroom |

**Simulation:** single-bus swing equation, 10 s at 1 ms steps:

`M * d(df)/dt = P_gfm + P_gov + P_der - P_lost - D * P_load * df/f0`

| Element | Model |
| --- | --- |
| Grid-forming storage (`grid_forming = yes`) | 1% droop, 20 ms lag, H = 3 s virtual inertia; limited by headroom = rating - discharge + charge |
| Hydro, pumped storage, engines | Physical inertia while running (H = 3 s hydro, 1 s engines); 5% governor droop, 4 s lag |
| Home batteries | IEEE 1547-2018 default droop: 5%, 0.036 Hz deadband, ~5 s response |
| Motor load | H = 0.3 s; damping 1.5%/% |

For each failing case, the tool reports what would fix it: a minimum grid-forming headroom, more grid-forming MW or a smaller block, or a second grid-forming unit.

## Inputs (one folder per scenario)

| File | Columns used |
| --- | --- |
| `timeseries.csv` | time, load, one column per source (MW; storage + discharge / - charge) |
| `sources.csv` | name, type, mw, grid_forming, substation; optional `units` |
| `corridors.csv`, `substations.csv` | Optional; enable corridor loss |

## Outputs (`results/<scenario>/`)

| File | Contents |
| --- | --- |
| `worst_cases.csv` | One row per case: hour, load, loss, headroom, nadir, PASS/FAIL, fix |
| `worst_nadir_by_contingency.png` | Worst nadir of each contingency |
| `largest_loss_traces.png` | Frequency after the five largest contingencies |

## Scenarios and results

### `td_model_2026-12-01`: T&D model inputs (default)
The latest T&D model inputs on the shared drive: 42 MW wind, Boulevard 85 / Borrego 55 / Ramona 25 MW PV, one 70 MW grid-forming battery at Mission, 18 MW engines, 60 MW rooftop PV.

| Contingency | Worst case | Fix |
| --- | --- | --- |
| Mission battery (only grid-forming unit) | Collapse | A second grid-forming unit |
| Corridor Boulevard-Mission | Collapse (24 MW, Jul 25 18:00); 59.15 Hz at 101 MW | ≥ 22.6 MW headroom; more grid-forming MW for the 101 MW case |
| Jacumba wind / Corridor Jacumba-Boulevard | Collapse (18 MW, Jul 24 19:00) | ≥ 17.3 MW headroom |
| Mission engines | Collapse (18 MW, Jul 28 19:00) | ≥ 17.0 MW headroom |
| Corridor Ramona-Mission | 58.53 Hz; 59.38 Hz at 74 MW | ≥ 3.1 MW headroom; more grid-forming MW |
| Boulevard PV | 59.34 Hz at 78 MW | More grid-forming MW, or Boulevard in two blocks |
| Borrego PV, Ramona PV, rooftop PV | Fail only on Sep 8 17:00, when battery headroom is zero | ≥ 0.1-1.7 MW headroom |

### `repo_portfolio_2026-12-02_prelim`: newer portfolio in the repository (PRELIMINARY)
Built by `build_new_design.py` from the repository files **as submitted, not rescaled**: Kumeyaay and Tule wind (99 MW each), Borrego 200 MW and smaller PV sites, 1,130 MW of standalone batteries (grid-forming assumed), San Vicente pumped hydro (500 MW). It uses a simple dispatch rule, not the team's dispatch model. **All cases pass;** the worst is Borrego PV at 200 MW, 59.89 Hz.

### `repo_portfolio_2026-12-02_prelim_one_gfm`: sensitivity
The same portfolio, with only Fallbrook (70 MW) grid-forming. Losing Borrego PV collapses frequency; losing either wind farm gives 58.5 Hz; losing Fallbrook leaves no grid-forming unit.

## Design rules

1. **Grid-forming storage MW ≥ about 1.2 × the largest single loss** (unit or corridor), with that much headroom in every hour. With 1% droop, each MW of grid-forming storage covers about 0.83 MW of lost generation within 0.5 Hz.
2. **At least two grid-forming units**, so losing one still leaves a voltage and frequency reference.
3. **Battery headroom ≥ the largest running unit in every hour.** On the current inputs that means about 17-23 MW on summer evenings.
4. **Corridor loss (P7):** plants sharing one double-circuit corridor trip together. Cover the total with grid-forming headroom, or accept controlled load shedding for this extreme event.
5. **Customer inverters** must meet IEEE 1547-2018 with ride-through enabled.

## Limitations
Single bus (no network, voltage or angle dynamics), no AGC, typical literature parameters, hourly operating points from the supplied dispatch. The repository portfolio scenario is preliminary: it is not yet scaled or merged by the team, and the PV profiles are typical-year (PVWatts) mapped onto 2012 dates.
