# Robustness checks and exploration of SPAN-DB (2026-11-27)

Write-ups: `docs/SPANDB_ROBUSTNESS.md` (test of the carbonate result) and `docs/SPANDB_EXPLORATION.md`
(information not used before, new conclusions).

| File | What it does |
|---|---|
| `common.py` | SPAN-DB tables, one metadata row per cell, every digitized curve (discharge and charge), paper-level statistics |
| `datasets.py` | series tables: network cycle fits (any threshold), model-free cycling series, `register()` (stretch + voltage loss), reported retention |
| `register_known_truth.py` | simulated aged cells (finite-volume solver) registered on the fresh cell -> `register_known_truth.json` |
| `robustness_cycles.py` | parts A-F of the robustness note -> `robustness_cycles.json`, `figures/rob_*.png` |
| `explore_spandb.py` | sections 3.1-3.13 of the exploration note -> `explore_spandb.json`, `figures/exp_*.png`, `tables/*.csv` |

```bash
export SPANDB=<folder with db/ and curves/>      # SPAN-DB is not in this repository
python report/explore/register_known_truth.py --workers 2   # 6 min; needs the v5 checkpoint for the parameter set
python report/explore/robustness_cycles.py                  # 7 min
python report/explore/explore_spandb.py                     # 26 s
python -m pytest tests/test_explore_register.py
```

The tables hold derived numbers per cell or series (no digitized curves).

**Temperature rule.** `common.curves()` tags every curve with the temperature of its test (`T_test`, `room_T`;
`scripts/lispan_spandb_fit.test_temperature`). `explore_spandb.py` and parts D-E of `robustness_cycles.py` use the
room-temperature tests only (15-35 degC or not stated) and the rate fits of `results/lispan/spandb_v5_rt`
(`report/spandb/analysis_v5_rt.csv`); both keep an all-temperature block in their JSON for comparison.

**Anode rule.** `common.cell_meta()` has the column `anode_reference` (`scripts/lispan_spandb_fit.anode_reference`):
"Li-In" for the cells with a lithium-indium alloy anode, whose voltage is about 0.6 V below the lithium scale.
`explore_spandb.py` leaves them out of the analyses of potentials and of the fitted cells.
