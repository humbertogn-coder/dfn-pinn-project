**Table S33.**

| Predictions | Predictions (cells) | Model, median RMSE (mV) | Linear in current (mV) | Linear in log current (mV) | Within 25 mV: model / linear | Model better than linear |
| ----------------------------- | -------------- | --------- | ---------- | ---------- | ------------- | ------------ |
| Interpolation, all eligible cells | 154 (88) | 21.5 | 18.4 | 37.1 | 56% / 68% | 42 of 154 |
| Interpolation, cells that meet all criteria | 60 (33) | 16.0 | 11.2 | 28.8 | 100% / 95% | 17 of 60 |
| Extrapolation, all eligible cells | 58 (51) | 36.6 | 45.4 | 68.4 | 33% / 29% | 26 of 58 |
| Extrapolation, cells that meet all criteria | 31 (29) | 27.7 | 42.7 | 63.3 | 48% / 42% | 15 of 31 |

The comparison curves are obtained from the two fitted experimental curves alone: at each capacity the voltage is interpolated or extrapolated linearly in the current or in its logarithm. The three predictions are scored on the same points, the capacities reached by both fitted curves (median 86% of the points of an interpolated curve), so the model errors differ slightly from those of Figure 4b. Of the 69 calibration-compatible cells with an interpolated prediction, every prediction is within 25 mV in 44 with the model and in 50 with the linear interpolation. Of the 29 cells that meet all criteria and have an extrapolated prediction, 17 exceed 25 mV at least once.
