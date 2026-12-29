**Table S6.**

| Run | Checkpoint selection (24), mean | Validation (72), mean (max) | Locked test (60), mean (median; max) | Locked cases below 2 mV / 5 mV | Locked mean, Θ ≤ 0.006 (52) / > 0.006 (8) | Largest shift of the end of discharge, reference cases / locked |
| ---------------------------- | ------------- | -------------- | -------------------- | ------------ | -------------- | ---------------- |
| Warm start, seed 0 (used) | 0.65 | 4.52 (21.8) | 1.96 (0.53; 17.7) | 82% / 88% | 0.70 / 10.2 | 0.24% / 0.20% |
| Warm start, seed 1 | 0.66 | 4.68 (23.2) | 1.97 (0.53; 17.5) | 80% / 88% | 0.70 / 10.3 | 0.23% / 0.21% |
| Random start, seed 0 | 0.90 | 8.25 (35.9) | 3.84 (1.23; 29.4) | 65% / 82% | 1.61 / 18.3 | 0.43% / 0.51% |
| Random start, seed 1 | 0.93 | 7.95 (34.7) | 3.73 (1.26; 29.0) | 68% / 82% | 1.57 / 17.8 | 0.39% / 0.45% |

Voltage errors are r.m.s. differences in mV over the first 95% of the discharge, after the first 100 s and outside a band of ±1% of the duration around a steep voltage drop of the reference. The last column gives the relative shift of the end of the discharge. With every point after the first 100 s the mean error of the selected run is 2.22 mV (median 0.76, maximum 17.7), 8 cases exceed 5 mV, and the means are 0.99 mV at Θ ≤ 0.006 A m⁻¹ and 10.2 mV above.
