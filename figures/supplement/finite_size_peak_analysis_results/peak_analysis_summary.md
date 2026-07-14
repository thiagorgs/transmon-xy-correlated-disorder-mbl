# Peak Analysis Summary

This analysis is centered on finite-size pseudocritical points
`Delta_phi_star(L) = argmax Q(L, Delta_phi)`.  Collapse quality is not used as the primary result here.

## Main finite-L peak positions

| observable | L | primary method | Delta_phi_star | method dispersion |
|---|---:|---|---:|---:|
| dynamic_abs_dM_raw_gradient | 8 | discrete_max | 1.20000 | 0.19860 |
| dynamic_abs_dM_raw_gradient | 10 | discrete_max | 1.60000 | 0.22457 |
| dynamic_abs_dM_raw_gradient | 12 | discrete_max | 1.60000 | 0.09135 |
| dynamic_abs_dM_raw_gradient | 14 | discrete_max | 1.60000 | 0.09361 |
| dynamic_abs_dM_raw_gradient | 16 | discrete_max | 1.60000 | 0.11651 |
| dynamic_abs_dM_tanh_derivative | 8 | analytic_tanh_peak | 1.20743 | 0.09594 |
| dynamic_abs_dM_tanh_derivative | 10 | analytic_tanh_peak | 1.49726 | 0.03140 |
| dynamic_abs_dM_tanh_derivative | 12 | analytic_tanh_peak | 1.65188 | 0.02287 |
| dynamic_abs_dM_tanh_derivative | 14 | analytic_tanh_peak | 1.77165 | 0.00307 |
| dynamic_abs_dM_tanh_derivative | 16 | analytic_tanh_peak | 1.80763 | 0.00419 |
| static_VarS2 | 8 | discrete_max | 2.40652 | 0.12791 |
| static_VarS2 | 10 | discrete_max | 2.31087 | 0.19407 |
| static_VarS2 | 12 | discrete_max | 2.02391 | 0.02853 |
| static_VarS2 | 14 | discrete_max | 2.16739 | 0.04908 |
| static_VarSvN | 8 | discrete_max | 3.20000 | 0.41097 |
| static_VarSvN | 10 | discrete_max | 2.60000 | 0.13558 |
| static_VarSvN | 12 | discrete_max | 2.35870 | 0.12115 |
| static_VarSvN | 14 | discrete_max | 2.40652 | 0.27684 |
| static_stdS2 | 8 | discrete_max | 2.40652 | 0.24003 |
| static_stdS2 | 10 | discrete_max | 2.31087 | 0.20336 |
| static_stdS2 | 12 | discrete_max | 2.02391 | 0.01918 |
| static_stdS2 | 14 | discrete_max | 2.16739 | 0.17926 |
| static_stdSvN | 8 | discrete_max | 3.20000 | 0.65361 |
| static_stdSvN | 10 | discrete_max | 2.60000 | 0.13654 |
| static_stdSvN | 12 | discrete_max | 2.35870 | 0.10559 |
| static_stdSvN | 14 | discrete_max | 2.40652 | 0.30239 |

## Drift fits

### dynamic_abs_dM_raw_gradient
- extrapolated Delta_phi_c range over attempted drift fits: 1.6000 to 2.8865.
- readable baseline, linear in 1/L using 8 10 12 14 16: Delta_phi_c = 2.0459, rmse = 0.09064.
- without L=8, linear in 1/L: Delta_phi_c = 1.6000, rmse = 9.055e-10.

### dynamic_abs_dM_tanh_derivative
- extrapolated Delta_phi_c range over attempted drift fits: 2.0205 to 3.5291.
- readable baseline, linear in 1/L using 8 10 12 14 16: Delta_phi_c = 2.4546, rmse = 0.02314.
- without L=8, linear in 1/L: Delta_phi_c = 2.3619, rmse = 0.01502.

### static_VarS2
- extrapolated Delta_phi_c range over attempted drift fits: 1.1075 to 1.9425.
- readable baseline, linear in 1/L using 8 10 12 14: Delta_phi_c = 1.6646, rmse = 0.08261.
- without L=8, linear in 1/L: Delta_phi_c = 1.6744, rmse = 0.09538.

### static_VarSvN
- extrapolated Delta_phi_c range over attempted drift fits: -0.3109 to 2.1355.
- readable baseline, linear in 1/L using 8 10 12 14: Delta_phi_c = 1.1505, rmse = 0.1121.
- without L=8, linear in 1/L: Delta_phi_c = 1.8380, rmse = 0.06027.

### static_stdS2
- extrapolated Delta_phi_c range over attempted drift fits: 1.1075 to 1.9425.
- readable baseline, linear in 1/L using 8 10 12 14: Delta_phi_c = 1.6646, rmse = 0.08261.
- without L=8, linear in 1/L: Delta_phi_c = 1.6744, rmse = 0.09538.

### static_stdSvN
- extrapolated Delta_phi_c range over attempted drift fits: -0.3109 to 2.1355.
- readable baseline, linear in 1/L using 8 10 12 14: Delta_phi_c = 1.1505, rmse = 0.1121.
- without L=8, linear in 1/L: Delta_phi_c = 1.8380, rmse = 0.06027.

## Honest Interpretation

The central finite-L quantities are the peak positions in `peak_positions_by_L.csv`.
For the dynamic tanh derivative, the preferred peak is the analytic tanh-derivative maximum, i.e. the fitted `Delta_phi_c` for each L.
The dynamic tanh-derivative finite-L peaks span 1.207 to 1.808; they drift upward with L and are not the same object as the earlier collapse estimate around 2.2-2.3.
The static raw variance peaks span 2.024 to 3.200; their extrapolations are fragile because only L=8,10,12,14 are available and L=8 can strongly influence the trend.

Recommended use in the paper: use the raw finite-L peak positions as transparent pseudocritical estimators.
The finite-size collapse attempts should remain supplementary or diagnostic, not the headline evidence.
The most defensible main-text statement is that static and dynamic finite-size estimators drift differently over the accessible sizes; this should not be over-interpreted as a thermodynamic critical point without larger L.