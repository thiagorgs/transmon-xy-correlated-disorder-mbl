# Dynamic Memory Processing

The canonical dynamic observable is the domain-wall memory evaluated at the
single final instant

\[
t = 320\,\mathrm{ns}.
\]

There is no temporal average in the processed result or in the reproduced
figure.

## Aggregation order

For each system size, disorder value, realization index, and seed, the two
domain-wall orientations are paired first:

\[
M_{\mathrm{pair}} = \frac{M_{\mathrm{left}}(320\,\mathrm{ns})
                         + M_{\mathrm{right}}(320\,\mathrm{ns})}{2}.
\]

The reported `M_mean`, `M_std`, and `M_sem` are then computed over the paired
disorder realizations. Left and right orientations are not treated as
independent samples.

The sample counts are:

| L | Paired disorder realizations per disorder point |
|---:|---:|
| 8 | 1000 |
| 10 | 1000 |
| 12 | 1000 |
| 14 | 500 |
| 16 | 500 |

## Processed files

- `data/processed/dynamics/final_time_memory.csv`: points and uncertainty data.
- `data/processed/fits/dynamic_final_time_tanh_parameters.csv`: unweighted tanh parameters and fit-quality metrics.
- `data/processed/fits/dynamic_final_time_tanh_fit_curves.csv`: dense fitted memory curves.
- `data/processed/fits/dynamic_final_time_tanh_derivative_curves.csv`: dense curves of the absolute analytic derivative.
- `data/processed/fits/dynamic_final_time_crossings.csv`: classified crossings of consecutive-size fits.

The fit is

\[
\langle M\rangle = A + B\tanh\!\left(\frac{\Delta_\phi-\Delta_\phi^\star}{w}\right),
\]

and the response shown in the second panel is

\[
\chi_M = \left|\frac{d\langle M\rangle}{d\Delta_\phi}\right|
       = \left|\frac{B}{w}\right|\operatorname{sech}^2\!\left(
         \frac{\Delta_\phi-\Delta_\phi^\star}{w}\right).
\]

All plotting scripts read these processed files only. They do not execute the
dynamics or alter production data.
