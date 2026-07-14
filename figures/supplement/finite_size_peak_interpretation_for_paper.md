# Finite-Size Peak Interpretation

## Short interpretation

The finite-size collapse inspired by Kjall et al. was attempted, but it is not robust for the accessible sizes.  The more transparent diagnostic is therefore the finite-L pseudocritical point

`Delta_phi_star(L) = argmax Q(L, Delta_phi)`.

For the static data, the peaks of `Var(S2)` and `Var(SvN)` lie broadly in the crossover region, with strong finite-size and observable dependence.  For the dynamic data, the preferred tanh-derivative response has a peak that grows and drifts upward with L; the finite-L peaks approach the crossover window from below, while simple drift estimates enter the `Delta_phi ~ 2.0-2.5` range.  Taken together, these data support a broad crossover/localization window, but they do not justify quoting a precise thermodynamic critical point.

## Suggested main-text paragraph

We attempted a Kjall-type finite-size scaling collapse of the entropy fluctuations and dynamic response, but the collapse was not robust over the accessible sizes, observables, and normalization choices.  We therefore use the finite-size maxima as transparent pseudocritical indicators, defining `Delta_phi_star(L)` from the maximum of each response curve.  The static entropy fluctuations peak in an approximate crossover/localization window `Delta_phi ~ 2.0-2.5`, while the dynamic-response maxima drift to larger disorder with increasing L and approach this region from below.  This supports a broad finite-size crossover regime, rather than a precise thermodynamic critical point.

## Suggested main-figure caption

Finite-size pseudocritical indicators for the correlated-disorder transmon/XY model.  (a) Variance of the Renyi-2 entropy as a function of disorder for `L=8,10,12,14`; star markers identify the finite-size maxima `Delta_phi_star(L)`.  (b) Dynamic response `|d<M>/dDelta_phi|`, obtained from the analytic derivative of the tanh fit to the late-time domain-wall memory, for `L=8,10,12,14,16`; stars again mark the finite-size maxima.  The shaded band denotes the approximate crossover/static-peak region, `2.0 <= Delta_phi <= 2.5`.  The dynamic maxima move to larger `Delta_phi` as L increases and approach this window from below.  These maxima are used as finite-size pseudocritical indicators, not as an extraction of a precise thermodynamic critical point.

## Suggested supplement text

We also attempted finite-size scaling collapses of the form `Q(L, Delta_phi)=g(L)f[(Delta_phi-Delta_phi_c)L^b]`, including several choices of `g(L)` and several size subsets.  The resulting collapses were partial and sensitive to peak normalization and to the inclusion of the smallest size.  We therefore report the collapse only as a diagnostic and use the raw finite-size peak positions as the main crossover estimator.
