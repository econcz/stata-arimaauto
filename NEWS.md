# arimaauto 1.2.0

Version 1.2.0 adds an R mode (option `r`) that replicates `auto.arima()` of
the R package forecast and the corrected AIC, and fixes the stopping rule of
the stepwise search. The default mode keeps its unit root tests (`hegy`,
`dfgls`, `kpss`); its selected models change only through the fix of the
stopping rule (see Fixed).

The preparation of version 1.2.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Option `r`: replicates `forecast::auto.arima()` (forecast 9.0) with its
  default arguments, computed in Mata without `hegy` and `kpss`: the seasonal
  difference by the seasonal strength of an STL decomposition (a Mata port of
  R's `stl()`), the regular differences by the KPSS test at 5%, the AICc,
  R's starting models and sequence of neighbors (with the constant switched
  on and off), the root check at 1.01, CSS-ML fitting with the CSS
  approximation for long series, and invertible MA polynomials.
* R mode: the candidate models are estimated by a Mata port of
  `stats::arima(method = "CSS-ML")` (or `"CSS"` with the approximation):
  R's CSS objective, the transformation of the AR parameters (`partrans`),
  the exact likelihood (`ARIMA_Like`, for the differenced series, with the
  initial state covariance by the doubling algorithm instead of `getQ0`),
  `optim()`'s BFGS (`vmmin`) with its parameter scaling, numerical gradient
  and hessian, `maInvert`, the SVD rotation of several regressors, and the
  checks of `myarima()`/`checkarima()`. The selected model is posted by
  `arima` evaluated at these estimates (`iterate(0)`, `e(converged)` = 1), so
  `e(b)` holds R's estimates (`e(converged)` is 1 if the BFGS converged
  within `iterate()`); for models with differences, the criteria are those
  of R's likelihood (the differences in the state, kappa = 1e6) at the
  estimates, and the selected model is estimated on R's likelihood from the
  CSS estimates, following R's path (co2: coefficients within 6e-5 of R).
  Remaining coefficient differences of about 1e-4 lie within R's
  own convergence precision: with its default `reltol`, R stops short of the
  maximum in flat directions (AirPassengers: R's AR(2) moves by 1.6e-4 with
  `reltol = 1e-12`, to within 7e-7 of `arimaauto`).
* A dependent variable named `ARMA`, `ARMA#` or `sigma` (the equation names
  of `arima`, which then cannot post its results) is rejected with an error;
  the coefficients of `e(b)` are classified by equation and name, so the
  constant and regressors are never taken for ARMA terms.
* The selected row of `r(models)` holds R's likelihood and criteria at the
  posted `e(b)`, also after a fallback or an MA-inversion refit.
* The R-mode forecast variances (R's σ² and `KalmanForecast()`) are computed
  from the posted `e(b)`, so they stay consistent with it when the final
  posting falls back to `arima` or the MA polynomial is inverted (they were
  taken from the earlier Mata fit), and with option `stataml`.
  The R mode is slower than R itself (up to about 35 times on long series
  with the CSS approximation, e.g. 2 s for sunspot.year), as Mata is
  interpreted. The searches are 10–35 times faster
  than with `arima` (the bulk search of AirPassengers: 26 s instead of
  904 s). On 17 test cases (11 R datasets; stepwise, bulk, BIC, exact and
  xreg variants), the R mode selects the same model as R, and 470 of 489
  candidate models agree with R's trace (the same criterion to 0.01, or
  rejected by both); the others differ where R's `getQ0()` fails near
  non-stationarity or where the BFGS path, sensitive to rounding, ends at a
  different point.
* Option `stataml` (R mode): the candidate models are estimated by `arima`,
  each from the CSS and from Stata's default starting values (the higher
  likelihood is kept, the first fit is held with `_estimates hold`); also
  used when `arima` options are specified.
* Options `period()`, `approximation(true|false)` and `maxorder()` of the R
  mode.
* `ic(aicc)` in the default mode; `r(models)` has an AICc column and
  `r(minaicc)` is returned.
* `r(mode)` and `r(bestmodel)` (the row of the selected model in
  `r(models)`) and `r(period)` (the seasonal period of the model space, 1
  for non-seasonal models), in both modes; with option `r`, also
  `r(approximation)`, `r(d)` and `r(D)`. The replay keeps all of them.
* Options `forecast(#)` and `flevel(#)`, as in `etsauto`: forecasts of the
  best model with prediction intervals in `r(forecasts)` (columns step,
  time, mean, lower, upper) and `r(flevel)`, in both modes. The means are
  the forecasts of the dependent variable as specified: the dynamic
  forecasts of `e(depvar)` (`predict, xb dynamic()`) integrated over the
  differences of the model only, from the actual values of the dependent
  variable, so `arimaauto LD.y` forecasts `LD.y` exactly as a model of a
  generated `z = LD.y` (and `forecast(auto.arima(z))` in R) does; the
  variances σ²Σψⱼ² with the ψ weights of the ARIMA polynomial and the
  differences of the model (as R's `forecast()`); σ² is the ML estimate of
  `arima` (for ARMA models, the variances equal Stata's `predict, mse
  dynamic()`). With option `r`, the variances are those of R's `forecast()`:
  `KalmanForecast()` from the final state of R's filter (which also reflects
  the uncertainty of the state in short series), times the σ² of
  `auto.arima()` (the squared standardized residuals of R's filter,
  including the first d + D·m from its diffuse initialization, over N − k).
  Shown after the estimates and on replay; `arimaauto_r_certification.do`
  checks them against R.
* Option `nomodels`, as in `etsauto`: the table of the model space is not
  displayed (also on replay).
* The output names the row of the best model, e.g. "Best model based on
  AICc: Model 17, ARIMA(2,2,1) without constant", as `etsauto` does.
* `arimaauto_r_certification.do`: the R mode against the results of R.
* Help file: sections "R mode" and "Stored results".

## Changed
* `arimaauto` requires Stata 16 (as `etsauto`). `larimaauto.mlib` is
  compiled in Stata 16.1 (a library compiled by a newer Stata, even under
  `version 16.0`, cannot be loaded by Stata 16), and the tests pass natively
  in Stata 16.1 (Windows) and in Stata 19 (macOS). Rebuild the library with
  `mata_arimaauto.mata` in Stata 16.
* `arimaauto` restores the sort order of the data (`sortpreserve`).
* The Mata objects of the command are temporary, so `arimaauto` no longer
  overwrites the user's Mata objects `AA`, `bm` and `j`.
* The class `ARIMAAuto` stores 13 columns in `MS` (column 13: AICc).
* The Mata library is built with `size(64)`.

## Fixed
* `tsset, noquery` re-declared the data with delta 1, so a series with
  another delta (e.g. `tsset t, delta(10)`) was rejected as gapped and its
  declaration changed; `arimaauto` now reads the settings with `tsset`.
* With `by:`, the estimation sample of the R mode (and the `if` of the
  default mode) did not include the by-group, so a group could be pooled
  with the preceding ones.
* Default mode: an `if` qualifier gave an invalid expression in the class
  (`if `touse' condition`); it is now `if `touse' & (condition)`.
* The lags of a seasonal equation of `e(b)` (`ARMA#: L2.ar`) are multiples of
  the period; at period 2 the second seasonal coefficient was taken as lag 2
  (in the forecast variances and in the MA inversion of the R mode).
* Replay without unit root tests (R mode with fixed differences) failed in
  the display: an absent `r(tests)` was copied as a missing 1 × 1 matrix.
* `maxorder()` without option `r` is now an error, as `period()` and
  `approximation()`.
* The break key during an estimation by `arima` is passed on (r(1)), with
  the held estimates released, instead of being treated as a failed fit.
* The check of the number of observations for `hegy` counted all
  observations in the data, not those selected by `if` and `in`.
* The frequency and sample checks of `hegy` (yearly data, at most one year
  of quarterly or monthly observations) stopped the default mode with
  r(459) even when the seasonal test does not run, i.e. with `stationary`
  or `sarima()` (since 1.0.0); they now apply only with seasonality,
  without `sarima()` and without `stationary`.
* The unit root tests of the default mode (since 1.0.0):
  - `mode(bic)` and `mode(seq)` looked for `r(biclag)` and `r(seqlag)`,
    which `dfgls` does not return, and stopped with a conformability error
    (r(3200)); they now use `r(siclag)` and `r(optlag)`, where -1 (no
    significant lag in the sequential test) means lag 0, as `dfgls`
    suggests;
  - `maxlag(0)` and `maxlag(1)` failed in the same way for `dfgls`, which
    then returns no selected lag; lag 0 now uses `dfgls`'s own statistic
    and critical values, and `maxlag(0)` with `hegy`, which needs at least
    one lag, stops with r(198);
  - `level(99)` compared the statistics with the 5% critical values; it now
    uses the 1% ones;
  - `level()` was checked against the session's `c(level)` before the
    given value was stored, so `level(95)` failed after `set level 92`; the
    given level is now used, and a level other than 90, 95 or 99 is an
    error (r(198)) only when a test runs;
  - a sample with gaps made `hegy` or `kpss` print a message without a
    statistic and `arimaauto` fail with a conformability error; it now
    stops with r(498). A constant series, or a test that returns no
    statistic for a short series (e.g. `dfgls` on 12 or 13 quarters),
    stops with a message and r(2001);
  - `hegy(nogls)` was ignored: the option was removed together with `gls`,
    so `hegy` always detrended by GLS and could select a different D
    (e.g. D = 0 instead of D = 1 on 180 months). `nogls` now gives OLS
    detrending, as `hegy` without `gls`;
  - the critical values of `hegy` followed only the full spelling
    `det()`: with the abbreviations `d()` or `de()`, which `hegy` accepts,
    they were those of `det(seas)` whatever the deterministic terms, so
    that, e.g., `hegy(nogls d(trend))` gave D = 1 but
    `hegy(nogls det(trend))` D = 0 on 180 months. All three spellings now
    give the same critical values;
  - malformed tokens such as `hegy(gs)` or `hegy(nogs)` were taken for
    `gls` and `nogls` (in 1.2.0 development versions, `nogs` silently
    gave OLS detrending). Only `g`, `gl`, `gls` and `nog`, `nogl`, `nogls`
    are recognized now; anything else is passed to `hegy`, which rejects
    it with r(198);
  - the options of `hegy()` were searched for anywhere in the text, so
    that an argument of another option could be taken for one: e.g.
    `residuals( nogls )` gave OLS detrending and no residuals, and
    `nogls residuals( gamma )` the critical values of GLS detrending. Only
    the top-level options are read now, and the native call and the
    critical values use the same GLS/OLS setting;
  - the critical values of `hegy` were computed by the package for the
    deterministic terms it read from `det()`, which could differ from the
    terms `hegy` used: a quoted value, e.g. `det("trend")`, stopped with a
    Mata error r(3301) in 1.2.0 development versions, and a value with
    quotes inside or with a macro reference that `hegy` expands
    differently, e.g. a deferred local, could give the critical values of
    other terms (on 180 months with `nogls`, D = 0 instead of D = 1). The
    critical values are now those `hegy` computed for the test it ran
    (which `hegy` leaves in the matrix `cv`; a matrix `cv` of the user is
    restored before the critical values are read, so that it is kept even
    if a child class stops with an error). Missing critical values give
    r(2001) (they gave r(3301));
  - `dfgls` and `kpss` tested `S`*s*`.`*y* whenever the period was
    estimated, even when `hegy` gave D = 0, and *y* when `sarima()` fixed
    D = 1. They now test *y* differenced seasonally D times, with D from
    `hegy` or `sarima()`, as R's `ndiffs()` after `nsdiffs()`; the row
    names of `r(tests)` follow (e.g. `S4.y:DFGLS`);
  - the automatically selected d had no upper limit: on 21 months with
    `sarima(0 0 0 12)`, the tests gave d = 3, and the search of near-singular models such as
    ARIMA(4,3,0)(2,0,0,12) did not finish. It is now at most 2, as R's
    `ndiffs(max.d = 2)` (and option `r`); a d fixed by `arima()` is kept;
    the search above takes about two
    minutes and selects ARIMA(5,2,0)(0,0,0,12) without constant.
* Option `r`: the check for gaps in the sample tolerates rounding of the
  time variable, as `etsauto`.
* The options reach `arima`, `hegy`, `dfgls` and `kpss` unchanged (since
  1.0.0), except for those set by `arimaauto` itself. Their text was written into the Mata code, and the commands built
  from it were macro-expanded a second time, so that an apostrophe or a
  lone macro quote, e.g. `hegy(nogls det("'"))`, stopped the default mode
  with a Mata error (r(3000)), even when the seasonal test did not run
  (`stationary`, `noseasonal` or `sarima()`), and the R mode with r(132).
  The options are now passed to Mata unchanged and the commands are run
  without a second expansion: `hegy` then gives no statistic (r(2001), as
  documented), and the options of a test that does not run are ignored.
* The options set by `arimaauto` (`arima()`, `sarima()`, `ar()`, `ma()`,
  `iterate()` among the options of `arima`, `maxlag()` among those of
  `dfgls()` and `kpss()`) are removed only as whole options (since 1.0.0).
  They were removed wherever they appeared, also inside the arguments of
  other options, so that, e.g., `mlopts(diparm(sigma, label("ar(1)
  noise")))`, which `arima` accepts, stopped with r(198). Also:
  - `maxlag()` is removed in any abbreviation, `m()` to `maxlag()`, as
    `dfgls` and `kpss` accept them: `dfgls(m(2))` set the lag of DF-GLS,
    which changed the selected model (e.g. ARIMA(0,0,0) with constant
    instead of ARIMA(0,2,0) on 20 months), and `kpss(m(2))` stopped with
    r(198);
  - as in Stata's syntax, an option ends with its closing parenthesis:
    `dfgls(maxlag(2)generate(g))` lost `generate()`, and
    `dfgls(maxlag(2)notrend)` or `kpss(maxlag(2)qs)` stopped with r(198);
  - as in Stata's syntax, an option name is bound to its argument across
    blanks or tabs: `dfgls(maxlag (2))` and `hegy(nogls maxlag (2))` set
    the lag, which could change d or D (e.g. D = 0 instead of D = 1 on 180
    months), `kpss(maxlag (2))` and `hegy(mode (bic))` stopped with
    r(198), and `mar1<tab>(1,4)` in a macro fitted a hidden seasonal term;
  - only the removed options are cut out; everything else is passed byte
    for byte (the options were rejoined with single blanks, so that, e.g.,
    `vce<tab>(robust)` from a macro, which `arima` rejects, was accepted);
    blanks or tabs left alone count as no options, so that, with `r`,
    `ar(1) ma(1)` does not switch the estimation to Stata's `arima`;
  - an `arima()`, `sarima()` or `iterate()` that the syntax of `arimaauto`
    cannot read (e.g. with a tab from a macro before the parenthesis, or
    `iterate(x)`) stops with r(198), in both modes; it fell among the
    options of `arima` and was removed there, so that the search silently
    used the default orders or iteration limit;
  - `mar1()`...`mar8()` and `mma1()`...`mma8()` are ignored, as `ar()` and
    `ma()`, in both modes (with `r`, `ar()` and `ma()` reached `arima`
    too): they fitted seasonal coefficients that `r(best)` and
    `r(models)` did not report, e.g. ARIMA(0,0,0) with a hidden seasonal
    AR term under `noseasonal`.
* In the class `ARIMAAuto`, D follows the `hegy` row just added to `T`: it
  followed the first row, so that a `T` put before (as the help suggested)
  gave a wrong D. An object used again starts from the default starting
  models (it started from the model space of the earlier search, which
  could also give a wrong D), tests seasonality again (after yearly data,
  the flag `f_s` stayed 0, so that seasonality and `sarima()` were
  ignored; the effective flag is now the key `f_se`), and keeps the flags
  of earlier rows of `T` when `level` changes (they were recomputed).
* `approximation()` without `r` stops with r(198) whatever its text; a text
  with a macro reference that expanded to nothing was accepted and
  ignored, and a lone macro quote gave r(132) (since 1.1.0).
* `noconstant` removes the constant from all models. In the default mode it
  was passed to `arima` twice (r(198), so every model failed) when the
  search started without a constant, and the stepwise search switched the
  constant on again; with option `r`, it was passed to every `arima` fit
  (and selected the slower `stataml` engine), while `r(models)` and
  `r(best)` still reported models with a constant. It is now R's
  `allowmean = FALSE` and `allowdrift = FALSE` (forecast 9.0.2: the same
  model, AICc and forecasts as R on lynx, austres, WWWusage and
  USAccDeaths). The option is found among the top-level options only, so
  the arguments of other options are kept (e.g. `from( noc , skip)` with a
  matrix named `noc`), also within Stata's compound quotes, which may
  contain a lone double quote (e.g. ``label(`"5" units"')``).
* The default mode could exceed `max()` and `mmax()`: the neighbor with
  p + 1 was not limited (since 1.0.0), so the AR order could grow beyond
  the limit (e.g. ARIMA(6,0,0) with `max(1 1)`), and the starting models
  (ARIMA(2,d,2)(1,D,1), ... or the orders of `arima()` and `sarima()`, also
  in the bulk estimation) were not limited at all. All models are now
  limited by `max()` and `mmax()`, as in R.
* An invalid option of `arima` stops `arimaauto` with `arima`'s message and
  r(198), in both modes; before, every model failed, which gave r(430) (or
  r(1) in the default mode, where any return code below 200 was taken for
  the break key).
* Both searches pass `state0()`, `p0()`, `from()` and `constraints()` to
  `arima` with the candidate's actual orders and constant. A matrix that
  fits AR(2) or MA(1) is no longer rejected by a preliminary AR(1) fit.
  If the starting models reject the options, the stepwise search can try
  another order within the limits. If all attempted native models return
  r(198), the command reports the native diagnostic. With the CSS
  approximation of `r`, the search rows are CSS values, which do not use
  these options; the exact refit skips incompatible candidates. If the
  options reject every refit, the stepwise search is repeated without the
  approximation, as R's bulk search already does when its refit fails; the
  repeated search starts again from R's starting models with its own
  `maxmodels()` limit. As in R, the common offset of the CSS criteria
  comes from an ARIMA(0,d,0) fit with the same options (0 if it fails); it
  shifts all CSS criteria equally and does not change their ranking.
  The default bulk grid also retains the period supplied in `sarima()`;
  previously, candidates after an explicit start could receive period zero.
* Default mode: no specification is estimated twice, including models that
  failed, and `maxmodels()` limits the models estimated by the stepwise
  search, failures included (since 1.0.0 it limited only the bulk
  estimation); the final estimation of the selected model is not counted.
  `r(models)` therefore has at most `maxmodels()` rows. A note reports a
  search stopped at the limit. The bulk estimation removes a repeated
  explicit start before applying the limit; before, the limit could drop a
  model of the grid, and a limit above the number of models stopped with a
  Mata subscript error (r(3301), since 1.0.0). With `noseasonal`, the
  seasonal orders of `sarima()` are ignored in the starting model too, so
  that it equals the same non-seasonal model of the search; before, it was
  treated as a different model, and a search under a limit could estimate
  it twice and miss another model (since 1.0.0). They no longer count for
  the constant of the starting models either, nor, without `arima()`, as a
  start: the bulk estimation then put the default starting models before
  the grid, so that `sarima()` alone changed which models a limit kept
  (e.g. ARIMA(2,0,0) instead of ARIMA(0,0,0) with `maxmodels(1)`). With
  `stationary`, d = D = 0 for every model, as in R: the d of `arima()` and
  the D of `sarima()` are ignored; before, the starting model kept them, so
  that one search compared, e.g., ARIMA(1,2,0) with ARIMA(0,0,0) (since
  1.0.0). If every model is rejected by an `arima` option, the first rejected command
  is run once more to show `arima`'s message; it fits no model and is not
  counted. With option `r`, `maxmodels()` is R's
  `nmodels`: R's starting models (including R's repeated AR(1) start) are
  always estimated, the limit applies to the search after them, and the
  bulk search is not limited, as in R; the exact refits of the
  approximation are not counted. Where R stops with an error because the
  limit is below the number of starting models, `arimaauto` stops the
  search after them.
* The stepwise search compared the best criterion with all values of the
  other models, including their orders, so it usually stopped after the
  first iteration, and it did not stop for negative criteria (e.g. the log
  of AirPassengers). It now continues while the criterion improves, and
  models estimated in an earlier iteration are not estimated again. The
  default mode can therefore select a different (better) model than 1.1.0.

# arimaauto 1.1.0

* Better handling of the break key; better error messages for panel data
  and `hegy`; fixes in the Mata code.

# arimaauto 1.0.0

* First release (2022), with fixes for yearly data and for the `dfgls` of
  Stata 15.
