# arimaauto — Automatic ARIMA Model Selection in Stata

**arimaauto** finds the best [S]ARIMA[X] model of a time series — ARIMA(p,d,q) or multiplicative seasonal ARIMA(p,d,q)(P,D,Q)s, optionally with regressors — and posts its estimates in `e()`, as `arima` does. It has two modes:

- the **default mode**, a Stata-adjusted Hyndman–Khandakar (2008) algorithm: the orders of differencing are found by the DF-GLS and KPSS tests (d) and the HEGY test (D), and the model is selected by the LLF, AIC, SIC or AICc through a stepwise search or a bulk estimation of the model space;
- the **R mode** (option `r`), which replicates `auto.arima()` of the R package forecast with its default arguments: the seasonal strength of an STL decomposition (D), the KPSS test (d), the AICc, R's stepwise search and CSS-ML fitting, all computed in Mata.

All estimated models are returned in `r(models)` and the unit root tests in `r(tests)`, consistent with Christopher F. Baum's `arimasel`. The selection engine is the Mata class `ARIMAAuto` (library `larimaauto.mlib`), which can be extended by inheritance.

Version 1.2.0 adds the R mode and the AICc and fixes the stopping rule of the stepwise search. Its panel wrapper is [`xtarimau`](https://github.com/econcz/stata-xtarimau), its exponential smoothing sister program [`etsauto`](https://github.com/econcz/stata-etsauto), and the R counterpart in panels `panelauto()` of [rpanelauto](https://github.com/econcz/rpanelauto). Changes between versions are listed in [NEWS.md](NEWS.md).

## Contents

- [Installation](#installation)
- [How arimaauto Works](#how-arimaauto-works): [In Plain Terms](#in-plain-terms), [Notation](#notation), [Default Mode](#default-mode), [R Mode](#r-mode-option-r)
- [Examples](#examples):
  [1. Quick Example](#1-quick-example-non-seasonal-quarterly-data),
  [2. Seasonal Data with Fixed Differencing](#2-seasonal-data-with-fixed-differencing),
  [3. As auto.arima() in R](#3-as-autoarima-in-r-option-r),
  [4. Bulk Search](#4-bulk-search-nostepwise),
  [5. CSS Approximation](#5-css-approximation-approximationtrue),
  [6. Forecasts and Roots](#6-forecasts-and-roots),
  [7. Reading the Results](#7-reading-the-results),
  [8. The ARIMAAuto Class](#8-the-arimaauto-mata-class)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Correspondence with R, Python and Julia](#correspondence-with-r-python-and-julia)
- [Limitations](#limitations)
- [What's New in 1.2.0](#whats-new-in-120)
- [Citing](#citing) · [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```stata
ssc install arimaauto, replace
* the default mode also needs hegy and kpss:
net install st0453, from("http://www.stata-journal.com/software/sj16-3")
ssc install kpss, replace
```

`arimaauto` requires Stata 16 or later, as `etsauto`. The distributed `larimaauto.mlib` is compiled in Stata 16, so that it loads in Stata 16 and later; rebuild it (`do mata_arimaauto.mata`) in Stata 16, not in a newer version. The R mode (option `r`) needs neither `hegy` nor `kpss`. The development version can be installed by copying `arimaauto.ado`, `arimaauto.sthlp` and `larimaauto.mlib` from this repository to your PERSONAL directory.

The package is also available from the conda channel `ilyabolotov` (`conda install -c ilyabolotov stata-arimaauto`), which installs the files into `$CONDA_PREFIX/share/stata/ado`. Start Stata from the activated environment and enter:

```stata
local p : environment CONDA_PREFIX
adopath ++ "`p'/share/stata/ado"
mata: mata mlib index
help arimaauto
```

## How arimaauto Works

### In Plain Terms

A seasonal ARIMA model describes a time series by how many times it has to be differenced to become stationary (d regular and D seasonal differences), how the differenced series depends on its own past values (the autoregressive orders p and P) and on past shocks (the moving-average orders q and Q), and whether it has a constant. There are hundreds of candidate models; `arimaauto` chooses the orders of differencing by unit root tests and then searches the orders p, q, P and Q by an information criterion, fitting every candidate with Stata's `arima`. Its default mode is a Stata-adjusted version of the Hyndman–Khandakar (2008) algorithm; option `r` follows R's `auto.arima()` step by step.

### Notation

| Symbol | Meaning | In `arimaauto` |
|---|---|---|
| y_t, n | the series and its number of observations | *depvar*, `r(N)` |
| s | seasonal period | `sarima(…, #s)`; with `r`: `period()`; `r(period)` |
| p, d, q | non-seasonal AR order, differences, MA order | columns AR, MA of `r(models)`; `r(d)` |
| P, D, Q | seasonal AR order, differences, MA order | columns MAR, MMA; `r(D)` |
| c | constant (mean if d + D = 0, drift if d + D = 1) | column const |
| L, k | log likelihood, number of parameters | LLF; `r(np)` |
| AIC, SIC (BIC), AICc | −2L + 2k; −2L + k log n; AIC + 2k(k+1)/(n−k−1) | columns AIC, SIC, AICc |

### Default Mode

1. **Differencing.** d is increased, up to 2 as in R, while DF-GLS does not reject a unit root, with a KPSS check against overdifferencing; D is set by the HEGY t-test at the Nyquist frequency (t_S/2). `arima()` and `sarima()` fix d and D; with `stationary`, d = D = 0, and the HEGY test runs only with seasonality, without `sarima()` and without `stationary`. The tests of d use the series differenced seasonally D times.
2. **Starting models.** ARIMA(2,d,2)(1,D,1), (0,d,0)(0,D,0), (1,d,0)(1,D,0) and (0,d,1)(0,D,1); with a constant if d + D ≤ 1.
3. **Stepwise search.** Around the best model, 13 neighbors are estimated: p, q, P or Q ± 1; p and q ± 1 together; P and Q ± 1 together; the constant switched (not with `noconstant`). The search continues while the criterion improves; no model is estimated twice, failures included, and `maxmodels()` limits the models estimated by the search (the final estimation of the selected model is not counted). With `nostepwise`, all combinations of p, q ≤ 5 and P, Q ≤ 2 are estimated (`maxmodels()` limits the number of distinct models, an explicit starting model included).
4. **Admissibility.** A model is kept if it converges and every inverse root of its AR and MA polynomials is at most 1/1.001 (`invroot()`).

### R Mode (Option `r`)

| Step | Default mode | Option `r` (R's `auto.arima()`) |
|---|---|---|
| D | HEGY t_S/2 | seasonal strength of STL > 0.64 (`nsdiffs`), tested if n > 2s |
| d | DF-GLS and KPSS | KPSS with a constant at 5%, lag trunc(3√n/13) (`ndiffs`), on the seasonally differenced series and on the residuals of the regression on the regressors |
| criterion | AIC | AICc |
| constant | in the starting models if d + D ≤ 1, switched on and off in the search | only if d + D ≤ 1 (a drift if d + D = 1), switched on and off in the search |
| starting models | four | (2,d,2)(1,D,1), (0,d,0)(0,D,0), (1,d,0)(1,D,0), (0,d,1)(0,D,1) and (0,d,0)(0,D,0) without a constant |
| search | all neighbors of the best model | R's sequence of neighbors, moving to the first improvement, at most 94 models |
| limits | p, q ≤ 5; P, Q ≤ 2 | also p, q ≤ n/3; P, Q ≤ n/(3s); p, q < s in seasonal models |
| roots | inverse roots ≤ 1/1.001 | roots ≥ 1.01 |
| fitting | ML by `arima` | R's `arima(method = "CSS-ML")` ported to Mata (CSS, then ML with R's AR transformation and BFGS); CSS for the search and ML for the best models if n > 150 or s > 12 (`approximation()`) |

The candidate models are estimated in Mata as `stats::arima()` does: the CSS objective, R's transformation of the AR parameters, the exact likelihood by the Kalman filter, `optim()`'s BFGS with its numerical gradient and hessian, and the rejections of `myarima()`. Only the selected model is estimated by `arima`, so that its results are in `e()`. This is 10–35 times faster than estimating every candidate by `arima` (the bulk search of AirPassengers takes 26 s), and 96% of all candidate models have the same criterion as in R's trace; the others differ where R's `getQ0()` fails near non-stationarity or where the BFGS path, sensitive to rounding, ends at a different point. Option `stataml` estimates the candidates by `arima` instead (from the CSS and the default starting values). The MA polynomials of the final model are reported in invertible form, as R's `arima()` does.

## Examples

### 1. Quick Example: Non-Seasonal Quarterly Data

```stata
sysuse gnp96, clear
arimaauto gnp96, noseasonal
```

```text
Unit root tests:

             |  unit root |  lags |      Stat    1% crit    5% crit   10% crit
-------------+------------+-------+-------------------------------------------
gnp96        |            |       |
       DFGLS |          1 |     2 | -0.611386  -3.529600  -2.966959  -2.678053
        KPSS |          1 |     2 |  0.884417   0.216000   0.146000   0.119000
D.gnp96      |            |       |
       DFGLS |          0 |     1 | -5.629783  -3.530800  -2.979746  -2.689645
        KPSS |          0 |     1 |  0.095649   0.216000   0.146000   0.119000

Model space:

             |   AR    MA   MAR   MMA  const |       LLF        AIC        SIC       AICc
-------------+-------------------------------+-------------------------------------------
      Model1 |    2     2     0     0      1 | -733.7056  1479.4111  1497.1037  1480.0380
      Model2 |    0     0     0     0      1 | -746.8914  1497.7829  1503.6804  1497.8698
      Model3 |    1     0     0     0      1 | -735.9544  1477.9088  1486.7551  1478.0840
      Model4 |    0     1     0     0      1 | -739.3259  1484.6519  1493.4981  1484.8270
      Model5 |    1     0     0     0      0 | -748.7779  1501.5557  1507.4532  1501.6427
      Model6 |    1     1     0     0      1 | -733.9584  1475.9168  1487.7118  1476.2109
      Model7 |    2     0     0     0      1 | -733.8424  1475.6849  1487.4799  1475.9790
      Model8 |    2     1     0     0      1 | -733.8364  1477.6729  1492.4167  1478.1173
      Model9 |    2     0     0     0      0 | -741.9137  1489.8275  1498.6737  1490.0026
     Model10 |    3     0     0     0      1 | -733.8403  1477.6807  1492.4245  1478.1251
     Model11 |    3     1     0     0      1 | -733.7450  1479.4899  1497.1825  1480.1168

Max LLF:  Model 1
Min AIC:  Model 7
Min SIC:  Model 3
Min AICc: Model 7

Best model based on AIC: Model 7, ARIMA(2,1,0) with constant

ARIMA regression
...
     D.gnp96 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
       _cons |   42.67828   7.397533     5.77   0.000     28.17938    57.17718
          ar |
         L1. |   .3113499   .0869899     3.58   0.000     .1408528     .481847
         L2. |   .1732042   .0810522     2.14   0.033     .0143448    .3320636
      /sigma |    44.0321   2.307224    19.08   0.000     39.51002    48.55417
```

DF-GLS does not reject a unit root in `gnp96` and KPSS rejects stationarity, so d = 1. The search starts from Models 1–4, moves to ARIMA(1,1,1) (Model 6) and then to ARIMA(2,1,0) (Model 7), whose neighbors (Models 8–11) do not improve the AIC.

### 2. Seasonal Data with Fixed Differencing

```stata
webuse air2, clear
arimaauto air, sarima(0,1,0,12) ic(aicc)
```

```text
Model space:

             |   AR    MA   MAR   MMA  const |       LLF        AIC        SIC       AICc
-------------+-------------------------------+-------------------------------------------
      Model1 |    2     2     0     0      1 | -507.0436  1026.0872  1043.3840  1026.7592
      Model2 |    0     0     0     0      1 | -565.7702  1135.5405  1141.3061  1135.6335
...
     Model13 |    3     2     0     0      1 | -503.9754  1021.9508  1042.1305  1022.8541
     Model14 |    3     1     0     0      1 | -507.1788  1026.3575  1043.6543  1027.0295

Best model based on AICc: Model 13, ARIMA(3,0,2)(0,1,0,12) with constant
...
     S12.air | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
          ar |
         L1. |  -.9444301   .1669672    -5.66   0.000     -1.27168   -.6171805
```

`sarima(0,1,0,12)` fixes D = 1 and the period 12; the tests of d, applied to S12.air, find d = 0; the best model by the AICc is ARIMA(3,0,2)(0,1,0,12) with constant.

### 3. As auto.arima() in R (Option `r`)

```stata
webuse air2, clear
arimaauto air, r period(12)
display r(best)
```

```text
 Fitting models:

 ARIMA(2,1,2)(1,1,1)[12] : 1020.959606
 ARIMA(0,1,0)(0,1,0)[12] : 1031.539116
 ARIMA(1,1,0)(1,1,0)[12] : 1020.582345
 ARIMA(0,1,1)(0,1,1)[12] : 1021.191945
 ARIMA(1,1,0)(0,1,0)[12] : 1020.487595
...
 ARIMA(2,1,1)(0,1,0)[12] : 1018.165521
...
 Best model: ARIMA(2,1,1)(0,1,0)[12]

ARIMA(2,1,1)(0,1,0,12) without constant
```

The same model, AICc (1018.17) and log likelihood (−504.92) as in R:

```r
forecast::auto.arima(AirPassengers)
#> ARIMA(2,1,1)(0,1,0)[12]
#> sigma^2 = 132.3:  log likelihood = -504.92
#> AIC=1017.85   AICc=1018.17   BIC=1029.35
```

The trace lists every model with its criterion, as `auto.arima(trace = TRUE)`; `Inf` marks a model rejected by the root check or by a non-stationary CSS fit.

### 4. Bulk Search (`nostepwise`)

```stata
arimaauto air, r period(12) nostepwise ic(aic)
display r(best)             // ARIMA(2,1,1)(2,1,0,12) without constant, LLF -502.8292
```

```r
forecast::auto.arima(AirPassengers, stepwise = FALSE, ic = "aic")
#> ARIMA(2,1,1)(2,1,0)[12],  log likelihood = -502.83
```

In the default mode, `nostepwise maxmodels(15)` estimates the first 15 models of the bulk model space.

### 5. CSS Approximation (`approximation(true)`)

```stata
sysuse gnp96, clear
arimaauto gnp96, r                       // ARIMA(2,2,1), LLF -730.2281
arimaauto gnp96, r approximation(true)   // ARIMA(1,2,1), LLF -731.7389
```

With the approximation (R's default for n > 150 or s > 12), the search ranks the models by their CSS criteria and refits the best ones by ML; as in R, it can select a different model than the exact search.

### 6. Forecasts and Roots

The best model is posted in `e()`, so all `arima` postestimation commands work:

```stata
webuse air2, clear
arimaauto air, r period(12)
estat aroots, nograph
tsappend, add(12)
predict double fc, y dynamic(145)
```

For forecasts with prediction intervals as in R's `forecast()`, use the `forecast(#)` option (`flevel(#)` sets the level; the data are not changed):

```stata
arimaauto air, r period(12) forecast(12) nomodels
matrix list r(forecasts)
```

```text
Best model based on AICc: Model 11, ARIMA(2,1,1)(0,1,0,12) without constant
...
Forecasts (95% prediction intervals):
             |         step          time          mean         lower         upper
-------------+---------------------------------------------------------------------
          r1 |            1           145       445.635       423.088       468.182
          r2 |            2           146       420.395       393.936       446.854
          r3 |            3           147       449.198       419.497       478.899
...
         r12 |           12           156       465.507       427.783       503.231
```

R gives `forecast(auto.arima(AirPassengers), h = 12)`: 445.635 [423.085, 468.185] for the first month. The means are the dynamic forecasts of `e(depvar)` (`predict, xb dynamic()`) integrated over the differences of the model only, from the actual values of the dependent variable, so `arimaauto LD.y` forecasts `LD.y` exactly as a model of a generated `z = LD.y` does; the variances are those of R's `forecast()` with `r` (`KalmanForecast()` from the final state of R's filter, times the σ² of `auto.arima()`) and, in the default mode, the ψ weights of the ARIMA polynomial and the differences of the model with the ML σ² of `arima` (as `predict, mse`). The panel version is the `forecast()` option of [`xtarimau`](https://github.com/econcz/stata-xtarimau).

### 7. Reading the Results

```stata
sysuse gnp96, clear
arimaauto gnp96, r
return list
matrix list r(models)
```

```text
scalars:
          r(bestmodel) =  17
             r(period) =  4
                  r(D) =  0
                  r(d) =  2
...
macros:
      r(approximation) : "false"
               r(mode) : "r"
            r(icarima) : "aicc"
            r(ictests) : "kpss"
               r(best) : "ARIMA(2,2,1) without constant"

matrices:
             r(models) :  25 x 10
              r(tests) :  4 x 6
```

`r(models)` has one row per estimated model: AR, MA, MAR, MMA, const, LLF, AIC, SIC, AICc (and, with `r`, approx: 1 for a CSS criterion); `r(bestmodel)` is the row of the selected model. `r(minaic)`, `r(minsic)`, `r(minaicc)` and `r(maxllf)` give the rows of the best models by each criterion.

### 8. The ARIMAAuto Mata Class

The default mode is an interface for the Mata class `ARIMAAuto`, which stores its settings and results in an associative array:

```stata
sysuse gnp96, clear
mata: AA = ARIMAAuto()
mata: AA.put("varlist", "gnp96")
mata: AA.put("MS", ("", ""))          // the default model space
mata: AA.start()
mata: AA.get("MS")                    // all models: p d q P D Q s const maxroot LLF AIC SIC AICc
mata: mata drop AA
```

See `mata_arimaauto_certification.do` and the Remarks of `help arimaauto`.

## User Reference

```text
arimaauto [varlist] [if] [in] [iweight] [, options]
```

| Option | Meaning |
|---|---|
| `ic(llf\|aic\|sic\|aicc)` | selection criterion (default `aic`; with `r`: `aicc`, `aic` or `bic`, default `aicc`) |
| `stationary`, `noseasonal`, `nostepwise` | restrict to d = D = 0, to non-seasonal models; bulk estimation |
| `r` | replicate `auto.arima()` of the R package forecast |
| `period(#)`, `approximation(true\|false)`, `maxorder(#)` | with `r`: the period (R's `frequency()`), the CSS approximation, the maximum p + q + P + Q of the bulk search |
| `stataml` | with `r`: estimate the candidates by `arima` (slower; used automatically with `arima` options) |
| `level(#)`, `mode(maic\|bic\|seq)` | level (90, 95 or 99) and lag criterion of the unit root tests |
| `hegy()`, `dfgls()`, `kpss()`, `arima()` (options) | options passed to `hegy`, `dfgls`, `kpss` and `arima` |
| `arima(#p,#d,#q)`, `sarima(#P,#D,#Q,#s)` | fixed orders of differencing and starting orders |
| `noconstant` | all models without a constant (with `r`: R's `allowmean = FALSE, allowdrift = FALSE`) |
| `max(numlist)`, `mmax(numlist)` | limits of p, q and of P, Q (default 5 5 and 2 2) |
| `invroot(real)`, `maxlag(#)`, `maxmodels(#)`, `iterate(#)` | root limit, lags of the tests, number of models, iterations |
| `trace(#)` | display the tests (1) and the `arima` output (2) |
| `forecast(#)`, `flevel(#)` | forecasts of the best model with prediction intervals in `r(forecasts)`, as in `etsauto` |
| `nomodels` | do not display the table of all models (also on replay), as in `etsauto` |

Stored results: the estimates of the best model in `e()`; scalars `r(maxllf)`, `r(minaic)`, `r(minsic)`, `r(minaicc)`, `r(bestmodel)`, `r(N)`, `r(np)`, `r(period)`, `r(flevel)`, and with `r` also `r(d)`, `r(D)`; macros `r(best)`, `r(mode)`, `r(ictests)`, `r(icarima)`, `r(approximation)`; matrices `r(models)`, `r(tests)`, `r(forecasts)`, hidden `r(limits)`.

## Warnings and Troubleshooting

| Message | Cause and remedy |
|---|---|
| *hegy not found; click to install …*, *kpss not found; install from SSC* | the default mode needs `hegy` and `kpss`; install them or use option `r`. |
| *command may not be used with panel data* | use `xtarimau` for panels. |
| *hegy must be used with monthly or quarterly data* | the seasonal test of the default mode, which runs only with seasonality, without `sarima()` and without `stationary`; use `noseasonal`, `stationary`, `sarima()` or option `r` with `period()`. |
| *the sample of … has gaps* | the unit root tests of the default mode need a sample without gaps (r(498)); restrict the sample, or use `arima()` and `sarima()`, or `stationary`. |
| *… is constant in the sample*, *… returned no test statistic* | the unit root tests are undefined for a constant series or returned no statistic for a short one (r(2001)); use `arima()` and `sarima()`, `stationary` or a longer series. |
| *level(#) cannot be used with the unit root tests*, *maxlag(0) cannot be used with hegy* | the critical values exist at 90, 95 and 99 only, and `hegy` needs at least one lag (r(198)). |
| *option r requires a contiguous series without gaps …* | restrict the sample with `if`/`in` or fill the gaps. |
| *weights not allowed with option r*, *option …() requires option r* | weights only in the default mode; `period()`, `approximation()` and `maxorder()` only with `r`. |
| *ic must be aicc, aic or bic with option r* | `llf` and `sic` are not criteria of `auto.arima()` (use `bic`). |
| *no suitable ARIMA model found*, *convergence failure or at least one eigenvalue is at least …* | every model failed or was rejected by the root check; relax `invroot()`, raise `iterate()` or fix the orders. |
| *the series is constant; no ARIMA model to select* | nothing to select. |
| *convergence not achieved* (from `arima`) | a candidate model did not converge; it is skipped. |

The bulk search (`nostepwise`) of seasonal models estimates up to 324 models; use `maxmodels()`. With option `r` and `trace(1)`, every model is listed with its criterion (`Inf` for a rejected model), as `auto.arima(trace = TRUE)`.

## Correspondence with R, Python and Julia

The Python package [pypanelauto](https://github.com/econcz/pypanelauto) and the Julia package [PanelAuto.jl](https://github.com/econcz/PanelAuto.jl) port R's `auto.arima()` with R's own optimizer, so their AICc equals R's to 10⁻⁷. Option `r` of `arimaauto` ports R's estimation to Mata and agrees with R to about 10⁻⁶ (AirPassengers: AICc 1018.1652 in R, Python, Julia and Stata).

With option `r`, `arimaauto` selects the same model as `forecast::auto.arima()` (forecast 9.0.2) on 19 R datasets (AirPassengers, its log, UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop, Nile, LakeHuron, co2, JohnsonJohnson, nhtemp, BJsales, wineind, woolyrnq), with the AICc within 10⁻⁵, the forecasts and the widths of the 80% and 95% intervals within 4·10⁻⁵ (relative) and the ARMA coefficients within 4·10⁻⁵ (absolute) of R's. The variants tested include:

| Case | R and Stata |
|---|---|
| AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop | the same model and constant |
| WWWusage and UKgas with `stepwise = FALSE` (`nostepwise`) | the same model |
| lynx with `ic = "bic"` (`ic(bic)`) | the same model |
| a regression with ARIMA errors (`xreg`, *indepvars*) | the same model and coefficients |
| nottem with `approximation = FALSE` | the same model |

These results are asserted by `arimaauto_r_certification.do`. A model where `arima` and R's `optim()` end at different local maxima may still be ranked differently. In panels, `xtarimau y, r` corresponds to `rpanelauto::panelauto()`.

## Limitations

- The default mode is not `auto.arima()`: its tests and search differ by design (see the table above).
- With `r`, weights are not allowed, the sample must be a contiguous series without gaps, and `hegy()`, `dfgls()`, `kpss()`, `mode()`, `maxlag()` and `level()` are ignored.
- The default mode estimates every candidate by `arima`, so its bulk estimation of seasonal models is slow (324 models by default); use `maxmodels()`. The R mode estimates the candidates in Mata.

## What's New in 1.2.0

- Option `r` (R mode) with `period()`, `approximation()` and `maxorder()`.
- `ic(aicc)` and an AICc column in `r(models)`.
- The stepwise search of the default mode continues while the criterion improves (it stopped after the first iteration in 1.1.0, or looped for negative criteria).
- Temporary Mata objects: `arimaauto` no longer overwrites the user's `AA`, `bm` and `j`.
- Options `forecast(#)`, `flevel(#)` and `nomodels`; `r(bestmodel)` and `r(period)` in both modes.
- `noconstant` removes the constant from all models, also in the search (with `r`: R's `allowmean = FALSE, allowdrift = FALSE`).
- The default mode respects `max()` and `mmax()` for every model (the starting models and one neighbor were not limited); an invalid `arima` option stops with r(198).
- In both modes `state0()` and `p0()` are checked for each candidate. A two-element state vector or a 2×2 covariance matrix is valid for AR(2) and MA(1); an incompatible AR(1) does not stop the search. With the CSS approximation of `r`, `r(models)` shows CSS values, which do not use these options; the exact refit skips incompatible candidates, and if the options reject every refit, the search is repeated without the approximation (from R's starting models, with its own `maxmodels()` limit). As in R, the common offset of the CSS criteria comes from an ARIMA(0,d,0) fit with the same options (0 if it fails), so the options can shift all CSS criteria equally without changing their ranking.
- With `noseasonal`, the seasonal orders of `sarima()` are ignored in the starting model too, so a search under `maxmodels()` cannot estimate the same model twice; `sarima()` alone is no start either, so it no longer changes which models of the bulk grid a limit keeps.
- With `stationary`, d = D = 0 for every model, as in R: the d of `arima()` and the D of `sarima()` are ignored (the starting model kept them, so that one search mixed, e.g., ARIMA(1,2,0) and ARIMA(0,0,0)).
- The frequency and sample checks of `hegy` apply only when the seasonal test runs, so `stationary` or `sarima()` work with yearly data and short quarterly or monthly series.
- The unit root tests: `mode(bic)` and `mode(seq)` use the lags selected by `dfgls` (both stopped with a conformability error), `maxlag(0)` and `maxlag(1)` work, `level(99)` uses the 1% critical values (it used the 5% ones), an explicit `level()` is used even if `c(level)` is not 90, 95 or 99, and a sample with gaps, a constant series or a test without a statistic stops with a message (r(498) or r(2001)).
- `hegy(nogls)` detrends by OLS (it was ignored), and the tests of d use the series differenced seasonally D times, with D from `hegy` or `sarima()` (they used the seasonal difference whenever the period was estimated, even with D = 0, and never with `sarima()`). The critical values of `hegy` also follow the abbreviations `d()` and `de()` of `det()` (they gave those of `det(seas)`), and malformed tokens such as `gs` or `nogs` are left to `hegy`, which rejects them (they were taken for `gls` and `nogls`). Only the top-level options of `hegy()` are read, so that an argument such as `residuals( nogls )` is no longer taken for an option, and the native call and the critical values use the same GLS/OLS setting. The critical values are those `hegy` computed for its test (the package computed them for the terms it read from `det()`, which could differ, e.g. with quotes or a macro reference in the value, and stopped with r(3301) for `det("trend")`). The automatically selected d is at most 2, as in R (it had no limit, so that 21 months gave d = 3 and a search that did not finish).
- In the default mode, no model is estimated twice (failures included), and `maxmodels()` limits every model estimated by the search, so `r(models)` has at most `maxmodels()` rows. If every model is rejected by an `arima` option, the first rejected command is run once more to show `arima`'s message (it fits no model and is not counted). With `r`, `maxmodels()` is R's `nmodels`: the starting models are always estimated and the limit applies to the search after them; the exact refits of the approximation are not counted, and where R stops with an error because the limit is below the number of starting models, `arimaauto` stops the search after them.
- The options reach `arima`, `hegy`, `dfgls` and `kpss` unchanged, except for those set by `arimaauto`, which are removed only as whole options: an apostrophe or a lone macro quote, e.g. `hegy(nogls det("'"))`, stopped with a Mata error (r(3000)), also when the seasonal test did not run, and the R mode with r(132); a label such as `"ar(1) noise"` in `mlopts()` stopped with r(198). `approximation()` without `r` stops with r(198) whatever its text. `maxlag()` of `dfgls()` and `kpss()` is removed in any abbreviation (`dfgls(m(2))` set the lag and could change the model), options written without a space (`maxlag(2)generate(g)`) are read as two options, an option name followed by blanks or a tab (`maxlag (2)`) is read as one option, and `mar1()`...`mar8()`, `mma1()`...`mma8()` are ignored in both modes, as `ar()` and `ma()` (they fitted seasonal coefficients that `r(best)` did not report). Missing critical values of `hegy` give r(2001). Everything else is passed byte for byte (blanks left alone count as no option), and an `arima()`, `sarima()` or `iterate()` that `arimaauto` cannot read (e.g. a tab from a macro before the parenthesis, or `iterate(x)`) stops with r(198) instead of being ignored.
- In the Mata class `ARIMAAuto`, D follows the `hegy` row just added to `T`; an object used again starts from the default starting models and tests seasonality again (the key `f_s` keeps the user's setting, `f_se` the effective one), and a new `level` keeps the flags of earlier rows of `T`.

See [NEWS.md](NEWS.md) for all changes.

## Citing

Bolotov, I. (2022). ARIMAAUTO: Stata module to find the best ARIMA model with the help of a Stata-adjusted Hyndman-Khandakar (2008) algorithm. <https://ideas.repec.org/c/boc/bocode/s459043.html>

## Acknowledgements

The R mode of version 1.2.0 — code, tests and documentation — was prepared with the assistance of Claude (Anthropic), an AI assistant.

## Bibliography

- del Barrio Castro, T., Osborn, D. R., & Taylor, A. M. R. (2016). The performance of lag selection and detrending methods for HEGY seasonal unit root tests. *Econometric Reviews*, 35, 122–168.
- Hylleberg, S., Engle, R. F., Granger, C. W. J., & Yoo, B. S. (1990). Seasonal integration and cointegration. *Journal of Econometrics*, 44, 215–238.
- Hyndman, R. J., & Khandakar, Y. (2008). Automatic time series forecasting: the forecast package for R. *Journal of Statistical Software*, 27(3), 1–22.
- Kwiatkowski, D., Phillips, P. C. B., Schmidt, P., & Shin, Y. (1992). Testing the null hypothesis of stationarity against the alternative of a unit root. *Journal of Econometrics*, 54, 159–178.
- Schwert, G. W. (1989). Tests for unit roots: A Monte Carlo investigation. *Journal of Business and Economic Statistics*, 7, 147–159.

## License

MIT © Ilya Bolotov. See [LICENSE](LICENSE).
