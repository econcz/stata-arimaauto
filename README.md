# arimaauto

Automatic selection of the best \[S\]ARIMA\[X\] model with a Stata-adjusted Hyndman-Khandakar (2008) algorithm or as `auto.arima()` of the R package **forecast**, through a stepwise search or a bulk estimation of the model space.

[SSC](https://ideas.repec.org/c/boc/bocode/s459043.html) · [Conda](https://anaconda.org/ilyabolotov/stata-arimaauto) · [Releases](https://github.com/econcz/stata-arimaauto/releases) · [License](#license)

This page is the help file of the command (`help arimaauto` in Stata). Underlined letters in the names of options are the shortest abbreviation.

## Contents

[Installation](#installation) · [Requirements](#requirements) · [Syntax](#syntax) · [Description](#description) · [Methods](#methods) · [Postestimation](#postestimation) · [Remarks](#remarks) · [Examples](#examples) · [Stored results](#stored-results) · [Warnings and troubleshooting](#warnings-and-troubleshooting) · [Limitations](#limitations) · [What's new in version 1.3.0](#whats-new-in-version-130) · [What's new in version 1.2.0](#whats-new-in-version-120) · [What's new in version 1.1.0](#whats-new-in-version-110) · [Author](#author) · [References](#references) · [License](#license)

## Installation

From SSC, in Stata:

```stata
ssc install arimaauto, replace
```

From Conda, in a terminal:

```sh
conda install -c ilyabolotov stata-arimaauto
```

Then add the folder of the package to the search path of Stata, with the path of the Conda environment in place of `prefix`:

```stata
adopath ++ "prefix/share/stata/ado"
```

Or copy the files of the [latest release](https://github.com/econcz/stata-arimaauto/releases/latest) into a folder on the `adopath`, e.g., the PERSONAL folder. The version on SSC can be older than the one here.

## Requirements

Stata 16 or later. The Mata library **larimaauto.mlib** is compiled in Stata 16, so that it loads in Stata 16 and later.

The default mode uses two community-contributed unit root tests:

- **hegy**: the Hylleberg et al. (1990) seasonal unit root tests with OLS and GLS detrending (Rodrigues and Taylor 2007) and lag-length selection by the MAIC, AIC, BIC and the sequential method, by Tomás del Barrio Castro, Andrii Bodnar and Andreu Sansó, University of the Balearic Islands, Palma, Spain;
- **kpss**: the Kwiatkowski et al. (1992) test for stationarity of a time series, by Christopher F. Baum, Boston College, USA.

The R mode (option `r`) needs neither package: it computes its tests in Mata.

## Syntax

<pre><b>arimaauto</b> [<i>varlist</i>] [<i>if</i>] [<i>in</i>] [<i>weight</i>] [<b>,</b> <i>options</i>]</pre>

<pre><b>arimaauto</b> [<b>,</b> <b><ins>nomod</ins></b><b>els</b>]</pre>

The second form replays the results of the last `arimaauto`.

| Option | Description |
|:---|:---|
| **Model selection** | |
| <code>ic(<i>string</i>)</code> | Selection criterion: **llf** – the largest log likelihood; **aic**, **sic** or **aicc** – the smallest AIC, SIC (BIC) or corrected AIC (default **aic**). With `r`: **aicc**, **aic** or **bic** (**sic** is a synonym) (default **aicc**). |
| <code><ins>stat</ins>ionary</code> | Limit the model space to stationary models ARIMA(*p*,0,*q*)(*P*,0,*Q*), so that *d* and *D* are not tested; as in R, the *d* of `arima()` and the *D* of `sarima()` are then ignored. |
| <code><ins>noseas</ins>onal</code> | Limit the model space to non-seasonal models ARIMA(*p*,*d*,*q*), so that *D* is not tested; the seasonal orders of `sarima()` are then ignored. |
| <code><ins>nostep</ins>wise</code> | Estimate the whole model space (bulk estimation) instead of the stepwise search. |
| **R mode** | |
| `r` | Replicate `auto.arima()` of the R package **forecast** (version 9.1.0) with its default arguments instead of the Stata-adjusted algorithm; see [R mode](#methods). |
| <code><ins>per</ins>iod(<i>#</i>)</code> | With `r`: the seasonal period, R's `frequency()` (default **4** for quarterly, **12** for monthly, **2** for half-yearly, **52** for weekly and **1** for other data). |
| <code><ins>approx</ins>imation(<i>true&#124;false</i>)</code> | With `r`: select the model with conditional sum-of-squares (CSS) approximations of the criteria and refit the best models by maximum likelihood (ML) (default **true** for more than 150 observations or a period above 12). |
| `stataml` | With `r`: estimate the candidate models with `[TS] arima`, each from the CSS and from the default starting values, instead of the Mata port of R's estimation (slower). It is also used when *arima_options* are specified. |
| <code><ins>maxo</ins>rder(<i>#</i>)</code> | With `r` and `nostepwise`: maximum of *p*+*q*+*P*+*Q* (default **5**). |
| <code><ins>mis</ins>sing</code> | With `r`: use all periods from the first value of *depvar*, as R, also those with missing values at the end; the forecasts begin after them. |
| **Unit root tests (default mode)** | |
| <code><ins>l</ins>evel(<i>#</i>)</code> | Confidence level of the tests: **90**, **95** or **99**, the levels of the critical values of `hegy` (default `c(level)`); another level is an error only when a test runs. |
| <code><ins>m</ins>ode(<i>string</i>)</code> | Lag selection of the tests: **maic**, **bic** or **seq** (default **maic**), i.e. the lag of `[TS] dfgls` by the modified AIC, the SIC or Ng and Perron's sequential t test (lag 0 if no lag is significant). |
| <code><ins>maxl</ins>ag(<i>#</i>)</code> | Maximum lag order of the tests (default: the Schwert (1989) formula); `hegy` needs at least **1**. |
| <code>hegy(<i>options</i>)</code> | Options passed to `hegy`, except `mode()` and `maxlag()`, which are ignored; GLS detrending is the default (<code><ins>g</ins>ls</code>), and <code><ins>nog</ins>ls</code> detrends by OLS. |
| <code>dfgls(<i>options</i>)</code> | Options passed to `[TS] dfgls`, except `maxlag()` (in any abbreviation, `m()` to `maxlag()`), which is ignored. |
| <code>kpss(<i>options</i>)</code> | Options passed to `kpss`, except `maxlag()` (in any abbreviation), which is ignored; the statistic is read at the lag selected by `[TS] dfgls`, so that with `auto`, which returns statistics only up to its own bandwidth, a missing statistic stops the command with r(2001). |
| **Model specification** | |
| <code>arima(<i>#p #d #q</i>)</code> | Fix *d* (it is not tested; 0 with `stationary`) and start the search at *p* and *q*. |
| <code>sarima(<i>#P #D #Q #s</i>)</code> | Fix *D* and the seasonal period *s* (*D* is not tested; 0 with `stationary`) and start the search at *P* and *Q*. |
| <code><ins>nocons</ins>tant</code> | Estimate all models without a constant (with `r`: R's `allowmean = FALSE` and `allowdrift = FALSE`). |
| *arima_options* | Other options of `[TS] arima`, passed to every estimation, except `ar()`, `ma()`, `mar1()`...`mar8()`, `mma1()`...`mma8()` and `iterate()`, which are ignored in both modes (the orders are set by the search). As in Stata's syntax, an option ends with its closing parenthesis, e.g. `maxlag(2)generate(g)` is two options, and an option name is bound to its argument across blanks, e.g. `maxlag (2)` is `maxlag(2)`. Everything else is passed byte for byte (blanks left alone count as no option). An `arima()`, `sarima()` or `iterate()` that `arimaauto` cannot read, e.g. with a tab from a macro before the parenthesis or `iterate(x)`, stops with r(198). A matrix in `state0()` or `p0()` must fit the state dimension of the candidate. For example, a two-element column vector fits AR(2) and MA(1), but not AR(1). The search skips incompatible candidates. With `r` and R's CSS approximation, `r(models)` holds the CSS values, which do not use these options except through R's common offset of the criteria (see *R mode* below); the exact refit skips incompatible candidates. If the options reject every refit, the search is repeated without the approximation, as a new search with R's starting models and its own `maxmodels()` limit, as R repeats its bulk search. |
| **Limits** | |
| <code>max(<i>numlist</i>)</code> | Maximum *p* and *q* (default **5 5**). |
| <code>mmax(<i>numlist</i>)</code> | Maximum *P* and *Q* (default **2 2**). |
| <code><ins>invr</ins>oot(<i>real</i>)</code> | Maximum modulus of the inverse roots of the AR and MA polynomials (`estat aroots`) (default **1/1.001**; with `r`: **1/1.01**). |
| <code><ins>maxm</ins>odels(<i>#</i>)</code> | Maximum number of models estimated by the search, failures included (default: unlimited; with `r`: **94**, R's `nmodels`, after R's starting models). |
| <code><ins>iter</ins>ate(<i>#</i>)</code> | Maximum number of iterations of each estimation (default **100**; with `r`: of the BFGS, R's `maxit`). |
| **Forecasts** | |
| <code><ins>for</ins>ecast(<i>#</i>)</code> | Forecast the best model *#* periods ahead, with prediction intervals, in `r(forecasts)`, as [`etsauto`](https://github.com/econcz/stata-etsauto) does (default **0**). |
| <code><ins>fl</ins>evel(<i>#</i>)</code> | Level of the prediction intervals (default `c(level)`). |
| **Reporting** | |
| <code>trace(<i>#</i>)</code> | **1** – display the unit root tests (with `r`: list each model with its criterion as it is fitted, as R's `trace = TRUE`); **2** – also display the output of `arima` (default **0**). |
| <code><ins>nomod</ins>els</code> | Do not display the table of all estimated models, as [`etsauto`](https://github.com/econcz/stata-etsauto); they are still returned in `r(models)`. Also allowed on replay. |

The data must be declared as time series with `tsset`; for panel data, see [`xtarimau`](https://github.com/econcz/stata-xtarimau). With `r`, the sample must be a contiguous series without gaps in time (see `tsfill`); missing values within it are allowed.

*depvar* and *indepvars* may contain time-series operators; see `tsvarlist`. *depvar* may not be named `ARMA`, `ARMA`<i>#</i> or `sigma`, the equation names of `arima`.

`by`, `collect`, `fp`, `rolling`, `statsby` and `xi` are allowed; see `prefix`.

`iweight`s are allowed in the default mode; see `weight`.

See [**Postestimation**](#postestimation) for features available after estimation.

## Description

`arimaauto` finds the best ARIMA(*p*,*d*,*q*) or multiplicative seasonal ARIMA(*p*,*d*,*q*)(*P*,*D*,*Q*)*s* model of a time series, optionally with regressors (ARIMAX), and posts its estimates in `e()`, as `[TS] arima` does. It is an estimation command built on `arima`: all estimated models are returned in `r(models)` and the unit root tests in `r(tests)`, consistent with the output of `arimasel` by Christopher F. Baum, which is limited to ARMA models.

`arimaauto` has two modes:

- the **default mode**, a Stata-adjusted Hyndman-Khandakar (2008) algorithm: the orders of differencing are found by the DF-GLS and KPSS tests (*d*) and the HEGY test (*D*), and the model is selected by the LLF, AIC, SIC or AICc;
- the **R mode** (option `r`), which replicates `auto.arima()` of the R package **forecast** (version 9.1.0) with its default arguments: the seasonal strength of an STL decomposition (*D*), the KPSS test (*d*), the AICc, R's stepwise search and R's estimation, all computed in Mata.

The selection engine of the default mode is the Mata class **ARIMAAuto** (library **larimaauto.mlib**), which can be extended by inheritance; see [Remarks](#remarks). The exponential smoothing sister program is [`etsauto`](https://github.com/econcz/stata-etsauto), and the panel wrapper is [`xtarimau`](https://github.com/econcz/stata-xtarimau).

**Version of the R package forecast.** Option `r` of `arimaauto` 1.3.0 corresponds to `auto.arima()` of **forecast** 9.1.0 (CRAN, December 10, 2026); version 1.2.0 of `arimaauto` corresponded to **forecast** 9.0.x.

## Methods

**The model.** A seasonal ARIMA model describes a series by the number of regular (*d*) and seasonal (*D*) differences that make it stationary, by the dependence of the differenced series on its own past values (the autoregressive orders *p* and *P*) and on past shocks (the moving-average orders *q* and *Q*) and by a constant (a mean if *d* + *D* = 0, a drift if *d* + *D* = 1). The criteria are

> AIC = −2*L* + 2*k*, SIC = −2*L* + *k* log *N*,<br>AICc = AIC + 2*k*(*k*+1)/(*N*−*k*−1),

with *L* the log likelihood, *k* the number of parameters and *N* the number of observations.

**Default mode.** The Stata-adjusted Hyndman-Khandakar algorithm has four parts:

1. **Differencing.** Hyndman and Khandakar (2008) combine a modified Canova-Hansen seasonal test with the KPSS test, which has stationarity as its null hypothesis, to avoid the overdifferencing of tests with a unit root under the null. The Canova-Hansen test is not available in Stata, so the algorithm is inverted: *d* is increased, up to 2 as in R's `ndiffs()`, while `[TS] dfgls` does not reject a unit root, with a `kpss` check against overdifferencing, and *D* is set by the `hegy` t test at the Nyquist frequency (t_S/2). `arima()` and `sarima()` fix *d* and *D*; with `stationary`, *d* = *D* = 0, and the seasonal test runs only with seasonality, without `sarima()` and without `stationary`. The tests of *d* use the series differenced seasonally *D* times, whether *D* comes from `hegy` or from `sarima()`, as R's `ndiffs()` follows `nsdiffs()`.
2. **Starting models.** ARIMA(2,*d*,2)(1,*D*,1), ARIMA(0,*d*,0)(0,*D*,0), ARIMA(1,*d*,0)(1,*D*,0) and ARIMA(0,*d*,1)(0,*D*,1) (without the seasonal part for *s* = 0), unless `arima()` or `sarima()` give the starting orders, all limited by `max()` and `mmax()`. The models include a constant if *d* + *D* ≤ 1.
3. **Stepwise search.** Around the best ("current") model, thirteen neighbors (seven for non-seasonal models) are estimated: *p*, *q*, *P* or *Q* ± 1; *p* and *q* ± 1 together; *P* and *Q* ± 1 together; the constant switched on or off (not with `noconstant`). The search continues while the criterion improves; no model is estimated twice, including models that failed. `maxmodels()` limits the number of models estimated by the search, failures included; the final estimation of the selected model is not counted. If every model is rejected by an *arima_option*, the first rejected command is run once more to show `arima`'s message; it fits no model and is not counted either.
4. **Admissibility.** A model is kept if `arima` converges and every inverse root of its AR and MA polynomials has a modulus of at most `invroot()`.

With `nostepwise`, all combinations of *p*, *q* ≤ 5 and *P*, *Q* ≤ 2 are estimated: 36 non-seasonal or 324 seasonal models by default (`maxmodels()` limits the number of distinct models, an explicit starting model included). To match `arimasel`, use `invroot(1)`.

**Unit root tests.** The default mode runs three tests:

- `hegy`, the Hylleberg, Engle, Granger and Yoo (1990) test for monthly and quarterly data, with GLS or OLS detrending (`nogls`). Its lag length is selected by the modified AIC (MAIC) (del Barrio Castro, Osborn and Taylor 2016), the BIC or the sequential t test of the last lag (Hall 1994; Ng and Perron 2001), and its critical values come from a response surface (del Barrio Castro, Bodnar and Sansó 2015). `arimaauto` uses only its t test at the Nyquist frequency (t_S/2);
- `[TS] dfgls`, the modified Dickey-Fuller t test on a GLS-detrended series (with a trend by default), applied to the series differenced seasonally *D* times;
- `kpss`, the Kwiatkowski, Phillips, Schmidt and Shin (1992) test, whose null hypothesis is stationarity (trend stationarity by default).

The maximum lag length of the tests is given by the Schwert (1989) formula or by `maxlag()`.

**R mode.** With option `r`, `arimaauto` follows `auto.arima()` of **forecast** 9.1.0 (December 10, 2026) with its default arguments. The default mode is unchanged. The differences are:

| *step* | *default mode* / *option r* |
|:---|:---|
| seasonal *D* | `hegy` t_S/2 test / seasonal strength of an STL decomposition above 0.64 (`nsdiffs(test = "seas")`, with a Mata port of R's `stl()`), tested only if *n* &gt; 2*s* |
| *d* | `[TS] dfgls` and `kpss` / KPSS with a constant at 5% and lag trunc(3√*n*/13) (`ndiffs(test = "kpss")`), on the seasonally differenced series and on the residuals of the regression on *indepvars* |
| criterion | AIC / AICc |
| constant | in the starting models if *d* + *D* ≤ 1, switched on and off in the search / allowed only if *d* + *D* ≤ 1 (a drift if *d* + *D* = 1), switched on and off in the search |
| starting models | four models / ARIMA(2,*d*,2)(1,*D*,1), (0,*d*,0)(0,*D*,0), (1,*d*,0)(1,*D*,0), (0,*d*,1)(0,*D*,1) and (0,*d*,0)(0,*D*,0) without a constant; if the last one is the best, the search goes on without a constant |
| search | all neighbors of the best model / R's sequence of neighbors, moving to the first improvement, at most 94 models |
| `maxmodels()` | all estimated models / as R's `nmodels`: the starting models are always estimated, and the limit applies to the search after them (R stops with an error if the limit is below the number of starting models; `arimaauto` stops the search after them); the exact refits of the approximation are not counted; the bulk search is not limited |
| limits | *p*, *q* ≤ 5, *P*, *Q* ≤ 2 / also *p*, *q* ≤ *n*/3, *P*, *Q* ≤ *n*/(3*s*) and *p*, *q* &lt; *s* in seasonal models |
| roots | inverse roots ≤ 1/1.001 / roots ≥ 1.01 of the AR and MA polynomials |
| fitting | ML by `[TS] arima` / R's `arima(method = "CSS-ML")` in Mata; with <code>approximation(<i>true</i>)</code>, CSS for the search and ML for the best models; as in R, the CSS criteria include a common offset from an ARIMA(0,*d*,0)(0,*D*,0) fit with the same options (0 if that fit fails), which shifts all of them equally and leaves their ranking unchanged |

**Estimation in the R mode.** The candidate models are estimated in Mata as `stats::arima()` does:

- CSS, then ML with R's transformation of the AR parameters, the BFGS of `optim()` and its numerical gradient and hessian;
- the exact likelihood by the Kalman filter, for a model with differences with these in the state (kappa = 1e6), and with the initial state covariance by the doubling algorithm instead of R's `getQ0()`;
- a model is rejected, as in R, if its AR part is non-stationary after CSS, if the optimization fails or if a coefficient has a negative variance (`checkarima()`);
- with *indepvars*, the regressors are differenced together with *depvar*, as in R's regression with ARIMA errors, and several regressors are rotated by their singular value decomposition (SVD) as in R.

**The selected model in the R mode.** Only the selected model is estimated by `arima`, so that its results are in `e()`:

- `arima` is evaluated at the Mata estimates without iterations (`iterate(0)`), so that `e(b)` holds R's estimates, and `e(converged)` is set to whether the BFGS converged within `iterate()`;
- the MA polynomials are reported in invertible form, as R's `arima()` does;
- the selected row of `r(models)` holds R's log likelihood and criteria at the posted `e(b)`, also after a fallback to `arima` or an MA inversion.

For models with differences, all LLF, AIC, SIC and AICc values of `r(models)` are those of R's likelihood, evaluated at the estimates. Coefficients can differ from R's by about 1e-4 in flat directions of the likelihood; this is R's own convergence precision (the BFGS stops on a relative change of 1.5e-8 in the objective).

## Postestimation

The best model is posted in `e()` by `arima`, so that all arima postestimation commands are available, e.g. `predict`, `estat aroots`, `estat acplot`, `irf` and `psdensity`. `e(cmd)` is `arima`.

**Forecasts.** With <code>forecast(<i>#</i>)</code>, `arimaauto` forecasts the best model *#* periods after the end of the estimation sample, as `forecast()` of an `auto.arima()` fit in R and `forecast()` of [`etsauto`](https://github.com/econcz/stata-etsauto):

- the means are the dynamic forecasts of `e(depvar)` (`predict` *newvar*`, xb dynamic()`) integrated over the differences of the model only, from the actual values of *depvar*, so that `arimaauto LD.y` forecasts `LD.y` exactly as a model of a generated `z = LD.y` does (and as `forecast(auto.arima(z))` in R);
- in the default mode, the variances are sigma^2 (1 + psi_1^2 + ... + psi\_(*h*−1)^2), with the psi weights of the MA polynomial divided by the AR polynomial and the differences of the model, and the ML sigma^2 of `arima` (for ARMA models, they equal the variances of `predict, mse dynamic()`);
- with `r`, the variances are those of R's `forecast()`: `KalmanForecast()` from the final state of R's filter (which also reflects the uncertainty of the state in short series), times the sigma^2 of `auto.arima()`, the sum of the squared standardized residuals of R's filter (including those of the first *d* + *Ds* observations) over *N* − *k*;
- the intervals are mean ± z sd, at the level `flevel()`.

With *indepvars*, their values in the forecast periods must be in the data (add the periods with `tsappend` and fill them in). The data are not changed.

**Replay.** `arimaauto` without arguments redisplays the last results (with `nomodels`, without the table of the model space) from `r()` and returns them again; it is therefore possible only until another r-class command replaces `r()`.

## Remarks

**Agreement with R.** With option `r`, `arimaauto` selects the same model as `forecast::auto.arima()` (forecast 9.1.0) on the R datasets AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop, Nile, LakeHuron, co2, JohnsonJohnson, nhtemp, BJsales, wineind and woolyrnq and on a regression with ARIMA errors, with stepwise, bulk, BIC and exact variants. Its AICc, forecasts and interval widths agree with R's to at least four significant digits, and 96% of all candidate models have the same criterion as in R's trace (to 0.01). The certification do-file **arimaauto_r_certification.do** asserts the results of R for AirPassengers and gnp96 (models, likelihoods and forecasts).

The other candidates differ where R's `getQ0()` fails near non-stationarity (R rejects such a model, the exact covariance does not) or where the BFGS path, sensitive to rounding, ends at a different point.

**Settings ignored in the R mode.** With `r`, `hegy()`, `dfgls()`, `kpss()`, `mode()`, `maxlag()` and `level()` are ignored (with a note), and weights are not allowed. `arima()` and `sarima()` fix *d*, *D* and *s* (R's `d`, `D` and `frequency()`) and give the starting *p*, *q*, *P* and *Q*.

**The Mata class.** The default mode is an interface for the Mata class **ARIMAAuto**, which can be extended by inheritance and used as a base for other programs. It is a child of **AssociativeArray** and stores its settings and results under keys:

```stata
mata: AA = ARIMAAuto()
mata: AA.put("key", value)
mata: AA.get("key")
```

The keys, in the order in which they should be set, are:

- **varlist** (*varlist*), **ifin** (`[if] [in]`) and **iw** (\[<code><i>weight</i></code>\]), string scalars;
- **o_hegy**, **o_dfgls**, **o_kpss** and **o_arima** (options of the commands), **mode** and **ic** (criteria), string scalars;
- **f_s**, **f_i**, **f_sw** and **f_t** (flags of the seasonal and integrated models, the stepwise search and the trace) and **level**, real scalars; the key **f_s** keeps the user's setting, and **f_se** (set by the search) is 0 if the data are not monthly or quarterly;
- **L**, **T** and **MS**, the limits, tests and models, real matrices.

**L** is a 1 × 8 vector, of which `r(limits)` is the transpose. **T** is a . × 6 matrix, of which `r(tests)` is a copy. **MS** is a . × 13 matrix, of which `r(models)` is the subset `AA.get("MS")[,(1,3,4,6,8,10..13)]`; the omitted columns are *d*, *D*, *s* and the largest inverse root, and column 13 is the AICc. `arimaauto.ado` shows how they are used.

The virtual function **get_cv_seas()** returns the critical values (test × 0.01, 0.05, 0.10) of `hegy`, read from a copy of the matrix `cv` that `hegy` leaves (a matrix `cv` of the user is restored before the call, so that it is kept even if a child class stops with an error); its second row is used. A child class can replace it for another seasonal test. The rows of a search are appended to **T** (a **T** put before is kept above them, with its flags), and *D* follows the row just added. **ARIMAAuto** treats a unit root as present if the statistic exceeds the critical value, so that the signs may need to be adjusted for tests other than `hegy`, `[TS] dfgls` and `kpss`. All estimations in **ARIMAAuto** are performed under `version 16.0`.

## Examples

Examples 1 to 4 use the default mode, which is specific to Stata and needs `hegy` and `kpss` (see Requirements above). Examples 5 to 7 use option `r`; the lines `* in R:` show the call of `auto.arima()` that gives the same model, and the comments below them the result of R (**forecast** 9.1.0) and of `arimaauto`.

```stata
* Example 1: annual data, default mode
* sample (life expectancy in the U.S., 1900-1999)
sysuse uslifeexp, clear
tsset year

* model: the tests choose d, the stepwise search p, q and the constant
arimaauto le
* best model: ARIMA(0,1,3) with constant

* results
return list
matrix list r(tests)
matrix list r(models)
display "best: `r(best)', row " r(bestmodel)
```

```stata
* Example 2: quarterly data, seasonal and regular unit root tests
* sample (U.S. GNP, 1967q1-2002q2)
sysuse gnp96, clear

* model: hegy chooses D, dfgls and kpss choose d
arimaauto gnp96
* best model: ARIMA(2,0,1)(2,1,2,4) with constant

* models without seasonal terms, by the AIC, stationary, or with
* a stricter limit for the inverse roots
arimaauto gnp96, noseasonal ic(aic) nomodels
arimaauto gnp96, stationary noseasonal nomodels
arimaauto gnp96, noseasonal invroot(.99) nomodels

* options of the tests: OLS detrending with a trend in hegy, no
* trend in dfgls and kpss, the 10% level, the lag by the BIC
arimaauto gnp96, hegy(nogls det(trend)) dfgls(notrend) kpss(notrend) level(90) nomodels
arimaauto gnp96, mode(bic) maxlag(8) nomodels

* bulk estimation of at most 20 models instead of the stepwise search
arimaauto gnp96, nostepwise maxmodels(20) nomodels
```

```stata
* Example 3: a regressor and options of arima
* sample (West German investment and income, quarterly)
webuse lutkepohl2, clear

* model with dln_inc as a regressor
arimaauto dln_inv dln_inc, noseasonal
* best model: ARIMA(0,0,1) without constant

* no constant in any model and robust standard errors
arimaauto dln_inv dln_inc, noseasonal noconstant vce(robust) nomodels
```

```stata
* Example 4: monthly data, fixed differences and forecasts
* sample (airline passengers, 1949-1960)
webuse air2, clear

* model: sarima() fixes D = 1 and the period 12
arimaauto air, sarima(0,1,0,12)
* best model: ARIMA(3,0,2)(0,1,0,12) with constant

* logarithms, fixed d = 1 and D = 1, search from ARIMA(0,1,1)(0,1,1,12)
generate double lair = ln(air)
arimaauto lair, arima(0 1 1) sarima(0,1,1,12) nomodels

* forecasts with 80% intervals
arimaauto air, sarima(0,1,0,12) forecast(12) flevel(80) nomodels
matrix list r(forecasts)
```

```stata
* Example 5: auto.arima() of R
* sample (AirPassengers; the time variable of air2 is not monthly,
* so that period(12) gives R's frequency)
webuse air2, clear

* in R: auto.arima(AirPassengers)
arimaauto air, r period(12)
* R and arimaauto: ARIMA(2,1,1)(0,1,0)[12], AICc 1018.165

* in R: auto.arima(AirPassengers, ic = "bic")
arimaauto air, r period(12) ic(bic) nomodels
* R and arimaauto: ARIMA(1,1,0)(0,1,0)[12]

* in R: auto.arima(AirPassengers, seasonal = FALSE)
arimaauto air, r noseasonal nomodels
* R and arimaauto: ARIMA(4,1,2) with drift (with constant)

* in R: auto.arima(AirPassengers, d = 1, D = 1)
arimaauto air, r arima(0 1 0) sarima(0 1 0 12) nomodels
* R and arimaauto: ARIMA(2,1,1)(0,1,0)[12]

* in R: auto.arima(AirPassengers, max.p = 2, max.q = 2, max.P = 1,
*       max.Q = 1, max.order = 4, stepwise = FALSE)
arimaauto air, r period(12) max(2 2) mmax(1 1) nostepwise maxorder(4) nomodels
* R and arimaauto: ARIMA(2,1,1)(0,1,0)[12]

* the estimation of the best model by Stata's arima
arimaauto air, r period(12) stataml nomodels
```

```stata
* Example 6: logarithms, stationary models and forecasts in R mode
generate double lair = ln(air)

* in R: auto.arima(log(AirPassengers))
arimaauto lair, r period(12) nomodels
* R and arimaauto: ARIMA(0,1,1)(0,1,1)[12], AICc -483.210

* in R: auto.arima(log(AirPassengers), stepwise = FALSE,
*       approximation = FALSE)
arimaauto lair, r period(12) nostepwise approximation(false) nomodels
* R and arimaauto: ARIMA(0,1,1)(0,1,1)[12]

* in R: auto.arima(log(AirPassengers), stationary = TRUE)
arimaauto lair, r period(12) stationary nomodels
* R and arimaauto: ARIMA(1,0,0)(0,0,2)[12] with non-zero mean

* in R: forecast(auto.arima(AirPassengers), h = 12, level = 80)
arimaauto air, r period(12) forecast(12) flevel(80) nomodels
matrix list r(forecasts)
* R and arimaauto: h = 1, 445.63 [430.89, 460.38];
*                  h = 12, 465.51 [440.82, 490.19]
```

```stata
* Example 7: quarterly data in R mode, results and postestimation
sysuse gnp96, clear

* in R: auto.arima(gnp96), with gnp96 a quarterly ts object
arimaauto gnp96, r
* R and arimaauto: ARIMA(2,2,1)

* in R: auto.arima(gnp96, approximation = TRUE)
arimaauto gnp96, r approximation(true) nomodels
* R and arimaauto: ARIMA(1,2,1)

* no constant in any model, forecasts with 80% intervals
arimaauto gnp96, r noconstant forecast(8) flevel(80) nomodels

* results: the replay and the postestimation of arima
return list
matrix list r(models)
arimaauto, nomodels
estat aroots, nograph
predict double res, residuals
```

## Stored results

`arimaauto` stores the estimates of the best model in `e()` (see \[TS\] arima); in the R mode, `e(converged)` is that of the BFGS. In addition, the following is stored in `r()`:

**Scalars**

| Result | Description |
|:---|:---|
| `r(N)` | number of observations of the best model |
| `r(np)` | number of parameters of the best model |
| `r(bestmodel)` | row of the selected model in `r(models)` (in the default mode, the row of the best `ic()`; with `r`, the row of the final ML fit) |
| `r(maxllf)` | row of the model with the largest LLF |
| `r(minaic)` | row of the model with the smallest AIC |
| `r(minsic)` | row of the model with the smallest SIC |
| `r(minaicc)` | row of the model with the smallest AICc |
| `r(period)` | seasonal period of the model space (**1** for non-seasonal models) |
| `r(d)` | number of regular differences (with `r`) |
| `r(D)` | number of seasonal differences (with `r`) |
| `r(sigma2)` | variance of the residuals as in R (with `r`) |
| `r(flevel)` | level of the prediction intervals (with `forecast()`) |

**Macros**

| Result | Description |
|:---|:---|
| `r(best)` | the best model, e.g. **ARIMA(2,1,1)(0,1,0,12) without constant** |
| `r(mode)` | **default** or **r** |
| `r(icarima)` | criterion of the model selection |
| `r(ictests)` | lag criterion of the unit root tests (**kpss** with `r`) |
| `r(approximation)` | **true** or **false** (with `r`) |

**Matrices**

| Result | Description |
|:---|:---|
| `r(models)` | all estimated models: AR, MA, MAR, MMA, const, LLF, AIC, SIC and AICc (with `r`, also approx: **1** for a CSS criterion, **0** for an ML fit) |
| `r(tests)` | unit root tests: unit root (**1** if indicated), lags, statistic and the 1%, 5% and 10% critical values (with `r`: the seasonal strength, with its threshold 0.64 as the 5% value, and the KPSS tests) |
| `r(forecasts)` | step, time, mean, lower and upper (with `forecast()`) |

The hidden matrix `r(limits)`, listed by `return list, all`, holds the limits of the model space: AR, MA, MAR, MMA, invroot, lags, models and iterations.

For models with differences, `e(ll)` is the log likelihood of `arima`, i.e. of the differenced series; in the R mode, R's log likelihood is the LLF of the selected row of `r(models)`. The results in `r()` are replaced by any later r-class command, e.g. `estat aroots`; save them first (e.g. `matrix M = r(models)`) if they are needed afterward.

## Warnings and troubleshooting

`arimaauto` skips the candidate models that cannot be estimated or are not admissible; with <code>trace(<i>2</i>)</code>, the messages of `arima` (e.g. *convergence not achieved* or *(backed up)*) are displayed. It stops with an error message in the following cases:

- *hegy not found* or *kpss not found* (r(499)): the default mode needs both packages; install them or use option `r`;
- *command may not be used with panel data* (r(459)): use [`xtarimau`](https://github.com/econcz/stata-xtarimau);
- *hegy must be used with monthly or quarterly data* or *observation numbers out of range for hegy* (r(459)): the seasonal test of the default mode, which runs only with seasonality, without `sarima()` and without `stationary`; use `noseasonal`, `stationary`, `sarima()` or option `r` with `period()`;
- *the sample of ... has gaps* (r(498)): the unit root tests of the default mode need a sample without gaps; restrict the sample, or use `arima()` and `sarima()`, or `stationary`;
- *... is constant in the sample* and *... returned no test statistic* (r(2001)): the unit root tests are undefined for a constant series, and `hegy`, `[TS] dfgls` or `kpss` returned no statistic for a short series; use `arima()` and `sarima()`, `stationary` or a longer series;
- *level(#) cannot be used with the unit root tests* and *maxlag(0) cannot be used with hegy* (r(198)): the critical values exist at 90, 95 and 99 only, and `hegy` needs at least one lag;
- *option r requires a contiguous time series without gaps* (r(459)): restrict the sample with `if` or `in` or fill the gaps (`tsfill`);
- *option stataml and the options of arima need a series without missing values* (r(459)): missing values are allowed only in the Mata estimation;
- *weights not allowed with option r* (r(101)) and *option ... requires option r* (r(198)): weights only in the default mode; `period()`, `approximation()`, `maxorder()`, `missing` and `stataml` only with `r`;
- *dependent variable may not be named ...* (r(198)): rename a *depvar* named `ARMA`, `ARMA`<i>#</i> or `sigma`;
- *convergence failure or at least one eigenvalue is at least* ... (r(430), default mode) and *no suitable ARIMA model found* or *no ARIMA model able to be estimated* (r(430), R mode): every model failed or was rejected by the root check; relax `invroot()`, raise `iterate()` or fix the orders;
- *the data follow a simple polynomial and are not suitable for ARIMA modeling* (r(459), R mode): the third or a higher difference is constant; R stops, too;
- *option ... not allowed* and other errors of `arima` (r(198)): every native candidate tried rejected the options with r(198). Check the option syntax and, for `state0()` or `p0()`, the matrix dimensions allowed by the specified orders;
- *forecast(): ...* (r(498)): the *indepvars* or the past values of *depvar* are missing in the periods that the forecasts need.

The bulk estimation of seasonal models estimates up to 324 models; use `maxmodels()`. Some models may take long to converge, or the optimizer may stall on flat regions with repeated *(backed up)* messages (with <code>trace(<i>2</i>)</code>); the break key stops the command with r(1) and releases the held estimates. A note reports a stepwise search stopped at the model limit `maxmodels()`, or a limit reached before any model could be estimated.

## Limitations

- **The default mode is not auto.arima().** Its tests and its search differ by design (see [R mode](#methods)); use option `r` to replicate R.
- **Precision of the R mode.** The coefficients agree with R's up to R's own convergence precision (about 1e-4 in flat directions). A model where R's `getQ0()` fails near non-stationarity, or where the BFGS path ends at another point, can be ranked differently from R's trace.
- **Degenerate series.** With `r`, a constant series and a series whose differences are constant (e.g. a linear trend) get ARIMA(0,*d*,0)(0,*D*,0) without a search, as in R. `arima` cannot estimate this model, so that `arimaauto` posts it itself, without standard errors; an infinite likelihood or criterion of R is missing in Stata. If *indepvars* explain *depvar* without any error, R stops with a singular matrix, and `arimaauto` returns the exact fit.
- **Models that arima cannot evaluate.** If `arima` rejects the final estimates of the R mode (e.g. *insufficient observations*), `arimaauto` posts them itself, without standard errors, and `e(cmd)` is `arimaauto`: use `forecast()`, as `predict` after `arima` is not available then.
- **Missing values.** With `r`, missing values within the series are filtered over, as in R, and so are periods with missing *indepvars*. Those at the start are left out, and those at the end, too, unless `missing` is specified: R keeps them, and its forecasts begin after them. The default mode leaves out all missing values.
- **Models close to the limits.** In seasonal models of incomplete series, R's optimizer may stop on rounding errors, and a candidate is then rejected. In a test of 109 short, constant and incomplete series, R selected another model in two; it also changed its own selection there when the data were multiplied by 1 + 1e-13.
- **Restrictions of the R mode.** Weights are not allowed, the sample must be a contiguous series without gaps in time, and the settings of the unit root tests are ignored.
- **Speed.** The default mode estimates every candidate by `arima`, so that its bulk estimation of seasonal models is slow. In a test of seven series, the R mode was up to 17 times faster than with `stataml`, but 4 to 40 times slower than R itself, as Mata is interpreted.
- **Log likelihood in e().** For models with differences, `e(ll)` is that of the differenced series, not R's diffuse likelihood, which is in `r(models)`. `e(sigma)` is the ML estimate of `arima`; the `sigma2` of R is `r(sigma2)`. After a seasonal difference, the constant in `e(b)` is that of the differenced series, i.e. the drift of R times the period.

## What's new in version 1.3.0

Version 1.3.0 corresponds to **forecast** 9.1.0 (version 1.2.0 to 9.0.x). Only option `r` changes:

- if the model ARIMA(0,*d*,0)(0,*D*,0) without a constant is the best starting model, the stepwise search goes on without a constant, as in `auto.arima()` since **forecast** 9.1.0. Before, the neighbors had a constant, so that another model could be selected, mostly for series that vary around 0 and for differenced series without a drift;
- all candidates with differences are estimated on R's likelihood; before, this applied to the selected model only, so that a candidate could be rejected that R accepts, and another model selected;
- missing values of *depvar* and *indepvars* within the series are allowed, and `missing` keeps those at its end, as in R;
- models of series with very large values are no longer rejected because of the tolerance of a matrix inversion in Mata, which was larger than in R;
- `r(sigma2)` returns the `sigma2` of R;
- a constant series and constant differences get a model, as in R, instead of an error;
- estimates that `arima` cannot evaluate, mostly of short series, are posted without standard errors; the command stopped with the error of `arima`.

## What's new in version 1.2.0

Version 1.2.0 adds the R mode and the AICc and fixes the stopping rule of the stepwise search:

- option `r` replicates `auto.arima()` of the R package **forecast** 9.0 with its default arguments, computed in Mata: the STL seasonal strength, the KPSS test, the AICc, R's starting models and sequence of neighbors, the root check at 1.01, R's CSS-ML estimation (a Mata port of `stats::arima()`) and the CSS approximation, with the options `period()`, `approximation()`, `maxorder()` and `stataml`;
- `ic(aicc)` in both modes, an AICc column in `r(models)` and `r(minaicc)`;
- options `forecast()` and `flevel()` (forecasts with prediction intervals in `r(forecasts)`, as R's `forecast()`) and `nomodels`, as in [`etsauto`](https://github.com/econcz/stata-etsauto);
- `r(mode)`, `r(bestmodel)` and `r(period)`, with `r` also `r(approximation)`, `r(d)` and `r(D)`; the replay keeps all of them;
- the stepwise search continues while the criterion improves; it usually stopped after the first iteration and did not stop for negative criteria, so that the default mode can select a better model than 1.1.0;
- `noconstant` removes the constant from all models, in the search too (it was passed to `arima` twice, which failed, or it was switched on again by the search); with `r`, it is R's `allowmean = FALSE` and `allowdrift = FALSE`;
- the default mode respects `max()` and `mmax()` for every model (the starting models and the neighbor with *p* + 1 were not limited); an invalid option of `arima` stops the command with r(198); no model is estimated twice, and `maxmodels()` limits the stepwise search too (it limited only the bulk estimation, where a repeated explicit start could drop a model of the grid or stop with r(3301)); with `noseasonal`, the seasonal orders of `sarima()` no longer make the starting model look different from the same non-seasonal model, and `sarima()` alone no longer puts the default starting models before the bulk grid; with `stationary`, the starting model is no longer differenced by the *d* of `arima()` or the *D* of `sarima()`;
- the frequency and sample checks of `hegy` apply only when the seasonal test runs, so that `stationary` or `sarima()` work with yearly data and short quarterly or monthly series;
- the unit root tests: <code>mode(<i>bic</i>)</code> and <code>mode(<i>seq</i>)</code> use the lags selected by `[TS] dfgls` (both stopped with a conformability error), <code>maxlag(<i>0</i>)</code> and <code>maxlag(<i>1</i>)</code> work for `[TS] dfgls` and `kpss`, <code>level(<i>99</i>)</code> uses the 1% critical values (it used the 5% ones), an explicit `level()` is used even if `c(level)` is not 90, 95 or 99, and a sample with gaps, a constant series or a test without a statistic stops with a message (r(498) or r(2001)) instead of a conformability error;
- <code>hegy(<i>nogls</i>)</code> detrends by OLS (it was ignored, and `hegy` always used GLS), and the tests of *d* use the series differenced seasonally *D* times (they used the seasonal difference whenever the period was estimated, even with *D* = 0, and never with `sarima()`); the critical values of `hegy` follow `d()` and `de()` as well as `det()` (the abbreviations gave those of `det(seas)`), and malformed tokens such as `gs` or `nogs` are left to `hegy`, which rejects them; only the top-level options of `hegy()` are read (an argument such as `residuals( nogls )` was taken for `nogls`), and the native call and the critical values use the same GLS/OLS setting; the critical values are those `hegy` computed for its test (the package computed them for the terms it read from `det()`, which could differ, e.g. with quotes or a macro reference in the value); the automatically selected *d* is at most 2, as in R (it had no limit, so that, e.g., 21 months gave *d* = 3 and a search that did not finish);
- the options reach `arima`, `hegy`, `dfgls` and `kpss` unchanged, except for those set by `arimaauto`, which are removed only as whole options: an apostrophe or a lone macro quote, e.g. `hegy(nogls det("'"))`, stopped with a Mata error (r(3000)), also when the seasonal test did not run, and a label such as `"ar(1) noise"` in `mlopts()` with r(198); `approximation()` without `r` stops with r(198) whatever its text; `maxlag()` of `dfgls()` and `kpss()` is removed in any abbreviation (e.g. `dfgls(m(2))` set the lag, which could change the selected model, and `kpss(m(2))` stopped with r(198)); options written without a space, such as `maxlag(2)generate(g)`, are read as two options (they were dropped together or rejected), and an option name followed by blanks or a tab before its argument, such as `maxlag (2)`, is read as one option (it was not removed, so that `dfgls(maxlag (2))` set the lag and `mar1`&lt;tab&gt;`(1,4)` fitted a hidden seasonal term); `mar1()`...`mar8()` and `mma1()`...`mma8()` are ignored, as `ar()` and `ma()`, also with `r` (they fitted seasonal coefficients that `r(best)` did not report, e.g. with `noseasonal`); missing critical values of `hegy` give r(2001) (they gave r(3301)); the other options are passed byte for byte (a tab became a blank), and an `arima()`, `sarima()` or `iterate()` that `arimaauto` cannot read, e.g. with a tab from a macro before the parenthesis, stops with r(198) (it was ignored);
- in the class **ARIMAAuto**, *D* follows the `hegy` row just added to **T** (it followed the first row, so that a **T** put before, as the help suggested, gave a wrong *D*), and the default starting models are used when an object is used again (the model space of the earlier search was used instead); an object used again tests seasonality again (after yearly data, it ignored seasonality and `sarima()`), and a new `level()` no longer changes the flags of earlier rows of **T**;
- a series with a delta other than 1, the `by` prefix, an `if` qualifier in the default mode and seasonal coefficients at period 2 are handled correctly; a *depvar* named `ARMA`, `ARMA`<i>#</i> or `sigma` is rejected;
- `arimaauto` requires Stata 16, restores the sort order of the data, uses temporary Mata objects (it no longer overwrites `AA`, `bm` and `j`) and passes the break key on (r(1));
- detailed examples of the default mode and of option `r`, with the calls of `auto.arima()` of R that give the same models.

## What's new in version 1.1.0

- better handling of the break key, better error messages for panel data and `hegy`, fixes in the Mata code.

## Author

**Ilya Bolotov**<br>Prague University of Economics and Business<br>Prague, Czech Republic<br>[ilya.bolotov@vse.cz](mailto:ilya.bolotov@vse.cz)

The R mode (versions 1.2.0 and 1.3.0) was prepared with the assistance of Claude (Anthropic), an AI assistant.

Thanks for citing this software and my works on the topic:

> Bolotov, I. (2022). ARIMAAUTO: Stata module to find the best ARIMA model with the help of a Stata-adjusted Hyndman-Khandakar (2008) algorithm. Available from <https://ideas.repec.org/c/boc/bocode/s459043.html>.

## References

del Barrio Castro, T., A. Bodnar, and A. Sansó. 2015. Numerical distribution functions for seasonal unit root tests with OLS and GLS detrending. Working Paper 73, DEA, University of the Balearic Islands. <http://dea.uib.es/digitalAssets/353/353054_w73.pdf>.

del Barrio Castro, T., D. R. Osborn, and A. M. R. Taylor. 2016. The performance of lag selection and detrending methods for HEGY seasonal unit root tests. *Econometric Reviews* 35: 122–168.

Hall, A. 1994. Testing for a unit root in time series with pretest data-based model selection. *Journal of Business and Economic Statistics* 12: 461–470.

Hylleberg, S., R. F. Engle, C. W. J. Granger, and B. S. Yoo. 1990. Seasonal integration and cointegration. *Journal of Econometrics* 44: 215–238.

Hyndman, R. J., and Y. Khandakar. 2008. Automatic time series forecasting: The forecast package for R. *Journal of Statistical Software* 27(3): 1–22.

Kwiatkowski, D., P. C. B. Phillips, P. Schmidt, and Y. Shin. 1992. Testing the null hypothesis of stationarity against the alternative of a unit root: How sure are we that economic time series have a unit root? *Journal of Econometrics* 54: 159–178.

Ng, S., and P. Perron. 2001. Lag length selection and the construction of unit root tests with good size and power. *Econometrica* 69: 1519–1554.

Rodrigues, P. M. M., and A. M. R. Taylor. 2007. Efficient tests of the seasonal unit root hypothesis. *Journal of Econometrics* 141: 548–573.

Schwert, G. W. 1989. Tests for unit roots: A Monte Carlo investigation. *Journal of Business and Economic Statistics* 7: 147–159.

## License

GNU General Public License, version 3 (GPL-3.0-only). See [LICENSE](LICENSE).
