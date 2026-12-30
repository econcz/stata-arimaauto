{smcl}
{* *! version 1.3.0  30dec2026}{...}
{vieweralsosee "[TS] arima" "mansection TS arima"}{...}
{vieweralsosee "[TS] arima postestimation" "help arima postestimation"}{...}
{vieweralsosee "" "--"}{...}
{vieweralsosee "etsauto" "help etsauto"}{...}
{vieweralsosee "xtarimau" "help xtarimau"}{...}
{viewerjumpto "Syntax" "arimaauto##syntax"}{...}
{viewerjumpto "Description" "arimaauto##description"}{...}
{viewerjumpto "Methods" "arimaauto##methods"}{...}
{viewerjumpto "Postestimation" "arimaauto##postestimation"}{...}
{viewerjumpto "Remarks" "arimaauto##remarks"}{...}
{viewerjumpto "Examples" "arimaauto##examples"}{...}
{viewerjumpto "Stored results" "arimaauto##results"}{...}
{viewerjumpto "Warnings and troubleshooting" "arimaauto##warnings"}{...}
{viewerjumpto "Limitations" "arimaauto##limitations"}{...}
{viewerjumpto "What's new" "arimaauto##whatsnew"}{...}
{viewerjumpto "References" "arimaauto##references"}{...}

{title:Title}
{phang}
{cmd:arimaauto} {hline 2} Automatic selection of the best [S]ARIMA[X] model
with a Stata-adjusted Hyndman-Khandakar (2008) algorithm or as
{cmd:auto.arima()} of the R package {bf:forecast}, through a stepwise search
or a bulk estimation of the model space

{title:Requirements}

{phang}
Stata 16 or later. The Mata library {bf:larimaauto.mlib} is compiled in
Stata 16, so that it loads in Stata 16 and later.

{pstd}
The default mode uses two community-contributed unit root tests:

{phang2}{c -} {net sj 16-3 st0453:{bf:hegy}}: the Hylleberg et al. (1990)
seasonal unit root tests with OLS and GLS detrending (Rodrigues and Taylor
2007) and lag-length selection by the MAIC, AIC, BIC and the sequential
method, by Tomás del Barrio Castro, Andrii Bodnar and Andreu Sansó,
University of the Balearic Islands, Palma, Spain;{p_end}
{phang2}{c -} {net sj 6-3 sts15_2:{bf:kpss}}: the Kwiatkowski et al. (1992)
test for stationarity of a time series, by Christopher F. Baum, Boston
College, USA.{p_end}

{pstd}
The R mode (option {opt r}) needs neither package: it computes its tests in
Mata.

{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmdab:arimaauto}
[{varlist}]
{ifin}
[{it:{help arimaauto##weight:weight}}]
[{cmd:,} {it:options}]

{p 8 17 2}
{cmdab:arimaauto}
[{cmd:,} {opt nomod:els}]

{pstd}
The second form replays the results of the last {cmd:arimaauto}.

{synoptset 35 tabbed}{...}
{synopthdr}
{synoptline}

{syntab:Model selection}
{synopt :{opt ic(string)}}Selection criterion: {bf:llf} {hline 1} the
        largest log likelihood; {bf:aic}, {bf:sic} or {bf:aicc} {hline 1} the
        smallest AIC, SIC (BIC) or corrected AIC (default {bf:aic}). With
        {opt r}: {bf:aicc}, {bf:aic} or {bf:bic} ({bf:sic} is a synonym)
        (default {bf:aicc}).{p_end}
{synopt :{opt stat:ionary}}Limit the model space to stationary models
        ARIMA({it:p},0,{it:q})({it:P},0,{it:Q}), so that {it:d} and {it:D} are
        not tested; as in R, the {it:d} of {opt arima()} and the {it:D} of
        {opt sarima()} are then ignored.{p_end}
{synopt :{opt noseas:onal}}Limit the model space to non-seasonal models
        ARIMA({it:p},{it:d},{it:q}), so that {it:D} is not tested; the
        seasonal orders of {opt sarima()} are then ignored.{p_end}
{synopt :{opt nostep:wise}}Estimate the whole model space (bulk estimation)
        instead of the stepwise search.{p_end}

{syntab:R mode}
{synopt :{opt r}}Replicate {cmd:auto.arima()} of the R package
        {bf:forecast} (version 9.1.0) with its default arguments instead of the
        Stata-adjusted algorithm; see
        {help arimaauto##rmode:R mode}.{p_end}
{synopt :{opt per:iod(#)}}With {opt r}: the seasonal period, R's
        {cmd:frequency()} (default {bf:4} for quarterly, {bf:12} for monthly,
        {bf:2} for half-yearly, {bf:52} for weekly and {bf:1} for other
        data).{p_end}
{synopt :{opt approx:imation(true|false)}}With {opt r}: select the model with
        conditional sum-of-squares (CSS) approximations of the criteria and
        refit the best models by maximum likelihood (ML) (default {bf:true}
        for more than 150 observations or a period above 12).{p_end}
{synopt :{opt stataml}}With {opt r}: estimate the candidate models with
        {helpb arima:[TS] arima}, each from the CSS and from the default
        starting values, instead of the Mata port of R's estimation (slower).
        It is also used when {it:arima_options} are specified.{p_end}
{synopt :{opt maxo:rder(#)}}With {opt r} and {opt nostepwise}: maximum of
        {it:p}+{it:q}+{it:P}+{it:Q} (default {bf:5}).{p_end}
{synopt :{opt mis:sing}}With {opt r}: use all periods from the first value of
        {it:depvar}, as R, also those with missing values at the end; the
        forecasts begin after them.{p_end}

{syntab:Unit root tests (default mode)}
{synopt :{opt l:evel(#)}}Confidence level of the tests: {bf:90}, {bf:95} or
        {bf:99}, the levels of the critical values of {helpb hegy} (default
        {helpb clevel:c(level)}); another level is an error only when a
        test runs.{p_end}
{synopt :{opt m:ode(string)}}Lag selection of the tests: {bf:maic},
        {bf:bic} or {bf:seq} (default {bf:maic}), i.e. the lag of
        {helpb dfgls:[TS] dfgls} by the modified AIC, the SIC or Ng and
        Perron's sequential t test (lag 0 if no lag is
        significant).{p_end}
{synopt :{opth maxl:ag(#)}}Maximum lag order of the tests (default: the
        Schwert (1989) formula); {helpb hegy} needs at least
        {bf:1}.{p_end}
{synopt :{opt hegy(options)}}Options passed to {helpb hegy}, except
        {opt mode()} and {opt maxlag()}, which are ignored; GLS detrending is
        the default ({opt g:ls}), and {opt nog:ls} detrends by OLS.{p_end}
{synopt :{opt dfgls(options)}}Options passed to {helpb dfgls:[TS] dfgls},
        except {opt maxlag()} (in any abbreviation, {opt m()} to
        {opt maxlag()}), which is ignored.{p_end}
{synopt :{opt kpss(options)}}Options passed to {helpb kpss}, except
        {opt maxlag()} (in any abbreviation), which is ignored; the
        statistic is read at the lag selected by
        {helpb dfgls:[TS] dfgls}, so that with {opt auto}, which returns
        statistics only up to its own bandwidth, a missing statistic stops
        the command with r(2001).{p_end}

{syntab:Model specification}
{synopt :{opt arima(#p #d #q)}}Fix {it:d} (it is not tested; 0 with
        {opt stationary}) and start the search at {it:p} and {it:q}.{p_end}
{synopt :{opt sarima(#P #D #Q #s)}}Fix {it:D} and the seasonal period
        {it:s} ({it:D} is not tested; 0 with {opt stationary}) and start
        the search at {it:P} and {it:Q}.{p_end}
{synopt :{opt nocons:tant}}Estimate all models without a constant (with
        {opt r}: R's {cmd:allowmean = FALSE} and
        {cmd:allowdrift = FALSE}).{p_end}
{synopt :{it:arima_options}}Other options of {helpb arima:[TS] arima}, passed
        to every estimation, except {opt ar()}, {opt ma()},
        {opt mar1()}...{opt mar8()}, {opt mma1()}...{opt mma8()} and
        {opt iterate()}, which are ignored in both modes (the orders are
        set by the search). As in Stata's syntax, an option ends with its
        closing parenthesis, e.g. {cmd:maxlag(2)generate(g)} is two
        options, and an option name is bound to its argument across
        blanks, e.g. {cmd:maxlag (2)} is {cmd:maxlag(2)}. Everything else
        is passed byte for byte (blanks left alone count as no
        option). An {opt arima()}, {opt sarima()} or
        {opt iterate()} that {cmd:arimaauto} cannot read, e.g. with a tab
        from a macro before the parenthesis or {cmd:iterate(x)}, stops
        with r(198). A matrix in
        {opt state0()} or {opt p0()} must fit the state dimension of the
        candidate. For example, a two-element column vector fits AR(2) and
        MA(1), but not AR(1). The search skips incompatible candidates.
        With {opt r} and R's CSS approximation, {cmd:r(models)} holds the
        CSS values, which do not use these options except through R's
        common offset of the criteria (see {it:R mode} below); the exact
        refit skips incompatible candidates. If the options reject every
        refit, the search is repeated without the approximation, as a new
        search with R's starting models and its own {opt maxmodels()}
        limit, as R repeats its bulk search.{p_end}

{syntab:Limits}
{synopt :{opth max(numlist)}}Maximum {it:p} and {it:q} (default
        {bf:5 5}).{p_end}
{synopt :{opth mmax(numlist)}}Maximum {it:P} and {it:Q} (default
        {bf:2 2}).{p_end}
{synopt :{opth invr:oot(real)}}Maximum modulus of the inverse roots of the AR
        and MA polynomials ({helpb estat aroots}) (default {bf:1/1.001}; with
        {opt r}: {bf:1/1.01}).{p_end}
{synopt :{opth maxm:odels(#)}}Maximum number of models estimated by the
        search, failures included (default: unlimited; with {opt r}:
        {bf:94}, R's {cmd:nmodels}, after R's starting models).{p_end}
{synopt :{opth iter:ate(#)}}Maximum number of iterations of each estimation
        (default {bf:100}; with {opt r}: of the BFGS, R's
        {cmd:maxit}).{p_end}

{syntab:Forecasts}
{synopt :{opth for:ecast(#)}}Forecast the best model {it:#} periods ahead,
        with prediction intervals, in {cmd:r(forecasts)}, as {helpb etsauto}
        does (default {bf:0}).{p_end}
{synopt :{opt fl:evel(#)}}Level of the prediction intervals (default
        {helpb clevel:c(level)}).{p_end}

{syntab:Reporting}
{synopt :{opth trace(#)}}{bf:1} {hline 1} display the unit root tests (with
        {opt r}: list each model with its criterion as it is fitted, as R's
        {cmd:trace = TRUE}); {bf:2} {hline 1} also display the output of
        {cmd:arima} (default {bf:0}).{p_end}
{synopt :{opt nomod:els}}Do not display the table of all estimated models,
        as {helpb etsauto}; they are still returned in {cmd:r(models)}. Also
        allowed on replay.{p_end}

{synoptline}
{p2colreset}{...}
{p 4 6 2}
The data must be declared as time series with {helpb tsset}; for panel data,
see {helpb xtarimau}. With {opt r}, the sample must be a contiguous series
without gaps in time (see {helpb tsfill}); missing values within it are
allowed.{p_end}
{p 4 6 2}
{it:depvar} and {it:indepvars} may contain time-series operators; see
{help tsvarlist}. {it:depvar} may not be named {cmd:ARMA}, {cmd:ARMA}{it:#}
or {cmd:sigma}, the equation names of {cmd:arima}.{p_end}
{p 4 6 2}
{opt by}, {opt collect}, {opt fp}, {opt rolling}, {opt statsby} and {cmd:xi}
are allowed; see {help prefix}.{p_end}
{marker weight}{...}
{p 4 6 2}
{opt iweight}s are allowed in the default mode; see {help weight}.{p_end}
{p 4 6 2}
See {ul:{bf:Postestimation}} for features available after estimation.{p_end}

{marker description}{...}
{title:Description}

{pstd}
{cmd:arimaauto} finds the best ARIMA({it:p},{it:d},{it:q}) or multiplicative
seasonal ARIMA({it:p},{it:d},{it:q})({it:P},{it:D},{it:Q}){it:s} model of a
time series, optionally with regressors (ARIMAX), and posts its estimates in
{cmd:e()}, as {helpb arima:[TS] arima} does. It is an estimation command
built on {cmd:arima}: all estimated models are returned in {cmd:r(models)}
and the unit root tests in {cmd:r(tests)}, consistent with the output of
{helpb arimasel} by Christopher F. Baum, which is limited to ARMA models.

{pstd}
{cmd:arimaauto} has two modes:

{phang2}{c -} the {bf:default mode}, a Stata-adjusted Hyndman-Khandakar
(2008) algorithm: the orders of differencing are found by the DF-GLS and
KPSS tests ({it:d}) and the HEGY test ({it:D}), and the model is selected by
the LLF, AIC, SIC or AICc;{p_end}
{phang2}{c -} the {bf:R mode} (option {opt r}), which replicates
{cmd:auto.arima()} of the R package {bf:forecast} (version 9.1.0) with its
default arguments: the seasonal strength of an STL decomposition ({it:D}),
the KPSS test ({it:d}), the AICc, R's stepwise search and R's estimation,
all computed in Mata.{p_end}

{pstd}
The selection engine of the default mode is the Mata class
{bf:ARIMAAuto} (library {bf:larimaauto.mlib}), which can be extended by
inheritance; see {help arimaauto##remarks:Remarks}. The exponential
smoothing sister program is {helpb etsauto}, and the panel wrapper is
{helpb xtarimau}.

{pstd}
{bf:Version of the R package forecast.} Option {opt r} of {cmd:arimaauto}
1.3.0 corresponds to {cmd:auto.arima()} of {bf:forecast} 9.1.0 (CRAN,
December 10, 2026); version 1.2.0 of {cmd:arimaauto} corresponded to
{bf:forecast} 9.0.x.

{marker methods}{...}
{title:Methods}

{pstd}
{bf:The model.} A seasonal ARIMA model describes a series by the number of
regular ({it:d}) and seasonal ({it:D}) differences that make it stationary,
by the dependence of the differenced series on its own past values (the
autoregressive orders {it:p} and {it:P}) and on past shocks (the
moving-average orders {it:q} and {it:Q}) and by a constant (a mean if
{it:d} + {it:D} = 0, a drift if {it:d} + {it:D} = 1). The criteria are

{p 8 8 2}
AIC = −2{it:L} + 2{it:k},{space 3}SIC = −2{it:L} + {it:k} log {it:N},{break}
AICc = AIC + 2{it:k}({it:k}+1)/({it:N}−{it:k}−1),{p_end}

{pstd}
with {it:L} the log likelihood, {it:k} the number of parameters and {it:N}
the number of observations.

{pstd}
{bf:Default mode.} The Stata-adjusted Hyndman-Khandakar algorithm has four
parts:

{p 8 11 2}
1. {bf:Differencing.} Hyndman and Khandakar (2008) combine a modified
Canova-Hansen seasonal test with the KPSS test, which has stationarity as its
null hypothesis, to avoid the overdifferencing of tests with a unit root under
the null. The Canova-Hansen test is not available in Stata, so the algorithm
is inverted: {it:d} is increased, up to 2 as in R's {cmd:ndiffs()}, while
{helpb dfgls:[TS] dfgls} does not reject a unit root, with a {helpb kpss}
check against overdifferencing, and {it:D} is set by the {helpb hegy} t test
at the Nyquist frequency (t_S/2). {opt arima()} and {opt sarima()} fix {it:d}
and {it:D}; with {opt stationary}, {it:d} = {it:D} = 0, and the seasonal test
runs only with seasonality, without {opt sarima()} and without
{opt stationary}. The tests of {it:d} use the series differenced seasonally
{it:D} times, whether {it:D} comes from {helpb hegy} or from
{opt sarima()}, as R's {cmd:ndiffs()} follows {cmd:nsdiffs()}.{p_end}
{p 8 11 2}
2. {bf:Starting models.} ARIMA(2,{it:d},2)(1,{it:D},1),
ARIMA(0,{it:d},0)(0,{it:D},0), ARIMA(1,{it:d},0)(1,{it:D},0) and
ARIMA(0,{it:d},1)(0,{it:D},1) (without the seasonal part for {it:s} = 0),
unless {opt arima()} or {opt sarima()} give the starting orders, all
limited by {opt max()} and {opt mmax()}. The models include a constant if
{it:d} + {it:D} ≤ 1.{p_end}
{p 8 11 2}
3. {bf:Stepwise search.} Around the best ("current") model, thirteen
neighbors (seven for non-seasonal models) are estimated: {it:p}, {it:q},
{it:P} or {it:Q} ± 1; {it:p} and {it:q} ± 1 together; {it:P} and {it:Q} ± 1
together; the constant switched on or off (not with {opt noconstant}). The
search continues while the criterion improves; no model is estimated
twice, including models that failed. {opt maxmodels()} limits the number of
models estimated by the search, failures included; the final estimation of
the selected model is not counted. If every model is rejected by an
{it:arima_option}, the first rejected command is run once more to show
{cmd:arima}'s message; it fits no model and is not counted either.{p_end}
{p 8 11 2}
4. {bf:Admissibility.} A model is kept if {cmd:arima} converges and every
inverse root of its AR and MA polynomials has a modulus of at most
{opt invroot()}.{p_end}

{pstd}
With {opt nostepwise}, all combinations of {it:p}, {it:q} ≤ 5 and {it:P},
{it:Q} ≤ 2 are estimated: 36 non-seasonal or 324 seasonal models by default
({opt maxmodels()} limits the number of distinct models, an explicit
starting model included). To match {helpb arimasel}, use
{cmd:invroot(1)}.

{pstd}
{bf:Unit root tests.} The default mode runs three tests:

{phang2}{c -} {helpb hegy}, the Hylleberg, Engle, Granger and Yoo (1990)
test for monthly and quarterly data, with GLS or OLS detrending
({opt nogls}). Its lag length is selected by the modified AIC (MAIC) (del
Barrio Castro, Osborn and Taylor 2016), the BIC or the sequential t test of
the last lag (Hall 1994; Ng and Perron 2001), and its critical values come
from a response surface (del Barrio Castro, Bodnar and Sansó 2015).
{cmd:arimaauto} uses only its t test at the Nyquist frequency
(t_S/2);{p_end}
{phang2}{c -} {helpb dfgls:[TS] dfgls}, the modified Dickey-Fuller t test
on a GLS-detrended series (with a trend by default), applied to the series
differenced seasonally {it:D} times;{p_end}
{phang2}{c -} {helpb kpss}, the Kwiatkowski, Phillips, Schmidt and Shin
(1992) test, whose null hypothesis is stationarity (trend stationarity by
default).{p_end}

{pstd}
The maximum lag length of the tests is given by the Schwert (1989) formula
or by {opt maxlag()}.

{marker rmode}{...}
{pstd}
{bf:R mode.} With option {opt r}, {cmd:arimaauto} follows
{cmd:auto.arima()} of {bf:forecast} 9.1.0 (December 10, 2026) with its default
arguments. The default mode is unchanged. The differences are:

{p2colset 9 32 34 2}{...}
{p2col:{it:step}}{it:default mode} / {it:option r}{p_end}
{p2line}
{p2col:seasonal {it:D}}{helpb hegy} t_S/2 test / seasonal strength of an STL
decomposition above 0.64 ({cmd:nsdiffs(test = "seas")}, with a Mata port of
R's {cmd:stl()}), tested only if {it:n} > 2{it:s}{p_end}
{p2col:{it:d}}{helpb dfgls:[TS] dfgls} and {helpb kpss} / KPSS with a
constant at 5% and lag trunc(3√{it:n}/13) ({cmd:ndiffs(test = "kpss")}), on
the seasonally differenced series and on the residuals of the regression on
{it:indepvars}{p_end}
{p2col:criterion}AIC / AICc{p_end}
{p2col:constant}in the starting models if {it:d} + {it:D} ≤ 1, switched on
and off in the search / allowed only if {it:d} + {it:D} ≤ 1 (a drift if
{it:d} + {it:D} = 1), switched on and off in the search{p_end}
{p2col:starting models}four models / ARIMA(2,{it:d},2)(1,{it:D},1),
(0,{it:d},0)(0,{it:D},0), (1,{it:d},0)(1,{it:D},0), (0,{it:d},1)(0,{it:D},1)
and (0,{it:d},0)(0,{it:D},0) without a constant; if the last one is the best,
the search goes on without a constant{p_end}
{p2col:search}all neighbors of the best model / R's sequence of neighbors,
moving to the first improvement, at most 94 models{p_end}
{p2col:{opt maxmodels()}}all estimated models / as R's {cmd:nmodels}: the
starting models are always estimated, and the limit applies to the search
after them (R stops with an error if the limit is below the number of
starting models; {cmd:arimaauto} stops the search after them); the exact
refits of the approximation are not counted; the bulk search is not
limited{p_end}
{p2col:limits}{it:p}, {it:q} ≤ 5, {it:P}, {it:Q} ≤ 2 / also {it:p},
{it:q} ≤ {it:n}/3, {it:P}, {it:Q} ≤ {it:n}/(3{it:s}) and {it:p},
{it:q} < {it:s} in seasonal models{p_end}
{p2col:roots}inverse roots ≤ 1/1.001 / roots ≥ 1.01 of the AR and MA
polynomials{p_end}
{p2col:fitting}ML by {helpb arima:[TS] arima} / R's
{cmd:arima(method = "CSS-ML")} in Mata; with {opt approximation(true)}, CSS
for the search and ML for the best models; as in R, the CSS criteria include
a common offset from an ARIMA(0,{it:d},0)(0,{it:D},0) fit with the same
options (0 if that fit fails), which shifts all of them equally and leaves
their ranking unchanged{p_end}
{p2colreset}{...}

{pstd}
{bf:Estimation in the R mode.} The candidate models are estimated in Mata as
{cmd:stats::arima()} does:

{phang2}{c -} CSS, then ML with R's transformation of the AR parameters,
the BFGS of {cmd:optim()} and its numerical gradient and hessian;{p_end}
{phang2}{c -} the exact likelihood by the Kalman filter, for a model with
differences with these in the state (kappa = 1e6), and with the initial state
covariance by the doubling algorithm instead of R's {cmd:getQ0()};{p_end}
{phang2}{c -} a model is rejected, as in R, if its AR part is non-stationary
after CSS, if the optimization fails or if a coefficient has a negative
variance ({cmd:checkarima()});{p_end}
{phang2}{c -} with {it:indepvars}, the regressors are differenced together
with {it:depvar}, as in R's regression with ARIMA errors, and several
regressors are rotated by their singular value decomposition (SVD) as in
R.{p_end}

{pstd}
{bf:The selected model in the R mode.} Only the selected model is estimated
by {cmd:arima}, so that its results are in {cmd:e()}:

{phang2}{c -} {cmd:arima} is evaluated at the Mata estimates without
iterations ({cmd:iterate(0)}), so that {cmd:e(b)} holds R's estimates, and
{cmd:e(converged)} is set to whether the BFGS converged within
{opt iterate()};{p_end}
{phang2}{c -} the MA polynomials are reported in invertible form, as R's
{cmd:arima()} does;{p_end}
{phang2}{c -} the selected row of {cmd:r(models)} holds R's log likelihood
and criteria at the posted {cmd:e(b)}, also after a fallback to {cmd:arima}
or an MA inversion.{p_end}

{pstd}
For models with differences, all LLF, AIC, SIC and AICc values of
{cmd:r(models)} are those of R's likelihood, evaluated at the estimates.
Coefficients can differ from R's by about 1e-4 in flat directions of the
likelihood; this is R's own convergence precision (the BFGS stops on a
relative change of 1.5e-8 in the objective).

{marker postestimation}{...}
{title:Postestimation}

{pstd}
The best model is posted in {cmd:e()} by {cmd:arima}, so that all
{help arima postestimation:arima postestimation} commands are available,
e.g. {cmd:predict}, {cmd:estat aroots}, {cmd:estat acplot}, {cmd:irf} and
{cmd:psdensity}. {cmd:e(cmd)} is {cmd:arima}.

{pstd}
{bf:Forecasts.} With {opt forecast(#)}, {cmd:arimaauto} forecasts the best
model {it:#} periods after the end of the estimation sample, as
{cmd:forecast()} of an {cmd:auto.arima()} fit in R and {opt forecast()} of
{helpb etsauto}:

{phang2}{c -} the means are the dynamic forecasts of {cmd:e(depvar)}
({cmd:predict} {it:newvar}{cmd:, xb dynamic()}) integrated over the
differences of the model only, from the actual values of {it:depvar}, so that
{cmd:arimaauto LD.y} forecasts {cmd:LD.y} exactly as a model of a generated
{cmd:z = LD.y} does (and as {cmd:forecast(auto.arima(z))} in R);{p_end}
{phang2}{c -} in the default mode, the variances are
sigma^2 (1 + psi_1^2 + ... + psi_({it:h}−1)^2), with the psi weights of the MA
polynomial divided by the AR polynomial and the differences of the model,
and the ML sigma^2 of {cmd:arima} (for ARMA models, they equal the variances
of {cmd:predict, mse dynamic()});{p_end}
{phang2}{c -} with {opt r}, the variances are those of R's {cmd:forecast()}:
{cmd:KalmanForecast()} from the final state of R's filter (which also
reflects the uncertainty of the state in short series), times the sigma^2
of {cmd:auto.arima()}, the sum of the squared standardized residuals of R's
filter (including those of the first {it:d} + {it:D}{it:s} observations)
over {it:N} − {it:k};{p_end}
{phang2}{c -} the intervals are mean ± z sd, at the level
{opt flevel()}.{p_end}

{pstd}
With {it:indepvars}, their values in the forecast periods must be in the
data (add the periods with {helpb tsappend} and fill them in). The data are
not changed.

{pstd}
{bf:Replay.} {cmd:arimaauto} without arguments redisplays the last results
(with {opt nomodels}, without the table of the model space) from
{cmd:r()} and returns them again; it is therefore possible only until
another r-class command replaces {cmd:r()}.

{marker remarks}{...}
{title:Remarks}

{pstd}
{bf:Agreement with R.} With option {opt r}, {cmd:arimaauto} selects the same
model as {cmd:forecast::auto.arima()} (forecast 9.1.0) on the R datasets
AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage,
nottem, sunspot.year, austres, ldeaths, uspop, Nile, LakeHuron, co2,
JohnsonJohnson, nhtemp, BJsales, wineind and woolyrnq and on a regression
with ARIMA errors, with stepwise, bulk, BIC and exact variants. Its AICc,
forecasts and interval widths agree with R's to at least four significant
digits, and 96% of all candidate models have the same criterion as in R's
trace (to 0.01). The certification do-file
{bf:arimaauto_r_certification.do} asserts the results of R for AirPassengers
and gnp96 (models, likelihoods and forecasts).

{pstd}
The other candidates differ where R's {cmd:getQ0()} fails near
non-stationarity (R rejects such a model, the exact covariance does not) or
where the BFGS path, sensitive to rounding, ends at a different point.

{pstd}
{bf:Settings ignored in the R mode.} With {opt r}, {opt hegy()},
{opt dfgls()}, {opt kpss()}, {opt mode()}, {opt maxlag()} and {opt level()}
are ignored (with a note), and weights are not allowed. {opt arima()} and
{opt sarima()} fix {it:d}, {it:D} and {it:s} (R's {cmd:d}, {cmd:D} and
{cmd:frequency()}) and give the starting {it:p}, {it:q}, {it:P} and
{it:Q}.

{pstd}
{bf:The Mata class.} The default mode is an interface for the Mata class
{bf:ARIMAAuto}, which can be extended by inheritance and used as a base for
other programs. It is a child of {bf:AssociativeArray} and stores its
settings and results under keys:

        {cmd:. mata: AA = ARIMAAuto()}
        {cmd:. mata: AA.put("key", value)}
        {cmd:. mata: AA.get("key")}

{pstd}
The keys, in the order in which they should be set, are:

{phang2}{c -} {bf:varlist} ({varlist}), {bf:ifin} ({ifin}) and {bf:iw}
([{it:{help weight}}]), string scalars;{p_end}
{phang2}{c -} {bf:o_hegy}, {bf:o_dfgls}, {bf:o_kpss} and {bf:o_arima}
(options of the commands), {bf:mode} and {bf:ic} (criteria), string
scalars;{p_end}
{phang2}{c -} {bf:f_s}, {bf:f_i}, {bf:f_sw} and {bf:f_t} (flags of the
seasonal and integrated models, the stepwise search and the trace) and
{bf:level}, real scalars; the key {bf:f_s} keeps the user's setting,
and {bf:f_se} (set by the search) is 0 if the data are not monthly or
quarterly;{p_end}
{phang2}{c -} {bf:L}, {bf:T} and {bf:MS}, the limits, tests and models,
real matrices.{p_end}

{pstd}
{bf:L} is a 1 × 8 vector, of which {cmd:r(limits)} is the transpose.
{bf:T} is a . × 6 matrix, of which {cmd:r(tests)} is a copy. {bf:MS} is a
. × 13 matrix, of which {cmd:r(models)} is the subset
{cmd:AA.get("MS")[,(1,3,4,6,8,10..13)]}; the omitted columns are {it:d},
{it:D}, {it:s} and the largest inverse root, and column 13 is the AICc.
{cmd:arimaauto.ado} shows how they are used.

{pstd}
The virtual function {bf:get_cv_seas()} returns the critical values
(test × 0.01, 0.05, 0.10) of {helpb hegy}, read from a copy of the matrix
{cmd:cv} that {helpb hegy} leaves (a matrix {cmd:cv} of the user is restored
before the call, so that it is kept even if a child class stops with an
error); its second row is used. A child
class can replace it for another seasonal test. The rows of a search are
appended to {bf:T} (a {bf:T} put before is kept above them, with its
flags), and {it:D} follows the row just added. {bf:ARIMAAuto} treats a unit
root as present if the statistic exceeds the critical value, so that the
signs may need to be adjusted for tests other than {helpb hegy},
{helpb dfgls:[TS] dfgls} and {helpb kpss}. All estimations in
{bf:ARIMAAuto} are performed under {cmd:version 16.0}.

{marker examples}{...}
{title:Examples}

{pstd}
Examples 1 to 4 use the default mode, which is specific to Stata and needs
{helpb hegy} and {helpb kpss} (see Requirements above).
Examples 5 to 7 use option {opt r}; the lines {cmd:* in R:} show the call of
{cmd:auto.arima()} that gives the same model, and the comments below them
the result of R ({bf:forecast} 9.1.0) and of {cmd:arimaauto}.

        * Example 1: annual data, default mode
        * sample (life expectancy in the U.S., 1900-1999)
        {cmd:. sysuse uslifeexp, clear}
        {cmd:. tsset year}

        * model: the tests choose d, the stepwise search p, q and the constant
        {cmd:. arimaauto le}
        * best model: ARIMA(0,1,3) with constant

        * results
        {cmd:. return list}
        {cmd:. matrix list r(tests)}
        {cmd:. matrix list r(models)}
        {cmd:. display "best: `r(best)', row " r(bestmodel)}

        * Example 2: quarterly data, seasonal and regular unit root tests
        * sample (U.S. GNP, 1967q1-2002q2)
        {cmd:. sysuse gnp96, clear}

        * model: hegy chooses D, dfgls and kpss choose d
        {cmd:. arimaauto gnp96}
        * best model: ARIMA(2,0,1)(2,1,2,4) with constant

        * models without seasonal terms, by the AIC, stationary, or with
        * a stricter limit for the inverse roots
        {cmd:. arimaauto gnp96, noseasonal ic(aic) nomodels}
        {cmd:. arimaauto gnp96, stationary noseasonal nomodels}
        {cmd:. arimaauto gnp96, noseasonal invroot(.99) nomodels}

        * options of the tests: OLS detrending with a trend in hegy, no
        * trend in dfgls and kpss, the 10% level, the lag by the BIC
        {cmd:. arimaauto gnp96, hegy(nogls det(trend)) dfgls(notrend) }{...}
{cmd:kpss(notrend) level(90) nomodels}
        {cmd:. arimaauto gnp96, mode(bic) maxlag(8) nomodels}

        * bulk estimation of at most 20 models instead of the stepwise search
        {cmd:. arimaauto gnp96, nostepwise maxmodels(20) nomodels}

        * Example 3: a regressor and options of arima
        * sample (West German investment and income, quarterly)
        {cmd:. webuse lutkepohl2, clear}

        * model with dln_inc as a regressor
        {cmd:. arimaauto dln_inv dln_inc, noseasonal}
        * best model: ARIMA(0,0,1) without constant

        * no constant in any model and robust standard errors
        {cmd:. arimaauto dln_inv dln_inc, noseasonal noconstant }{...}
{cmd:vce(robust) nomodels}

        * Example 4: monthly data, fixed differences and forecasts
        * sample (airline passengers, 1949-1960)
        {cmd:. webuse air2, clear}

        * model: sarima() fixes D = 1 and the period 12
        {cmd:. arimaauto air, sarima(0,1,0,12)}
        * best model: ARIMA(3,0,2)(0,1,0,12) with constant

        * logarithms, fixed d = 1 and D = 1, search from ARIMA(0,1,1)(0,1,1,12)
        {cmd:. generate double lair = ln(air)}
        {cmd:. arimaauto lair, arima(0 1 1) sarima(0,1,1,12) nomodels}

        * forecasts with 80% intervals
        {cmd:. arimaauto air, sarima(0,1,0,12) forecast(12) flevel(80) nomodels}
        {cmd:. matrix list r(forecasts)}

        * Example 5: auto.arima() of R
        * sample (AirPassengers; the time variable of air2 is not monthly,
        * so that period(12) gives R's frequency)
        {cmd:. webuse air2, clear}

        * in R: auto.arima(AirPassengers)
        {cmd:. arimaauto air, r period(12)}
        * R and arimaauto: ARIMA(2,1,1)(0,1,0)[12], AICc 1018.165

        * in R: auto.arima(AirPassengers, ic = "bic")
        {cmd:. arimaauto air, r period(12) ic(bic) nomodels}
        * R and arimaauto: ARIMA(1,1,0)(0,1,0)[12]

        * in R: auto.arima(AirPassengers, seasonal = FALSE)
        {cmd:. arimaauto air, r noseasonal nomodels}
        * R and arimaauto: ARIMA(4,1,2) with drift (with constant)

        * in R: auto.arima(AirPassengers, d = 1, D = 1)
        {cmd:. arimaauto air, r arima(0 1 0) sarima(0 1 0 12) nomodels}
        * R and arimaauto: ARIMA(2,1,1)(0,1,0)[12]

        * in R: auto.arima(AirPassengers, max.p = 2, max.q = 2, max.P = 1,
        *       max.Q = 1, max.order = 4, stepwise = FALSE)
        {cmd:. arimaauto air, r period(12) max(2 2) mmax(1 1) nostepwise }{...}
{cmd:maxorder(4) nomodels}
        * R and arimaauto: ARIMA(2,1,1)(0,1,0)[12]

        * the estimation of the best model by Stata's arima
        {cmd:. arimaauto air, r period(12) stataml nomodels}

        * Example 6: logarithms, stationary models and forecasts in R mode
        {cmd:. generate double lair = ln(air)}

        * in R: auto.arima(log(AirPassengers))
        {cmd:. arimaauto lair, r period(12) nomodels}
        * R and arimaauto: ARIMA(0,1,1)(0,1,1)[12], AICc -483.210

        * in R: auto.arima(log(AirPassengers), stepwise = FALSE,
        *       approximation = FALSE)
        {cmd:. arimaauto lair, r period(12) nostepwise }{...}
{cmd:approximation(false) nomodels}
        * R and arimaauto: ARIMA(0,1,1)(0,1,1)[12]

        * in R: auto.arima(log(AirPassengers), stationary = TRUE)
        {cmd:. arimaauto lair, r period(12) stationary nomodels}
        * R and arimaauto: ARIMA(1,0,0)(0,0,2)[12] with non-zero mean

        * in R: forecast(auto.arima(AirPassengers), h = 12, level = 80)
        {cmd:. arimaauto air, r period(12) forecast(12) flevel(80) nomodels}
        {cmd:. matrix list r(forecasts)}
        * R and arimaauto: h = 1, 445.63 [430.89, 460.38];
        *                  h = 12, 465.51 [440.82, 490.19]

        * Example 7: quarterly data in R mode, results and postestimation
        {cmd:. sysuse gnp96, clear}

        * in R: auto.arima(gnp96), with gnp96 a quarterly ts object
        {cmd:. arimaauto gnp96, r}
        * R and arimaauto: ARIMA(2,2,1)

        * in R: auto.arima(gnp96, approximation = TRUE)
        {cmd:. arimaauto gnp96, r approximation(true) nomodels}
        * R and arimaauto: ARIMA(1,2,1)

        * no constant in any model, forecasts with 80% intervals
        {cmd:. arimaauto gnp96, r noconstant forecast(8) flevel(80) nomodels}

        * results: the replay and the postestimation of arima
        {cmd:. return list}
        {cmd:. matrix list r(models)}
        {cmd:. arimaauto, nomodels}
        {cmd:. estat aroots, nograph}
        {cmd:. predict double res, residuals}

{marker results}{...}
{title:Stored results}

{pstd}
{cmd:arimaauto} stores the estimates of the best model in {cmd:e()} (see
{manhelp arima TS}); in the R mode, {cmd:e(converged)} is that of the BFGS.
In addition, the following is stored in {cmd:r()}:

{synoptset 23 tabbed}{...}
{p2col 5 23 26 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}number of observations of the best model{p_end}
{synopt:{cmd:r(np)}}number of parameters of the best model{p_end}
{synopt:{cmd:r(bestmodel)}}row of the selected model in {cmd:r(models)} (in
       the default mode, the row of the best {opt ic()}; with {opt r}, the
       row of the final ML fit){p_end}
{synopt:{cmd:r(maxllf)}}row of the model with the largest LLF{p_end}
{synopt:{cmd:r(minaic)}}row of the model with the smallest AIC{p_end}
{synopt:{cmd:r(minsic)}}row of the model with the smallest SIC{p_end}
{synopt:{cmd:r(minaicc)}}row of the model with the smallest AICc{p_end}
{synopt:{cmd:r(period)}}seasonal period of the model space ({bf:1} for
       non-seasonal models){p_end}
{synopt:{cmd:r(d)}}number of regular differences (with {opt r}){p_end}
{synopt:{cmd:r(D)}}number of seasonal differences (with {opt r}){p_end}
{synopt:{cmd:r(sigma2)}}variance of the residuals as in R (with
       {opt r}){p_end}
{synopt:{cmd:r(flevel)}}level of the prediction intervals (with
       {opt forecast()}){p_end}

{p2col 5 23 26 2: Macros}{p_end}
{synopt:{cmd:r(best)}}the best model, e.g.
       {bf:ARIMA(2,1,1)(0,1,0,12) without constant}{p_end}
{synopt:{cmd:r(mode)}}{bf:default} or {bf:r}{p_end}
{synopt:{cmd:r(icarima)}}criterion of the model selection{p_end}
{synopt:{cmd:r(ictests)}}lag criterion of the unit root tests ({bf:kpss}
       with {opt r}){p_end}
{synopt:{cmd:r(approximation)}}{bf:true} or {bf:false} (with
       {opt r}){p_end}

{p2col 5 23 26 2: Matrices}{p_end}
{synopt:{cmd:r(models)}}all estimated models: AR, MA, MAR, MMA, const, LLF,
       AIC, SIC and AICc (with {opt r}, also approx: {bf:1} for a CSS
       criterion, {bf:0} for an ML fit){p_end}
{synopt:{cmd:r(tests)}}unit root tests: unit root ({bf:1} if indicated),
       lags, statistic and the 1%, 5% and 10% critical values (with
       {opt r}: the seasonal strength, with its threshold 0.64 as the 5%
       value, and the KPSS tests){p_end}
{synopt:{cmd:r(forecasts)}}step, time, mean, lower and upper (with
       {opt forecast()}){p_end}
{p2colreset}{...}

{pstd}
The hidden matrix {cmd:r(limits)}, listed by {cmd:return list, all}, holds
the limits of the model space: AR, MA, MAR, MMA, invroot, lags, models and
iterations.

{pstd}
For models with differences, {cmd:e(ll)} is the log likelihood of
{cmd:arima}, i.e. of the differenced series; in the R mode, R's log
likelihood is the LLF of the selected row of {cmd:r(models)}. The results
in {cmd:r()} are replaced by any later r-class command, e.g.
{cmd:estat aroots}; save them first (e.g. {cmd:matrix M = r(models)}) if
they are needed afterward.

{marker warnings}{...}
{title:Warnings and troubleshooting}

{pstd}
{cmd:arimaauto} skips the candidate models that cannot be estimated or are
not admissible; with {opt trace(2)}, the messages of {cmd:arima} (e.g.
{it:convergence not achieved} or {it:(backed up)}) are displayed. It stops
with an error message in the following cases:

{phang2}{c -} {it:hegy not found} or {it:kpss not found} (r(499)): the
default mode needs both packages; install them or use option
{opt r};{p_end}
{phang2}{c -} {it:command may not be used with panel data} (r(459)): use
{helpb xtarimau};{p_end}
{phang2}{c -} {it:hegy must be used with monthly or quarterly data} or
{it:observation numbers out of range for hegy} (r(459)): the seasonal test
of the default mode, which runs only with seasonality, without
{opt sarima()} and without {opt stationary}; use {opt noseasonal},
{opt stationary}, {opt sarima()} or option {opt r} with
{opt period()};{p_end}
{phang2}{c -} {it:the sample of ... has gaps} (r(498)): the unit root
tests of the default mode need a sample without gaps; restrict the sample,
or use {opt arima()} and {opt sarima()}, or {opt stationary};{p_end}
{phang2}{c -} {it:... is constant in the sample} and
{it:... returned no test statistic} (r(2001)): the unit root tests are
undefined for a constant series, and {helpb hegy},
{helpb dfgls:[TS] dfgls} or {helpb kpss} returned no statistic for a short
series; use {opt arima()} and {opt sarima()}, {opt stationary} or a longer
series;{p_end}
{phang2}{c -} {it:level(#) cannot be used with the unit root tests} and
{it:maxlag(0) cannot be used with hegy} (r(198)): the critical values exist
at 90, 95 and 99 only, and {helpb hegy} needs at least one lag;{p_end}
{phang2}{c -} {it:option r requires a contiguous time series without gaps}
(r(459)): restrict the sample with {cmd:if} or {cmd:in} or fill the gaps
({helpb tsfill});{p_end}
{phang2}{c -} {it:option stataml and the options of arima need a series}
{it:without missing values} (r(459)): missing values are allowed only in the
Mata estimation;{p_end}
{phang2}{c -} {it:weights not allowed with option r} (r(101)) and
{it:option ... requires option r} (r(198)): weights only in the default
mode; {opt period()}, {opt approximation()}, {opt maxorder()}, {opt missing} and
{opt stataml} only with {opt r};{p_end}
{phang2}{c -} {it:dependent variable may not be named ...} (r(198)): rename
a {it:depvar} named {cmd:ARMA}, {cmd:ARMA}{it:#} or {cmd:sigma};{p_end}
{phang2}{c -} {it:convergence failure or at least one eigenvalue is at least}
... (r(430), default mode) and {it:no suitable ARIMA model found} or
{it:no ARIMA model able to be estimated} (r(430), R mode): every model
failed or was rejected by the root check; relax {opt invroot()}, raise
{opt iterate()} or fix the orders;{p_end}
{phang2}{c -} {it:the data follow a simple polynomial and are not suitable}
{it:for ARIMA modeling} (r(459), R mode): the third or a higher difference is
constant; R stops, too;{p_end}
{phang2}{c -} {it:option ... not allowed} and other errors of {cmd:arima}
(r(198)): every native candidate tried rejected the options with r(198).
Check the option syntax and, for {opt state0()} or {opt p0()}, the matrix
dimensions allowed by the specified orders;{p_end}
{phang2}{c -} {it:forecast(): ...} (r(498)): the {it:indepvars} or the past
values of {it:depvar} are missing in the periods that the forecasts
need.{p_end}

{pstd}
The bulk estimation of seasonal models estimates up to 324 models; use
{opt maxmodels()}. Some models may take long to converge, or the optimizer
may stall on flat regions with repeated {it:(backed up)} messages (with
{opt trace(2)}); the break key stops the command with r(1) and releases the
held estimates. A note reports a stepwise search stopped at the model limit
{opt maxmodels()}, or a limit reached before any model could be
estimated.

{marker limitations}{...}
{title:Limitations}

{phang}{c -} {bf:The default mode is not auto.arima().} Its tests and its
search differ by design (see {help arimaauto##rmode:R mode}); use option
{opt r} to replicate R.{p_end}
{phang}{c -} {bf:Precision of the R mode.} The coefficients agree with R's
up to R's own convergence precision (about 1e-4 in flat directions). A model
where R's {cmd:getQ0()} fails near non-stationarity, or where the BFGS path
ends at another point, can be ranked differently from R's
trace.{p_end}
{phang}{c -} {bf:Degenerate series.} With {opt r}, a constant series and a
series whose differences are constant (e.g. a linear trend) get
ARIMA(0,{it:d},0)(0,{it:D},0) without a search, as in R. {helpb arima} cannot
estimate this model, so that {cmd:arimaauto} posts it itself, without standard
errors; an infinite likelihood or criterion of R is missing in Stata. If
{it:indepvars} explain {it:depvar} without any error, R stops with a
singular matrix, and {cmd:arimaauto} returns the exact fit.{p_end}
{phang}{c -} {bf:Models that arima cannot evaluate.} If {helpb arima} rejects
the final estimates of the R mode (e.g. {it:insufficient observations}),
{cmd:arimaauto} posts them itself, without standard errors, and
{cmd:e(cmd)} is {cmd:arimaauto}: use {opt forecast()}, as {cmd:predict} after
{cmd:arima} is not available then.{p_end}
{phang}{c -} {bf:Missing values.} With {opt r}, missing values within the
series are filtered over, as in R, and so are periods with missing
{it:indepvars}. Those at the start are left out, and those at the end, too,
unless {opt missing} is specified: R keeps them, and its forecasts begin after
them. The default mode leaves out all missing values.{p_end}
{phang}{c -} {bf:Models close to the limits.} In seasonal models of
incomplete series, R's optimizer may stop on rounding errors, and a
candidate is then rejected. In a test of 109 short, constant and incomplete
series, R selected another model in two; it also changed its own selection
there when the data were multiplied by 1 + 1e-13.{p_end}
{phang}{c -} {bf:Restrictions of the R mode.} Weights are not allowed, the
sample must be a contiguous series without gaps in time, and the settings of
the unit root tests are ignored.{p_end}
{phang}{c -} {bf:Speed.} The default mode estimates every candidate by
{cmd:arima}, so that its bulk estimation of seasonal models is slow. In a
test of seven series, the R mode was up to 17 times faster than with
{opt stataml}, but 4 to 40 times slower than R itself, as Mata is
interpreted.{p_end}
{phang}{c -} {bf:Log likelihood in e().} For models with differences,
{cmd:e(ll)} is that of the differenced series, not R's diffuse likelihood,
which is in {cmd:r(models)}. {cmd:e(sigma)} is the ML estimate of {cmd:arima};
the {cmd:sigma2} of R is {cmd:r(sigma2)}. After a seasonal difference, the
constant in {cmd:e(b)} is that of the differenced series, i.e. the drift of R
times the period.{p_end}

{marker whatsnew}{...}
{title:What's new in version 1.3.0}

{pstd}
Version 1.3.0 corresponds to {bf:forecast} 9.1.0 (version 1.2.0 to 9.0.x).
Only option {opt r} changes:

{p 8 10 2}
- if the model ARIMA(0,{it:d},0)(0,{it:D},0) without a constant is the best
starting model, the stepwise search goes on without a constant, as in
{cmd:auto.arima()} since {bf:forecast} 9.1.0. Before, the neighbors had a
constant, so that another model could be selected, mostly for series that
vary around 0 and for differenced series without a drift;{p_end}
{p 8 10 2}
- all candidates with differences are estimated on R's likelihood; before,
this applied to the selected model only, so that a candidate could be
rejected that R accepts, and another model selected;{p_end}
{p 8 10 2}
- missing values of {it:depvar} and {it:indepvars} within the series are
allowed, and {opt missing} keeps those at its end, as in R;{p_end}
{p 8 10 2}
- models of series with very large values are no longer rejected because of
the tolerance of a matrix inversion in Mata, which was larger than in R;{p_end}
{p 8 10 2}
- {cmd:r(sigma2)} returns the {cmd:sigma2} of R;{p_end}
{p 8 10 2}
- a constant series and constant differences get a model, as in R, instead of
an error;{p_end}
{p 8 10 2}
- estimates that {helpb arima} cannot evaluate, mostly of short series, are
posted without standard errors; the command stopped with the error of
{cmd:arima}.{p_end}

{title:What's new in version 1.2.0}

{pstd}
Version 1.2.0 adds the R mode and the AICc and fixes the stopping rule of
the stepwise search:

{p 8 10 2}
- option {opt r} replicates {cmd:auto.arima()} of the R package
{bf:forecast} 9.0 with its default arguments, computed in Mata: the STL
seasonal strength, the KPSS test, the AICc, R's starting models and
sequence of neighbors, the root check at 1.01, R's CSS-ML estimation (a
Mata port of {cmd:stats::arima()}) and the CSS approximation, with the
options {opt period()}, {opt approximation()}, {opt maxorder()} and
{opt stataml};{p_end}
{p 8 10 2}
- {cmd:ic(aicc)} in both modes, an AICc column in {cmd:r(models)} and
{cmd:r(minaicc)};{p_end}
{p 8 10 2}
- options {opt forecast()} and {opt flevel()} (forecasts with prediction
intervals in {cmd:r(forecasts)}, as R's {cmd:forecast()}) and
{opt nomodels}, as in {helpb etsauto};{p_end}
{p 8 10 2}
- {cmd:r(mode)}, {cmd:r(bestmodel)} and {cmd:r(period)}, with {opt r} also
{cmd:r(approximation)}, {cmd:r(d)} and {cmd:r(D)}; the replay keeps all of
them;{p_end}
{p 8 10 2}
- the stepwise search continues while the criterion improves; it usually
stopped after the first iteration and did not stop for negative criteria,
so that the default mode can select a better model than 1.1.0;{p_end}
{p 8 10 2}
- {opt noconstant} removes the constant from all models, in the search too
(it was passed to {cmd:arima} twice, which failed, or it was switched on
again by the search); with {opt r}, it is R's {cmd:allowmean = FALSE} and
{cmd:allowdrift = FALSE};{p_end}
{p 8 10 2}
- the default mode respects {opt max()} and {opt mmax()} for every model
(the starting models and the neighbor with {it:p} + 1 were not limited);
an invalid option of {cmd:arima} stops the command with r(198); no model is
estimated twice, and {opt maxmodels()} limits the stepwise search too (it
limited only the bulk estimation, where a repeated explicit start could drop
a model of the grid or stop with r(3301)); with {opt noseasonal}, the
seasonal orders of {opt sarima()} no longer make the starting model look
different from the same non-seasonal model, and {opt sarima()} alone no
longer puts the default starting models before the bulk grid; with
{opt stationary}, the starting model is no longer differenced by the
{it:d} of {opt arima()} or the {it:D} of {opt sarima()};{p_end}
{p 8 10 2}
- the frequency and sample checks of {helpb hegy} apply only when the
seasonal test runs, so that {opt stationary} or {opt sarima()} work with
yearly data and short quarterly or monthly series;{p_end}
{p 8 10 2}
- the unit root tests: {opt mode(bic)} and {opt mode(seq)} use the lags
selected by {helpb dfgls:[TS] dfgls} (both stopped with a conformability
error), {opt maxlag(0)} and {opt maxlag(1)} work for
{helpb dfgls:[TS] dfgls} and {helpb kpss}, {opt level(99)} uses the 1%
critical values (it used the 5% ones), an explicit {opt level()} is used
even if {helpb clevel:c(level)} is not 90, 95 or 99, and a sample with gaps,
a constant series or a test without a statistic stops with a message (r(498)
or r(2001)) instead of a conformability error;{p_end}
{p 8 10 2}
- {opt hegy(nogls)} detrends by OLS (it was ignored, and {helpb hegy} always
used GLS), and the tests of {it:d} use the series differenced seasonally
{it:D} times (they used the seasonal difference whenever the period was
estimated, even with {it:D} = 0, and never with {opt sarima()}); the
critical values of {helpb hegy} follow {opt d()} and {opt de()} as well as
{opt det()} (the abbreviations gave those of {cmd:det(seas)}), and malformed
tokens such as {cmd:gs} or {cmd:nogs} are left to {helpb hegy}, which
rejects them; only the top-level options of {opt hegy()} are read (an
argument such as {cmd:residuals( nogls )} was taken for {opt nogls}), and
the native call and the critical values use the same GLS/OLS setting; the
critical values are those {helpb hegy} computed for its test (the package
computed them for the terms it read from {opt det()}, which could differ,
e.g. with quotes or a macro reference in the value); the automatically
selected {it:d} is at most 2, as
in R (it had no limit, so that, e.g., 21 months gave {it:d} = 3 and a
search that did not finish);{p_end}
{p 8 10 2}
- the options reach {cmd:arima}, {helpb hegy}, {helpb dfgls} and
{helpb kpss} unchanged, except for those set by {cmd:arimaauto}, which are
removed only as whole options: an apostrophe or a lone macro quote, e.g.
{cmd:hegy(nogls det("'"))}, stopped with a Mata error (r(3000)), also when
the seasonal test did not run, and a label such as {cmd:"ar(1) noise"} in
{opt mlopts()} with r(198); {opt approximation()} without {opt r} stops
with r(198) whatever its text; {opt maxlag()} of {opt dfgls()} and
{opt kpss()} is removed in any abbreviation (e.g. {cmd:dfgls(m(2))} set
the lag, which could change the selected model, and {cmd:kpss(m(2))}
stopped with r(198)); options written without a space, such as
{cmd:maxlag(2)generate(g)}, are read as two options (they were dropped
together or rejected), and an option name followed by blanks or a tab
before its argument, such as {cmd:maxlag (2)}, is read as one option (it
was not removed, so that {cmd:dfgls(maxlag (2))} set the lag and
{cmd:mar1}<tab>{cmd:(1,4)} fitted a hidden seasonal term);
{opt mar1()}...{opt mar8()} and
{opt mma1()}...{opt mma8()} are ignored, as {opt ar()} and {opt ma()},
also with {opt r} (they fitted seasonal coefficients that
{cmd:r(best)} did not report, e.g. with {opt noseasonal}); missing
critical values of {helpb hegy} give r(2001) (they gave r(3301)); the
other options are passed byte for byte (a tab became a blank), and an
{opt arima()}, {opt sarima()} or {opt iterate()} that {cmd:arimaauto}
cannot read, e.g. with a tab from a macro before the parenthesis, stops
with r(198) (it was ignored);{p_end}
{p 8 10 2}
- in the class {bf:ARIMAAuto}, {it:D} follows the {helpb hegy} row just
added to {bf:T} (it followed the first row, so that a {bf:T} put before,
as the help suggested, gave a wrong {it:D}), and the default starting
models are used when an object is used again (the model space of the
earlier search was used instead); an object used again tests seasonality
again (after yearly data, it ignored seasonality and {opt sarima()}), and
a new {opt level()} no longer changes the flags of earlier rows of
{bf:T};{p_end}
{p 8 10 2}
- a series with a delta other than 1, the {cmd:by} prefix, an {cmd:if}
qualifier in the default mode and seasonal coefficients at period 2 are
handled correctly; a {it:depvar} named {cmd:ARMA}, {cmd:ARMA}{it:#} or
{cmd:sigma} is rejected;{p_end}
{p 8 10 2}
- {cmd:arimaauto} requires Stata 16, restores the sort order of the data,
uses temporary Mata objects (it no longer overwrites {cmd:AA}, {cmd:bm} and
{cmd:j}) and passes the break key on (r(1));{p_end}
{p 8 10 2}
- detailed examples of the default mode and of option {opt r}, with the
calls of {cmd:auto.arima()} of R that give the same models.{p_end}

{title:What's new in version 1.1.0}

{p 8 10 2}
- better handling of the break key, better error messages for panel data
and {helpb hegy}, fixes in the Mata code.{p_end}

{title:Author}

{pstd}
{bf:Ilya Bolotov}
{break}Prague University of Economics and Business
{break}Prague, Czech Republic
{break}{browse "mailto:ilya.bolotov@vse.cz":ilya.bolotov@vse.cz}

{pstd}
The R mode (versions 1.2.0 and 1.3.0) was prepared with the assistance of Claude
(Anthropic), an AI assistant.

{pstd}
    Thanks for citing this software and my works on the topic:

{p 8 8 2}
    Bolotov, I. (2022). ARIMAAUTO: Stata module to find the best ARIMA model
    with the help of a Stata-adjusted Hyndman-Khandakar (2008) algorithm.
    Available from {browse "https://ideas.repec.org/c/boc/bocode/s459043.html"}.

{marker references}{...}
{title:References}

{phang}
del Barrio Castro, T., A. Bodnar, and A. Sansó. 2015. Numerical
distribution functions for seasonal unit root tests with OLS and GLS
detrending. Working Paper 73, DEA, University of the Balearic Islands.
{browse "http://dea.uib.es/digitalAssets/353/353054_w73.pdf"}.

{phang}
del Barrio Castro, T., D. R. Osborn, and A. M. R. Taylor. 2016. The
performance of lag selection and detrending methods for HEGY seasonal unit
root tests. {it:Econometric Reviews} 35: 122–168.

{phang}
Hall, A. 1994. Testing for a unit root in time series with pretest
data-based model selection. {it:Journal of Business and Economic Statistics}
12: 461–470.

{phang}
Hylleberg, S., R. F. Engle, C. W. J. Granger, and B. S. Yoo. 1990.
Seasonal integration and cointegration. {it:Journal of Econometrics} 44:
215–238.

{phang}
Hyndman, R. J., and Y. Khandakar. 2008. Automatic time series forecasting:
The forecast package for R. {it:Journal of Statistical Software} 27(3):
1–22.

{phang}
Kwiatkowski, D., P. C. B. Phillips, P. Schmidt, and Y. Shin. 1992. Testing
the null hypothesis of stationarity against the alternative of a unit root:
How sure are we that economic time series have a unit root?
{it:Journal of Econometrics} 54: 159–178.

{phang}
Ng, S., and P. Perron. 2001. Lag length selection and the construction of
unit root tests with good size and power. {it:Econometrica} 69:
1519–1554.

{phang}
Rodrigues, P. M. M., and A. M. R. Taylor. 2007. Efficient tests of the
seasonal unit root hypothesis. {it:Journal of Econometrics} 141: 548–573.

{phang}
Schwert, G. W. 1989. Tests for unit roots: A Monte Carlo investigation.
{it:Journal of Business and Economic Statistics} 7: 147–159.
{p_end}
