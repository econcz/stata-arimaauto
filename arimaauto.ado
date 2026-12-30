*! version 1.3.0  30dec2026  I I Bolotov
program define arimaauto, rclass byable(recall) sortpreserve
	version 16.0
	/*
		Finds the best [S]ARIMA[X] model with the help of the Hyndman-Khandakar
		algorithm through stepwise traversing of the model space or a bulk
		estimation. The user can choose between LLF, AIC, SIC and AICc and pass
		arguments to arima (estimation), hegy, dfgls, and kpss (unit root tests)
		commands. The output is consistent with (SSC) arimasel. Option r
		replicates auto.arima() of the R package forecast 9.1.0 instead.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 30 December 2026
	*/
	tempname limits tests msp vmaxLLF vminAIC vminSIC vminAICc AA bm JJ fc
	// replay last result
	if replay() {
		if _by() {
			error 190
		}
		cap confirm mat r(models)
		if _rc {
			di as err "results of arimaauto not found"
			exit 301
		}
		/* copy return values                                                 */
		loc  best    `"`r(best)'"'
		loc  ictests `"`r(ictests)'"'
		loc  icarima `"`r(icarima)'"'
		loc  rmode   `"`r(mode)'"'
		loc  approx  `"`r(approximation)'"'
		/* copy only existing matrices (mat X = r(absent) gives a missing)  */
		foreach m in limits tests {
			cap confirm mat r(`m')
			if ! _rc mat ``m'' = r(`m')
		}
		mat `msp'  = r(models)
		sca `vmaxLLF' = r(maxllf)
		sca `vminAIC' = r(minaic)
		sca `vminSIC' = r(minsic)
		cap sca `vminAICc'= r(minaicc)
		loc rbest  `"`r(bestmodel)'"'
		loc rd     `"`r(d)'"'
		loc rD     `"`r(D)'"'
		loc rm     `"`r(period)'"'
		loc flevel `"`r(flevel)'"'
		loc rsig2  `"`r(sigma2)'"'
		cap confirm mat r(forecasts)
		if ! _rc mat `fc' = r(forecasts)
		syntax [, noMODels]
		_arimaauto_display `tests' `msp' `vmaxLLF' `vminAIC' `vminSIC'      ///
		                   `vminAICc' "`icarima'" "`models'" "`rbest'"		///
		                   `"`best'"' `fc' "`flevel'"
		/* return output                                                      */
		cap ret        loc best     `"`best'"'
		cap ret        loc ictests  `"`ictests'"'
		cap ret        loc icarima  `"`icarima'"'
		cap ret        loc mode     `"`rmode'"'
		if "`approx'" != "" ret loc approximation `"`approx'"'
		if "`rd'"     != "" ret sca d      = `rd'
		if "`rD'"     != "" ret sca D      = `rD'
		if "`rm'"     != "" ret sca period = `rm'
		if "`rsig2'"  != "" ret sca sigma2 = `rsig2'
		if "`rbest'"  != "" ret sca bestmodel = `rbest'
		if "`flevel'" != "" ret sca flevel = `flevel'
		cap ret        mat forecasts = `fc'
		cap ret hidden mat limits = `limits'
		cap ret        mat tests  = `tests'
		cap ret        mat models = `msp'
		cap ret        sca maxllf = `vmaxLLF'
		cap ret        sca minaic = `vminAIC'
		cap ret        sca minsic = `vminSIC'
		cap ret        sca minaicc= `vminAICc'
		cap ret        sca N      = e(N)
		cap ret        sca np     = e(df_m) + 1
		exit 0
	}
	// syntax
	syntax																	///
	[varlist(ts fv)] [if] [in] [iw] [,										///
		ARIMA(numlist int min=3 max=3 >-1)									///
		SARIMA(numlist int min=4 max=4 >-1)									///
		MAX(numlist int min=2 max=2 >-1)									///
		MMAX(numlist int min=2 max=2 >-1)									///
		HEGY(string asis) DFGLS(string asis) KPSS(string asis)				///
			MAXLag(numlist integer >=0 max=1)								///
		Level(cilevel) Mode(string) IC(string)								///
		STATionary noSEASonal												///
		noSTEPwise															///
			MAXModels(numlist integer >=1 max=1)							///
		INVRoot(real -1)													///
		R PERiod(numlist int max=1 >0) APPROXimation(string)				///
			MAXOrder(integer -1) STATAml MISsing							///
		ITERate(int 100) TRACE(int 0) noMODels								///
		FORecast(integer 0) FLevel(cilevel) *								///
	]
	// adjust and preprocess options
	loc iw        = cond(`"`weight'`exp'"' == "", "",  `"[`weight'`exp']"'     )
	loc maxlag    = cond(`"`maxlag'"'      == "", ".", `"`maxlag'"'            )
	loc maxmodels = cond(`"`maxmodels'"'   == "", ".", `"`maxmodels'"'         )
	if `forecast' < 0 {
		di as err "forecast() must be a positive integer"
		exit 198
	}
	/* arima names its equations ARMA, ARMA# and sigma, and the equation of */
	/* the regressors after depvar: a depvar with such a name breaks e()    */
	/* arima(), sarima() and iterate() that syntax could not read      */
	mata: _aa_ownopts(st_local("options"))
	gettoken dv : varlist
	loc dv = regexr("`dv'", "^.*\.", "")
	if ustrregexm("`dv'", "^ARMA[0-9]*$") | "`dv'" == "sigma" {
		di as err "dependent variable may not be named `dv' (an equation"	///
		          " name of arima); please rename it"
		exit 198
	}
	// examine data
	qui tsset
	if "`r(panelvar)'" != "" {
		di as err "command may not be used with panel data; see xtarimau"
		exit 459
	}
	loc unit `r(unit1)'
	/* the estimation sample, with the by-group of the by prefix           */
	if "`r'" == "" marksample touse
	else           marksample touse, novarlist
	if "`r'" != "" {
		/* R mode: auto.arima() of the R package forecast                     */
		if `maxorder' == -1 loc maxorder 5
		/* the options are passed with macval(), and read with st_local(),  */
		/* so that their text is not expanded a second time                 */
		mata: st_local("ignored", (st_local("hegy") + st_local("dfgls") +	///
		      st_local("kpss") + st_local("mode") != "" |					///
		      st_local("maxlag") != ".") ? "x" : "")
		_arimaauto_r `varlist' if `touse' `iw', tests(`tests')				///
			models(`msp') limits(`limits') arima(`arima')					///
			sarima(`sarima') max(`max') mmax(`mmax') ic(`macval(ic)')		///
			`stationary' `seasonal' `stepwise' maxmodels(`maxmodels')		///
			invroot(`invroot') period(`period')								///
			approximation(`macval(approximation)') maxorder(`maxorder')		///
			iterate(`iterate') trace(`trace')								///
			arimaopts(`macval(options)') `stataml' `missing'				///
			forecast(`forecast')											///
			ignored(`ignored')
		loc best    `"`s(best)'"'
		loc icarima `"`s(ic)'"'
		loc ictests "kpss"
		loc approx  `"`s(approx)'"'
		loc rd      `s(d)'
		loc rD      `s(D)'
		loc rm      `s(m)'
		loc rbest   `s(bestrow)'
		loc rsig2   `s(rsig2)'
		loc rfvar   `s(rfvar)'
		loc rfmean  `s(rfmean)'
		loc rxb     `s(rxb)'
		loc rtmax   `s(rtmax)'
		loc rmode   "r"
	}
	else {
		// check for third-party packages from SSC
		cap which hegy
		if _rc {
			di as err "hegy not found; click to install "					///
					  "{net sj 16-3 st0453:hegy}"
			exit 499
		}
		cap which kpss
		if _rc {
			di as err "kpss not found; install from SSC"
			exit 499
		}
		/* the option text is checked in Mata, without being expanded       */
		foreach o in period approximation {
			mata: st_local("given", strofreal(st_local("`o'") != ""))
			if `given' {
				di as err "option `o'() requires option r"
				exit 198
			}
		}
		if "`stataml'`missing'" != "" | `maxorder' != -1 {
			di as err "option "												///
			  cond("`stataml'" != "", "stataml",							///
			  cond("`missing'" != "", "missing", "maxorder()"))				///
			  " requires option r"
			exit 198
		}
		if `invroot' == -1 loc invroot = 1/1.001
		/* the seasonal test runs only with seasonality, without sarima()    */
		/* and without stationary; the checks of hegy apply only then       */
		loc f_hegy = trim(`"`seasonal'`sarima'`stationary'"') == ""
		if `f_hegy' & ! inlist("`unit'", ".", "q", "m") {
			di as err "hegy must be used with monthly or quarterly data"	///
			_n as txt "please check " as res "tsset" as txt " or specify "	///
			as res "noseasonal" as txt ", " as res "stationary" as txt		///
			" or " as res "sarima()"
			exit 459
		}
		if `f_hegy' & inlist("`unit'", "q", "m") {
			qui count if `touse'
			if r(N) <= cond("`unit'" == "q",  4, 12) {
				di as err "observation numbers out of range for hegy"		///
				_n as txt "must be greater than " as res					///
				cond("`unit'" == "q", 4, 12)
				exit 459
			}
		}
		cap noi {
			// pass arguments to ARIMAAuto (a temporary Mata object)
			mata: `AA' = ARIMAAuto()
			mata: `AA'.put("varlist","`varlist'"                               )
			mata: `AA'.put("ifin",   "if `touse'"                              )
			mata: `AA'.put("iw", st_local("iw"))
			mata: `AA'.put("level",  `level'                                   )
			mata: `AA'.put("mode", st_local("mode"))
			mata: `AA'.put("ic", st_local("ic"))
			mata: `AA'.put("o_hegy", st_local("hegy"))
			mata: `AA'.put("o_dfgls", st_local("dfgls"))
			mata: `AA'.put("o_kpss", st_local("kpss"))
			mata: `AA'.put("o_arima", st_local("options"))
			mata: `AA'.put("f_s",    `"`seasonal'"'   == "" ? 1 : 0            )
			mata: `AA'.put("f_i",    `"`stationary'"' == "" ? 1 : 0            )
			mata: `AA'.put("f_sw",   `"`stepwise'"'   == "" ? 1 : 0            )
			mata: `AA'.put("f_t",    `trace'                                   )
			mata: `AA'.put("L",      ("`max'","`mmax'","`invroot'",         ///
			                         "`maxlag'","`maxmodels'","`iterate'")     )
			mata: `AA'.put("MS",     ("`arima'","`sarima'")                    )
			// run ARIMAAuto
			mata: `AA'.start()
			/* get information criteria                                       */
			mata: st_local("ictests", `AA'.get("mode")                         )
			mata: st_local("icarima", `AA'.get("ic")                           )
			/* get limits                                                     */
			mata: st_matrix("`limits'", `AA'.get("L")'                         )
			mata: if (length(`AA'.get("L"))) st_matrixrowstripe(            ///
				"`limits'", (J(8,1,""),("AR","MA","MAR","MMA","invroot",    ///
				                        "lags","models","iterations")')     ///
			);;
			mata: if (length(`AA'.get("L"))) st_matrixcolstripe(            ///
				"`limits'", (J(1,1,""),("value"))                           ///
			);;
			/* get tests (the regular tests use S_s applied D times)          */
			mata: st_matrix("`tests'",  `AA'.get("T")                          )
			mata: if (length(`AA'.get("T"))) st_matrixrowstripe(            ///
				"`tests'", (((""\(rows(`AA'.get("T")) == 1 ? J(0,1,"")    : ///
				  (subinstr(((`AA'.get("MS")[1,5] * ("S"                  + ///
				     strofreal(`AA'.get("MS")[1,7]) + ".")) + "D")       :+ ///
				     strofreal((0::floor(rows(`AA'.get("T"))/2)-1)#         ///
				     J(2,1,1)) :+ ".", "D0.", ""))))                     :+ ///
				     "`: word 1 of `varlist''"                              ///
				),("HEGY",                                                  ///
				tokens("DFGLS KPSS " * floor(rows(`AA'.get("T"))/2)))')[    ///
				(mod(rows(`AA'.get("T")), 2)?.:2::rows(`AA'.get("T"))+1),.] ///
			);;
			mata: if (length(`AA'.get("T"))) st_matrixcolstripe(            ///
				"`tests'", (J(6,1,""),("unit root","lags","Stat",           ///
				                       ("1%","5%","10%"):+" crit")')        ///
			);;
			/* get models                                                     */
			mata: st_matrix("`msp'",                                        ///
			                `AA'.get("MS")[,(1,3,4,6,8,10..13)]                )
			/* seasonal period of the model space (1: non-seasonal models)    */
			mata: st_local("rm", strofreal(max((1, `AA'.get("MS")[1,7]))))
			mata: if (length(`AA'.get("MS"))) st_matrixrowstripe(           ///
				"`msp'", (J(rows(`AA'.get("MS")),1,""),                     ///
				           ("Model" :+ strofreal(1::rows(`AA'.get("MS"))))) ///
			);;
			mata: if (length(`AA'.get("MS"))) st_matrixcolstripe(           ///
				"`msp'", (J(9,1,""),("AR","MA","MAR","MMA","const",         ///
				                        "LLF","AIC","SIC","AICc")')         ///
			);;
			/* get the best [S]ARIMA[X] model based on LLF, AIC, SIC, AICc    */
			mata: `bm' = `AA'.get("MS")[selectindex(`AA'.get("MS")[,(`JJ'=( ///
			       `AA'.get("ic") :== ("llf","aic","sic","aicc")) *         ///
			       (10::13))] :== (*((`JJ'==10)? &max() : &min()))(         ///
			       `AA'.get("MS")[,`JJ']))[1],];                            ///
			  st_local("best", "ARIMA"                                    + ///
			         "(" + invtokens(strofreal(`bm'[1..3]),",") + ")"     + ///
			  (`AA'.get("f_se") ? "(" + invtokens(strofreal(`bm'[4..7]),    ///
			         ",") + ")" : "") + (`bm'[8]  ? " with constant"      : ///
			         " without constant"))
		}
		loc rc = _rc
		cap mata: mata drop `AA' `bm' `JJ'
		if `rc' exit `rc'
		loc rmode "default"
	}
	cap confirm mat `msp'
	if ! _rc {
		mata: st_numscalar("`vmaxLLF'", selectindex(                        ///
			st_matrix("`msp'")[,6] :== max(st_matrix("`msp'")[,6]))[1])
		mata: st_numscalar("`vminAIC'", selectindex(                        ///
			st_matrix("`msp'")[,7] :== min(st_matrix("`msp'")[,7]))[1])
		mata: st_numscalar("`vminSIC'", selectindex(                        ///
			st_matrix("`msp'")[,8] :== min(st_matrix("`msp'")[,8]))[1])
		mata: st_numscalar("`vminAICc'", selectindex(                       ///
			st_matrix("`msp'")[,9] :== min(st_matrix("`msp'")[,9]))[1])
		/* default mode: the row of the best model by ic()                    */
		if "`rmode'" != "r" {
			loc rbest = cond("`icarima'" == "llf", `vmaxLLF',				///
			            cond("`icarima'" == "sic", `vminSIC',				///
			            cond("`icarima'" == "aicc", `vminAICc', `vminAIC')))
		}
	}
	// forecasts of the best model (as forecast() of etsauto)
	loc dvar : word 1 of `varlist'
	if `forecast' {
		_arimaauto_forecast `forecast' `flevel' `fc' `rmode' "`rsig2'"		///
			"`: word 1 of `varlist''" "`rfvar'" "`rfmean'" "`rxb'"			///
			"`rtmax'" "`: list varlist - dvar'"
	}
	// print output
	_arimaauto_display `tests' `msp' `vmaxLLF' `vminAIC' `vminSIC'          ///
	                   `vminAICc' "`icarima'" "`models'" "`rbest'"          ///
	                   `"`best'"' `fc' "`=cond(`forecast', "`flevel'", "")'"
	// return output
	cap ret        loc best     `"`best'"'
	cap ret        loc ictests  `"`ictests'"'
	cap ret        loc icarima  `"`icarima'"'
	cap ret        loc mode     `"`rmode'"'
	if "`rmode'" == "r" {
		ret loc approximation `"`approx'"'
		ret sca d      = `rd'
		ret sca D      = `rD'
		if "`rsig2'" != "" ret sca sigma2 = `rsig2'
	}
	if "`rm'" != "" ret sca period = `rm'
	if "`rbest'" != "" ret sca bestmodel = `rbest'
	if `forecast' {
		ret sca flevel    = `flevel'
		ret mat forecasts = `fc'
	}
	cap ret hidden mat limits = `limits'
	cap ret        mat tests  = `tests'
	cap ret        mat models = `msp'
	cap ret        sca maxllf = `vmaxLLF'
	cap ret        sca minaic = `vminAIC'
	cap ret        sca minsic = `vminSIC'
	cap ret        sca minaicc= `vminAICc'
	cap ret        sca N      = e(N)
	cap ret        sca np     = e(df_m) + 1
end

program define _arimaauto_display
	version 16.0
	args tests models vmaxLLF vminAIC vminSIC vminAICc icarima nomodels		///
	     bestmodel best fc flevel
	cap confirm mat `tests'
	if ! _rc {
		di as res _n "Unit root tests:"
		loc rspec = "& - `= "& " * rowsof(`tests')'"
		loc cspec = "& %12s | %10.0f | %5.0f | %9.6f & %9.6f & " +			///
					  "%9.6f & %9.6f &"
		matlist `tests', rspec(`rspec') cspec(`cspec')
	}
	cap confirm mat `models'
	if ! _rc & "`nomodels'" == "" {
		di as res _n "Model space:"
		loc rspec = "& - `= "& " * rowsof(`models')'"
		loc cspec = "& %12s | %4.0f & %4.0f & %4.0f & %4.0f & %5.0f | "
		forv j = 6/`=colsof(`models')' {
			loc cspec = "`cspec'" +											///
				cond(`j' == 10, "%6.0f &", "%9.4f &")
		}
		matlist `models', rspec(`rspec') cspec(`cspec')
	}
	cap di as res _n "Max LLF:  Model `=`vmaxLLF''"
	cap di as res    "Min AIC:  Model `=`vminAIC''"
	cap di as res    "Min SIC:  Model `=`vminSIC''"
	cap di as res    "Min AICc: Model `=`vminAICc''"
	di as res _n "Best model based on "										///
		`"`=cond("`icarima'" == "aicc", "AICc", ustrupper("`icarima'"))':"'	///
		cond("`bestmodel'" != "", " Model `bestmodel'", "")					///
		cond(`"`best'"' != "", `", `best'"', "")
	if "`e(cmd)'" == "arima" arima
	else {
		/* the results posted by arimaauto (see _arimaauto_epost)            */
		if e(constant) di as txt _n "`e(depvar)' is constant: ARIMA model "	///
				  "without a search, no standard errors"
		else           di as txt _n "ARIMA regression: arima cannot "		///
				  "evaluate the estimates, no standard errors"
		eret di
	}
	cap confirm mat `fc'
	if ! _rc {
		di as txt _n "Forecasts (`flevel'% prediction intervals):"
		matlist `fc', format(%12.6g) noblank
	}
end

program define _arimaauto_post, eclass
	version 16.0
	/* e(converged) of the final arima (iterate(0)) in the R mode: the      */
	/* estimates are those of the converged Mata (R) estimation             */
	args conv nobs ll
	ereturn scalar converged = `conv'
	/* missing values: the observations of the undifferenced series less    */
	/* the differences, as nobs() in R                                      */
	if "`nobs'" != "" ereturn scalar N = `nobs'
	/* the log likelihood of estimates posted by _arimaauto_epost           */
	if "`ll'"   != "" ereturn scalar ll = `ll'
end

program define _arimaauto_epost, eclass
	version 16.0
	/* results without standard errors: a constant series or constant       */
	/* differences (constant = 1: the model of auto.arima() without a       */
	/* search) or estimates that arima cannot evaluate                      */
	args b touse nobs ll depvar conv constant
	tempname V
	tempvar es
	mat `V' = `b'' * `b' * 0
	qui tsset
	loc tv `r(timevar)'
	qui su `tv' if `touse', meanonly
	loc tmin = r(min)
	loc tmax = r(max)
	qui gen byte `es' = `touse'
	loc sig = `b'[1, colsof(`b')]
	ereturn post `b' `V', esample(`es') obs(`nobs')
	ereturn scalar sigma     = `sig'
	ereturn scalar ll        = `ll'
	ereturn scalar df_m      = 0
	ereturn scalar converged = `conv'
	ereturn scalar constant  = `constant'
	ereturn scalar tmin      = `tmin'
	ereturn scalar tmax      = `tmax'
	ereturn local  depvar    `depvar'
	ereturn local  cmd       arimaauto
end

program define _arimaauto_forecast
	version 16.0
	/*
		h-step forecasts of the best model in e() with prediction intervals,
		as forecast() of the R package forecast: the means are the dynamic
		forecasts of the dependent variable as specified (predict, y, with
		the user's D. and S. operators applied again), the variances
		sigma^2 * sum(psi_j^2), with psi from the MA polynomial divided by
		the AR polynomial times the differences of the model;
		sigma^2 is the ML estimate of arima (as predict, mse) or, in the R
		mode, the ML estimate times N / (N - #coefficients), as auto.arima()
	*/
	args h level fc rmode rsig2 depvar rfvar rfmean rxb rtmax indv
	qui tsset
	loc tv   `r(timevar)'
	loc dl = r(tdelta)
	loc tmax = cond("`rfmean'" != "", real("`rtmax'"), e(tmax))
	loc tend = `tmax' + `h' * `dl'
	tempvar f
	preserve
	qui su `tv', meanonly
	if r(max) < `tend' {
		qui tsappend, add(`=round((`tend' - r(max)) / `dl')')
	}
	if "`rfmean'" != "" {
		/* missing values or a constant series: the means of the filter, too  */
		loc xv
		if "`rxb'" != "" {
			tsrevar `indv'
			loc xv `r(varlist)'
		}
		mata: _arimaauto_fcr("`tv'", `tmax', `dl', `h', `level',			///
			`rsig2', "`fc'", "`rfvar'", "`rfmean'", "`rxb'", "`xv'")
		restore
		exit 0
	}
	/* the forecasts refer to the dependent variable as specified (x): the  */
	/* dynamic forecasts of e(depvar) (predict, xb, over all observations:  */
	/* the Kalman filter needs the history), integrated over the            */
	/* differences of the model only, from the actual values of x           */
	qui predict double `f', xb dynamic(`=`tmax' + `dl'')
	tempvar x
	qui gen double `x' = `depvar'
	mata: _arimaauto_ops("`depvar'")
	loc sig = e(sigma)
	if "`rmode'" == "r" {
		/* sigma2 of auto.arima(): the standardized residuals of R's filter  */
		/* over N - #coefficients (from the Mata estimation); otherwise the  */
		/* ML sigma2 times N / (N - k)                                       */
		tempname eb
		mat `eb' = e(b)
		loc sig = e(sigma) * sqrt(e(N) / (e(N) - colsof(`eb') + 1))
		if "`rsig2'" != "" {
			if `rsig2' < . & `rsig2' > 0 loc sig = sqrt(`rsig2')
		}
	}
	/* R mode: the variances of R's KalmanForecast() (the final state of the */
	/* filter of the Mata estimation), otherwise the psi weights            */
	if "`rmode'" != "r" | "`rsig2'" == "" loc rfvar
	mata: _arimaauto_fc("`f'", "`tv'", `tmax', `dl', `h', `level', `sig',	///
		"`fc'", "`_ds'", "`rfvar'", "`x'")
	restore
end


program define _arimaauto_r, sclass
	version 16.0
	syntax varlist(ts fv) [if] [in] [iw], TESTS(name) MODELS(name)			///
		LIMITS(name) [ARIMA(numlist) SARIMA(numlist) MAX(numlist)			///
		MMAX(numlist) IC(string) STATionary noSEASonal noSTEPwise			///
		MAXModels(string) INVRoot(real -1) PERiod(numlist)					///
		APPROXimation(string) MAXOrder(integer 5) ITERate(int 100)			///
		TRACE(int 0) ARIMAOPTS(string asis) IGNORED(string asis) STATAml	///
		FORecast(integer 0) MISsing]
	if `"`weight'"' != "" {
		di as err "weights not allowed with option r"
		exit 101
	}
	if "`ignored'" != "" {
		di as txt "note: hegy(), dfgls(), kpss(), mode() and maxlag() are " ///
		          "ignored with option r"
	}
	mata: st_local("ic", strlower(st_local("ic")));							///
	      st_local("ic", st_local("ic") == "" ? "aicc" : st_local("ic"));	///
	      st_local("okic", strofreal(anyof(("aicc", "aic", "bic", "sic"),	///
	      st_local("ic"))))
	if ! `okic' {
		di as err "ic must be aicc, aic or bic with option r"
		exit 198
	}
	if "`ic'" == "sic" loc ic "bic"
	mata: st_local("approximation", strlower(st_local("approximation")));	///
	      st_local("okap", strofreal(anyof(("", "true", "false"),			///
	      st_local("approximation"))))
	if ! `okap' {
		di as err "approximation() must be true or false"
		exit 198
	}
	loc ap = cond("`approximation'" == "", -1, "`approximation'" == "true")
	if `invroot' == -1 loc invroot = 1/1.01
	if "`max'"  == "" loc max  "5 5"
	if "`mmax'" == "" loc mmax "2 2"
	loc max  : subinstr loc max  " " ",", all
	loc mmax : subinstr loc mmax " " ",", all
	loc maxmodels = cond("`maxmodels'" == "", ".", "`maxmodels'")
	/* estimation sample: a contiguous series, from the first to the last   */
	/* complete observation; missing values within it are kept, as in R, and, */
	/* with missing, all periods from the first value of depvar              */
	marksample touse, novarlist
	gettoken depv indv : varlist
	tsrevar `depv'
	loc ydata `r(varlist)'
	loc xdata
	if trim("`indv'") != "" {
		tsrevar `indv'
		loc xdata `r(varlist)'
	}
	qui tsset
	loc tv `r(timevar)'
	loc dl = r(tdelta)
	loc unit `r(unit1)'
	markout `touse' `tv'
	tempvar full
	qui gen byte `full' = `touse' & `ydata' < .
	if "`xdata'" != "" markout `full' `xdata'
	qui count if `full'
	if r(N) == 0 error 2000
	if "`missing'" != "" qui replace `full' = `touse' & `ydata' < .
	qui su `tv' if `full', meanonly
	qui replace `touse' = 0 if `tv' < r(min)
	if "`missing'" == "" qui replace `touse' = 0 if `tv' > r(max)
	qui count if `touse'
	loc N = r(N)
	qui su `tv' if `touse', meanonly
	loc rtmax = r(max)
	if round((r(max) - r(min)) / `dl') + 1 != `N' {
		di as err "option r requires a contiguous time series without "		///
				  "gaps; see tsfill"
		exit 459
	}
	/* seasonal period: the frequency() of a ts in R                          */
	if "`period'" == "" {
		loc period = cond("`unit'" == "q", 4, cond("`unit'" == "m", 12,     ///
		             cond("`unit'" == "h", 2, cond("`unit'" == "w", 52, 1))))
	}
	/* fixed d, D and starting orders from arima() and sarima()               */
	loc d .
	loc D .
	loc sp .
	loc sq .
	loc sP .
	loc sQ .
	if "`arima'" != "" {
		tokenize `arima'
		loc sp `1'
		loc d  `2'
		loc sq `3'
	}
	if "`sarima'" != "" {
		tokenize `sarima'
		loc sP `1'
		loc D  `2'
		loc sQ `3'
		loc period `4'
	}
	mata: _arimaauto_r("`depv'", "`indv'", "`ydata'", "`xdata'",            ///
		"`touse'", "", st_local("arimaopts"), "`ic'",                       ///
		(`period', "`seasonal'" == "", "`stationary'" == "",                ///
		 "`stepwise'" == "", `trace' + 1, `ap', `maxorder', `d', `D',       ///
		 `sp', `sq', `sP', `sQ', "`stataml'" != "", `forecast'),            ///
		(`max', `mmax', `invroot', ., `maxmodels', `iterate'),              ///
		"`tests'", "`models'", "`limits'")
	sret clear
	sret loc best    `"`best'"'
	sret loc ic      `"`ic'"'
	sret loc approx  = cond(`approx', "true", "false")
	sret loc d       `dd'
	sret loc D       `DD'
	sret loc m       `mm'
	sret loc bestrow `bestrow'
	sret loc rsig2   `rsig2'
	sret loc rfvar   `rfvar'
	sret loc rfmean  `rfmean'
	sret loc rxb     `rxb'
	sret loc rtmax   `rtmax'
end

version 16.0
mata:
mata set matastrict on

real rowvector _arimaauto_poly(string scalar eq, string scalar type)
{
	/* the lag polynomial (constant first) of the AR (1 - a1 B - ...) or the */
	/* MA (1 + m1 B + ...) terms of equation eq of e(b) (ARMA or ARMA#)      */
	real rowvector b, c
	string matrix  cs
	real scalar    i, lag, s
	b = st_matrix("e(b)")
	cs = st_matrixcolstripe("e(b)")
	s = (eq == "ARMA" ? 1 : strtoreal(substr(eq, 5, .)))
	c = 1
	for (i = 1; i <= cols(b); i++) {
		if (cs[i,1] != eq) continue
		if (! regexm(cs[i,2], "^L([0-9]*)\.(ar|ma)$")) continue
		if (regexs(2) != type) continue
		lag = (regexs(1) == "" ? 1 : strtoreal(regexs(1)))
		/* the lags of a seasonal equation are multiples of the period      */
		if (s > 1) lag = lag * s
		if (cols(c) < lag + 1) c = c, J(1, lag + 1 - cols(c), 0)
		c[lag + 1] = (type == "ar" ? -b[i] : b[i])
	}
	return(c)
}

real rowvector _arimaauto_dlags(string scalar ops)
{
	/* the differences of a string of time-series operators as their lags:  */
	/* D# gives # lags 1, S# one lag # (L. and F. give none)                 */
	real rowvector lags
	real scalar    n, j
	string scalar  op
	lags = J(1, 0, .)
	while (regexm(ops, "^([DSLFdslf])([0-9]*)")) {
		op  = strupper(regexs(1))
		n   = (regexs(2) == "" ? 1 : strtoreal(regexs(2)))
		ops = substr(ops, strlen(regexs(0)) + 1, .)
		if (op == "D") for (j = 1; j <= n; j++) lags = lags, 1
		if (op == "S") lags = lags, n
	}
	return(lags)
}

void _arimaauto_fcr(string scalar tv, real scalar tmax, real scalar dl,
                    real scalar h, real scalar level, real scalar sig2,
                    string scalar fname, string scalar rfvar,
                    string scalar rfmean, string scalar rxb,
                    string scalar xv)
{
	/* forecasts from the filter of the Mata estimation: missing values or  */
	/* a constant series                                                      */
	real rowvector v, sd
	real colvector t, k
	real matrix    X
	real scalar    i, z
	v  = strtoreal(tokens(rfmean))
	sd = sqrt(sig2 * strtoreal(tokens(rfvar)))
	if (rxb != "") {
		t = st_data(., tv)
		X = st_data(., tokens(xv))
		for (i = 1; i <= h; i++) {
			k = selectindex(abs(t :- (tmax + i * dl)) :< dl / 2)
			v[i] = (length(k) ? v[i] + X[k[1], .] * strtoreal(tokens(rxb))' : .)
		}
	}
	if (hasmissing(v)) {
		errprintf("forecast(): forecasts could not be computed; the " +
		          "indepvars must be nonmissing in the forecast periods\n")
		exit(498)
	}
	z = invnormal(0.5 + level / 200)
	st_matrix(fname, ((1..h)', (tmax :+ (1..h) * dl)', v', (v - z * sd)',
	                  (v + z * sd)'))
	st_matrixcolstripe(fname, (J(5, 1, ""),
	                   ("step", "time", "mean", "lower", "upper")'))
}

void _arimaauto_ops(string scalar depvar)
{
	/* locals _ds (the D. and S. operators of the dependent variable as     */
	/* specified), _lf (its L. and F. operators with a dot) and _base        */
	/* (L. and F. are undone by predict, y and applied again)               */
	string scalar ops, ds, lf, tok
	ops = (regexm(depvar, "^(.*)\.([^.]+)$") ? regexs(1) : "")
	st_local("_base", (ops != "" ? regexs(2) : depvar))
	ops = subinstr(ops, ".", "")
	ds  = lf = ""
	while (regexm(ops, "^([DSLFdslf])([0-9]*)")) {
		tok = strupper(regexs(1)) + regexs(2)
		ops = substr(ops, strlen(regexs(0)) + 1, .)
		if (substr(tok, 1, 1) == "D" | substr(tok, 1, 1) == "S") ds = ds + tok
		else lf = lf + tok
	}
	st_local("_ds", ds)
	st_local("_lf", (lf != "" ? lf + "." : ""))
}

void _arimaauto_fc(string scalar fv, string scalar tv, real scalar tmax,
                   real scalar dl, real scalar h, real scalar level,
                   real scalar sig, string scalar fname, string scalar uds,
                   string scalar rfvar, string scalar xv)
{
	real colvector t, f, k, x
	real rowvector ar, ma, psi, v, c, FC, el, ul, dp, xh
	string rowvector eqs
	string scalar  ops
	real scalar    i, j, z
	t = st_data(., tv)
	f = st_data(., fv)
	x = st_data(., xv)
	/* the forecasts of e(depvar) for the steps 1, ..., h                     */
	v = J(1, h, .)
	for (i = 1; i <= h; i++) {
		k = selectindex(abs(t :- (tmax + i * dl)) :< dl / 2)
		if (length(k)) v[i] = f[k[1]]
	}
	if (hasmissing(v)) {
		errprintf("forecast(): forecasts could not be computed; the " +
		          "indepvars must be nonmissing in the forecast periods\n")
		exit(498)
	}
	/* AR and MA polynomials of all equations, and the differences           */
	ar  = ma = 1
	eqs = uniqrows(st_matrixcolstripe("e(b)")[,1])'
	for (i = 1; i <= cols(eqs); i++) {
		if (! regexm(eqs[i], "^ARMA[0-9]*$")) continue
		ar = polymult(ar, _arimaauto_poly(eqs[i], "ar"))
		ma = polymult(ma, _arimaauto_poly(eqs[i], "ma"))
	}
	/* the differences of the model: those of e(depvar) without the D. and  */
	/* S. operators of the dependent variable as specified (uds)            */
	ops = (regexm(st_global("e(depvar)"), "^(.*)\.[^.]+$") ? regexs(1) : "")
	el  = _arimaauto_dlags(subinstr(ops, ".", ""))
	ul  = _arimaauto_dlags(uds)
	for (i = 1; i <= cols(ul); i++) {
		k = selectindex(el :== ul[i])
		if (length(k)) el[k[1]] = .
	}
	dp = 1
	for (i = 1; i <= cols(el); i++) {
		if (el[i] < .) dp = polymult(dp, (1, J(1, el[i] - 1, 0), -1))
	}
	ar = polymult(ar, dp)
	/* integration: x(t) = w(t) - dp[2] x(t-1) - ..., with the actual x up   */
	/* to tmax and the forecasts after it                                    */
	if (cols(dp) > 1) {
		xh = J(1, h, .)
		for (i = 1; i <= h; i++) {
			c = v[i]
			for (j = 2; j <= cols(dp); j++) {
				if (dp[j] == 0) continue
				if (i - j + 1 >= 1) c = c - dp[j] * xh[i - j + 1]
				else {
					k = selectindex(abs(t :- (tmax + (i - j + 1) * dl)) :<
					                dl / 2)
					c = c - dp[j] * (length(k) ? x[k[1]] : .)
				}
			}
			xh[i] = c
		}
		if (hasmissing(xh)) {
			errprintf("forecast(): the past values of the dependent variable" +
			          " are missing\n")
			exit(498)
		}
		v = xh
	}
	/* psi weights: ar(B) psi(B) = ma(B)                                      */
	psi = J(1, h, 0)
	for (j = 0; j < h; j++) {
		c = (j < cols(ma) ? ma[j + 1] : 0)
		for (i = 1; i <= min((j, cols(ar) - 1)); i++)
			c = c - ar[i + 1] * psi[j - i + 1]
		psi[j + 1] = c
	}
	z   = invnormal(0.5 + level / 200)
	FC  = sig * sqrt(runningsum(psi :^ 2))
	if (rfvar != "") {
		psi = strtoreal(tokens(rfvar))
		if (cols(psi) >= h & ! hasmissing(psi[|1\h|]))
			FC = sig * sqrt(psi[|1\h|])
	}
	st_matrix(fname, ((1..h)', (tmax :+ (1..h) * dl)', v', (v - z * FC)',
	                  (v + z * FC)'))
	st_matrixcolstripe(fname, (J(5, 1, ""),
	                   ("step", "time", "mean", "lower", "upper")'))
}

end
* an extra line to even the total number
