version 16.0

* CERTIFICATION FILE for arimaauto 1.2.0, option r (auto.arima() of R's
* forecast); expected results from forecast 9.0.2:
*   air2 (AirPassengers): ARIMA(2,1,1)(0,1,0)[12], AICc 1018.165, LLF -504.924
*   air2, stepwise = FALSE, ic = "aic": ARIMA(2,1,1)(2,1,0)[12], LLF -502.829
*   gnp96 (frequency 4):  ARIMA(2,2,1), LLF -730.228
*   gnp96, approximation = TRUE: ARIMA(1,2,1), LLF -731.739
discard
clear all

* monthly data, no approximation (n = 144)
webuse air2.dta, clear
arimaauto air, r period(12)
assert r(d) == 1 & r(D) == 1 & r(period) == 12
assert reldif(r(models)[r(bestmodel), 9], 1018.1655) < 1e-5
assert reldif(e(ll), -504.92403) < 1e-6
assert "`r(best)'" == "ARIMA(2,1,1)(0,1,0,12) without constant"

* forecasts as forecast(auto.arima(AirPassengers), h = 12, level = 95) in R
* (forecast 9.0.2): step 1 445.635055 [423.085193, 468.184918],
* step 12 465.508527 [427.755322, 503.261732]
arimaauto air, r period(12) forecast(12) nomodels
mat F = r(forecasts)
assert reldif(F[1,3],  445.635055) < 1e-4
assert reldif(F[1,4],  423.085193) < 1e-4
assert reldif(F[1,5],  468.184918) < 1e-4
assert reldif(F[12,3], 465.508527) < 1e-4
assert reldif(F[12,4], 427.755322) < 1e-4
assert reldif(F[12,5], 503.261732) < 1e-4

* the same with the bulk search and the AIC
arimaauto air, r period(12) nostepwise ic(aic)
assert "`r(best)'" == "ARIMA(2,1,1)(2,1,0,12) without constant"
assert reldif(e(ll), -502.8292) < 1e-5

* default mode is unchanged and offers the AICc
arimaauto air, sarima(0,1,0,12) ic(aicc)

* quarterly data
sysuse gnp96.dta, clear
arimaauto gnp96, r
assert "`r(best)'" == "ARIMA(2,2,1) without constant"
assert reldif(e(ll), -730.2281) < 1e-5
* forecast(auto.arima(gnp96), h = 4, level = 80) in R: step 1 9735.635966
* [9678.276258, 9792.995673], step 4 9902.970110 [9737.281146, 10068.659074]
arimaauto gnp96, r forecast(4) flevel(80) nomodels
mat F = r(forecasts)
assert reldif(F[1,3], 9735.635966) < 1e-4
assert reldif(F[1,4], 9678.276258) < 1e-4
assert reldif(F[4,3], 9902.970110) < 1e-4
assert reldif(F[4,5], 10068.659074) < 1e-4
arimaauto gnp96, r approximation(true)
assert "`r(best)'" == "ARIMA(1,2,1) without constant"
assert reldif(e(ll), -731.7389) < 1e-5

* replay
arimaauto

* Candidate-specific initialization. The round-9 audit uses the same checks
* on map_stationary.csv; this stationary fixture runs without external files.
clear
set seed 41217
set obs 180
gen int t = _n
tsset t
gen double x = rnormal()
gen double y = 2 + .4*x + rnormal()
matrix s2 = J(2,1,0)
matrix p2 = I(2)
local opts stationary noseasonal nomodels
constraint free
local cn = r(free)
constraint define `cn' [ARMA]L.ma = .1
foreach opt in "state0(s2)" "p0(p2)" "state0(s2) p0(p2)" {
	capture arima y x, arima(1 0 0) `opt'
	assert _rc == 198
	foreach order in "0 0 1" "2 0 0" {
		quietly arima y x, arima(`order') `opt'
		assert e(converged)
	}
	foreach mode in "" "r" "r approximation(false)" {
		foreach search in "" "nostepwise" {
			quietly arimaauto y x, `mode' `search' `opts' arima(1 0 0) ///
				max(2 1) `opt'
			local k = r(bestmodel)
			matrix M = r(models)
			local p = M[`k',1]
			local q = M[`k',2]
			local c = M[`k',5]
			assert max(`p', `q'+1) == 2 & e(converged)
			assert "`r(best)'" == "ARIMA(`p',0,`q') " + ///
				cond(`c', "with constant", "without constant")
			assert e(ar_max) == `p' & e(ma_max) == `q' & e(k1) == 1 + `c'
			if strpos("`opt'", "p0(") {
				matrix V0 = e(P0)
				assert mreldif(V0, p2) == 0
			}
			* with R's CSS approximation the rows are CSS values, which do
			* not use state0() or p0(); only the exact refit checks them
			if "`mode'" != "r" {
				forvalues i = 1/`=rowsof(M)' {
					if M[`i',9] < . assert max(M[`i',1], M[`i',2]+1) == 2
				}
			}
			capture arimaauto y x, `mode' `search' `opts' max(1 0) `opt'
			assert _rc == 198
		}
	}
}
quietly arima y x, arima(2 0 0)
matrix b2 = e(b)
foreach mode in "" "r" {
	foreach search in "" "nostepwise" {
		quietly arimaauto y x, `mode' `search' `opts' arima(2 0 0) ///
			max(2 1) constraints(`cn')
		assert abs(_b[ARMA:L.ma] - .1) < 1e-8
		quietly arimaauto y x, `mode' `search' `opts' arima(1 0 0) ///
			max(2 0) from(b2)
		assert "`r(best)'" == "ARIMA(2,0,0) with constant"
	}
}
constraint drop `cn'

* One quarterly AR term needs four states. Keep the explicit period in
* the bulk grid as well as in the initial model.
tsset t, quarterly
matrix s4 = J(4,1,.05)
matrix p4 = I(4)
quietly arima y x, arima(0 0 0) sarima(1 0 0 4) state0(s4) p0(p4)
assert e(converged)
foreach mode in "" "r" {
	foreach search in "" "nostepwise" {
		quietly arimaauto y x, `mode' `search' stationary max(0 0) ///
			mmax(1 0) arima(0 0 0) sarima(0 0 0 4) state0(s4) p0(p4) nomodels
		matrix M = r(models)
		assert M[r(bestmodel),3] == 1 & r(period) == 4
		matrix U0 = e(Xi0)
		matrix V0 = e(P0)
		assert mreldif(U0,s4) == 0 & mreldif(V0,p4) == 0
	}
}

display as result "ALL PASS"
