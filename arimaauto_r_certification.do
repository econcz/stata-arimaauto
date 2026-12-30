version 16.0

* CERTIFICATION FILE for arimaauto 1.3.0, option r (auto.arima() of R's
* forecast); expected results from forecast 9.1.0:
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
* (forecast 9.1.0): step 1 445.635055 [423.085193, 468.184918],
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

* LakeHuron: the null model without a constant is the best starting model, and
* the search goes on without a constant (since forecast 9.1.0; ARIMA(0,1,0)
* in 9.0.2); auto.arima(LakeHuron): ARIMA(2,1,1), AICc 213.506052, forecasts
* 579.598554, 579.227051
clear
input double y
580.38
581.86000000000001
580.97000000000003
580.79999999999995
579.78999999999996
580.38999999999999
580.41999999999996
580.82000000000005
581.39999999999998
581.32000000000005
581.44000000000005
581.67999999999995
581.16999999999996
580.52999999999997
580.00999999999999
579.90999999999997
579.13999999999999
579.15999999999997
579.54999999999995
579.66999999999996
578.44000000000005
578.24000000000001
579.10000000000002
579.09000000000003
579.35000000000002
578.82000000000005
579.32000000000005
579.00999999999999
579
579.79999999999995
579.83000000000004
579.72000000000003
579.88999999999999
580.00999999999999
579.37
578.69000000000005
578.19000000000005
578.66999999999996
579.54999999999995
578.91999999999996
578.09000000000003
579.37
580.13
580.13999999999999
579.50999999999999
579.24000000000001
578.65999999999997
578.86000000000001
578.04999999999995
577.78999999999996
576.75
576.75
577.82000000000005
578.63999999999999
580.58000000000004
579.48000000000002
577.38
576.89999999999998
576.94000000000005
576.24000000000001
576.84000000000003
576.85000000000002
576.89999999999998
577.78999999999996
578.17999999999995
577.50999999999999
577.23000000000002
578.41999999999996
579.61000000000001
579.04999999999995
579.25999999999999
579.22000000000003
579.38
579.10000000000002
577.95000000000005
578.12
579.75
580.85000000000002
580.40999999999997
579.96000000000004
579.61000000000001
578.75999999999999
578.17999999999995
577.21000000000004
577.13
579.10000000000002
578.25
577.90999999999997
576.88999999999999
575.96000000000004
576.79999999999995
577.67999999999995
578.38
578.51999999999998
579.74000000000001
579.30999999999995
579.88999999999999
579.96000000000004
end
gen int t = 1874 + _n
tsset t
arimaauto y, r forecast(2) nomodels
assert "`r(best)'" == "ARIMA(2,1,1) without constant"
assert reldif(r(models)[r(bestmodel), 9], 213.506052) < 1e-5
mat F = r(forecasts)
assert reldif(F[1,3], 579.598554) < 1e-5
assert reldif(F[2,3], 579.227051) < 1e-5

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
