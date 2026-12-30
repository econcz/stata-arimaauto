* version 1.3.0  30dec2026

version 16.0
clear all

loc RS        real scalar
loc RM        real matrix
loc SS        string scalar
loc TM        transmorphic matrix
loc CC        class
loc VV        void

loc version   "version 16.0:"

mata:
mata set matastrict on

`CC' ARIMAAuto extends AssociativeArray                            /* class   */
{
	public:
		`VV' new(), put(), start()
	protected:
		`RS' f_s, f_i, f_sw, f_t, level
		`RM' L, T, MS, hcv
		`SS' varlist, ifin, iw, o_hegy, o_dfgls, o_kpss, o_arima, mode, ic
	virtual `RM' get_cv_seas()
}

/* a scalar returned by a test, missing if the test did not return it      */
`RS' _aa_rscalar(`SS' name)
{
	`RM' v
	v = st_numscalar(name)
	return(rows(v) & cols(v) ? v[1,1] : .)
}

/* the column of T (unit root, lags, Stat, 1%, 5%, 10%) with the critical   */
/* value at the level of the tests                                          */
`RS' _aa_cvcol(`RS' level)
{
	return(level == 99 ? 4 : (level == 95 ? 5 : 6))
}

/* checked before a unit root test runs: the critical values exist only at  */
/* the levels 90, 95 and 99, the tests are undefined for a constant series, */
/* and hegy and kpss only print a message for a sample with gaps (dfgls    */
/* exits with r(498))                                                       */
`VV' _aa_testcheck(`SS' varlist, `SS' ifin, `RS' level)
{
	if (! anyof(level:==(90,95,99), 1)) {
		errprintf("level(%g) cannot be used with the unit root tests, whose " +
		          "critical values are at 90, 95 and 99\n", level)
		errprintf("specify level(90), level(95) or level(99), arima() and " +
		          "sarima(), or stationary\n")
		exit(198)
	}
	if (! _stata("`version' tsreport " + ifin, 1)) {
		if (_aa_rscalar("r(N_gaps)") > 0 & _aa_rscalar("r(N_gaps)") < .) {
			errprintf("the sample of %s has gaps; the unit root tests need " +
			          "a sample without gaps\n", varlist)
			errprintf("use a sample without gaps, or specify arima() and "    +
			          "sarima(), or stationary\n")
			exit(498)
		}
	}
	if (! _stata("`version' summarize " + varlist + " " + ifin, 1)) {
		if (_aa_rscalar("r(N)") > 0 & _aa_rscalar("r(sd)") == 0) {
			errprintf("%s is constant in the sample; the unit root tests are " +
			          "undefined\n", varlist)
			errprintf("specify arima() and sarima(), or stationary\n")
			exit(2001)
		}
	}
}

/* a unit root test that returned no statistic (e.g. a short or constant    */
/* series)                                                                  */
`VV' _aa_nostat(`SS' test, `SS' remedy)
{
	errprintf("%s returned no test statistic; the series may be too short " +
	          "or constant\n", test)
	errprintf("specify %s, or use a longer series\n", remedy)
	exit(2001)
}

/* noconstant among the options of arima: the option string is split into   */
/* top-level tokens, so that the arguments of other options (in parentheses */
/* or quotes, e.g. from(noc, skip) with a matrix noc) are kept whole        */
string rowvector _aa_opttokens(`SS' o)
{
	`RM' sp
	return(_aa_optscan(o, sp))
}

/* the tokens and their spans in o (first and last character), so that   */
/* removed options can be cut out and the rest kept byte for byte         */
string rowvector _aa_optscan(`SS' o, `RM' sp)
{
	/* Stata's compound quotes (char(96) char(34) ... char(34) char(39)) */
	/* nest and may contain a lone double quote; simple quotes do not    */
	`RS' i, j, n, d, q, cq, s0
	`SS' c, c2, t
	string rowvector r
	r  = J(1, 0, "")
	sp = J(0, 2, .)
	t  = ""
	d = q = cq = 0
	s0 = .
	n = ustrlen(o)
	for (i = 1; i <= n; i++) {
		c  = usubstr(o, i, 1)
		c2 = i < n ? usubstr(o, i, 2) : c
		if (! q & c2 == char(96) + char(34)) {
			cq++
			if (t == "") s0 = i
			t = t + c2
			i++
			continue
		}
		if (cq & c2 == char(34) + char(39)) {
			cq--
			if (t == "") s0 = i
			t = t + c2
			i++
			continue
		}
		if (! cq & c == char(34)) q = ! q
		if (! q & ! cq & c == "(") d++
		if (! q & ! cq & c == ")") d--
		if (! q & ! cq & d <= 0 & (c == " " | c == char(9))) {
			/* as in Stata's syntax, an option name is bound to its argument */
			/* across blanks, e.g. maxlag (2) is the option maxlag(2)        */
			j = i + 1
			while (j <= n & anyof((" ", char(9)), usubstr(o, j, 1))) j++
			if (j <= n & usubstr(o, j, 1) == "(" &
			    regexm(t, "^[A-Za-z_][A-Za-z0-9_]*$")) {
				i = j - 1
				continue
			}
			if (t != "") {
				r  = r, t
				sp = sp \ (s0, i - 1)
			}
			t = ""
		}
		else {
			if (t == "") s0 = i
			t = t + c
			/* as in Stata's syntax, an option also ends with its closing */
			/* parenthesis, e.g. maxlag(2)generate(g) is two options      */
			if (! q & ! cq & d == 0 & c == ")") {
				r  = r, t
				sp = sp \ (s0, i)
				t  = ""
			}
		}
	}
	if (t != "") {
		r  = r, t
		sp = sp \ (s0, n)
	}
	return(r)
}

/* Keep a native diagnostic only if every attempted specification returned
   r(198). An accepted option set can still fail the convergence/root tests. */
struct _aa_errors
{
	`SS' cmd
	`RS' other, rejected
}

`RS' _aa_note_rc(struct _aa_errors scalar errors, `SS' cmd, `RS' rc)
{
	if (rc == 1) exit(error(1))
	if (rc != 198) errors.other = 1
	else if (errors.cmd == "") errors.cmd = cmd
	/* Invalid option/dimension, absent term, no equation for a constraint,
	   or a nonconformable starting vector. Convergence is a separate test. */
	if (anyof((198,111,303,503), rc)) {
		errors.rejected = 1
		return(1)
	}
	return(0)
}

/* every command with the user's options is run by _stata(cmd, ., 1),     */
/* without a second macro expansion, so that the options reach arima,      */
/* hegy, dfgls and kpss as they were typed                                 */
void _aa_report_rc(struct _aa_errors scalar errors)
{
	if (errors.other != 1 & errors.cmd != "") {
		(void) _stata(errors.cmd, 0, 1)
		exit(198)
	}
}

/* Next untried (p,q,P,Q,constant) when no starting model accepts the
   options. Generate one at a time; stop as soon as there is a seed. */
`RM' _aa_nextseed(`RM' cursor, `RM' limits, `RM' tried)
{
	`RS' j
	while (1) {
		for (j = 5; j >= 1; j--) {
			cursor[j] = cursor[j] + 1
			if (cursor[j] <= limits[j]) break
			cursor[j] = 0
		}
		if (! j) return(J(0, 5, .))
		if (! anyof(rowsum(tried :== cursor), 5)) return(cursor)
	}
}

`RS' _aa_isnocons(`SS' t)
{
	return(ustrregexm(t, "^noc(o(n(s(t(a(n(t)?)?)?)?)?)?)?$"))
}

`RS' _aa_hasnocons(`SS' o)
{
	`RS' i
	string rowvector t
	t = _aa_opttokens(o)
	for (i = 1; i <= cols(t); i++) if (_aa_isnocons(t[i])) return(1)
	return(0)
}

/* top-level options of hegy(): only whole tokens count, so that an     */
/* argument, e.g. residuals( nogls ), is never taken for an option        */
`RS' _aa_hastok(`SS' o, `SS' re)
{
	`RS' i
	string rowvector t
	t = _aa_opttokens(o)
	for (i = 1; i <= cols(t); i++) if (regexm(t[i], re)) return(1)
	return(0)
}

/* the options matching re are cut out of o; everything else, blanks and */
/* tabs included, is kept byte for byte                                   */
`SS' _aa_droptok(`SS' o, `SS' re)
{
	`RS' i, pos
	`SS' r
	`RM' sp
	string rowvector t
	t   = _aa_optscan(o, sp)
	r   = ""
	pos = 1
	for (i = 1; i <= cols(t); i++) {
		if (! regexm(t[i], re)) continue
		if (sp[i,1] > pos) r = r + usubstr(o, pos, sp[i,1] - pos)
		pos = sp[i,2] + 1
	}
	if (pos == 1) return(o)
	if (pos <= ustrlen(o)) r = r + usubstr(o, pos, .)
	/* if only blanks or tabs are left, there are no options (otherwise R  */
	/* mode would take the separator of, e.g., ar(1) ma(1) for options of  */
	/* arima and switch to Stata's estimation)                             */
	if (! cols(_aa_opttokens(r))) r = ""
	return(r)
}

/* arima(), sarima() and iterate() are options of arimaauto; if syntax   */
/* left one among the options for arima (e.g. a tab from a macro before  */
/* the parenthesis, or an invalid argument), it would be lost: stop      */
`VV' _aa_ownopts(`SS' o)
{
	`RS' i
	`RM' sp
	string rowvector t
	t = _aa_optscan(o, sp)
	for (i = 1; i <= cols(t); i++) {
		if (regexm(t[i], "^(s?arima|iter(a(te?)?)?)\(.*\)$")) {
			errprintf("option %s could not be read: arima(), sarima() and " +
			          "iterate() need valid\n", usubstr(o, sp[i,1],
			          sp[i,2] - sp[i,1] + 1))
			errprintf("arguments and no tab before the parenthesis\n")
			exit(198)
		}
	}
}

/* the order and iteration options of arima are set by arimaauto in both    */
/* modes: arima(), sarima(), ar(), ma(), mar#(), mma#() and iterate() of    */
/* the user are removed as whole top-level options                          */
`SS' _aa_droparma(`SS' o)
{
	return(_aa_droptok(o,
	       "^(s?arima|ar|ma|mar[1-8]?|mma[1-8]?|iter(a(te?)?)?)\(.*\)$"))
}

`SS' _aa_dropnocons(`SS' o)
{
	return(_aa_droptok(o, "^noc(o(n(s(t(a(n(t)?)?)?)?)?)?)?$"))
}

`VV' ARIMAAuto::new()                                              /* public  */
{
	/*

		(void) new()

		class constructor: default order and values of member variables
		L, T (optional) and MS should be declared last!
	*/
	`SS' rc
	rc = st_tempname()

	// produce error 1 on any _rc caused by pressing the break key
	(void) _stata("`version' loc " + rc + " = _rc", 1)
	if (strtoreal(st_local(rc)) == 1)                           exit(error(  1))

	// default values of member variables
	/* default IC, lag selection MODE  and confidence LEVEL                   */
	this.level   = /* restricted by critical values in HEGY test   */ c("level")
	this.mode    = /* lag selection for HEGY, DFGLS and KPSS tests */ "maic"
	this.ic      = /* best model selection for ARIMA               */ "aic"
	/* default model and test OPTIONS                                         */
	this.o_hegy  = /* ignored: Mode(), MAXLag(); new option: noGls */ ""
	this.o_dfgls = /* ignored: MAXLag()                            */ ""
	this.o_kpss  = /* ignored: MAXLag()                            */ ""
	this.o_arima = /* ignored: [M][M][A]R[IMA](), ITERate()        */ ""
	/* default FLAGS                                                          */
	this.f_s     = /* consider seasonal models                     */ 1
	this.f_i     = /* consider non-stationary models               */ 1
	this.f_sw    = /* stepwise traversing of the model space       */ 1
	this.f_t     = /* display output from hegy, kpss and arima     */ 0
	/* default HK algorithm LIMITS and MAXIMUM VALUES (1 x 8)                 */
	this.L       = (
		/* limit of #p in arima(#p,#d,#q)                          */ 5,
		/* limit of #q in arima(#p,#d,#q)                          */ 5,
		/* limit of #P in sarima(#P,#D,#Q,#s)                      */ 2,
		/* limit of #Q in sarima(#P,#D,#Q,#s)                      */ 2,
		/* limit of inverse characteristic roots                   */ 1/1.001,
		/* maximum lag order to be used in unit root tests         */ .,
		/* maximum number of models (rows) in the MODEL SPACE      */ .,
		/* maximum number of iterations                            */ 100
	)
	/* default statistics of the unit root TESTS (. x 6)                      */
	this. T      =                                                    J(0,6,.)
	/* default HK algorithm base (4 x 4) for the MODEL SPACE (. x 13)         */
	this.MS      = (
		/* ARIMA(2,d,2) and ARIMA(2,d,2)(1,D,1)                    */ 2,2,1,1\
		/* ARIMA(0,d,0) and ARIMA(0,d,0)(0,D,0)                    */ 0,0,0,0\
		/* ARIMA(1,d,0) and ARIMA(1,d,0)(1,D,0)                    */ 1,0,1,0\
		/* ARIMA(0,d,1) and ARIMA(0,d,1)(0,D,1)                    */ 0,1,0,1
	)
}

`VV' ARIMAAuto::start()                                            /* public  */
{
	/*

		(void) start()


		returns: N/A, updates: MS in the associative array              (. x 13)
	*/
	`RM' ms, c, i, j, k
	`RS' ic0, imp, nc, attempts, full
	`RM' tried, seed, cursor, limits
	`SS' cmd
	struct _aa_errors scalar errors
	`TM' tmp, rc
	rc = st_tempname()
	/* noconstant: the constant is not switched on in the search            */
	nc = _aa_hasnocons(exists("o_arima") ? get("o_arima") : "")

	// general configuration
	if (exists("varlist")) varlist = get("varlist")                /* varlist */
	else {
		errprintf("Error: results of arima not found\n")
		exit(301)
	}
	if (cols(MS) != 13) {                                          /* models  */
		errprintf("Error: model space undefined\n")
		exit(3001)
	}
	/* if `touse' & (condition) [in range]: the sample of marksample, the    */
	/* condition and the range of the user                                   */
	tmp     = (exists("ifin") ? strtrim(get("ifin")) : "")
	ifin    = "if \`touse'"
	if (regexm(tmp, "^in +(.+)$"))
		ifin = ifin + " in " + regexs(1)
	else if (regexm(tmp, "^if +(.+) +in +(.+)$"))
		ifin = ifin + " & (" + regexs(1) + ") in " + regexs(2)
	else if (regexm(tmp, "^if +(.+)$"))          ifin = ifin + " & (" +
	                                              regexs(1) + ")"
	iw      = exists("iw")   ? get("iw")   : ""
	c       = (ic:==("llf", "aic","sic","aicc")) * (10::13)

	// recursive estimation
	ms = MS                                          /* current model space   */
	MS = J(0,cols(MS),.)                             /* final model space     */
	k  = 0
	ic0 = .                                          /* best IC so far        */
	if ((tmp=_stata("`version' cap marksample touse", 1)))      exit(error(tmp))
	/* the commands run without macro expansion: the name of touse is put */
	/* in the condition here                                               */
	ifin = subinstr(ifin, "\`touse'", st_local("touse"))
	/* every specification tried, including failures: none is fitted     */
	/* twice, and maxmodels() (L[7]) limits the attempts of the search    */
	/* (the final estimation of the best model is not counted)            */
	tried  = J(0, 8, .)
	cursor = (0,0,0,0,-1)
	limits = (L[1..2], (f_s ? L[3..4] : (0,0)), !nc)
	attempts = full = 0
	do {
		/* ARIMA for all IC == . where inverse characteristic roots ≤ L[#]    */
		for(j = 1; j <= rows(ms); j++) {
			// skip models tried in an earlier step
			if (rows(tried)) if (anyof(rowsum(tried:==ms[j,1..8]), 8))  continue
			// stop at the model limit
			if (attempts >= L[7]) {
				full = 1
				break
			}
			// // produce error 1 on any _rc caused by pressing the break key
			(void) _stata("`version' loc " + rc + " = _rc", 1)
			if ((tmp=strtoreal(st_local(rc))) == 1)             exit(error(  1))
			// estimate a [S]ARIMA[X] model
			cmd = "`version' arima " + varlist + " " + ifin + " " + iw +
			       ", arima("+invtokens(strofreal(ms[j,1..3]))+") "            +
			(f_s ? " sarima("+invtokens(strofreal(ms[j,4..7]))+") "
			     : "") + (! ms[j,8] ? "noconst " : "")                         +
			       "iter("+strofreal(L[8])+") " + o_arima
			attempts++
			tried = tried \ ms[j,1..8]
			tmp = _stata(cmd, 1-(f_t>1), 1)
			(void) _aa_note_rc(errors, cmd, tmp)
			if (tmp) continue
			if (! st_numscalar("e(converged)"))                        continue
			// store its inverse characteristic roots
			if (_stata("`version' cap estat aroots, nogra", 1))        continue
			if (sum(st_matrix("r(Modulus_ar)") :> L[5])                       +
			    sum(st_matrix("r(Modulus_ma)") :> L[5]))               continue
			ms[j,9]      = max((max(st_matrix("r(Modulus_ar)")),
				                max(st_matrix("r(Modulus_ma)"))))
			// store its LLF and IC
			if (_stata("`version' cap estat ic", 1))                   continue
			if (anyof(st_matrix("r(S)")[(3,5,6)]:==., 1))              continue
			ms[j,10..12] = st_matrix("r(S)")[(3,5,6)]
			ms[j,13]     = ms[j,11] + 2 * st_matrix("r(S)")[4]                 *
			               (st_matrix("r(S)")[4] + 1)                          /
			               (st_matrix("r(S)")[1] - st_matrix("r(S)")[4] - 1)
			// store the model itself
			MS = MS\ms[j,]
			// print message
			if (! f_t) printf("Model" + strofreal(++k) + ": ARIMA"             +
			       "(" + invtokens(strofreal(ms[j,1..3]), ",") + ")"           +
			(f_s ? "(" + invtokens(strofreal(ms[j,4..7]), ",") + ")" : "")     +
			(ms[j,8] ? " with constant" : " without constant") + "\n")
		}
		if (! rows(MS)) {                            /* if all models failed  */
			if (f_sw & o_arima != "" & errors.rejected == 1 & attempts < L[7]) {
				seed = _aa_nextseed(cursor, limits, tried[,(1,3,4,6,8)])
				if (rows(seed)) {
					ms = ms[1,]
					ms[1,(1,3,4,6,8)] = seed
					imp = 1
					continue
				}
			}
			if (f_sw & attempts >= L[7])
				printf("{txt}note: no model could be fitted within the " +
				       "model limit of %g\n", L[7])
			if (o_arima != "") _aa_report_rc(errors)
			errprintf("Error: convergence failure or at least one eigenvalue " +
			          "is at least " + strofreal(L[5]) + "\n")
			exit(430)
		}
		/* stepwise traversing of the MS                                      */
		i = sort(MS, c)[1,]                          /* min IC: MS[1,.]       */
		imp = i[,c] < ic0 & ! full                   /* IC improved?          */
		ic0 = i[,c]
		if (f_sw) {
			ms = abs((J(1,7,0),(nc ? 0 : -1),J(1,cols(i)-8,.)) + i)\(
				(((1,0,0,0,0,0\-1,0,0,0,0,0\0,0,1,0,0,0\0,0,-1,0,0,0)\
				  (1,0,1,0,0,0\-1,0,-1,0,0,0)\
				  (f_s ? (0,0,0,1,0,0\0,0,0,-1,0,0\0,0,0,0,0,1\0,0,0,0,0,-1)\
				         (0,0,0,1,0,1\0,0,0,-1,0,-1) : J(0,6,.))
				 ),J(f_s?12:6,7,0)):+(J(f_s?12:6,1,1)#(i[1..8],J(1,5,.))))
			for(j = 2; j <= rows(ms); j++) {         /* limit #p-#Q: <0,L[#]> */
				ms[j,1] = (tmp=ms[j,1]) < 0 ? 0 : (tmp > L[1] ? L[1] : tmp)
				ms[j,3] = (tmp=ms[j,3]) < 0 ? 0 : (tmp > L[2] ? L[2] : tmp)
				ms[j,4] = (tmp=ms[j,4]) < 0 ? 0 : (tmp > L[3] ? L[3] : tmp)
				ms[j,6] = (tmp=ms[j,6]) < 0 ? 0 : (tmp > L[4] ? L[4] : tmp)
			}
			ms = uniqrows(ms)                        /* drop duplicate models */
		}
	} while(f_sw & imp)
	if (full & f_sw) printf("{txt}note: the stepwise search was stopped at " +
	                        "the model limit of %g\n", L[7])
	// final estimation
	ms = sort(MS, c)[1,]                             /* min IC: MS[1,.]       */
	if ((tmp=_stata("`version' arima " + varlist + " " + ifin + " " + iw       +
	                ", arima("+invtokens(strofreal(ms[1..3]))+") "             +
	         (f_s ? " sarima("+invtokens(strofreal(ms[4..7]))+") " : "")       +
	     (! ms[8] ? " noconst "                                    : "")       +
	                "iter(" + strofreal(L[8]) + ") " + o_arima, 1, 1)))     ///
	                                                            exit(error(tmp))

	// update MS in the associative array
	super.put("MS", MS)
}

`VV' ARIMAAuto::put(`SS' key, `TM' val)                            /* public  */
{
	/*

		(void) put(key, val)
		           ---  ---
		key: *                                                    string (1 x 1)
		val: depvar, ifin, iw, o_*, mode, ic                      string (1 x 1)
		     f_*, level                                           real   (1 x 1)
		     L                                                    string (1 x 5)
		     T (optional)                                         real   (. x 4)
		     MS                                                   string (1 x 2)

		returns: N/A, updates: * in the associative array                (. x .)
	*/
	`RS' s, D, d, c, i, lag, k, r0
	`RM' stat, cv, hc
	`SS' cmd, lagname, oh, sd, cvn
	`RS' g
	`TM' tmp
	string rowvector uv

	// general configuration: the value being put is checked, the stored
	// values otherwise
	level = exists("level") & (tmp=get("level")) != . ? tmp : this.level
	if (key == "level") level = val < . ? val : this.level
	/* 90, 95 or 99 is required only when a unit root test runs, see      */
	/* _aa_testcheck()                                                    */
	if (level >= . | level < 10 | level > 99.99) {
		errprintf("Error: level must be between 10 and 99.99\n")
		exit(198)
	}
	super.put("level", level)
	mode  = exists("mode") & (tmp=get("mode"))   != "" ? tmp : this.mode
	if (key == "mode") mode = val != "" ? val : this.mode
	if (! anyof(mode:==("maic","bic","seq"), 1)) {
		errprintf("Error: mode must be maic, bic or seq\n")
		exit(198)
	}
	super.put("mode", mode)
	ic    = exists("ic") & (tmp=get("ic"))       != "" ? tmp : this.ic
	if (key == "ic") ic = val != "" ? val : this.ic
	if (! anyof(ic:==("llf","aic","sic","aicc"), 1)) {
		errprintf("Error: ic must be llf, aic, sic or aicc\n")
		exit(198)
	}
	super.put("ic", ic)

	// all variables except L, T and MS
	if (! anyof(key:==("MS","L"), 1)) super.put(key, val)

	// L
	if (key == "L") {
		/* specific configuration                                             */
		if (((tmp=length(tokens(val[1]))) & tmp != 2)                          |
		    ((tmp=length(tokens(val[2]))) & tmp != 2)) {
			errprintf("Error: " + (length(tokens(val[1])) ? "max() " : "")     +
			                     (length(tokens(val[2])) ? "mmax() " : "")     +
			          "invalid -- invalid numlist has too few elements\n")
			exit(122)
		}
		if (length(tmp=tokens(val[1]))) L[1..2] = strtoreal(tmp)
		if (length(tmp=tokens(val[2]))) L[3..4] = strtoreal(tmp)
		if (length(val) == 6          ) L[5..8] = strtoreal(val[3..6])
		/* update L in the associative array                                  */
		super.put("L",  L )
	}

	// T and MS
	if (key == "MS") {
		/* specific configuration                                             */
		if (((tmp=length(tokens(val[1]))) & tmp != 3)                          |
		    ((tmp=length(tokens(val[2]))) & tmp != 4)) {
			errprintf("Error: " + (length(tokens(val[1])) ? "arima() " : "")   +
			                     (length(tokens(val[2])) ? "sarima() " : "")   +
			          "invalid -- invalid numlist has too few elements\n")
			exit(122)
		}
		if (exists("varlist")) varlist = tokens(get("varlist"))[1] /* depvar  */
		else {
			errprintf("Error: results of arima not found\n")
			exit(301)
		}
		ifin    = exists("ifin")    ? get("ifin")               : ""
		/* AssociativeArray -> member variables                               */
		o_hegy  = exists("o_hegy")  ? _aa_droptok(get("o_hegy"),
		                              "^(g(ls?)?|maxl(ag?)?\(.*\)|"            +
		                              "m(o(de?)?)?\(.*\))$") : this.o_hegy
		                              /* ignored: Gls, Mode(), MAXLag();      */
		                              /* noGls is kept and read below         */
		/* the options set by arimaauto are removed as whole top-level      */
		/* options, so that e.g. a label "ar(1) noise" in mlopts() is kept   */
		if (exists("o_dfgls")) o_dfgls = _aa_droptok(get("o_dfgls"),
		                              "^m(a(x(l(ag?)?)?)?)?\(.*\)$")
		                              /* ignored: Maxlag() (m() to maxlag())  */
		if (exists("o_kpss"))  o_kpss  = _aa_droptok(get("o_kpss"),
		                              "^m(a(x(l(ag?)?)?)?)?\(.*\)$")
		                              /* ignored: Maxlag() (m() to maxlag())  */
		if (exists("o_arima")) o_arima = _aa_droparma(get("o_arima"))
		                              /* ignored: [S]ARIMA(), AR(), MA(),     */
		                              /* MAR#(), MMA#(), ITERate()            */
		o_arima = _aa_dropnocons(o_arima)
		                              /* noconstant: set by c below           */
		/* the member f_s holds the effective flag of the last search: the   */
		/* default (1) is used again unless the key f_s is put               */
		f_s     = exists("f_s")     ? get("f_s")                : 1
		f_i     = exists("f_i")     ? get("f_i")                : this.f_i
		f_sw    = exists("f_sw")    ? get("f_sw")               : this.f_sw
		f_t     = exists("f_t")     ? get("f_t")                : this.f_t
		L       = exists("L" )      ? get("L" )                 : this.L
		T       = exists("T" )      ? get("T" )                 : this.T
		r0      = rows(T)             /* rows of T put before are kept     */
		/* the default starting models (MS also holds the model space of  */
		/* an earlier search when the object is used again)                */
		MS      = (2, 2, 1, 1 \ 0, 0, 0, 0 \ 1, 0, 1, 0 \ 0, 1, 0, 1)
		/* seasonal period and difference, #s and #D in sarima(#P,#D,#Q,#s)   */
		s = D = 0
		if (f_s & ! length(tokens(val[2]))) {
			// estimate #s, disable seasonal models for yearly data
			if ((tmp=_stata("`version' cap tsset", 1)))    exit(error(tmp))
			/* the key f_s keeps the user's setting; the effective one is */
			/* f_se, so that an object used again tests seasonality again */
			f_s = s = (st_global("r(unit1)"):==("q","m")) * (4\12)
			// estimate #D if #s > 0
			if (f_i & s) {
				_aa_testcheck(varlist, ifin, level)
				/* hegy needs at least one lag                                */
				if (L[6] == 0) {
					errprintf("maxlag(0) cannot be used with hegy, which " +
					          "needs at least one lag\n")
					errprintf("specify maxlag(1) or more, or sarima(), "       +
					          "noseasonal or stationary\n")
					exit(198)
				}
				/* GLS detrending unless nogls, which is arimaauto's option  */
				/* (hegy has only gls)                                        */
				g  = ! _aa_hastok(o_hegy, "^nog(ls?)?$")
				oh = _aa_droptok(o_hegy, "^nog(ls?)?$")
				/* hegy leaves its critical values in the matrix cv: they are */
				/* copied to hcv, and a matrix cv of the user is restored     */
				/* before get_cv_seas() is called, so that a child class that */
				/* stops with an error cannot leave the user's cv replaced    */
				cvn = st_tempname()
				(void) _stata("capture matrix rename cv " + cvn, 1)
				(void) _stata("capture matrix drop cv", 1)
				tmp = _stata("`version' hegy " + varlist + " " + ifin          +
				    ", " + (g ? "g " : " ")                                    +
				    "m("+mode+") "                                             +
				    (L[6] < . ? "maxl("+strofreal(L[6])+") " : "")             +
				    oh, 1-(f_t>0), 1)
				k   = _aa_rscalar("r(t2)")
				hcv = ! tmp & k < . ? st_matrix("cv") : J(0, 0, .)
				(void) _stata("capture matrix drop cv", 1)
				(void) _stata("capture matrix rename " + cvn + " cv", 1)
				if (tmp)                                        exit(error(tmp))
				if (k >= .)
					_aa_nostat("hegy", "sarima(), noseasonal or stationary")
				hc = get_cv_seas(s, (g ? "g " : "") + oh)
				if (rows(hc) < 2 | cols(hc) != 3) {
					errprintf("hegy returned no critical values\n")
					exit(2001)
				}
				if (missing(hc[2,])) {
					errprintf("hegy returned no critical values\n")
					exit(2001)
				}
				T = T\((
					.,                               /* seasonal unit root    */
					.,                               /* number of lags        */
					k),
					hc[2,])
				/* the row just added (a T put before is kept above it)      */
				if (T[rows(T),3] > T[rows(T),_aa_cvcol(level)]) D = 1
				/* H0: seasonal unit root, t_S/2 > t_cv                       */
			} else if (f_i & st_global("r(unit1)") != ".") {
				errprintf(
					"hegy must be used with monthly or quarterly data\n"       +
					"please re-tsset the data or add a sarima() option\n"
				)
				exit(198)
			}
		} else if (f_s & f_i) {
			D = strtoreal(tokens(val[2]))[2]
			s = strtoreal(tokens(val[2]))[4]
		}
		/* with stationary, d = D = 0 for every model, as in R: the d of   */
		/* arima() and the D of sarima() are ignored                       */
		/* trend difference, #d in arima(#p,#d,#q)                            */
		d = 0
		if (f_i & ! length(tokens(val[1]))) {
			_aa_testcheck(varlist, ifin, level)
			/* the lag selected by dfgls: maic -> r(maiclag), bic -> r(siclag)*/
			/* and seq (Ng-Perron's sequential t) -> r(optlag)                */
			lagname = "r(" + ("maiclag", "siclag", "optlag")[
			          selectindex(mode :== ("maic", "bic", "seq"))] + ")"
			/* the regular tests use the seasonally differenced series,  */
			/* S_s applied D times (none if D = 0), as R's ndiffs()      */
			sd = D & s ? (D * ("S" + strofreal(s) + ".")) : ""
			d--
			do {
				// estimate #d recursively
				d++
				cmd = "`version' dfgls D" + strofreal(d) + "." + sd + varlist  +
				      " " + ifin + ", "
				if ((tmp=_stata(cmd + (L[6] < . ? "maxl(" + strofreal(L[6])   +
				    ") " : "") + o_dfgls, 1-(f_t>0), 1)))       exit(error(tmp))
				/* lag 0: maxlag(0), or no significant lag in the sequential  */
				/* test, for which dfgls returns -1 and suggests maxlag(0);   */
				/* with maxlag(1), dfgls selects nothing and the lag is 1     */
				lag = L[6] <= 1 ? L[6] : _aa_rscalar(lagname)
				if (lag == -1 & mode == "seq") {
					lag = 0
					if ((tmp=_stata(cmd + "maxl(0) " + o_dfgls, 1-(f_t>0), 1)))
						                                        exit(error(tmp))
				}
				/* tau and its critical values at 1%, 5% and 10%              */
				stat = J(1, 4, .)
				if (lag == 0) stat = (_aa_rscalar("r(dft0)"),
				                      _aa_rscalar("r(cv_1)"),
				                      _aa_rscalar("r(cv_5)"),
				                      _aa_rscalar("r(cv_10)"))
				else if (lag >= 1 & lag < .) {
					cv = st_matrix("r(cvalues)")
					if (cols(cv) == 5) {
						if (length(tmp=selectindex(cv[,1] :== lag)))
							stat = cv[tmp[1],2..5]
					}
				}
				if (lag >= . | missing(stat)) _aa_nostat("dfgls",
				                                    "arima() or stationary")
				T = T\((
					.,                               /* unit root             */
					lag                              /* number of lags        */
				), stat)
				if ((tmp=_stata("`version' kpss "                              +
				    "D" + strofreal(d) + "." + sd + varlist                    +
				    " " + ifin + ", "                                          +
				    "maxl("+strofreal(lag)+") "                                +
				    o_kpss, 1-(f_t>0), 1)))                     exit(error(tmp))
				if ((k=_aa_rscalar("r(kpss" + strofreal(lag) + ")")) >= .)
					_aa_nostat("kpss", "arima() or stationary")
				T = T\((
					.,                               /* unit root             */
					lag,                             /* number of lags        */
					k
				),(! regexm(o_kpss, "^not| not") ? (0.216,0.146,0.119) :
					                               (0.739,0.463,0.347)))
			} while(T[rows(T)-1,3]>T[rows(T)-1,_aa_cvcol(level)] &
			        /* H0: unit root,    tau > t_cv                          */
			        T[rows(T),  3]>T[rows(T),  _aa_cvcol(level)]  &
			        /* H0: stationarity, LM  < LM_cv                         */
			        d < 2
			        /* at most d = 2, as R's ndiffs(max.d = 2)               */)
		} else if (f_i) d = strtoreal(tokens(val[1]))[2]
		/* lags, statistics and critical values of unit root tests, T         */
		/* (the flags of the rows of T put before are kept)                  */
		for (i = r0 + 1; i <= rows(T); i++)
			T[i,1] = T[i,3] > T[i,_aa_cvcol(level)]
		// update T and the effective seasonal flag in the associative array
		super.put("T", T)
		super.put("f_se", f_s != 0)
		/* the user's starting orders; with noseasonal, sarima() is ignored */
		/* everywhere below (the constant, the start and the bulk grid)     */
		uv  = (val[1], (f_s ? val[2] : ""))
		/* initial model space with|without constant, MS                      */
		/* (noconstant: no constant; else with arima() and sarima(): a     */
		/* constant; otherwise d + D < 2)                                  */
		c   = (_aa_hasnocons(exists("o_arima") ? get("o_arima") : "") ? 0
				: (length((tokens(uv[1]), tokens(uv[2]))) == 7 ? 1
				: (d + D < 2 ? 1 : 0))
		)
		// stepwise traversing of the MS
		tmp = (f_s ? (MS,J(rows(MS),1,d),J(rows(MS),1,D),J(rows(MS),1,s)
			         )[,(1,5,2,3,6,4,7)]
			       : (MS[,1..2],J(rows(MS),1,d))[,(1,3,2)],
			         J(rows(MS),4,0)
		)
		MS  = (! length(tokens(invtokens(uv)))       /* default model space   */
			? tmp
			: (length(tokens(invtokens(uv))) <= 4    /* user-defined model(s) */
				? (! length(tokens(uv[1]))
					? tmp[,1..3], (J(rows(tmp),1,1)#strtoreal(tokens(uv[2])))
					: (J(rows(tmp),1,1)#strtoreal(tokens(uv[1]))),tmp[,4..7]
				  )
				: strtoreal((tokens(uv[1]),tokens(uv[2])))
			  )
		)
		/* with noseasonal, the seasonal orders of sarima() are ignored, so  */
		/* that the start cannot differ from the same nonseasonal model     */
		if (! f_s) MS[,4..7] = J(rows(MS), 4, 0)
		/* with stationary, the start is not differenced either (as in R)  */
		if (! f_i) MS[,(2,5)] = J(rows(MS), 2, 0)
		/* the starting orders are limited by max() and mmax(), as in R      */
		MS[,1] = rowmin((MS[,1], J(rows(MS), 1, L[1])))
		MS[,3] = rowmin((MS[,3], J(rows(MS), 1, L[2])))
		MS[,4] = rowmin((MS[,4], J(rows(MS), 1, L[3])))
		MS[,6] = rowmin((MS[,6], J(rows(MS), 1, L[4])))
		tmp = J(0, 7, .)
		for (i = 1; i <= rows(MS); i++) {
			if (! rows(tmp)) tmp = MS[i,]
			else if (! anyof(rowsum(tmp :== MS[i,]), 7)) tmp = tmp \ MS[i,]
		}
		MS = tmp
		// bulk estimation of the MS
		if (! f_sw) {
			/* The period may have come from sarima() rather than tsset. */
			s = MS[1,7]
			MS  = (
				(! length(tokens(invtokens(uv)))
					? J(0,7,.)
					: MS
				)\                                   /* user-defined model(s) */
				(f_s ? ((tmp=(((0::L[1])#J(L[2]+1,1,1),
					     J(L[1]+1,1,1)#(0::L[2]))#J(L[3]+1,1,1),
					     J((L[1]+1)*(L[2]+1),1,1)#(0::L[3]))#J(L[4]+1,1,1),
					     J((L[1]+1)*(L[2]+1)*(L[3]+1),1,1)#(0::L[4])),
					    J(rows(tmp),1,d),J(rows(tmp),1,D),J(rows(tmp),1,s)
					   )[,(1,5,2,3,6,4,7)]
					 : ((tmp=(0::L[1])#J(L[2]+1,1,1),J(L[1]+1,1,1)#(0::L[2])),
					    J(rows(tmp),1,d))[,(1,3,2)],J(rows(tmp),4,0)
				)
			)
			/* distinct models in order (the explicit start may repeat a    */
			/* model of the grid), then at most maxmodels() of them           */
			tmp = J(0, 7, .)
			for (i = 1; i <= rows(MS); i++) {
				if (! rows(tmp)) tmp = MS[i,]
				else if (! anyof(rowsum(tmp :== MS[i,]), 7)) tmp = tmp \ MS[i,]
			}
			MS = tmp[|1,.\min((L[7], rows(tmp))),.|]
		}
		MS  = MS,J(rows(MS),1,c),J(rows(MS),5,.)
		// update MS in the associative array
		super.put("MS", MS)
	}
}

`RM' ARIMAAuto::get_cv_seas(`RS' s, `SS' o)                        /* virtual */
{
	/*
		--
		cv = `RM' get_cv_seas(s, o)
		                      -  -
		HEGY critical values at 1%, 5% and 10% significance levels, as hegy
		computed them for the test just run, from the response surface of
		del Barrio Castro, Bodnar and Sansó (2015): hegy leaves them in the
		matrix cv (1 x 15), whose copy hcv is read here (the user's matrix cv
		is already restored); s and o (the period and the options of hegy) are
		not needed, but a child class may use them

		returns: (t_0\t_S/2\F_K\F_SEAS\F_ALL x 0.01,0.05,0.10)           (5 x 3)
		         or J(0, 3, .) if hegy left no critical values
	*/
	if (rows(hcv) != 1 | cols(hcv) != 15) return(J(0, 3, .))
	return(colshape(hcv, 3))
}

/* ========================================================================== */
/*  R mode: the auto.arima() algorithm of the R package forecast (9.1.0)      */
/*  nsdiffs(test = "seas") with an STL port, ndiffs(test = "kpss"), CSS and   */
/*  ML fits, the stepwise search of Hyndman and Khandakar (2008)              */
/* ========================================================================== */

struct _aa_r
{
	struct _aa_errors scalar errors
	`SS' depv, indv, touse, o_arima, ic, iw
	`RS' m, d, D, n, iter, approx, offset, trace, invroot, ad, am, k, engine
	`RS' nobs, na, nfix     /* observations, any missing values, fixed mean */
	`RS' nuse               /* observations with nonmissing regressors      */
	real colvector okx      /* the rows with nonmissing regressors          */
	real colvector y, w
	`RM' X, Z, R
}

`RS' _aa_isconst(real colvector x0)
{
	/* is.constant(): all.equal(x, rep(x[1], length(x)))                      */
	/* (a series with missing values is constant only if all are missing)    */
	real colvector x, out, t
	`RS' xy, xn
	if (hasmissing(x0)) return(! any(x0 :< .))
	x = x0
	if (rows(x) <= 1) return(1)
	out = (x :== x[1])
	if (all(out)) return(1)
	t  = select(x, !out)
	xy = sum(abs(t :- x[1])) / rows(t)
	xn = sum(abs(t)) / rows(t)
	if (xn < . & xn > 1.5e-8) xy = xy / xn
	return(xy <= 1.5e-8)
}

`RM' _aa_diff(`RM' x, `RS' lag, `RS' k)
{
	`RM' y
	`RS' i
	y = x
	for (i = 1; i <= k; i++) {
		if (rows(y) <= lag) return(J(0, cols(x), .))
		y = y[|lag+1,1\rows(y),.|] - y[|1,1\rows(y)-lag,.|]
	}
	return(y)
}

`RS' _aa_kpss(real colvector x)
{
	/* urca::ur.kpss(x, type = "mu", use.lag = trunc(3 * sqrt(n) / 13))       */
	real colvector e, S
	`RS' n, l, s2, i, out
	n   = rows(x)
	l   = trunc(3 * sqrt(n) / 13)
	e   = x :- mean(x)
	S   = runningsum(e)
	s2  = sum(e:^2) / n
	out = 0
	for (i = 1; i <= l; i++) out = out + (1 - i / (l + 1)) *
	                               (e[|i+1\n|]' * e[|1\n-i|])
	return((sum(S:^2) / n^2) / (s2 + 2 / n * out))
}

`RS' _aa_kpss_p(`RS' stat)
{
	/* approx(cval, c(.10, .05, .025, .01), xout = stat, rule = 2)            */
	`RM' cv, pv
	`RS' i
	cv = (0.347, 0.463, 0.574, 0.739)
	pv = (0.10,  0.05,  0.025, 0.01 )
	if (stat <= cv[1]) return(pv[1])
	if (stat >= cv[4]) return(pv[4])
	for (i = 1; i < 4; i++) {
		if (stat <= cv[i+1]) return(pv[i] + (pv[i+1] - pv[i]) *
		                            (stat - cv[i]) / (cv[i+1] - cv[i]))
	}
	return(pv[4])
}

`RS' _aa_stlest(real colvector y, `RS' n, `RS' len, `RS' ideg, `RS' xs,
                `RS' nleft, `RS' nright, real colvector w, `RS' ok)
{
	/* stlest of stl.f (Cleveland et al., 1990), without robustness weights  */
	`RS' range, h, h9, h1, a, b, c, j, r, ys
	range = n - 1
	h     = max((xs - nleft, nright - xs))
	if (len > n) h = h + trunc((len - n) / 2)
	h9    = .999 * h
	h1    = .001 * h
	a     = 0
	for (j = nleft; j <= nright; j++) {
		w[j] = 0
		r    = abs(j - xs)
		if (r <= h9) {
			if (r <= h1) w[j] = 1
			else         w[j] = (1 - (r / h)^3)^3
			a = a + w[j]
		}
	}
	if (a <= 0) {
		ok = 0
		return(.)
	}
	ok = 1
	for (j = nleft; j <= nright; j++) w[j] = w[j] / a
	if (h > 0 & ideg > 0) {
		a = 0
		for (j = nleft; j <= nright; j++) a = a + w[j] * j
		b = xs - a
		c = 0
		for (j = nleft; j <= nright; j++) c = c + w[j] * (j - a)^2
		if (sqrt(c) > .001 * range) {
			b = b / c
			for (j = nleft; j <= nright; j++) w[j] = w[j] * (b * (j - a) + 1)
		}
	}
	ys = 0
	for (j = nleft; j <= nright; j++) ys = ys + w[j] * y[j]
	return(ys)
}

real colvector _aa_stless(real colvector y, `RS' n, `RS' len, `RS' ideg,
                          `RS' njump)
{
	real colvector ys, res
	`RS' newnj, nleft, nright, nsh, i, j, k, ok, delta
	ys  = J(n, 1, 0)
	res = J(n, 1, 0)
	ok  = 0
	if (n < 2) {
		ys[1] = y[1]
		return(ys)
	}
	newnj = min((njump, n - 1))
	nleft = nright = 0
	if (len >= n) {
		nleft  = 1
		nright = n
		for (i = 1; i <= n; i = i + newnj) {
			ys[i] = _aa_stlest(y, n, len, ideg, i, nleft, nright, res, ok)
			if (! ok) ys[i] = y[i]
		}
	}
	else if (newnj == 1) {
		nsh    = trunc((len + 1) / 2)
		nleft  = 1
		nright = len
		for (i = 1; i <= n; i++) {
			if (i > nsh & nright != n) {
				nleft++
				nright++
			}
			ys[i] = _aa_stlest(y, n, len, ideg, i, nleft, nright, res, ok)
			if (! ok) ys[i] = y[i]
		}
	}
	else {
		nsh = trunc((len + 1) / 2)
		for (i = 1; i <= n; i = i + newnj) {
			if (i < nsh) {
				nleft  = 1
				nright = len
			}
			else if (i >= n - nsh + 1) {
				nleft  = n - len + 1
				nright = n
			}
			else {
				nleft  = i - nsh + 1
				nright = len + i - nsh
			}
			ys[i] = _aa_stlest(y, n, len, ideg, i, nleft, nright, res, ok)
			if (! ok) ys[i] = y[i]
		}
	}
	if (newnj != 1) {
		for (i = 1; i <= n - newnj; i = i + newnj) {
			delta = (ys[i+newnj] - ys[i]) / newnj
			for (j = i + 1; j <= i + newnj - 1; j++)
				ys[j] = ys[i] + delta * (j - i)
		}
		k = trunc((n - 1) / newnj) * newnj + 1
		if (k != n) {
			ys[n] = _aa_stlest(y, n, len, ideg, n, nleft, nright, res, ok)
			if (! ok) ys[n] = y[n]
			if (k != n - 1) {
				delta = (ys[n] - ys[k]) / (n - k)
				for (j = k + 1; j <= n - 1; j++) ys[j] = ys[k] + delta * (j - k)
			}
		}
	}
	return(ys)
}

real colvector _aa_stlss(real colvector y, `RS' n, `RS' np, `RS' ns,
                         `RS' isdeg, `RS' nsjump)
{
	real colvector season, work1, work2, work4
	`RS' j, k, i, nright, nleft, ok, mm
	season = J(n + 2 * np, 1, 0)
	ok     = 0
	for (j = 1; j <= np; j++) {
		k     = trunc((n - j) / np) + 1
		work1 = J(k, 1, .)
		for (i = 1; i <= k; i++) work1[i] = y[(i - 1) * np + j]
		work2 = J(k + 2, 1, 0)
		work2[|2\k+1|] = _aa_stless(work1, k, ns, isdeg, nsjump)
		work4 = J(k, 1, 0)
		nright = min((ns, k))
		work2[1] = _aa_stlest(work1, k, ns, isdeg, 0, 1, nright, work4, ok)
		if (! ok) work2[1] = work2[2]
		nleft = max((1, k - ns + 1))
		work2[k+2] = _aa_stlest(work1, k, ns, isdeg, k + 1, nleft, k, work4, ok)
		if (! ok) work2[k+2] = work2[k+1]
		for (mm = 1; mm <= k + 2; mm++) season[(mm - 1) * np + j] = work2[mm]
	}
	return(season)
}

real colvector _aa_stlma(real colvector x, `RS' n, `RS' len)
{
	real colvector ave
	`RS' newn, v, j
	newn   = n - len + 1
	ave    = J(newn, 1, 0)
	v      = sum(x[|1\len|])
	ave[1] = v / len
	for (j = 2; j <= newn; j++) {
		v      = v - x[j-1] + x[len+j-1]
		ave[j] = v / len
	}
	return(ave)
}

`RS' _aa_nextodd(`RS' x)
{
	`RS' y
	y = round(x)
	if (abs(y - x) == .5 & mod(y, 2)) y = y - 1  /* R rounds half to even */
	return(mod(y, 2) ? y : y + 1)
}

`RS' _aa_seas(real colvector y0, `RS' m)
{
	/* seas.heuristic(): mstl() = stl(x, s.window = 11) for one season;     */
	/* missing values are interpolated and left out of the variances        */
	real colvector y, season, trend, w1, w2, w3, rem
	`RS' n, ns, nt, nl, j
	y  = _aar_nainterp(y0, m)
	if (! rows(y)) return(0)
	n  = rows(y)
	ns = 11
	nt = _aa_nextodd(ceil(1.5 * m / (1 - 1.5 / ns)))
	nl = _aa_nextodd(m)
	nt = max((3, nt)); if (! mod(nt, 2)) nt++
	nl = max((3, nl)); if (! mod(nl, 2)) nl++
	trend  = J(n, 1, 0)
	season = J(n, 1, 0)
	for (j = 1; j <= 2; j++) {
		w1     = y - trend
		w2     = _aa_stlss(w1, n, m, ns, 0, ceil(ns / 10))
		w3     = _aa_stlma(_aa_stlma(_aa_stlma(w2, n + 2 * m, m),
		                   n + m + 1, m), n + 2, 3)
		w1     = _aa_stless(w3, n, nl, 1, ceil(nl / 10))
		season = w2[|m+1\m+n|] - w1
		w1     = y - season
		trend  = _aa_stless(w1, n, nt, 1, ceil(nt / 10))
	}
	rem = y - season - trend
	if (hasmissing(y0)) {
		rem    = select(rem,    y0 :< .)
		season = select(season, y0 :< .)
	}
	/* 0 / 0: the test of R fails, and there is no (further) difference       */
	if (! (variance(rem + season) > 0)) return(0)
	return(max((0, min((1, 1 - variance(rem) / variance(rem + season))))))
}

// --------------------------------------------------------------------------
// na.interp() of forecast: linear interpolation of missing values, for a
// seasonal series after a robust STL decomposition (stl() of R, Cleveland et
// al., 1990)
// --------------------------------------------------------------------------
real scalar _aar_stlest(real colvector y, real scalar n, real scalar len,
                        real scalar ideg, real scalar xs, real scalar nleft,
                        real scalar nright, real scalar userw,
                        real colvector rw)
{
	// the loess estimate at xs from y[nleft..nright], missing if the weights
	// are zero
	real scalar    h, a, b, c
	real colvector j, r, w

	h = max((xs - nleft, nright - xs))
	if (len > n) h = h + floor((len - n) / 2)
	j = (nleft::nright)
	r = abs(j :- xs)
	if (h > 0) w = (r :<= 0.999 * h) :* ((r :<= 0.001 * h) +
	               (r :> 0.001 * h) :* (1 :- (r / h) :^ 3) :^ 3)
	else       w = (r :== 0)
	if (userw) w = w :* rw[|nleft \ nright|]
	a = sum(w)
	if (a <= 0) return(.)
	w = w / a
	if (h > 0 & ideg > 0) {
		a = sum(w :* j)
		b = xs - a
		c = sum(w :* (j :- a) :^ 2)
		if (sqrt(c) > 0.001 * (n - 1)) w = w :* (b / c * (j :- a) :+ 1)
	}
	return(sum(w :* y[|nleft \ nright|]))
}

real colvector _aar_stless(real colvector y, real scalar n, real scalar len,
                           real scalar ideg, real scalar njump,
                           real scalar userw, real colvector rw)
{
	real colvector ys
	real scalar    newnj, nleft, nright, nsh, i, j, k, v, delta

	ys = J(n, 1, 0)
	if (n < 2) return(y[1])
	newnj  = min((njump, n - 1))
	nsh    = floor((len + 1) / 2)
	nleft  = 1
	nright = min((len, n))
	for (i = 1; i <= n; i = i + newnj) {
		if (len < n) {
			if (newnj == 1) {
				if (i > nsh & nright != n) {
					nleft++
					nright++
				}
			}
			else if (i < nsh) {
				nleft  = 1
				nright = len
			}
			else if (i >= n - nsh + 1) {
				nleft  = n - len + 1
				nright = n
			}
			else {
				nleft  = i - nsh + 1
				nright = len + i - nsh
			}
		}
		v     = _aar_stlest(y, n, len, ideg, i, nleft, nright, userw, rw)
		ys[i] = (v < . ? v : y[i])
	}
	if (newnj == 1) return(ys)
	for (i = 1; i <= n - newnj; i = i + newnj) {
		delta = (ys[i + newnj] - ys[i]) / newnj
		for (j = i + 1; j < i + newnj; j++) ys[j] = ys[i] + delta * (j - i)
	}
	k = floor((n - 1) / newnj) * newnj + 1
	if (k != n) {
		v     = _aar_stlest(y, n, len, ideg, n, nleft, nright, userw, rw)
		ys[n] = (v < . ? v : y[n])
		if (k != n - 1) {
			delta = (ys[n] - ys[k]) / (n - k)
			for (j = k + 1; j < n; j++) ys[j] = ys[k] + delta * (j - k)
		}
	}
	return(ys)
}

real colvector _aar_stlss(real colvector y, real scalar n, real scalar m,
                          real scalar ns, real scalar nsjump,
                          real scalar userw, real colvector rw)
{
	real colvector season, idx, sub, w, z
	real scalar    j, k, v

	season = J(n + 2 * m, 1, 0)
	for (j = 1; j <= m; j++) {
		k   = floor((n - j) / m) + 1
		idx = (0::(k - 1)) * m :+ j
		sub = y[idx]
		w   = (userw ? rw[idx] : J(k, 1, 1))
		z   = J(k + 2, 1, 0)
		z[|2 \ k + 1|] = _aar_stless(sub, k, ns, 0, nsjump, userw, w)
		v = _aar_stlest(sub, k, ns, 0, 0, 1, min((ns, k)), userw, w)
		z[1] = (v < . ? v : z[2])
		v = _aar_stlest(sub, k, ns, 0, k + 1, max((1, k - ns + 1)), k,
		                userw, w)
		z[k + 2] = (v < . ? v : z[k + 1])
		season[(0::(k + 1)) * m :+ j] = z
	}
	return(season)
}

real colvector _aar_stlma(real colvector x, real scalar len)
{
	real colvector ave
	real scalar    j, v

	ave = J(rows(x) - len + 1, 1, 0)
	v   = sum(x[|1 \ len|])
	ave[1] = v / len
	for (j = 2; j <= rows(ave); j++) {
		v = v - x[j - 1] + x[len + j - 1]
		ave[j] = v / len
	}
	return(ave)
}

real colvector _aar_psort(real colvector a0, real rowvector ind)
{
	// the partial sorting of stl() (Singleton's algorithm), kept exactly, as
	// the robustness weights depend on it
	real colvector a
	real rowvector il, iu, indl, indu
	real scalar    i, j, k, l, m, p, jl, ju, ij, t, tt, lab

	a = a0
	if (rows(a) < 2 | cols(ind) == 0) return(a)
	il = iu = indl = indu = J(1, 17, 0)
	jl = 1
	ju = cols(ind)
	indl[1] = 1
	indu[1] = ju
	i = m = 1
	j = rows(a)
	k = l = t = 0
	lab = 161
	while (1) {
		if (lab == 161) lab = (i < j ? 10 : 166)
		else if (lab == 166) {
			m--
			if (m == 0) return(a)
			i   = il[m]
			j   = iu[m]
			jl  = indl[m]
			ju  = indu[m]
			lab = (jl <= ju ? 173 : 166)
		}
		else if (lab == 173) lab = (j - i > 10 ? 10 : 174)
		else if (lab == 10) {
			k  = i
			ij = floor((i + j) / 2)
			t  = a[ij]
			if (a[i] > t) {
				a[ij] = a[i]
				a[i]  = t
				t     = a[ij]
			}
			l = j
			if (a[j] < t) {
				a[ij] = a[j]
				a[j]  = t
				t     = a[ij]
				if (a[i] > t) {
					a[ij] = a[i]
					a[i]  = t
					t     = a[ij]
				}
			}
			while (1) {
				l--
				if (a[l] <= t) {
					tt = a[l]
					k++
					while (a[k] < t) k++
					if (k > l) break
					a[l] = a[k]
					a[k] = tt
				}
			}
			indl[m] = jl
			indu[m] = ju
			p = m
			m++
			lab = 173
			if (l - i <= j - k) {
				il[p] = k
				iu[p] = j
				j     = l
				while (1) {
					if (jl > ju) {
						lab = 166
						break
					}
					if (ind[ju] <= j) break
					ju--
				}
				if (lab != 166) indl[p] = ju + 1
			}
			else {
				il[p] = i
				iu[p] = l
				i     = k
				while (1) {
					if (jl > ju) {
						lab = 166
						break
					}
					if (ind[jl] >= i) break
					jl++
				}
				if (lab != 166) indu[p] = jl - 1
			}
		}
		else if (i == 1) lab = 161
		else {
			for (; i < j; i++) {
				t = a[i + 1]
				if (a[i] > t) {
					k = i
					do {
						a[k + 1] = a[k]
						k--
					} while (t < a[k])
					a[k + 1] = t
				}
			}
			lab = 166
		}
	}
}

real colvector _aar_stlrob(real colvector y, real scalar m)
{
	// the seasonal component of stl(y, s.window = 11, robust = TRUE)
	real colvector trend, season, rw, w2, w3, r
	real scalar    n, nt, nl, k, mid, cmad

	n  = rows(y)
	nt = ceil(1.5 * m / (1 - 1.5 / 11))
	nt = max((3, nt + !mod(nt, 2)))
	nl = max((3, m + !mod(m, 2)))
	trend = J(n, 1, 0)
	rw    = J(n, 1, 1)
	for (k = 0; k <= 15; k++) {
		w2     = _aar_stlss(y - trend, n, m, 11, 2, k > 0, rw)
		w3     = _aar_stlma(_aar_stlma(_aar_stlma(w2, m), m), 3)
		season = w2[|m + 1 \ m + n|] -
		         _aar_stless(w3, n, nl, 1, ceil(nl / 10), 0, rw)
		trend  = _aar_stless(y - season, n, nt, 1, ceil(nt / 10), k > 0, rw)
		if (k == 15) break
		// bisquare weights of the residuals scaled by 6 MAD
		r    = abs(y - trend - season)
		mid  = floor(n / 2) + 1
		cmad = 3 * sum(_aar_psort(r, (mid, n - mid + 1))[(mid \ n - mid + 1)])
		if (cmad > 0) rw = (r :<= 0.001 * cmad) + (r :> 0.001 * cmad) :*
		                   (r :<= 0.999 * cmad) :* (1 :- (r / cmad) :^ 2) :^ 2
		else          rw = (r :== 0)
	}
	return(season)
}

real colvector _aar_interp(real colvector idx, real colvector v,
                           real scalar n)
{
	// linear interpolation at 1..n, constant outside the observations
	real colvector x
	real scalar    i, k

	x = J(n, 1, v[1])
	k = 1
	for (i = 1; i <= n; i++) {
		while (k < rows(idx)) {
			if (idx[k + 1] > i) break
			k++
		}
		if (i <= idx[1])              x[i] = v[1]
		else if (k == rows(idx))      x[i] = v[k]
		else if (i == idx[k])         x[i] = v[k]
		else x[i] = v[k] + (v[k + 1] - v[k]) / (idx[k + 1] - idx[k]) *
		            (i - idx[k])
	}
	return(x)
}

real colvector _aar_lmpred(real matrix X, real colvector idx,
                        real colvector y)
{
	// the predictions of R's lm(y ~ X) for all rows, estimated on the rows
	// idx: a column that depends on the columns before it (tolerance 1e-7) is
	// left out, as in R, e.g. if a season is never observed
	real matrix    Q
	real colvector v
	real rowvector keep
	real scalar    j, k, nv, nr

	Q    = J(rows(idx), 0, .)
	keep = J(1, 0, .)
	for (j = 1; j <= cols(X); j++) {
		v  = X[idx, j]
		nv = sqrt(quadcross(v, v))
		for (k = 1; k <= 2 & cols(Q); k++) v = v - Q * quadcross(Q, v)
		nr = sqrt(quadcross(v, v))
		if (nr > 0 & nr >= 1e-7 * nv) {
			Q    = Q, v / nr
			keep = keep, j
		}
	}
	return(X[., keep] * qrsolve(X[idx, keep], y[idx]))
}

real colvector _aar_nainterp(real colvector y, real scalar m)
{
	real colvector x, idx, mis, z, season, sa
	real matrix    X, V
	real scalar    n, k, d, lo, hi

	if (!hasmissing(y)) return(y)
	n   = rows(y)
	idx = selectindex(y :< .)
	if (rows(idx) < 2) return(J(0, 1, .))
	if (m <= 1 | rows(idx) <= 2 * m) return(_aar_interp(idx, y[idx], n))
	// a regression on Fourier terms and a polynomial trend
	X = J(n, 1, 1)
	z = (1::n)
	for (k = 1; k <= min((floor(m / 2), 5)); k++) {
		if (2 * k != m) X = X, sin(2 * pi() * k / m * z)
		X = X, cos(2 * pi() * k / m * z)
	}
	z = (z :- mean(z)) / sqrt((n * n - 1) / 12)
	// orthogonal polynomials, as poly()
	V = J(n, 1, 1 / sqrt(n))
	for (d = 1; d <= min((max((floor(n / 10), 1)), 6)); d++) {
		sa = z :^ d
		for (k = 1; k <= 2; k++) sa = sa - V * quadcross(V, sa)
		V  = V, sa / sqrt(quadcross(sa, sa))
	}
	X = X, V[|1, 2 \ n, .|]
	mis    = selectindex(y :>= .)
	x      = y
	x[mis] = _aar_lmpred(X, idx, y)[mis]
	season = _aar_stlrob(x, m)
	sa     = _aar_interp(idx, (x - season)[idx], n)
	x[mis] = sa[mis] + season[mis]
	lo = min(y)
	hi = max(y)
	if (max(x) > hi + 0.5 * (hi - lo) | min(x) < lo - 0.5 * (hi - lo))
		return(_aar_interp(idx, y[idx], n))
	return(x)
}

void _aa_expand(`RM' b, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' m, `RM' phi,
                `RM' theta)
{
	/* full AR and MA polynomials of a multiplicative SARMA (R's transPars)   */
	`RS' i, j
	phi   = J(1, p + P * m, 0)
	theta = J(1, q + Q * m, 0)
	for (i = 1; i <= p; i++) phi[i]   = b[i]
	for (i = 1; i <= q; i++) theta[i] = b[p+i]
	for (j = 1; j <= P; j++) {
		phi[j*m] = phi[j*m] + b[p+q+j]
		for (i = 1; i <= p; i++) phi[j*m+i] = phi[j*m+i] - b[i] * b[p+q+j]
	}
	for (j = 1; j <= Q; j++) {
		theta[j*m] = theta[j*m] + b[p+q+P+j]
		for (i = 1; i <= q; i++) theta[j*m+i] = theta[j*m+i] + b[p+i] *
		                                        b[p+q+P+j]
	}
}

`RS' _aa_css_ssq(`RM' b, real colvector w, `RM' Z, `RM' sp, `RS' nu)
{
	/* conditional sum of squares of R's ARIMA_CSS on the differenced data    */
	real colvector u, e
	`RM' phi, theta
	`RS' na, l, j, tmp, ssq, lp, lq, ncond
	na = sp[1] + sp[2] + sp[3] + sp[4]
	_aa_expand(b, sp[1], sp[2], sp[3], sp[4], sp[5], phi, theta)
	u  = cols(Z) ? w - Z * b[|na+1\na+cols(Z)|]' : w
	lp = cols(phi)
	lq = cols(theta)
	ncond = sp[6]
	e   = J(rows(u), 1, 0)
	ssq = nu = 0
	for (l = ncond + 1; l <= rows(u); l++) {
		tmp = u[l]
		for (j = 1; j <= lp; j++) tmp = tmp - phi[j] * u[l-j]
		for (j = 1; j <= min((l - ncond - 1, lq)); j++) tmp = tmp - theta[j] *
		                                                     e[l-j]
		e[l] = tmp
		ssq  = ssq + tmp^2
		nu++
	}
	return(ssq)
}

void _aa_css_eval(`RS' todo, `RM' b, real colvector w, `RM' Z, `RM' sp,
                  `RS' v, `RM' g, `RM' H)
{
	`RS' nu, ssq
	nu  = 0
	ssq = _aa_css_ssq(b, w, Z, sp, nu)
	v   = -0.5 * log(ssq / nu)
	if (ssq >= . | ssq <= 0) v = .
}

`RM' _aa_css(real colvector w, `RM' Z, `RM' sp, `RS' conv, `RS' sig2,
             `RS' bad)
{
	/* CSS estimates (ar, ma, sar, sma, xreg) as optim() in stats::arima      */
	transmorphic S
	`RM' b
	`RS' na, nu, rc
	na = sp[1] + sp[2] + sp[3] + sp[4]
	b  = J(1, na, 0)
	if (cols(Z)) b = b, qrsolve(Z, w)'
	conv = 1
	bad  = 0
	if (cols(b)) {
		S = optimize_init()
		optimize_init_evaluator(S, &_aa_css_eval())
		optimize_init_evaluatortype(S, "d0")
		optimize_init_params(S, b)
		optimize_init_argument(S, 1, w)
		optimize_init_argument(S, 2, Z)
		optimize_init_argument(S, 3, sp)
		optimize_init_technique(S, "nr")
		optimize_init_conv_maxiter(S, 100)
		optimize_init_singularHmethod(S, "hybrid")
		optimize_init_tracelevel(S, "none")
		optimize_init_verbose(S, 0)
		optimize_init_conv_warning(S, "off")
		rc = _optimize(S)
		if (rc) {
			conv = 0
			bad  = 1
		}
		else {
			b    = optimize_result_params(S)
			conv = optimize_result_converged(S)
		}
	}
	nu   = 0
	sig2 = _aa_css_ssq(b, w, Z, sp, nu) / nu
	return(b)
}

`RS' _aa_archeck(`RM' ar)
{
	`RM' c
	`RS' p
	if (! cols(ar)) return(1)
	c = (1, -ar)
	p = max(selectindex(c :!= 0)) - 1
	if (! p) return(1)
	return(all(abs(polyroots(c[|1\p+1|])) :> 1))
}

`RS' _aa_minroot(`RM' phi, `RM' theta)
{
	`RM' k
	`RS' minroot
	minroot = 2
	if (cols(phi)) {
		k = selectindex(abs(phi) :> 1e-8)
		if (length(k)) minroot = min((minroot,
		                min(abs(polyroots((1, -phi[|1\max(k)|]))))))
	}
	if (cols(theta)) {
		k = selectindex(abs(theta) :> 1e-8)
		if (length(k)) minroot = min((minroot,
		                min(abs(polyroots((1,  theta[|1\max(k)|]))))))
	}
	return(minroot)
}

`SS' _aa_label(`RS' p, `RS' d, `RS' q, `RS' P, `RS' D, `RS' Q, `RS' m, `RS' c)
{
	`SS' s
	s = "ARIMA(" + strofreal(p) + "," + strofreal(d) + "," + strofreal(q) + ")"
	if (P + D + Q) s = s + "(" + strofreal(P) + "," + strofreal(D) + "," +
	                   strofreal(Q) + ")[" + strofreal(m) + "]"
	if (d + D == 0) s = s + (c ? " with non-zero mean" : " with zero mean")
	if (d + D == 1) s = s + (c ? " with drift" : "")
	return(s)
}

`SS' _aa_cmd(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
            | `SS' from, `RS' iter)
{
	return("arima " + s.depv + " " + s.indv + " if " + s.touse + " " + s.iw +
	       ", arima(" + strofreal(p) + " " + strofreal(s.d) + " "         +
	       strofreal(q) + ") "                                            +
	       (P + s.D + Q ? "sarima(" + strofreal(P) + " " + strofreal(s.D) +
	       " " + strofreal(Q) + " " + strofreal(s.m) + ") " : "")         +
	       (c ? "" : "noconstant ") + "iterate(" +
	       strofreal(iter < . ? iter : s.iter) + ") " +
	       (from != "" ? "from(" + from + ", copy) " : "") + s.o_arima)
}

`RS' _aa_run(`SS' cmd, `RS' quiet)
{
	`RS' rc
	if (! quiet) return(_stata(cmd, 0, 1))
	rc = _stata("capture quietly " + cmd, 1, 1)
	return(rc ? rc : c("rc"))
}

`RM' _aa_regs(struct _aa_r scalar s, `RS' c)
{
	/* differenced regressors: xreg and the drift or the mean                 */
	`RM' Z
	Z = s.Z
	if (c & s.d + s.D == 0) Z = J(rows(s.w), 1, 1), Z
	if (c & s.d + s.D == 1) Z = _aa_diff(_aa_diff((1::s.n), s.m, s.D), 1,
	                                     s.d), Z
	return(Z)
}

`SS' _aa_from(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
              `RM' b0, `RS' conv, `RS' sig2)
{
	/* starting values from CSS (as CSS-ML in R), in the order of e(b)       */
	`RM' Z, b
	`RS' na
	`SS' fm
	fm = st_tempname()
	na = p + q + P + Q
	Z  = _aa_regs(s, c)
	b  = conv ? b0 : (J(1, na, 0), (cols(Z) ? qrsolve(Z, s.w)' : J(1, 0, .)))
	st_matrix(fm, ((cols(s.Z) ? b[|na+c+1\na+cols(Z)|] : J(1, 0, .)),
	               (c ? b[na+1] * Z[1,1] : J(1, 0, .)),
	               (na ? b[|1\na|] : J(1, 0, .)),
	               sqrt((sig2 > 0 & sig2 < . ? sig2 : variance(s.w)))))
	return(fm)
}

`RS' _aa_ml(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
            `SS' fm)
{
	/* ML from the CSS and from the default starting values: the higher      */
	/* likelihood is kept in e(); the first fit is held (_estimates hold)    */
	/* and restored instead of being estimated again                         */
	`RS' rc, ll1, ll2
	`SS' hn, cmd
	hn  = st_tempname()
	rc  = _aa_run(_aa_cmd(s, p, q, P, Q, c, fm), s.trace < 2)
	if (rc == 1) exit(error(1))                      /* the break key */
	if (! rc) rc = ! st_numscalar("e(converged)")
	ll1 = rc ? . : st_numscalar("e(ll)")
	if (ll1 < .) if (_stata("_estimates hold " + hn, 1)) ll1 = .
	cmd = _aa_cmd(s, p, q, P, Q, c)
	rc  = _aa_run(cmd, s.trace < 2)
	if (rc == 1) {                                   /* the break key */
		if (ll1 < .) (void) _stata("_estimates unhold " + hn, 1)
		exit(error(1))
	}
	(void) _aa_note_rc(s.errors, cmd, ll1 < . ? 0 : rc)
	if (! rc) rc = ! st_numscalar("e(converged)")
	ll2 = rc ? . : st_numscalar("e(ll)")
	if (ll2 < . & (ll1 >= . | ll2 >= ll1)) {
		if (ll1 < .) (void) _stata("_estimates drop " + hn, 1)
		return(0)
	}
	if (ll1 >= .)                          return(430)
	return(_stata("_estimates unhold " + hn, 1) ? 430 : 0)
}

`RM' _aa_mainvert(`RM' ma, `RS' scale)
{
	/* maInvert() of stats::arima: reflect the MA roots inside the unit       */
	/* circle; scale: the factor of sigma that keeps the likelihood          */
	complex rowvector r, x
	`RM' c, k
	`RS' q, q0, i
	scale = 1
	q = cols(ma)
	if (! q) return(ma)
	c  = (1, ma)
	q0 = max(selectindex(c :!= 0)) - 1
	if (! q0) return(ma)
	r  = polyroots(c[|1\q0+1|])
	k  = selectindex(abs(r) :< 1)
	if (! length(k)) return(ma)
	for (i = 1; i <= length(k); i++) {
		scale   = scale / abs(r[k[i]])
		r[k[i]] = 1 / r[k[i]]
	}
	x = C(1)
	for (i = 1; i <= cols(r); i++) x = (x, C(0)) - (C(0), x) / r[i]
	return((Re(x[|2\cols(x)|]), J(1, q - q0, 0)))
}

`RM' _aa_ebarma(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q,
                `RM' idx)
{
	/* the ARMA coefficients of e(b) as (ar, ma, sar, sma) and their columns */
	string matrix cs
	`RM' eb, b
	`RS' i, j, lag
	eb  = st_matrix("e(b)")
	cs  = st_matrixcolstripe("e(b)")
	b   = J(1, p + q + P + Q, 0)
	idx = J(1, p + q + P + Q, .)
	for (i = 1; i <= cols(eb); i++) {
		if (! regexm(cs[i,2], "^L([0-9]*)\.(ar|ma)$")) continue
		lag = regexs(1) == "" ? 1 : strtoreal(regexs(1))
		j   = .
		if (cs[i,1] == "ARMA") j = regexs(2) == "ar" ? lag : p + lag
		else if (cs[i,1] == "ARMA" + strofreal(s.m)) {
			/* the lags of a seasonal equation are multiples of the period  */
			j = regexs(2) == "ar" ? p + q + lag : p + q + P + lag
		}
		if (j < .) {
			b[j]   = eb[i]
			idx[j] = i
		}
	}
	return(b)
}

`RM' _aa_inv(`RM' b, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' scale)
{
	/* maInvert() of the non-seasonal and the seasonal MA polynomials        */
	`RM' bi
	`RS' s1, s2
	bi = b
	s1 = s2 = 1
	if (q) bi[|p+1\p+q|]         = _aa_mainvert(b[|p+1\p+q|], s1)
	if (Q) bi[|p+q+P+1\p+q+P+Q|] = _aa_mainvert(b[|p+q+P+1\p+q+P+Q|], s2)
	scale = s1 * s2
	return(bi)
}

`RM' _aa_fit_st(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q,
                `RS' c, `RS' approx)
{
	/* myarima() with Stata's arima (1.2.0): (ic, llf, aic, bic, aicc,       */
	/* 1/minroot), ic = . if unusable                                         */
	`RM' Z, b, phi, theta, sp, eb, V
	string matrix cs
	`RS' conv, sig2, bad, npar, nstar, ll, aic, bic, aicc, ic, mr, rc, sc
	`RM' idx
	`SS' eq, fm
	Z     = _aa_regs(s, c)
	sp    = (p, q, P, Q, s.m, p + P * s.m)
	nstar = s.n - s.d - s.D * s.m
	conv  = sig2 = bad = 0
	b     = _aa_css(s.w, Z, sp, conv, sig2, bad)
	ll    = aic = bic = aicc = ic = .
	mr    = 2
	if (approx) {
		npar = p + q + P + Q + cols(Z) + 1
		aic  = s.offset + nstar * log(sig2) + 2 * npar
		ll   = -0.5 * (nstar - p - P * s.m) * (log(2 * pi()) + 1 + log(sig2))
		_aa_expand(b, p, q, P, Q, s.m, phi, theta)
		mr   = _aa_minroot(phi, theta)
		if (bad) aic = .
	}
	else {
		/* CSS-ML: stats::arima stops on a non-stationary AR part from CSS   */
		if (conv) {
			if (! _aa_archeck(p ? b[|1\p|]                 : J(1, 0, .)) |
			    ! _aa_archeck(P ? b[|p+q+1\p+q+P|]         : J(1, 0, .))) {
				if (s.trace) printf(" %s : Inf\n", _aa_label(p, s.d, q, P,
				                    s.D, Q, s.m, c))
				return((., ., ., ., ., .))
			}
		}
		fm = _aa_from(s, p, q, P, Q, c, b, conv, sig2)
		rc = _aa_ml(s, p, q, P, Q, c, fm)
		if (! rc) {
			eb   = st_matrix("e(b)")
			cs   = st_matrixcolstripe("e(b)")
			V    = st_matrix("e(V)")
			ll   = st_numscalar("e(ll)")
			npar = cols(eb)
			nstar= st_numscalar("e(N)")
			aic  = -2 * ll + 2 * npar
			b    = _aa_inv(_aa_ebarma(s, p, q, P, Q, idx), p, q, P, Q, sc)
			_aa_expand(b, p, q, P, Q, s.m, phi, theta)
			mr   = _aa_minroot(phi, theta)
			V    = rows(V) > 1 ? diagonal(V)[|1\rows(V)-1|] : J(0, 1, .)
			if (hasmissing(V) | any(V :< 0)) aic = .
		}
	}
	if (aic < .) {
		npar = p + q + P + Q + cols(Z) + 1
		if (! approx) npar = cols(eb)
		bic  = aic + npar * (log(nstar) - 2)
		aicc = aic + 2 * npar * (npar + 1) / (nstar - npar - 1)
		ic   = s.ic == "bic" ? bic : (s.ic == "aic" ? aic : aicc)
		if (mr < 1 / s.invroot) ic = aic = bic = aicc = .
	}
	if (s.trace) printf(" %s : %s\n", _aa_label(p, s.d, q, P, s.D, Q, s.m, c),
	                    ic < . ? strofreal(ic, "%12.0g") : "Inf")
	return((ic, ll, aic, bic, aicc, (mr < 2 ? 1 / mr : 0)))
}

/* -------------------------------------------------------------------------- */
/*  R mode, estimation of the candidate models in Mata: stats::arima() with   */
/*  method "CSS-ML" (or "CSS" for the approximation), as auto.arima() calls   */
/*  it -- R's parameter transformations (partrans, transPars, Gradtrans),     */
/*  the CSS objective (ARIMA_CSS), the exact likelihood (ARIMA_Like), optim's */
/*  BFGS (vmmin) with its numerical gradient, parscale and optimhess, and the */
/*  checks of forecast's myarima() and checkarima(). The likelihood is        */
/*  computed for the differenced series (as Stata's arima) and the initial    */
/*  state covariance (R's getQ0) by the doubling algorithm.                   */
/* -------------------------------------------------------------------------- */

struct _aa_o
{
	real colvector w, y0
	`RM' Z, X0, arma, ps, Delta
	`RS' kind, trans, ncond, na, dbg, d, D, miss
}

`RS' _aa_dlike(real colvector u, `RM' phi, `RM' theta, `RM' Delta, `RS' ssl,
               `RS' sml, `RS' nu)
{
	/* R's ARIMA_Like() with the differences in the state (kappa = 1e6) on  */
	/* the undifferenced series u: ssq, sumlog and nu of the observations   */
	/* with a gain below 1e4; returns 1 if Q0 fails                          */
	`RM' T, Pn, Pnew, Pk, V, Q0, TP
	real colvector a, anew, Z, R, M, ph
	`RS' r, nd, rd, l, resid, gain
	Q0 = _aa_q0(phi, theta)
	if (! rows(Q0)) return(1)
	r  = rows(Q0)
	nd = cols(Delta)
	rd = r + nd
	T  = J(rd, rd, 0)
	if (cols(phi)) T[|1,1\cols(phi),1|] = phi'
	if (r > 1) T[|1,2\r-1,r|] = I(r - 1)
	Z  = J(rd, 1, 0)
	Z[1] = 1
	if (nd) {
		Z[|r+1\rd|] = Delta'
		T[r+1, .] = Z'
		if (nd > 1) T[|r+2,r+1\rd,rd-1|] = I(nd - 1)
	}
	R  = J(rd, 1, 0)
	R[1] = 1
	if (cols(theta)) R[|2\cols(theta)+1|] = theta'
	V  = R * R'
	Pn = J(rd, rd, 0)
	Pn[|1,1\r,r|] = Q0
	if (nd) Pn[|r+1,r+1\rd,rd|] = 1e6 * I(nd)
	a  = J(rd, 1, 0)
	Pk = J(rd, rd, 0)
	ph = J(r, 1, 0)
	if (cols(phi)) ph[|1\cols(phi)|] = phi'
	ssl = sml = nu = 0
	for (l = 1; l <= rows(u); l++) {
		anew  = T * a
		if (l == 1) Pnew = Pn
		else {
			/* T P T' + V by the structure of T (as R's ARIMA_Like):        */
			/* rows (then columns) phi * first + shift, Z', shift            */
			TP = ph * Pk[1, .] + (r > 1 ? Pk[|2,1\r,rd|] \ J(1, rd, 0) :
			                              J(1, rd, 0))
			if (nd) {
				TP = TP \ (Z' * Pk)
				if (nd > 1) TP = TP \ Pk[|r+1,1\rd-1,rd|]
			}
			Pnew = TP[., 1] * ph' + (r > 1 ? (TP[|1,2\rd,r|], J(rd, 1, 0)) :
			                                 J(rd, 1, 0))
			if (nd) {
				Pnew = Pnew, TP * Z
				if (nd > 1) Pnew = Pnew, TP[|1,r+1\rd,rd-1|]
			}
			Pnew = Pnew + V
		}
		if (u[l] >= .) {                         /* a missing value */
			a  = anew
			Pk = Pnew
			continue
		}
		resid = u[l] - Z' * anew
		M     = Pnew * Z
		gain  = Z' * M
		if (gain < 1e4) {
			nu++
			ssl = ssl + (resid * resid) / gain
			sml = sml + ln(gain)
		}
		a  = anew + (M * resid) / gain
		Pk = Pnew - (M * M') / gain
	}
	return(0)
}

`RM' _aa_partrans(`RM' raw)
{
	/* R's partrans(): tanh, then the Durbin-Levinson recursions             */
	`RM' nw, work
	`RS' p, j, k, a
	p    = cols(raw)
	nw   = tanh(raw)
	work = nw
	for (j = 2; j <= p; j++) {
		a = nw[j]
		for (k = 1; k < j; k++) work[k] = work[k] - a * nw[j - k]
		for (k = 1; k < j; k++) nw[k] = work[k]
	}
	return(nw)
}

`RM' _aa_invpartrans(`RM' phi)
{
	/* R's invpartrans(): the Durbin-Levinson recursions backwards, atanh    */
	`RM' nw, work
	`RS' p, j, k, a
	p    = cols(phi)
	nw   = phi
	work = phi
	for (j = p; j >= 2; j--) {
		a = nw[j]
		for (k = 1; k < j; k++) work[k] = (nw[k] + a * nw[j - k]) / (1 - a * a)
		for (k = 1; k < j; k++) nw[k] = work[k]
	}
	return(atanh(nw))
}

`RM' _aa_undopars(`RM' b, `RM' arma)
{
	/* R's ARIMA_undoPars() (and the AR part of ARIMA_transPars())           */
	`RM' r
	`RS' p, q, P
	r = b
	p = arma[1]; q = arma[2]; P = arma[3]
	if (p) r[|1\p|] = _aa_partrans(b[|1\p|])
	if (P) r[|p+q+1\p+q+P|] = _aa_partrans(b[|p+q+1\p+q+P|])
	return(r)
}

`RM' _aa_invtrans(`RM' b, `RM' arma)
{
	/* R's ARIMA_Invtrans()                                                   */
	`RM' r
	`RS' p, q, P
	r = b
	p = arma[1]; q = arma[2]; P = arma[3]
	if (p) r[|1\p|] = _aa_invpartrans(b[|1\p|])
	if (P) r[|p+q+1\p+q+P|] = _aa_invpartrans(b[|p+q+1\p+q+P|])
	return(r)
}

`RM' _aa_gradtrans(`RM' b, `RM' arma)
{
	/* R's ARIMA_Gradtrans(): numerical Jacobian of partrans (eps 1e-3)      */
	`RM' A, w1, w2, w3
	`RS' n, p, q, P, v, i, j
	n = cols(b)
	A = I(n)
	p = arma[1]; q = arma[2]; P = arma[3]
	if (p) {
		w1 = b[|1\p|]
		w2 = _aa_partrans(w1)
		for (i = 1; i <= p; i++) {
			w1[i] = w1[i] + 1e-3
			w3 = _aa_partrans(w1)
			for (j = 1; j <= p; j++) A[i,j] = (w3[j] - w2[j]) / 1e-3
			w1[i] = w1[i] - 1e-3
		}
	}
	if (P) {
		v  = p + q
		w1 = b[|v+1\v+P|]
		w2 = _aa_partrans(w1)
		for (i = 1; i <= P; i++) {
			w1[i] = w1[i] + 1e-3
			w3 = _aa_partrans(w1)
			for (j = 1; j <= P; j++) A[v+i,v+j] = (w3[j] - w2[j]) / 1e-3
			w1[i] = w1[i] - 1e-3
		}
	}
	return(A)
}

void _aa_transpars(`RM' b, `RM' arma, `RS' trans, `RM' phi, `RM' theta)
{
	/* R's ARIMA_transPars(): (transformed) AR parts, expanded polynomials   */
	_aa_expand((trans ? _aa_undopars(b, arma) : b), arma[1], arma[2],
	           arma[3], arma[4], arma[5], phi, theta)
}

`RM' _aa_q0(`RM' phi, `RM' theta)
{
	/* the stationary covariance of the state (R's getQ0): P = T P T' + V,   */
	/* solved by doubling; J(0,0,.) if it does not converge                  */
	`RM' T, v, P, A, inc
	`RS' p, q, r, k, mp
	p = cols(phi)
	q = cols(theta)
	r = max((p, q + 1))
	if (r == 1) return(p ? 1 / (1 - phi[1]^2) : 1)
	T = J(r, r, 0)
	if (p) T[|1,1\p,1|] = phi'
	T[|1,2\r-1,r|] = I(r - 1)
	v = J(r, 1, 0)
	v[1] = 1
	if (q) v[|2\q+1|] = theta'
	P = v * v'
	A = T
	for (k = 1; k <= 64; k++) {
		inc = A * P * A'
		P   = P + inc
		if (hasmissing(P)) return(J(0, 0, .))
		mp  = max(abs(P))
		if (max(abs(inc)) <= 1e-16 * mp) return(P)
		A   = A * A
	}
	return(J(0, 0, .))
}

`RS' _aa_like(real colvector y, `RM' phi, `RM' theta, `RS' ssq, `RS' sumlog,
              `RS' nu)
{
	/* R's ARIMA_Like() for a stationary ARMA (d = 0): ssq, sumlog and nu    */
	/* (observations with a gain below 1e4); returns 1 if Q0 fails. Once     */
	/* the predicted covariance is constant (1e-14), it is not updated.      */
	real colvector ph, v, a, anew, M, u
	`RM' Q0, V, P, Pnew, Pold
	`RS' n, r, p, q, l, resid, gain, steady, sc
	Q0 = _aa_q0(phi, theta)
	if (! rows(Q0)) return(1)
	n  = rows(y)
	p  = cols(phi)
	q  = cols(theta)
	r  = rows(Q0)
	ph = J(r, 1, 0)
	if (p) ph[|1\p|] = phi'
	v  = J(r, 1, 0)
	v[1] = 1
	if (q) v[|2\q+1|] = theta'
	V  = v * v'
	a  = J(r, 1, 0)
	P  = J(r, r, 0)
	ssq = sumlog = nu = 0
	steady = 0
	Pold   = J(0, 0, .)
	for (l = 1; l <= n; l++) {
		anew = (r > 1 ? (a[|2\r|] \ 0) : 0) + ph * a[1]
		if (l == 1) Pnew = Q0
		else if (! steady) {
			if (r > 1) {
				u    = P[|2,1\r,1|] \ 0
				Pnew = V + P[1,1] * (ph * ph') + ph * u' + u * ph'
				Pnew[|1,1\r-1,r-1|] = Pnew[|1,1\r-1,r-1|] + P[|2,2\r,r|]
			}
			else Pnew = V + P[1,1] * (ph * ph')
			if (rows(Pold)) {
				sc = max(abs(Pnew))
				if (max(abs(Pnew - Pold)) <= 1e-14 * sc) steady = 1
			}
			Pold = Pnew
		}
		resid = y[l] - anew[1]
		M     = Pnew[., 1]
		gain  = M[1]
		if (gain < 1e4) {
			nu++
			ssq    = ssq + (resid * resid) / gain
			sumlog = sumlog + ln(gain)
		}
		a = anew + (M * resid) / gain
		if (! steady) P = Pnew - (M * M') / gain
	}
	return(0)
}

`RS' _aa_css2(real colvector u, `RS' d, `RS' D, `RS' ns, `RM' phi,
              `RM' theta, `RS' ncond, `RS' nu)
{
	/* R's ARIMA_CSS(), in its order of operations: u = x - xreg b (not      */
	/* differenced), differences, then the residuals from ncond (= d + D ns  */
	/* + p + P ns) with sequential sums                                       */
	real colvector w, ar, e
	`RM' nz
	`RS' n, lp, lq, l, k, j, tmp, miss
	n  = rows(u)
	lp = cols(phi)
	lq = cols(theta)
	w  = u
	for (j = 1; j <= d; j++)  w[|2\n|]    = w[|2\n|]    - w[|1\n-1|]
	for (j = 1; j <= D; j++)  w[|ns+1\n|] = w[|ns+1\n|] - w[|1\n-ns|]
	nu = n - ncond
	if (nu <= 0) return(.)
	/* the zero coefficients of the expanded seasonal polynomials are       */
	/* skipped: x - 0 y = x, so the sums are those of R; with missing       */
	/* values, they are kept, as 0 * NA is NA                                */
	miss = hasmissing(w)
	ar = w[|ncond+1\n|]
	for (j = 1; j <= lp; j++) {
		if (phi[j] != 0 | miss) ar = ar - phi[j] * w[|ncond+1-j\n-j|]
	}
	if (lq) {
		nz = (miss ? (1..lq) : selectindex(theta :!= 0))
		if (! length(nz)) nz = J(1, 0, .)
		e  = J(n, 1, 0)
		for (l = ncond + 1; l <= n; l++) {
			tmp = ar[l - ncond]
			k   = min((l - ncond - 1, lq))
			for (j = 1; j <= cols(nz); j++) {
				if (nz[j] > k) break
				tmp = tmp - theta[nz[j]] * e[l - nz[j]]
			}
			e[l] = tmp
		}
		ar = e[|ncond+1\n|]
	}
	if (hasmissing(ar)) {                        /* missing residuals */
		ar = select(ar, ar :< .)
		nu = rows(ar)
		if (! nu) return(.)
	}
	e = runningsum(ar :* ar)
	return(e[nu])
}

`RS' _aa_obj(struct _aa_o scalar o, `RM' sp)
{
	/* objective at the scaled parameters sp (optim's fminfn): armaCSS() or  */
	/* armafn() of stats::arima; a model without parameters whose residuals  */
	/* are all 0 has the objective -Inf in R: mindouble() here                */
	`RM' x, b, phi, theta
	real colvector u
	`RS' ssq, sumlog, nu
	x = sp :* o.ps
	b = (o.na ? x[|1\o.na|] : J(1, 0, .))
	nu = 0
	if (o.kind == 1) {
		_aa_expand(b, o.arma[1], o.arma[2], o.arma[3], o.arma[4], o.arma[5],
		           phi, theta)
		ssq = _aa_css2((cols(o.X0) ? o.y0 - o.X0 * x[|o.na+1\cols(x)|]' :
		               o.y0), o.d, o.D, o.arma[5], phi, theta, o.ncond, nu)
		if (ssq == 0 & nu > 0 & ! cols(sp)) return(mindouble())
		return(ssq > 0 & ssq < . ? 0.5 * ln(ssq / nu) : .)
	}
	if (o.kind == 3) {
		/* armafn() of stats::arima on the undifferenced series             */
		_aa_transpars(b, o.arma, o.trans, phi, theta)
		ssq = sumlog = 0
		if (_aa_dlike((cols(o.X0) ? o.y0 - o.X0 * x[|o.na+1\cols(x)|]' :
		              o.y0), phi, theta, o.Delta, ssq, sumlog, nu))
			return(maxdouble())
		if (ssq == 0 & nu > 0 & ! cols(sp)) return(mindouble())
		if (! (ssq > 0 & ssq < . & nu > 0)) return(.)
		return(0.5 * (ln(ssq / nu) + sumlog / nu))
	}
	u = (cols(o.Z) ? o.w - o.Z * x[|o.na+1\cols(x)|]' : o.w)
	_aa_transpars(b, o.arma, o.trans, phi, theta)
	ssq = sumlog = 0
	if (_aa_like(u, phi, theta, ssq, sumlog, nu)) return(maxdouble())
	if (! (ssq > 0 & ssq < . & nu > 0)) return(.)
	return(0.5 * (ln(ssq / nu) + sumlog / nu))
}

`RM' _aa_grad(struct _aa_o scalar o, `RM' sp, `RS' err)
{
	/* optim's fmingr(): central differences with ndeps = 1e-3               */
	`RM' g, x
	`RS' i, f1, f2
	g = J(1, cols(sp), .)
	for (i = 1; i <= cols(sp); i++) {
		x    = sp
		x[i] = sp[i] + 1e-3
		f1   = _aa_obj(o, x)
		x[i] = sp[i] - 1e-3
		f2   = _aa_obj(o, x)
		g[i] = (f1 - f2) / (2e-3)
		if (g[i] >= .) {
			err = 1
			return(g)
		}
	}
	return(g)
}

`RM' _aa_vmmin(struct _aa_o scalar o, `RM' b0, `RS' maxit, `RS' Fmin,
               `RS' fail, `RS' err)
{
	/* optim(method = "BFGS"): R's vmmin() on the scaled parameters; err = 1 */
	/* where R stops with an error (non-finite initial value or gradient)    */
	`RM' b, g, B, X, c, t
	`RS' n, f, funcount, gradcount, iter, ilast, count, gradproj
	`RS' steplength, accpoint, enough, D1, D2, reltol
	err    = 0
	fail   = 0
	reltol = sqrt(epsilon(1))
	b = b0
	n = cols(b)
	if (maxit <= 0) {
		Fmin = _aa_obj(o, b)
		return(b)
	}
	f = _aa_obj(o, b)
	if (f >= .) {
		err = 1
		return(b)
	}
	Fmin = f
	funcount = gradcount = 1
	g = _aa_grad(o, b, err)
	if (err) return(b)
	iter  = 1
	ilast = gradcount
	do {
		if (ilast == gradcount) B = I(n)
		X = b
		c = g
		t = -(g * B)
		gradproj = t * g'
		if (gradproj < 0) {
			steplength = 1
			accpoint   = 0
			do {
				b     = X + steplength * t
				count = sum((10 :+ X) :== (10 :+ b))
				if (count < n) {
					f = _aa_obj(o, b)
					funcount++
					accpoint = (f < . &
					            f <= Fmin + gradproj * steplength * 1e-4)
					if (! accpoint) steplength = steplength * 0.2
				}
			} while (! (count == n | accpoint))
			enough = (f < .) & (abs(f - Fmin) > reltol * (abs(Fmin) + reltol))
			if (! enough) {
				count = n
				Fmin  = f
			}
			if (count < n) {
				Fmin = f
				g = _aa_grad(o, b, err)
				if (err) return(b)
				gradcount++
				iter++
				if (o.dbg == 1)
					printf("iter%4.0f value %18.15f step %g g1 %20.12e\n",
					       iter, f, steplength, g[1])
				t  = steplength * t
				c  = g - c
				D1 = t * c'
				if (D1 > 0) {
					X  = c * B
					D2 = 1 + (X * c') / D1
					B  = B + (D2 * (t' * t) - X' * t - t' * X) / D1
				}
				else ilast = gradcount
			}
			else if (ilast < gradcount) {
				count = 0
				ilast = gradcount
			}
		}
		else {
			count = 0
			if (ilast == gradcount) count = n
			else ilast = gradcount
		}
		if (iter >= maxit) break
		if (gradcount - ilast > 2 * n) ilast = gradcount
	} while (count != n | ilast != gradcount)
	fail = (iter < maxit ? 0 : 1)
	return(b)
}

`RM' _aa_hess(struct _aa_o scalar o, `RM' par, `RS' err)
{
	/* optimhess() at the (unscaled) parameters par                           */
	`RM' H, dpar, df1, df2
	`RS' n, i, e
	n    = cols(par)
	H    = J(n, n, .)
	dpar = par :/ o.ps
	for (i = 1; i <= n; i++) {
		e       = 1e-3 / o.ps[i]
		dpar[i] = dpar[i] + e
		df1     = _aa_grad(o, dpar, err)
		if (err) return(H)
		dpar[i] = dpar[i] - 2 * e
		df2     = _aa_grad(o, dpar, err)
		if (err) return(H)
		H[., i] = ((df1 - df2) :/ (2 * e * o.ps[i] :* o.ps))'
		dpar[i] = dpar[i] + e
	}
	return((H + H') / 2)
}

`RS' _aa_varok(`RM' H, `RM' A, `RS' nused)
{
	/* stats::arima's var.coef = A' solve(H * n.used, A) and forecast's       */
	/* checkarima(): 0 if solve() fails or a variance is negative            */
	`RM' Hn, V
	Hn = H * nused
	if (hasmissing(Hn)) return(0)
	/* solve() in R stops if the reciprocal condition number (1-norm) is     */
	/* below epsilon(1); the default tolerance of lusolve() is larger        */
	V  = luinv(Hn, 0)
	if (hasmissing(V)) return(0)
	if (! (1 / (norm(Hn, 1) * norm(V, 1)) >= epsilon(1))) return(0)
	V = A' * lusolve(Hn, A, 0)
	if (hasmissing(V)) return(0)
	return(! any(diagonal(V) :< 0))
}

`RM' _aa_rfit(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
              `RS' css, `RS' xc, `RM' coef, `RS' sig2, `RS' ok,
              | `RS' polish, `RS' conv)
{
	/* for d + D > 0, ML on R's likelihood (the differences in the state);  */
	/* polish = 1 (the selected model): sig2 is that of the differenced     */
	/* series, for arima; conv: BFGS converged (R's code 0)                  */
	/* stats::arima(method = "CSS-ML" or, with css, "CSS") of one model:     */
	/* returns (loglik, value); coef (R's order: ar, ma, sar, sma, then the  */
	/* regressors: intercept or drift, xreg), sig2 (sigma2 of arima) and ok  */
	/* (0 where arima() fails, or checkarima() is true); xc = 1 for the      */
	/* offset model (no drift)                                                */
	struct _aa_o scalar o
	`RM' Xu, Sv, Su, Ss, Svt, Zd, b0, ses, init, arma, res, coefi, A, H, phi
	`RM' theta, Z0, fv
	real colvector e, w0
	`RS' na, nx, nused, Fmin, fail, err, ll, value, ssq, sumlog, nu, rot, sc
	`RS' llr, s2r, i
	if (args() < 12) polish = 0
	conv = .
	ok   = 0
	err  = 0
	sig2 = .
	coef = J(1, 0, .)
	na   = p + q + P + Q
	arma = (p, q, P, Q, s.m)
	/* regressors as in myarima(): intercept (d + D = 0) or drift (d + D =   */
	/* 1) first, then xreg; rotated by their SVD if there are several       */
	Xu = J(s.n, 0, .)
	if (c & s.d + s.D == 0) Xu = J(s.n, 1, 1)
	if (c & s.d + s.D == 1 & ! xc) Xu = (1::s.n)
	Xu  = Xu, s.X
	nx  = cols(Xu)
	rot = (nx > 1)
	if (rot) {
		svd(rows(s.okx) ? select(Xu, s.okx) : Xu, Su, Ss, Svt)
		Sv = Svt'
		Xu = Xu * Sv
	}
	Zd = (nx ? _aa_diff(_aa_diff(Xu, s.m, s.D), 1, s.d) : J(rows(s.w), 0, .))
	nused = s.nuse - s.d - s.D * s.m
	if (nused <= 0) return((., .))
	/* initial values and parscale: lm(dx ~ dxreg - 1)                       */
	b0  = J(1, 0, .)
	ses = J(1, 0, .)
	if (nx) {
		w0 = s.w
		Z0 = Zd
		if (s.na) {
			/* lm() leaves the missing values out; without any difference,   */
			/* it uses the levels                                             */
			if (! any(w0 :< .)) {
				w0 = s.y
				Z0 = Xu
			}
			Z0 = select(Z0, w0 :< .)
			w0 = select(w0, w0 :< .)
		}
		if (rows(w0) <= nx) return((., .))
		b0  = qrsolve(Z0, w0)'
		e   = w0 - Z0 * b0'
		ses = sqrt(diagonal(quadcross(e, e) / (rows(w0) - nx) *
		                    invsym(quadcross(Z0, Z0))))'
		if (hasmissing(ses) | any(ses :<= 0)) return((., .))
	}
	o.w     = s.w
	o.Z     = Zd
	o.y0    = s.y
	o.X0    = Xu
	o.d     = s.d
	o.D     = s.D
	o.dbg   = 0
	o.arma  = arma
	o.na    = na
	o.ps    = (J(1, na, 1), 10 * ses)
	o.ncond = s.d + s.D * s.m + p + P * s.m
	init    = (J(1, na, 0), b0)
	o.miss  = s.na
	o.Delta = J(1, 0, .)
	/* CSS (with missing values, method "CSS-ML" of stats::arima is "ML")     */
	o.kind  = 1
	o.trans = 0
	if (s.na & ! css) {
		res  = init
		fail = 1
	}
	else if (cols(init)) {
		res = _aa_vmmin(o, init :/ o.ps, s.iter, Fmin, fail, err) :* o.ps
		if (err) return((., .))
	}
	else {
		res  = init
		Fmin = _aa_obj(o, init)
		fail = 0
	}
	if (css) {
		/* method "CSS": the CSS estimates and the hessian of armaCSS        */
		if (cols(res)) {
			H = _aa_hess(o, res, err)
			if (err) return((., .))
			if (! _aa_varok(H, I(cols(res)), nused)) return((., .))
		}
		value = Fmin
		coef  = res
		_aa_expand((na ? coef[|1\na|] : J(1, 0, .)), p, q, P, Q, s.m,
		           phi, theta)
		nu    = 0
		ssq   = _aa_css2((nx ? s.y - Xu * coef[|na+1\na+nx|]' : s.y), s.d,
		                 s.D, s.m, phi, theta, o.ncond, nu)
		sig2  = ssq / nu
	}
	else {
		if (! fail) init = res
		if (p) if (! _aa_archeck(init[|1\p|]))             return((., .))
		if (P) if (! _aa_archeck(init[|p+q+1\p+q+P|]))     return((., .))
		/* ML with transform.pars = TRUE                                     */
		init = _aa_invtrans(init, arma)
		if (q) init[|p+1\p+q|] = _aa_mainvert(init[|p+1\p+q|], sc)
		if (Q) init[|p+q+P+1\na|] = _aa_mainvert(init[|p+q+P+1\na|], sc)
		o.kind  = 2
		o.trans = 1
		o.ncond = 0
		if (s.na) o.kind = 3
		if (s.d + s.D > 0) {
			/* ML on R's likelihood (the differences in the state, kappa =   */
			/* 1e6) from the CSS estimates, as stats::arima, so that R's     */
			/* path and coefficients are followed                            */
			o.Delta = 1
			for (i = 1; i <= s.d; i++) o.Delta = polymult(o.Delta, (1, -1))
			for (i = 1; i <= s.D; i++) o.Delta = polymult(o.Delta,
			                                     (1, J(1, s.m - 1, 0), -1))
			o.Delta = -o.Delta[|2\cols(o.Delta)|]
			o.kind  = 3
		}
		if (cols(init)) {
			res = _aa_vmmin(o, init :/ o.ps, s.iter, Fmin, fail, err) :* o.ps
			if (err) return((., .))
		}
		else {
			res  = init
			Fmin = _aa_obj(o, init)
			fail = 0
			if (Fmin >= .) return((., .))
		}
		conv = ! fail
		coefi = res
		if (q) coefi[|p+1\p+q|] = _aa_mainvert(res[|p+1\p+q|], sc)
		if (Q) coefi[|p+q+P+1\na|] = _aa_mainvert(res[|p+q+P+1\na|], sc)
		if (coefi != res) {
			res  = coefi
			Fmin = _aa_obj(o, res :/ o.ps)
		}
		if (cols(res)) {
			H = _aa_hess(o, res, err)
			if (err) return((., .))
			A = _aa_gradtrans(res, arma)
			if (! _aa_varok(H, A, nused)) return((., .))
		}
		value = Fmin
		coef  = _aa_undopars(res, arma)
		if (o.kind == 3 & (s.na | ! polish)) {
			/* the exact likelihood of the undifferenced series               */
			fv = J(1, 0, .)
			if (rot) coef[|na+1\na+nx|] = (Sv * coef[|na+1\na+nx|]')'
			if (_aa_rsig2(s, p, q, P, Q, c - xc * c * (s.d + s.D == 1), coef, 0,
			              fv, llr, s2r) >= .)              return((., .))
			sig2 = (value == mindouble() ? 0 : s2r)
			ok   = 1
			return((-0.5 * (2 * nused * value + nused + nused * ln(2 * pi())),
			        value))
		}
		/* sigma2 = ssq / n.used at the final estimates                      */
		_aa_transpars((na ? coef[|1\na|] : J(1, 0, .)), arma, 0, phi, theta)
		ssq = sumlog = nu = 0
		if (_aa_like((nx ? s.w - Zd * coef[|na+1\na+nx|]' : s.w), phi,
		             theta, ssq, sumlog, nu))              return((., .))
		sig2 = ssq / nused
	}
	if (rot) coef[|na+1\na+nx|] = (Sv * coef[|na+1\na+nx|]')'
	ll = -0.5 * (2 * nused * value + nused + nused * ln(2 * pi()))
	ok = 1
	return((ll, value))
}

`RS' _aa_obj_test(real colvector y, `RM' Xd, `RS' m, `RS' d, `RS' D,
                   `RM' ord, `RS' kind, `RS' trans, `RM' x)
{
	/* test entry point: the CSS (kind 1) or ML (kind 2) objective at the    */
	/* unscaled parameters x, with the (undifferenced) regressors Xd         */
	struct _aa_o scalar o
	o.w     = _aa_diff(_aa_diff(y, m, D), 1, d)
	o.Z     = (cols(Xd) ? _aa_diff(_aa_diff(Xd, m, D), 1, d) :
	                      J(rows(o.w), 0, .))
	o.y0    = y
	o.X0    = Xd
	o.d     = d
	o.D     = D
	o.dbg   = 0
	o.arma  = (ord, m)
	o.na    = sum(ord)
	o.ps    = J(1, cols(x), 1)
	o.ncond = (kind == 1 ? d + D * m + ord[1] + ord[3] * m : 0)
	o.kind  = kind
	o.trans = trans
	return(_aa_obj(o, x))
}

`RM' _aa_vmmin_test(real colvector y, `RM' Xd, `RS' m, `RS' d, `RS' D,
                    `RM' ord, `RS' kind, `RS' trans, `RM' x0, `RM' ps,
                    `RS' Fmin, `RS' fail, `RS' err)
{
	/* test entry point: vmmin from x0 (unscaled) with parscale ps            */
	struct _aa_o scalar o
	o.w     = _aa_diff(_aa_diff(y, m, D), 1, d)
	o.Z     = (cols(Xd) ? _aa_diff(_aa_diff(Xd, m, D), 1, d) :
	                      J(rows(o.w), 0, .))
	o.y0    = y
	o.X0    = Xd
	o.d     = d
	o.D     = D
	o.arma  = (ord, m)
	o.na    = sum(ord)
	o.ps    = ps
	o.ncond = (kind == 1 ? d + D * m + ord[1] + ord[3] * m : 0)
	o.kind  = kind
	o.trans = trans
	o.dbg   = 1
	return(_aa_vmmin(o, x0 :/ ps, 100, Fmin, fail, err) :* ps)
}

`RS' _aa_rsig2(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q,
                `RS' c, `RM' coef, `RS' h, `RM' fvar, `RS' llr, `RS' s2r,
                | `RM' fmean)
{
	/* also llr: the log likelihood of stats::arima (ARIMA_Like with the    */
	/* differences in the state, observations with a gain below 1e4), and   */
	/* s2r: its sigma2 (ssq / n.used)                                        */
	/* also fvar: the forecast variances / sigma2 of R's KalmanForecast()    */
	/* for h steps from the final state of the filter (forecast.Arima), and  */
	/* fmean: the means without the part of the regressors                   */
	/* sigma2 of forecast's myarima(): sum of the squared standardized       */
	/* residuals of stats::arima (ARIMA_Like on the undifferenced series,    */
	/* the differences in the state with kappa = 1e6, so the first d + D m   */
	/* residuals are included) / (nstar - npar + 1)                          */
	`RM' phi, theta, Xu, Delta, T, Pn, Pnew, Pk, V, Q0
	real colvector y, a, anew, Z, R, M
	`RS' na, nx, r, nd, rd, l, resid, gain, ssq, npar, nstar, i, ssl, sml, nu,
	     nused
	na = p + q + P + Q
	llr = s2r = .
	Xu = J(s.n, 0, .)
	if (c & s.d + s.D == 0) Xu = J(s.n, 1, 1)
	if (c & s.d + s.D == 1) Xu = (1::s.n)
	Xu = Xu, s.X
	nx = cols(Xu)
	y  = (nx ? s.y - Xu * coef[|na+1\na+nx|]' : s.y)
	_aa_expand((na ? coef[|1\na|] : J(1, 0, .)), p, q, P, Q, s.m, phi, theta)
	Q0 = _aa_q0(phi, theta)
	if (! rows(Q0)) {
		fvar = J(1, h, .)
		return(.)
	}
	r  = rows(Q0)
	Delta = 1
	for (i = 1; i <= s.d; i++) Delta = polymult(Delta, (1, -1))
	for (i = 1; i <= s.D; i++)
		Delta = polymult(Delta, (1, J(1, s.m - 1, 0), -1))
	Delta = (cols(Delta) > 1 ? -Delta[|2\cols(Delta)|] : J(1, 0, .))
	nd = cols(Delta)
	rd = r + nd
	T  = J(rd, rd, 0)
	if (cols(phi)) T[|1,1\cols(phi),1|] = phi'
	if (r > 1) T[|1,2\r-1,r|] = I(r - 1)
	Z  = J(rd, 1, 0)
	Z[1] = 1
	if (nd) {
		Z[|r+1\rd|] = Delta'
		T[r+1, .] = Z'
		if (nd > 1) T[|r+2,r+1\rd,rd-1|] = I(nd - 1)
	}
	R  = J(rd, 1, 0)
	R[1] = 1
	if (cols(theta)) R[|2\cols(theta)+1|] = theta'
	V  = R * R'
	Pn = J(rd, rd, 0)
	Pn[|1,1\r,r|] = Q0
	if (nd) Pn[|r+1,r+1\rd,rd|] = 1e6 * I(nd)
	a   = J(rd, 1, 0)
	Pk  = J(rd, rd, 0)
	ssq = ssl = sml = nu = 0
	for (l = 1; l <= s.n; l++) {
		anew  = T * a
		Pnew  = (l == 1 ? Pn : T * Pk * T' + V)
		if (y[l] >= .) {                         /* a missing value */
			a  = anew
			Pk = Pnew
			continue
		}
		resid = y[l] - Z' * anew
		M     = Pnew * Z
		gain  = Z' * M
		ssq   = ssq + (resid * resid) / gain
		if (gain < 1e4) {
			nu++
			ssl = ssl + (resid * resid) / gain
			sml = sml + ln(gain)
		}
		a     = anew + (M * resid) / gain
		Pk    = Pnew - (M * M') / gain
	}
	fvar = fmean = J(1, h, .)
	for (l = 1; l <= h; l++) {
		a  = T * a
		fmean[l] = Z' * a
		if (c & s.d + s.D == 0) fmean[l] = fmean[l] + coef[na+1]
		if (c & s.d + s.D == 1) fmean[l] = fmean[l] + coef[na+1] * (s.n + l)
		Pk = T * Pk * T' + V
		fvar[l] = Z' * Pk * Z
	}
	npar  = na + nx + 1 - s.nfix
	nstar = s.nobs - s.d - s.D * s.m
	nused = s.nuse - s.d - s.D * s.m             /* n.used of stats::arima */
	if (nu > 0 & ssl > 0) {
		llr = -0.5 * (nused * (ln(ssl / nu) + sml / nu) + nused +
		              nused * ln(2 * pi()))
		s2r = ssl / nused
	}
	return(ssq / (nstar - npar + 1))
}

`RM' _aa_ebcoef(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q,
                `RS' c)
{
	/* the estimates in e(b) in R's order: ar, ma, sar, sma, then the       */
	/* intercept or drift (the constant of the differenced series divided   */
	/* by the differenced drift) and the regressors                          */
	`RM' b, eb, idx, Z, xr
	string matrix cs
	`RS' i, cons
	b  = _aa_ebarma(s, p, q, P, Q, idx)
	eb = st_matrix("e(b)")
	cs = st_matrixcolstripe("e(b)")
	xr = J(1, 0, .)
	cons = 0
	for (i = 1; i <= cols(eb); i++) {
		/* an ARMA term: equation ARMA or ARMA# and name L#.ar or L#.ma (the */
		/* equation of the regressors is named after depvar, e.g. ARMA)      */
		if (regexm(cs[i,1], "^ARMA[0-9]*$") &
		    regexm(cs[i,2], "^L[0-9]*\.(ar|ma)$"))              continue
		if (cs[i,1] == "sigma" | cs[i,1] == "/sigma")          continue
		if (cs[i,2] == "_cons") cons = eb[i]
		else                    xr   = xr, eb[i]
	}
	if (c) {
		Z    = _aa_regs(s, 1)
		cons = cons / Z[1,1]
		b    = b, cons
	}
	return((b, xr))
}

`RM' _aa_rfit_test(real colvector y, `RM' X, `RS' m, `RS' d, `RS' D,
                   `RM' ord, `RS' c, `RS' css, `RM' coef, `RS' sig2, `RS' ok)
{
	/* test entry point: stats::arima() of ARIMA(p,d,q)(P,D,Q)[m] in Mata,   */
	/* ord = (p, q, P, Q); returns (loglik, value), coef, sig2 and ok        */
	struct _aa_r scalar s
	s.y = y
	s.n = s.nobs = s.nuse = rows(y)
	s.na = s.nfix = 0
	s.m = m
	s.d = d
	s.D = D
	s.X = X
	s.w = _aa_diff(_aa_diff(y, m, D), 1, d)
	s.Z = (cols(X) ? _aa_diff(_aa_diff(X, m, D), 1, d) : J(rows(s.w), 0, .))
	s.iter    = 100
	s.invroot = 1 / 1.01
	s.engine  = 0
	return(_aa_rfit(s, ord[1], ord[2], ord[3], ord[4], c, css, 0, coef, sig2,
	                ok))
}

`RM' _aa_fit(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
             `RS' approx)
{
	/* myarima() with the Mata estimation: (ic, llf, aic, bic, aicc,         */
	/* 1/minroot), ic = . if unusable; option stataml or arima options:      */
	/* Stata's arima (_aa_fit_st)                                             */
	`RM' r, coef, phi, theta
	`RS' ok, sig2, npar, nstar, ll, aic, bic, aicc, ic, mr, na
	if (s.engine) return(_aa_fit_st(s, p, q, P, Q, c, approx))
	ok   = sig2 = 0
	r    = _aa_rfit(s, p, q, P, Q, c, approx, 0, coef, sig2, ok)
	ll   = aic = bic = aicc = ic = .
	mr   = 2
	if (ok) {
		na    = p + q + P + Q
		npar  = cols(coef) + 1
		nstar = s.nobs - s.d - s.D * s.m
		ll    = r[1]
		aic   = (approx ? s.offset + nstar * ln(sig2) + 2 * npar
		                : -2 * ll + 2 * npar)
		_aa_expand((na ? coef[|1\na|] : J(1, 0, .)), p, q, P, Q, s.m, phi,
		           theta)
		mr    = _aa_minroot(phi, theta)
		if (aic < .) {
			bic  = aic + npar * (ln(nstar) - 2)
			aicc = aic + 2 * npar * (npar + 1) / (nstar - npar - 1)
			ic   = s.ic == "bic" ? bic : (s.ic == "aic" ? aic : aicc)
			if (mr < 1 / s.invroot) ic = aic = bic = aicc = .
		}
		else if (r[2] == mindouble() & (! approx | s.offset < .))
			ic = aic = bic = aicc = mindouble()                  /* -Inf */
	}
	if (s.trace) printf(" %s : %s\n", _aa_label(p, s.d, q, P, s.D, Q, s.m, c),
	                    ic == mindouble() ? "-Inf" :
	                    (ic < . ? strofreal(ic, "%12.0g") : "Inf"))
	return((ic, ll, aic, bic, aicc, (mr < 2 ? 1 / mr : 0)))
}

`SS' _aa_eq(struct _aa_r scalar s)
{
	/* e(depvar) of arima: the dependent variable with its differences       */
	`SS' ops
	ops = (s.D ? "S" + (s.m != 1 ? strofreal(s.m) : "") : "") +
	      (s.d ? "D" + (s.d != 1 ? strofreal(s.d) : "") : "")
	return((ops != "" ? ops + "." : "") + s.depv)
}

`RS' _aa_epost(struct _aa_r scalar s, `RM' b, `SS' bn, `RS' conv)
{
	/* post the estimates bn of the model b in the order of arima, without   */
	/* standard errors: arima cannot evaluate or estimate the model, e.g.,   */
	/* for lack of observations                                              */
	string matrix cs
	`RS' i
	`SS' eq
	eq = _aa_eq(s)
	cs = (s.indv != "" ? (J(cols(tokens(s.indv)), 1, eq), tokens(s.indv)') :
	                     J(0, 2, ""))
	if (b[5]) cs = cs \ (eq, "_cons")
	for (i = 1; i <= b[1]; i++) cs = cs \ ("ARMA", _aa_lag(i) + "ar")
	for (i = 1; i <= b[2]; i++) cs = cs \ ("ARMA", _aa_lag(i) + "ma")
	eq = "ARMA" + strofreal(s.m)
	for (i = 1; i <= b[3]; i++) cs = cs \ (eq, _aa_lag(i) + "ar")
	for (i = 1; i <= b[4]; i++) cs = cs \ (eq, _aa_lag(i) + "ma")
	st_matrixcolstripe(bn, (cs \ ("sigma", "_cons")))
	return(_stata("_arimaauto_epost " + bn + " " + s.touse + " " +
	              strofreal(s.nuse - s.d - s.D * s.m) + " . " + _aa_eq(s) +
	              " " + strofreal(conv < . ? conv : 1) + " 0", 1))
}

`SS' _aa_lag(`RS' i) return("L" + (i > 1 ? strofreal(i) : "") + ".")

`RM' _aa_constant(struct _aa_r scalar s, `RS' level, `RS' c, `RS' h,
                  `RM' fcoef)
{
	/* a constant series (level = 1) or constant differences: the model of   */
	/* auto.arima() without a search. arima cannot estimate it (sigma = 0),  */
	/* so that the results are posted by _arimaauto_epost; the mean or the   */
	/* drift is given (fixed = in R) and not counted as a parameter          */
	/* returns the criterion, LLF, AIC, SIC and AICc (missing if infinite)   */
	`RM' fv, fm, Z
	`RS' s2, ll, sr, k, ns
	`SS' bn, eq, nm
	Z  = _aa_regs(s, c)
	fv = fm = J(1, 0, .)
	ll = sr = .
	s.nfix = (c & cols(fcoef) == 1)
	s.nobs = s.nuse             /* Arima() counts the nonmissing residuals */
	s2 = _aa_rsig2(s, 0, 0, 0, 0, c, fcoef, h, fv, ll, sr, fm)
	if (level) {
		/* forecast.Arima(): the first value, without uncertainty            */
		fv = J(1, h, 0)
		fm = J(1, h, select(s.y, s.y :< .)[1])
	}
	k  = cols(fcoef) + 1 - s.nfix
	ns = s.nobs - s.d - s.D * s.m
	bn  = st_tempname()
	eq  = _aa_eq(s)
	/* the regressors first, then the constant of the differenced series     */
	nm  = (level | s.indv == "" ? "" : s.indv) + (c ? " _cons" : "")
	st_matrix(bn, ((cols(fcoef) > c ? fcoef[|c+1\cols(fcoef)|] : J(1, 0, .)),
	               (c ? fcoef[1] * Z[1,1] : J(1, 0, .)),
	               (sr < . ? sqrt(sr) : 0)))
	st_matrixcolstripe(bn, ((J(cols(tokens(nm)), 1, s.depv) \ "sigma"),
	                        (tokens(nm)' \ "_cons")))
	if (_stata("_arimaauto_epost " + bn + " " + s.touse + " " +
	           strofreal(ns) + " " + strofreal(ll, "%21.0g") + " " + eq +
	           " 1 1"))
		exit(error(498))
	st_local("rsig2",  strofreal(s2, "%21.0g"))
	st_local("rfvar",  (h ? invtokens(strofreal(fv, "%21.0g")) : ""))
	st_local("rfmean", (h ? invtokens(strofreal(fm, "%21.0g")) : ""))
	st_local("rxb", (cols(fcoef) > c ? invtokens(strofreal(
	         fcoef[|c+1\cols(fcoef)|], "%21.0g")) : ""))
	fm = (., ll, -2 * ll + 2 * k, -2 * ll + k * ln(ns),
	      -2 * ll + 2 * k + 2 * k * (k + 1) / (ns - k - 1))
	fm[1] = (s.ic == "bic" ? fm[4] : (s.ic == "aic" ? fm[3] : fm[5]))
	return(fm)
}

`RS' _aa_newmodel(`RM' R, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c)
{
	`RS' i
	for (i = 1; i <= rows(R); i++) if (R[i,1..5] == (p, q, P, Q, c)) return(0)
	return(1)
}

void _aa_record(struct _aa_r scalar s, `RS' p, `RS' q, `RS' P, `RS' Q, `RS' c,
                `RM' f, `RS' approx)
{
	s.R = s.R \ (p, q, P, Q, c, f, approx)
}

void _arimaauto_r(`SS' depv, `SS' indv, `SS' ydata, `SS' xdata, `SS' touse,
                  `SS' iw, `SS' o_arima, `SS' ic, `RM' opt, `RM' L,
                  `SS' Tname, `SS' Mname, `SS' Lname)
{
	/*
		opt: m, f_s, f_i, f_sw, trace, approx (-1 auto), maxorder, d, D,
		     start p, q, P, Q (missing: R's defaults), stataml, forecast h
		L:   max.p, max.q, max.P, max.Q, invroot, ., nmodels, iterations
	*/
	struct _aa_r scalar s
	`RM' X, T, f, best, mv, b, ord, MS, R, cursor
	`RS' pass, ap
	string colvector tn
	`SS' lab
	real colvector xx, dx, x
	`RS' bc, n, m, D, d, st, dodiff, maxp, maxq, maxP, maxQ, sp, sq, sP, sQ, p,
	     q, P, Q, c, k, startk, i, j, nmodels, rc, K, bi, fsig, fok, fconv,
	     fll, fs2, nocons, level, constant, own, st1
	`RM' fcoef, fv, fr, fm
	s.y     = st_data(., ydata, touse)
	s.X     = indv != "" ? st_data(., xdata, touse) : J(rows(s.y), 0, .)
	s.depv  = depv
	s.indv  = indv
	s.touse = touse
	s.iw    = iw
	/* noconstant: R's allowmean = FALSE and allowdrift = FALSE (all models */
	/* without a constant); it is not passed on to arima                    */
	nocons    = _aa_hasnocons(o_arima)
	s.o_arima = _aa_droparma(_aa_dropnocons(o_arima))
	s.ic    = ic
	/* the estimation of the candidates: Mata (0) or Stata's arima (1, with */
	/* option stataml or arima options)                                       */
	s.engine = (s.o_arima != "" | (cols(opt) >= 14 ? opt[14] == 1 : 0))
	s.trace = opt[5]
	s.iter  = L[8]
	s.invroot = L[5]
	s.R     = J(0, 12, .)
	n = s.n = rows(s.y)
	s.nobs  = sum(s.y :< .)
	s.nfix  = 0
	s.na    = s.nobs < n | hasmissing(s.X)
	s.nuse  = s.nobs
	if (s.na & s.engine) {
		errprintf("option stataml and the options of arima need a series " +
		          "without missing values\n")
		exit(459)
	}
	m = opt[2] ? opt[1] : 1
	if (m < 1) m = 1
	m = round(m)
	level = _aa_isconst(s.y)
	if (level) opt[(8,9)] = (0, 0)      /* Arima(x, c(0,0,0)) */
	maxp = min((L[1], floor(s.nobs / 3)))
	maxq = min((L[2], floor(s.nobs / 3)))
	maxP = min((L[3], floor(s.nobs / 3 / m)))
	maxQ = min((L[4], floor(s.nobs / 3 / m)))
	if (s.nobs <= 3) s.ic = "aic"
	/* xx: residuals of the regression on xreg                                */
	X = (level ? J(n, 0, .) : s.X)
	if (cols(X)) X = select(X, colsum(X :!= X[1,]) :> 0)
	xx = s.y
	if (cols(X)) {
		/* where xreg is missing, the series itself is kept, as in R          */
		x  = selectindex(s.y :< . :& ! rowmissing(X))
		if (! rows(x)) error(2000)
		xx[x] = s.y[x] - (J(rows(x), 1, 1), X[x, .]) *
		        qrsolve((J(rows(x), 1, 1), X[x, .]), s.y[x])
	}
	/* seasonal differences: nsdiffs(xx, test = "seas")                       */
	T  = J(0, 6, .)
	tn = J(0, 2, "")
	D  = opt[9]
	d  = opt[8]
	if (! opt[3]) d = D = 0
	if (m == 1) {
		D = 0
		maxP = maxQ = 0
	}
	else if (D >= . & n <= 2 * m) D = 0
	else if (D >= .) {
		D = 0
		if (! _aa_isconst(xx) & m < n) {
			st = _aa_seas(xx, m)
			dodiff = st > 0.64 & st < .   /* missing: no difference */
			T  = T \ (dodiff, ., st, ., 0.64, .)
			tn = tn \ (depv, "SEAS")
			if (dodiff) D = 1
		}
		if (D & cols(X)) {
			if (any(colsum(_aa_diff(X, m, D) :!= _aa_diff(X, m, D)[1,]) :== 0))
				D--
		}
		if (D) if (! any(_aa_diff(xx, m, D) :< .)) D--
	}
	dx = D ? _aa_diff(xx, m, D) : xx
	/* differences: ndiffs(dx, test = "kpss")                                 */
	if (d >= .) {
		x = select(dx, dx :< .)              /* na.omit() */
		d = 0
		lab = (D ? "S" + (m != 1 ? strofreal(m) : "") + "." : "") + depv
		if (! _aa_isconst(x)) {
			st = _aa_kpss(x)
			dodiff = _aa_kpss_p(st) < 0.05
			T  = T \ (dodiff, trunc(3 * sqrt(rows(x)) / 13), st, 0.739, 0.463,
			          0.347)
			tn = tn \ (lab, "KPSS")
			while (dodiff & d < 2) {
				d++
				x = _aa_diff(x, 1, 1)
				if (_aa_isconst(x)) break
				st = _aa_kpss(x)
				dodiff = _aa_kpss_p(st) < 0.05
				T  = T \ (dodiff, trunc(3 * sqrt(rows(x)) / 13), st, 0.739,
				          0.463, 0.347)
				tn = tn \ ((d == 1 ? "D." : "D" + strofreal(d) + ".") + lab,
				           "KPSS")
			}
		}
		if (d & cols(X)) {
			if (any(colsum(_aa_diff(_aa_diff(X, m, D), 1, d) :!=
			               _aa_diff(_aa_diff(X, m, D), 1, d)[1,]) :== 0)) d--
		}
		if (d) if (! any(_aa_diff(dx, 1, d) :< .)) d--
	}
	if (d) dx = _aa_diff(dx, 1, d)
	if (! rows(dx)) {
		errprintf("not enough data to proceed\n")
		exit(2001)
	}
	constant = _aa_isconst(dx)
	if (constant & d > 2) {
		errprintf("the data follow a simple polynomial and are not " +
		          "suitable for ARIMA modeling\n")
		exit(459)
	}
	if (m > 1) {
		if (maxP > 0) maxp = min((maxp, m - 1))
		if (maxQ > 0) maxq = min((maxq, m - 1))
	}
	s.m = m
	s.d = d
	s.D = D
	if (! level & hasmissing(s.X)) {
		/* arima() filters over an observation with a missing regressor      */
		s.okx  = ! rowmissing(s.X)
		s.y    = editvalue(s.y :/ s.okx, ., .)
		s.X    = editmissing(s.X, 0)
		s.nuse = sum(s.y :< .)
	}
	s.w = _aa_diff(_aa_diff(s.y, m, D), 1, d)
	s.Z = cols(s.X) ? _aa_diff(_aa_diff(s.X, m, D), 1, d) : J(rows(s.w), 0, .)
	if (constant) {
		/* a mean, a drift (d + D = 1) or the regressors, without a search   */
		if (level) s.X = s.Z = J(rows(s.w), 0, .)
		c = (level ? ! nocons : (cols(s.X) ? d + D == 0 : d + D == 1))
		if (cols(s.X)) fcoef = qrsolve(select(_aa_regs(s, c), s.w :< .),
		                               select(s.w, s.w :< .))'
		else           fcoef = (c ? mean(s.w) / _aa_regs(s, 1)[1,1] :
		                        J(1, 0, .))
		s.approx = 0
		if (s.trace) printf("\n Constant %s: no search\n\n", level ?
		                    "series" : "differences")
		best = (0, 0, 0, 0, c)
		s.R  = (best, _aa_constant(s, level, c, opt[15], fcoef), ., 0)
		_aa_results(s, best, T, tn, L, Tname, Mname, Lname, 1)
		return
	}
	/* approximation and its offset                                           */
	s.approx = opt[6] < . & opt[6] >= 0 ? opt[6] : (n > 150 | m > 12)
	s.offset = 0
	if (s.approx) {
		if (! s.engine) {
			/* arima(x, order = c(0, d, 0), seasonal = c(0, D, 0), xreg)      */
			fok = fsig = 0
			f   = _aa_rfit(s, 0, 0, 0, 0, d + D == 0, 0, 1, fcoef, fsig, fok)
			if (fok) s.offset = -2 * f[1] - s.nobs * log(fsig)
		}
		else {
			rc = _aa_run(_aa_cmd(s, 0, 0, 0, 0, d + D == 0), 1)
			if (! rc) s.offset = -2 * st_numscalar("e(ll)") - n *
			                     log(st_numscalar("e(sigma)")^2)
		}
	}
	s.ad = (d + D) == 1 & ! nocons
	s.am = (d + D) == 0 & ! nocons
	c    = s.ad | s.am
	nmodels = L[7] < . ? L[7] : 94
	if (s.trace) printf("\n Fitting models%s:\n\n", s.approx ?
	                    " using approximations to speed things up" : "")
	if (! opt[4]) {
		/* search.arima(): all models with p + q + P + Q <= max.order        */
		bi = .
		for (p = 0; p <= maxp; p++) for (q = 0; q <= maxq; q++)
		for (P = 0; P <= maxP; P++) for (Q = 0; Q <= maxQ; Q++)
		for (K = 0; K <= c; K++) {
			if (p + q + P + Q > opt[7]) continue
			f = _aa_fit(s, p, q, P, Q, K, s.approx)
			_aa_record(s, p, q, P, Q, K, f, s.approx)
			if (f[1] < bi) {
				bi   = f[1]
				best = (p, q, P, Q, K)
			}
		}
		if (bi >= .) {
			if (s.o_arima != "") _aa_report_rc(s.errors)
			errprintf("no ARIMA model able to be estimated\n")
			exit(430)
		}
		if (s.approx) {
			if (s.trace) printf("\n Now re-fitting the best model without " +
			                    "approximations...\n\n")
			f = _aa_fit(s, best[1], best[2], best[3], best[4], best[5], 0)
			_aa_record(s, best[1], best[2], best[3], best[4], best[5], f, 0)
			if (f[1] >= .) {
				bi = .
				for (p = 0; p <= maxp; p++) for (q = 0; q <= maxq; q++)
				for (P = 0; P <= maxP; P++) for (Q = 0; Q <= maxQ; Q++)
				for (K = 0; K <= c; K++) {
					if (p + q + P + Q > opt[7]) continue
					f = _aa_fit(s, p, q, P, Q, K, 0)
					_aa_record(s, p, q, P, Q, K, f, 0)
					if (f[1] < bi) {
						bi   = f[1]
						best = (p, q, P, Q, K)
					}
				}
			}
		}
	}
	else {
		/* stepwise search                                                    */
		sp = opt[10] < . ? opt[10] : 2
		sq = opt[11] < . ? opt[11] : 2
		sP = opt[12] < . ? opt[12] : 1
		sQ = opt[13] < . ? opt[13] : 1
		if (n < 10) {
			sp = min((sp, 1))
			sq = min((sq, 1))
			sP = sQ = 0
		}
		p = sp = min((sp, maxp))
		q = sq = min((sq, maxq))
		P = sP = min((sP, maxP))
		Q = sQ = min((sQ, maxQ))
		/* if native options reject every exact refit of the CSS search, the  */
		/* search is repeated without the approximation, as search.arima()  */
		for (pass = 1; pass <= 2; pass++) {
			ap = pass == 1 ? s.approx : 0
			c  = s.ad | s.am
			p  = sp; q = sq; P = sP; Q = sQ
			if (pass == 2 & s.trace) printf("\n Repeating the search without " +
			                               "approximations...\n\n")
			R = J(0, 6, .)
			f = _aa_fit(s, p, q, P, Q, c, ap)
			_aa_record(s, p, q, P, Q, c, f, ap)
			R = R \ (p, q, P, Q, c, f[1])
			bi = f[1]
			bc = c
			st1 = f[2] < . | s.engine
			f = _aa_fit(s, 0, 0, 0, 0, c, ap)
			_aa_record(s, 0, 0, 0, 0, c, f, ap)
			R = R \ (0, 0, 0, 0, c, f[1])
			if (f[1] < bi) {
				bi = f[1]
				p = q = P = Q = 0
			}
			if (maxp > 0 | maxP > 0) {
				f = _aa_fit(s, maxp > 0, 0, (m > 1) & (maxP > 0), 0, c, ap)
				_aa_record(s, maxp > 0, 0, (m > 1) & (maxP > 0), 0, c, f, ap)
				R = R \ (maxp > 0, 0, (m > 1) & (maxP > 0), 0, c, f[1])
				if (f[1] < bi) {
					bi = f[1]
					p  = maxp > 0
					P  = (m > 1) & (maxP > 0)
					q  = Q = 0
				}
			}
			if (maxq > 0 | maxQ > 0) {
				f = _aa_fit(s, 0, maxq > 0, 0, (m > 1) & (maxQ > 0), c, ap)
				_aa_record(s, 0, maxq > 0, 0, (m > 1) & (maxQ > 0), c, f, ap)
				R = R \ (0, maxq > 0, 0, (m > 1) & (maxQ > 0), c, f[1])
				if (f[1] < bi) {
					bi = f[1]
					p  = P = 0
					Q  = (m > 1) & (maxQ > 0)
					q  = maxq > 0
				}
			}
			if (c) {
				f = _aa_fit(s, 0, 0, 0, 0, 0, ap)
				_aa_record(s, 0, 0, 0, 0, 0, f, ap)
				R = R \ (0, 0, 0, 0, 0, f[1])
				if (f[1] < bi) {
					bi = f[1]
					p = q = P = Q = 0          /* as R since 9.1.0  */
					c = bc = 0
				}
			}
			k  = rows(R)
			cursor = (0,0,0,0,-1)
			while (bi >= . & s.errors.rejected == 1 & s.o_arima != "" &
			       k < nmodels) {
				b = _aa_nextseed(cursor, (maxp,maxq,maxP,maxQ,c), R[,1..5])
				if (! rows(b)) break
				f = _aa_fit(s, b[1], b[2], b[3], b[4], b[5], ap)
				_aa_record(s, b[1], b[2], b[3], b[4], b[5], f, ap)
				R = R \ (b, f[1])
				k++
				bi = f[1]
				if (bi < .) {
					p = b[1]; q = b[2]; P = b[3]; Q = b[4]; c = bc = b[5]
				}
			}
			/* neighbors in the order of auto.arima(): P, Q, p, q, constant   */
			mv = ( 0, 0,-1, 0\ 0, 0, 0,-1\ 0, 0, 1, 0\ 0, 0, 0, 1\
			       0, 0,-1,-1\ 0, 0,-1, 1\ 0, 0, 1,-1\ 0, 0, 1, 1\
			      -1, 0, 0, 0\ 0,-1, 0, 0\ 1, 0, 0, 0\ 0, 1, 0, 0\
			      -1,-1, 0, 0\-1, 1, 0, 0\ 1,-1, 0, 0\ 1, 1, 0, 0)
			startk = 0
			while (startk < k & k < nmodels) {
				startk = k
				for (j = 1; j <= rows(mv) + 1; j++) {
					if (j <= rows(mv)) {
						b = (p, q, P, Q) + mv[j,]
						if (any(b :< 0) | b[1] > maxp | b[2] > maxq |
						    b[3] > maxP | b[4] > maxQ)               continue
						K = c
					}
					else {
						if (! (s.ad | s.am))                          continue
						b = (p, q, P, Q)
						K = ! c
					}
					if (! _aa_newmodel(R, b[1], b[2], b[3], b[4], K)) continue
					k++
					if (k > nmodels) break
					f = _aa_fit(s, b[1], b[2], b[3], b[4], K, ap)
					_aa_record(s, b[1], b[2], b[3], b[4], K, f, ap)
					R = R \ (b, K, f[1])
					if (f[1] < bi) {
						bi = f[1]
						p  = b[1]; q = b[2]; P = b[3]; Q = b[4]; c = K; bc = K
						break
					}
				}
			}
			if (k > nmodels) printf("{txt}note: the stepwise search was " +
			                        "stopped at the model limit of %g\n",
			                        nmodels)
			best = (p, q, P, Q, bc)
			/* (as in R, not if the first and all other models have failed)   */
			if (ap & (bi < . | st1)) {
				if (s.trace) printf("\n Now re-fitting the best model(s) " +
				                    "without approximations...\n\n")
				ord = order((R[,6], (1::rows(R))), (1, 2))
				bi  = .
				for (i = 1; i <= rows(ord); i++) {
					b = R[ord[i],]
					f = _aa_fit(s, b[1], b[2], b[3], b[4], b[5], 0)
					_aa_record(s, b[1], b[2], b[3], b[4], b[5], f, 0)
					if (f[1] < .) {
						bi   = f[1]
						best = b[1..5]
						break
					}
				}
			}
			if (bi < . | ! ap | s.errors.rejected != 1 | s.o_arima == "") break
		}
	}
	if (bi >= .) {
		if (s.o_arima != "") _aa_report_rc(s.errors)
		errprintf("no suitable ARIMA model found\n")
		exit(430)
	}
	/* final estimation: Stata's arima from the Mata estimates; with        */
	/* stataml (or if that fails) from the CSS and default starting values  */
	rc = 430
	if (! s.engine) {
		fok = fsig = 0
		fr = _aa_rfit(s, best[1], best[2], best[3], best[4], best[5], 0, 0,
		              fcoef, fsig, fok, 1, fconv)
		if (fok) {
			/* the estimates of the Mata (R) estimation, evaluated by arima  */
			/* without iterations; e(converged) as the BFGS of R            */
			k      = s.iter
			s.iter = 0
			if (fsig > 0)
				rc = _aa_run(_aa_cmd(s, best[1], best[2], best[3], best[4],
				     best[5], _aa_from(s, best[1], best[2], best[3], best[4],
				     best[5], fcoef, 1, fsig)), s.trace < 2)
			s.iter = k
			if (rc == 1) exit(error(1))              /* the break key */
			if (! rc) rc = _stata("_arimaauto_post " +
			                      strofreal(fconv < . ? fconv : 1) + (s.na ?
			                      " " + strofreal(s.nuse - d - D * m) : ""), 1)
		}
	}
	own = 0
	if (rc & ! s.na) {
		f  = (best[1], best[2], best[3], best[4], s.m, best[1] + best[3] * s.m)
		b  = _aa_css(s.w, _aa_regs(s, best[5]), f, i, j, k)
		if ((rc = _aa_ml(s, best[1], best[2], best[3], best[4], best[5],
		                 _aa_from(s, best[1], best[2], best[3], best[4],
		                          best[5], b, i, j)))) {
			if (rc == 1 | s.engine | ! fok)              exit(error(rc))
		}
	}
	if (rc) {
		/* arima cannot evaluate the Mata (R) estimates: they are posted     */
		/* without standard errors                                           */
		if (! fok) exit(error(rc))
		if ((rc = _aa_epost(s, best, _aa_from(s, best[1], best[2], best[3],
		     best[4], best[5], fcoef, 1, fsig), fconv))) exit(error(rc))
		own = 1
	}
	/* report the invertible MA polynomials, as stats::arima does             */
	b  = _aa_ebarma(s, best[1], best[2], best[3], best[4], mv)
	f  = _aa_inv(b, best[1], best[2], best[3], best[4], j)
	if (f != b) {
		X  = st_matrix("e(b)")
		for (i = 1; i <= cols(mv); i++) if (mv[i] < .) X[mv[i]] = f[i]
		X[cols(X)] = X[cols(X)] * j
		ord = st_matrix("e(b)")
		lab = st_tempname()
		st_matrix(lab, X)
		if (own) {
			if ((rc = _aa_epost(s, best, lab, fconv)))   exit(error(rc))
		}
		else if (_aa_run(_aa_cmd(s, best[1], best[2], best[3], best[4], best[5],
		                    lab), s.trace < 2)) {
			st_matrix(lab, ord)
			if ((rc = _aa_run(_aa_cmd(s, best[1], best[2], best[3], best[4],
			                  best[5], lab), s.trace < 2)))    exit(error(rc))
		}
	}
	/* R's sigma2 and KalmanForecast variances of the posted e(b) (after a  */
	/* fallback or an MA inversion too), for forecast()                      */
	fcoef = _aa_ebcoef(s, best[1], best[2], best[3], best[4], best[5])
	fll   = fs2 = .
	st_local("rsig2", strofreal(_aa_rsig2(s, best[1], best[2], best[3],
	         best[4], best[5], fcoef, opt[15], fv, fll, fs2, fm), "%21.0g"))
	if (own) stata("_arimaauto_post " + strofreal(fconv < . ? fconv : 1) +
	               " " + strofreal(s.nuse - d - D * m) + " " +
	               strofreal(fll, "%21.0g"))
	if ((s.na | own) & cols(fm)) {
		/* with missing values, the means of the filter too                  */
		st_local("rfmean", invtokens(strofreal(fm, "%21.0g")))
		st_local("rxb", (cols(s.X) ? invtokens(strofreal(
		         fcoef[|cols(fcoef)-cols(s.X)+1\cols(fcoef)|], "%21.0g")) : ""))
	}
	st_local("rfvar", (cols(fv) ? invtokens(strofreal(fv, "%21.0g")) : ""))
	/* the selected row of r(models): the scores of the posted e(b) (R's     */
	/* likelihood), whichever path posted it (Mata, fallback, MA inversion)  */
	if (fll < .) {
		k = cols(fcoef) + 1
		f = (., fll, -2 * fll + 2 * k, ., .)
		f[4] = f[3] + k * (ln(s.nobs - d - D * m) - 2)
		f[5] = f[3] + 2 * k * (k + 1) / (s.nobs - d - D * m - k - 1)
		f[1] = (s.ic == "bic" ? f[4] : (s.ic == "aic" ? f[3] : f[5]))
		bi = selectindex(s.R[,1] :== best[1] :& s.R[,2] :== best[2] :&
		                 s.R[,3] :== best[3] :& s.R[,4] :== best[4] :&
		                 s.R[,5] :== best[5] :& s.R[,12] :== 0 :&
		                 s.R[,6] :< .)
		if (length(bi)) s.R[bi[rows(bi)], 6..10] = f
	}
	if (s.trace) printf("\n Best model: %s\n\n", _aa_label(best[1], d, best[2],
	                    best[3], D, best[4], m, best[5]))
	_aa_results(s, best, T, tn, L, Tname, Mname, Lname, 0)
}

void _aa_results(struct _aa_r scalar s, `RM' best, `RM' T,
                 string matrix tn, `RM' L, `SS' Tname, `SS' Mname,
                 `SS' Lname, `RS' constant)
{
	/* the results of the R mode as matrices and locals                      */
	`RM' R, MS, bi
	`RS' d, D, m
	d  = s.d
	D  = s.D
	m  = s.m
	R  = s.R
	MS = R[,1], J(rows(R), 1, d), R[,2], R[,3], J(rows(R), 1, D), R[,4],
	     J(rows(R), 1, m), R[,5], R[,11], R[,7], R[,8], R[,9], R[,10]
	MS = editvalue(MS, mindouble(), .)                    /* -Inf of R */
	st_matrix(Mname, (MS[,(1,3,4,6,8,10..13)], R[,12]))
	st_matrixrowstripe(Mname, (J(rows(R), 1, ""), ("Model" :+
	                   strofreal(1::rows(R)))))
	st_matrixcolstripe(Mname, (J(10, 1, ""), ("AR", "MA", "MAR", "MMA",
	                   "const", "LLF", "AIC", "SIC", "AICc", "approx")'))
	if (rows(T)) {
		st_matrix(Tname, T)
		st_matrixrowstripe(Tname, tn)
		st_matrixcolstripe(Tname, (J(6, 1, ""), ("unit root", "lags", "Stat",
		                   ("1%", "5%", "10%") :+ " crit")'))
	}
	st_matrix(Lname, (L[1..4], s.invroot, ., (L[7] < . ? L[7] : 94), L[8])')
	st_matrixrowstripe(Lname, (J(8, 1, ""), ("AR", "MA", "MAR", "MMA",
	                   "invroot", "lags", "models", "iterations")'))
	st_matrixcolstripe(Lname, ("", "value"))
	bi = selectindex(R[,1] :== best[1] :& R[,2] :== best[2] :&
	                 R[,3] :== best[3] :& R[,4] :== best[4] :&
	                 R[,5] :== best[5] :& R[,12] :== 0 :& R[,6] :< .)
	if (constant) bi = 1                         /* without a likelihood */
	st_local("bestrow", strofreal(length(bi) ? bi[rows(bi)] : .))
	st_local("best", "ARIMA(" + invtokens(strofreal((best[1], d, best[2])),
	         ",") + ")" + (best[3] + D + best[4] ? "(" +
	         invtokens(strofreal((best[3], D, best[4], m)), ",") + ")" : "") +
	         (best[5] ? " with constant" : " without constant"))
	st_local("rlabel", _aa_label(best[1], d, best[2], best[3], D, best[4], m,
	         best[5]))
	st_local("approx", strofreal(s.approx))
	st_local("ic", s.ic)
	st_local("dd", strofreal(d))
	st_local("DD", strofreal(D))
	st_local("mm", strofreal(m))
}

end

version 16.0: lmbuild larimaauto.mlib, replace size(128)
