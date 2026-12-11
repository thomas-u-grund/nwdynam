* nwdynam, several variables in one covariate option: a call with ONE variable per option must give exactly the numbers of
* nwdynam 1.13.2 (bit-identical e(b), e(V), log likelihood, coefficient names). dev/multicov/identity_ref.dta holds those numbers (made
* with nwdynam 1.13.2 by this file: mcid save); mcid check runs the same calls with the code under test and compares with ==.
* Data: the files of dev/multicov (made by dev/dynam_multicov_crosscheck.R). The caller sets the adopath and the global MCDIR.

capture program drop mcload
program mcload
	args id twomode directed
	tempfile nodes
	import delimited using `"$MCDIR/nodes_`id'.csv"', clear varnames(1) stringcols(1)
	generate byte pres = 1
	save `nodes'
	nwclear
	import delimited using `"$MCDIR/events_`id'.csv"', clear varnames(1) stringcols(2 3)
	if "`twomode'" == "1" nwset sender receiver, twomode eventtime(time) name(net) dropvars
	else if "`directed'" == "0" nwset sender receiver, eventtime(time) undirected name(net) dropvars
	else nwset sender receiver, eventtime(time) name(net) dropvars
	local chgopt ""
	foreach v in x y z g h {
		capture confirm file `"$MCDIR/changes_`v'_`id'.csv"'
		if !_rc {
			preserve
			import delimited using `"$MCDIR/changes_`v'_`id'.csv"', clear varnames(1) stringcols(2)
			generate node2 = node
			nwset node node2 value, eventtime(time) selfloop name(chg_`v') dropvars
			restore
			local chgopt "`chgopt' `v' chg_`v'"
		}
	}
	global MCCHG "`chgopt'"
	global MCCHGALL "`chgopt'"
	rename _nwnode label
	merge 1:1 label using `nodes', keep(match master) nogen
	rename label _nwnode
end

* the calls: data case, twomode, directed, options (change() is appended where the case has change events: ", change" in the options)
capture program drop mcid_calls
program mcid_calls
	global MCN 0
	foreach c in ///
		"m01|0|1|submodel(choice) inertia same(g) alter(x)" ///
		"m01|0|1|submodel(choice) recip indeg diff(x) sim(y)" ///
		"m01|0|1|submodel(choice) inertia tertius(x)" ///
		"m01|0|1|submodel(choice) inertia tertius(x) tertiusagg(max)" ///
		"m01|0|1|submodel(choice) inertia tertius(y) ignorerep(tertius)" ///
		"m01|0|1|submodel(choice) inertia alter(x) egoalterint(x y)" ///
		"m01|0|1|submodel(choice) inertia same(h) diff(z) sim(y) alter(z) tertius(x) egoalterint(y z)" ///
		"m01|0|1|submodel(choice) inertiawindow(8) recip same(g) sim(x)" ///
		"m01|0|1|submodel(choice) inertia tertius(x) tertiuswindow(6)" ///
		"m01|0|1|submodel(choice) inertia alter(x) controls(3) seed(5)" ///
		"m01|0|1|submodel(choice) inertia alter(x) present(pres)" ///
		"m01|0|1|submodel(choice) inertia alter(x) fix(inertia=0.3)" ///
		"m01|0|1|submodel(choice) inertia alter(x) scorefrom(30)" ///
		"m04|0|1|submodel(rate) indeg ego(x)" ///
		"m04|0|1|submodel(rate) indeg ego(y) tertius(z)" ///
		"m04|0|1|submodel(rate) indeg ego(x) totaldeg" ///
		"m05|0|1|submodel(rate) indeg ego(x) intercept" ///
		"m05|0|1|submodel(rate) indeg ego(z) tertius(x) intercept" ///
		"m06|0|0|submodel(choice_coordination) inertia same(g) sim(x) alter(y) tertius(x)" ///
		"m06|0|0|submodel(choice_coordination) inertia indeg diff(y) egoalterint(x y)" ///
		"m07|0|1|submodel(choice) inertia same(g) alter(x) , change" ///
		"m07|0|1|submodel(choice) inertia diff(y) sim(x) alter(y) , change" ///
		"m12|0|1|submodel(choice) inertia alter(x) egoalterint(x y) , change" ///
		"m08|0|1|submodel(rate) indeg ego(x) , change increment" ///
		"m09|0|1|submodel(rate) indeg ego(x) intercept , change" ///
		"m14|0|0|submodel(choice_coordination) inertia alter(x) tertius(y) , change" ///
		"t01|1|1|submodel(choice) inertia alter(x)" ///
		"t01|1|1|submodel(choice) inertia indeg alter(y)" ///
		"t02|1|1|submodel(rate) outdeg ego(x)" ///
		"t03|1|1|submodel(rate) outdeg ego(y) intercept" {
		global MCN = $MCN + 1
		global MCCALL_$MCN `"`c'"'
	}
end

capture program drop mcid
program mcid
	args mode
	mcid_calls
	tempfile out
	tempname H
	postfile `H' str12 caseid int callno str8 what int i double val str244 txt using `out', replace
	local nfail 0
	forvalues k = 1/$MCN {
		tokenize `"${MCCALL_`k'}"', parse("|")
		local id `1'
		local tm `3'
		local dir `5'
		local opts `7'
		mcload `id' `tm' `dir'
		local chg ""
		if strpos(`"`opts'"', ", change") {
			local opts = subinstr(`"`opts'"', ", change", "", 1)
			local inc ""
			if strpos(`"`opts'"', "increment") {
				local opts = subinstr(`"`opts'"', "increment", "", 1)
				local inc "increment"
			}
			* only the variables the options use
			local used ""
			local nw : word count $MCCHG
			forvalues w = 1(2)`nw' {
				local v : word `w' of $MCCHG
				local n : word `=`w' + 1' of $MCCHG
				if ustrregexm(`"`opts'"', "[( ]`v'[) ]") local used "`used' `v' `n'"
			}
			local chg "change(`used') `inc'"
		}
		capture noisily quietly nwdynam net, `opts' `chg'
		local rc = _rc
		post `H' ("`id'") (`k') ("rc") (0) (`rc') ("")
		if `rc' continue
		matrix b = e(b)
		matrix V = e(V)
		local kk = colsof(b)
		post `H' ("`id'") (`k') ("names") (0) (.) ("`: colnames b'")
		post `H' ("`id'") (`k') ("ll") (0) (e(ll)) ("")
		post `H' ("`id'") (`k') ("N") (0) (e(N)) ("")
		forvalues j = 1/`kk' {
			post `H' ("`id'") (`k') ("b") (`j') (b[1, `j']) ("")
			forvalues l = 1/`kk' {
				post `H' ("`id'") (`k') ("V") (`=(`j' - 1) * `kk' + `l'') (V[`j', `l']) ("")
			}
		}
		quietly estat ic
		post `H' ("`id'") (`k') ("aic") (0) (r(S)[1, 5]) ("")
	}
	postclose `H'
	if "`mode'" == "save" {
		use `out', clear
		save `"$MCDIR/identity_ref.dta"', replace
		di as result "saved `=_N' numbers of $MCN calls"
	}
	else {
		use `out', clear
		rename val newval
		rename txt newtxt
		quietly merge 1:1 caseid callno what i using `"$MCDIR/identity_ref.dta"'
		quietly count if _merge != 3
		if r(N) > 0 {
			di as error "identity: " r(N) " numbers are missing on one side"
			exit 9
		}
		quietly count if !(newval == val | (missing(newval) & missing(val)))
		local nbad = r(N)
		quietly count if newtxt != txt
		local nbadt = r(N)
		if `nbad' > 0 | `nbadt' > 0 {
			di as error "identity: `nbad' numbers and `nbadt' names differ from nwdynam 1.13.2"
			list caseid callno what i val newval if !(newval == val | (missing(newval) & missing(val))), noobs
			exit 9
		}
		quietly count if what == "b"
		di as result "PASS identity: $MCN calls with one variable per covariate option, " r(N) " coefficients, e(V), ll, names and AIC identical (==) to nwdynam 1.13.2"
	}
end
