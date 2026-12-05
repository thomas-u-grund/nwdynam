* test_nwdynam_tertiuswin_change: rate model with intercept, tertiuswindow() and change() of the tertius variable against goldfish
* (12 random logs, dev/dynam_tertiuswin_change.R; needs R with goldfish, "not run" without). Event and change times are multiples of 0.25.
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
local out `"`c(tmpdir)'/nwdynam_twc"'
capture mkdir `"`out'"'
capture erase `"`out'/results.csv"'
quietly shell Rscript dev/dynam_tertiuswin_change.R "`out'" > /dev/null 2>&1
capture confirm file `"`out'/results.csv"'
if _rc {
	di as text "NOT RUN: R with the package goldfish is not available"
	exit 0
}
global WINDIR `"`out'"'
program define impd
	syntax using/ [, stringcols(string)]
	import delimited using `"`using'"', clear varnames(1) stringcols(`stringcols')
	quietly ds, has(type float)
	foreach v in `r(varlist)' {
		quietly recast double `v'
	}
end
import delimited using `"`out'/results.csv"', clear
save `"`out'/res.dta"', replace
levelsof id, local(ids)
foreach id of local ids {
	use `"`out'/res.dta"', clear
	keep if id == "`id'"
	local k = _N
	forvalues j = 1/`k' {
		local g`j' = est[`j']
	}
	impd using `"`out'/nodes_`id'.csv"', stringcols(1)
	tempfile nodes
	save `nodes'
	nwclear
	impd using `"`out'/events_`id'.csv"', stringcols(2 3)
	nwset sender receiver increment, eventtime(time) directed name(net) dropvars
	preserve
	impd using `"`out'/changes_x_`id'.csv"', stringcols(2)
	generate node2 = node
	nwset node node2 value, eventtime(time) selfloop name(chg_x) dropvars
	restore
	rename _nwnode label
	merge 1:1 label using `nodes', keep(match master) nogen
	rename label _nwnode
	quietly nwdynam net, submodel(rate) tertius(x) tertiuswindow(6) intercept change(x chg_x)
	assert reldif(el(e(b), 1, 1), `g1') < 1e-6 & reldif(el(e(b), 1, 2), `g2') < 1e-6 & reldif(e(ll), `g3') < 1e-6
	di as text "PASS: `id' agrees with goldfish"
}
di as text "ALL OK test_nwdynam_tertiuswin_change"
