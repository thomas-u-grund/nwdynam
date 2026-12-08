* test_nwdynam_goldfish_opts: transform(), tertiusagg(), fix(), scorefrom()/scoreto() against goldfish (needs R with goldfish; "not run" without)
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
local out `"`c(tmpdir)'/nwdynam_gfopts"'
capture mkdir `"`out'"'
capture erase `"`out'/estimates.csv"'
quietly shell Rscript dev/goldfish_options_check.R "`out'" > /dev/null 2>&1
capture confirm file `"`out'/estimates.csv"'
if _rc {
	di as text "NOT RUN: R with the package goldfish is not available"
	exit 0
}
import delimited using `"`out'/estimates.csv"', clear
save `"`out'/est.dta"', replace
global GFEST `"`out'/est.dta"'
import delimited using `"`out'/actors.csv"', clear
tempfile act
save `act'
import delimited using `"`out'/ev.csv"', clear
gen s = real(substr(sender, 2, .))
gen r = real(substr(receiver, 2, .))
nwset s r, eventtime(time) directed name(net) dropvars
use `act', clear
gen long id = _n

program define chk
	args tag rev
	preserve
	use "$GFEST", clear
	keep if tag == "`tag'"
	local k = _N
	tempname bg
	matrix `bg' = J(1, `k', .)
	forvalues j = 1/`k' {
		matrix `bg'[1, `j'] = b[`j']
	}
	local llg = ll[1]
	restore
	matrix bs = e(b)
	forvalues j = 1/`k' {
		local jj = cond("`rev'" == "rev", `k' + 1 - `j', `j')
		assert abs(bs[1, `jj'] - `bg'[1, `j']) < 2e-3
	}
	assert abs(e(ll) - `llg') < 2e-3
	di as text "PASS: `tag' agrees with goldfish"
end

nwdynam net, submodel(choice) weightedinertia weightedindeg transform(weightedinertia sqrt weightedindeg sqrt)
chk sqrt
nwdynam net, submodel(choice) weightedinertia weightedrecip transform(weightedinertia log1p weightedrecip sqrt)
chk log1p
nwdynam net, submodel(rate) weightedoutdeg transform(weightedoutdeg sqrt)
chk ratesqrt
nwdynam net, submodel(choice) weightedinertia weightedindeg transform(weightedinertia square weightedindeg sqrt)
chk square
nwdynam net, submodel(choice) weightedinertia weightedrecip transform(weightedinertia cube weightedrecip square)
chk cube
nwdynam net, submodel(rate) weightedoutdeg transform(weightedoutdeg square)
chk ratesquare
foreach a in sum max min {
	nwdynam net, submodel(choice) tertius(x) inertia tertiusagg(`a')
	chk t`a' rev
}
nwdynam net, submodel(choice) inertia recip fix(inertia=0.5)
assert abs(e(b)[1,1] - 0.5) < 1e-12
assert "`e(fixed)'" == "inertia"
* the free coefficient only is in goldfish's output
quietly {
	preserve
	use "$GFEST", clear
	keep if tag == "fixed"
	local bg = b[1]
	local llg = ll[1]
	restore
}
assert abs(e(b)[1,2] - `bg') < 2e-3 & abs(e(ll) - `llg') < 2e-3
di as text "PASS: fix() agrees with goldfish"
nwdynam net, submodel(choice) inertia recip scorefrom(50) scoreto(200)
chk window

rcof "nwdynam net, submodel(choice) inertia recip fix(inertia=0.5 recip=1)" == 198
rcof "nwdynam net, submodel(choice) inertia fix(nonsense=1)" == 198
rcof "nwdynam net, submodel(choice) inertia transform(weightedinertia sqrt)" == 198
rcof "nwdynam net, submodel(choice) tertius(x) tertiusagg(median)" == 198
rcof "nwdynam net, submodel(rate) intercept indeg scorefrom(5)" == 198
di as text "ALL OK test_nwdynam_goldfish_opts"
