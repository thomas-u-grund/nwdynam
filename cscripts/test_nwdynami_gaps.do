* test_nwdynami_gaps: the DyNAM-i effects dyad (rate), inertia (rate), dyadXdiff, dyadXego, sizeXdiff and sizeXego (rate and choice) against goldfish
* Runs dev/dynami_gaps_export.R (goldfish defineGroups_interaction on the RFID data, 11 rate and choice models), then fits the same prepared events
* with dyi_run() and Stata's poisson / clogit: coefficients, standard errors and log likelihoods must agree. "NOT RUN" without R and goldfish.
* The second part checks the effect names, the errors and the whole command nwdynami on simulated interactions.
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do unw_dynam.do
local out `"`c(tmpdir)'/nwdynami_gaps"'
capture mkdir `"`out'"'
capture erase `"`out'/gaps.csv"'
quietly shell Rscript dev/dynami_gaps_export.R "`out'" > /dev/null 2>&1
capture confirm file `"`out'/gaps.csv"'
if _rc {
	di as text "NOT RUN: R with the package goldfish is not available"
	exit 0
}
forvalues k = 1/3 {
	local nm : word `k' of dependent.events exogenous.events interaction.updates
	import delimited using `"`out'/`nm'.csv"', clear stringcols(2 3)
	gen typ = `k'
	replace sender = subinstr(sender, "Actor", "", .)
	replace receiver = subinstr(receiver, "Actor", "", .)
	replace receiver = subinstr(receiver, "Group", "", .)
	destring sender receiver, replace
	keep typ time sender receiver increment order
	save `"`out'/ev`k'.dta"', replace
}
use `"`out'/ev1.dta"', clear
append using `"`out'/ev2.dta"'
append using `"`out'/ev3.dta"'
sort order
mata: EV = st_data(., ("typ", "time", "sender", "receiver", "increment"))
import delimited using `"`out'/participants.csv"', clear
sort actor
mata: ATT = st_data(., ("age", "gender", "group", "level")); n = rows(ATT)
import delimited using `"`out'/known.csv"', clear
mata: K = st_data(., .); K = K[1::n, 1::n]
mata: lines = cat(st_local("out") + "/opp.txt"); OPP = J(rows(lines), n, 0)
mata: for (i = 1; i <= rows(lines); i++) OPP[i, strtoreal(tokens(lines[i]))] = J(1, cols(tokens(lines[i])), 1)
import delimited using `"`out'/gaps.csv"', clear
mata: GM = st_sdata(., "model"); GK = st_data(., "k"); GC = st_data(., "coef"); GS = st_data(., "se"); GL = st_data(., "ll")

capture program drop cmpmodel
program define cmpmodel
	args model sub nwin
	* the effects are in the Mata matrix EFFX, the windows in WINX
	mata: RR = dyi_run("`sub'", EV, OPP, ATT, K, EFFX, n, 5000, WINX)
	mata: st_matrix("RR", RR)
	preserve
	clear
	quietly svmat double RR
	mata: st_local("P", strofreal(rows(EFFX)))
	if "`sub'" == "rate" {
		generate double lnexp = ln(max(RR4, 1e-200))
		quietly poisson RR3 RR5-RR`=4+`P'', offset(lnexp)
		local ll = e(ll)
		quietly summarize lnexp if RR3 == 1, meanonly
		local ll = `ll' - r(sum)
	}
	else {
		quietly clogit RR3 RR5-RR`=4+`P'', group(RR1)
		local ll = e(ll)
	}
	matrix b = e(b)
	matrix V = e(V)
	restore
	mata: sel = (GM :== "`model'"); gc = select(GC, sel); gs = select(GS, sel); gl = select(GL, sel)[1]
	mata: b = st_matrix("b"); V = st_matrix("V")
	if "`sub'" == "rate" mata: b = b[cols(b)], b[1..cols(b)-1]; v = diagonal(V); v = v[rows(v)] \ v[1..rows(v)-1]
	else mata: v = diagonal(V)
	mata: st_local("dc", strofreal(max(abs(b' - gc))))
	mata: st_local("ds", strofreal(max(abs(sqrt(v) - gs))))
	mata: st_numscalar("__gl", gl)
	local dl = abs(`ll' - scalar(__gl))
	di as text "`model' (`sub'): max |coef diff| " %9.2e `dc' "  max |se diff| " %9.2e `ds' "  |ll diff| " %9.2e `dl'
	assert `dc' < 2e-4 & `ds' < 2e-4 & `dl' < 2e-3
	di as text "PASS `model' equals goldfish"
end
scalar __gl = 0

mata: WINX = J(1, 0, .)
mata: EFFX = ("dyad","0","identity","-1","0" \ "dyadXdiff","1","averaged_sum","-1","0" \ "dyadXego","1","centered","-1","0")
cmpmodel r1 rate
mata: EFFX = ("sizeXdiff","1","mean","-1","0" \ "sizeXego","1","normalized","-1","0" \ "size","0","identity","-1","0")
cmpmodel r2 rate
mata: WINX = 60
mata: EFFX = ("inertia","0","mean","-1","0" \ "inertia","0","proportion","-1","1" \ "ego","1","centered","1","0")
cmpmodel r3 rate
mata: WINX = J(1, 0, .)
mata: EFFX = ("dyadXdiff","4","max","-1","0" \ "dyadXego","1","identity","-1","0" \ "sizeXdiff","4","min","-1","0" \ "sizeXego","4","squared","-1","0")
cmpmodel r4 rate
mata: EFFX = ("dyadXdiff","1","min","-1","0" \ "sizeXdiff","1","mean","-1","0" \ "sizeXdiff","4","max","-1","0" \ "inertia","0","count","-1","0" \ "inertia","0","presence","-1","0")
cmpmodel r5 rate
mata: EFFX = ("dyadXego","4","squared","-1","0" \ "sizeXego","1","centered","-1","0" \ "sizeXdiff","1","averaged_sum","-1","0" \ "dyad","0","identity","-1","0")
cmpmodel r6 rate
mata: WINX = (60, 120)
mata: EFFX = ("egopop","0","normalized","1","1" \ "alterpop","0","mean","-1","2" \ "egodeg","0","identity","-1","1")
cmpmodel r7 rate
mata: WINX = J(1, 0, .)
mata: EFFX = ("dyadXdiff","1","averaged_sum","","0" \ "dyadXego","1","centered","","0" \ "size","0","identity","","0")
cmpmodel c1 choice
mata: EFFX = ("sizeXdiff","1","mean","","0" \ "sizeXego","1","normalized","","0" \ "same","2","proportion","","0")
cmpmodel c2 choice
mata: EFFX = ("dyadXdiff","4","max","","0" \ "dyadXego","1","identity","","0" \ "sizeXdiff","4","min","","0" \ "sizeXego","4","squared","","0")
cmpmodel c3 choice
mata: EFFX = ("dyadXdiff","1","min","","0" \ "sizeXdiff","1","mean","","0" \ "sizeXdiff","4","max","","0" \ "dyadXego","4","squared","","0" \ "sizeXego","1","centered","","0")
cmpmodel c4 choice
mata: EFFX = ("sizeXdiff","1","averaged_sum","","0" \ "dyadXego","1","normalized","","0" \ "dyad","0","","","0" \ "diff","1","averaged_sum","","0")
cmpmodel c5 choice
di as text "PASS all models equal goldfish"

* the command nwdynami with the new effects
capture program drop rcof
program define rcof
	args cmd eq rc
	capture `cmd'
	assert _rc == `rc'
end
set seed 20261208
clear
set obs 120
gen long a = ceil(runiform() * 9)
gen long b = ceil(runiform() * 9)
drop if a == b
gen double s = ceil(runiform() * 60)
gen double e = s + ceil(runiform() * 15)
frame create actors
frame actors {
	set obs 9
	gen double age = 20 + 3 * _n + mod(_n * 7, 5)
	gen byte gender = mod(_n, 2)
}
local base nodea(a) nodeb(b) start(s) end(e) actors(actors)
nwdynami, `base' submodel(rate) terms("dyad | dyadXdiff age | dyadXego age centered | sizeXdiff age mean | sizeXego age normalized | size")
assert e(k) == 7 & e(ll) < 0 & e(converged) == 1
local nm : colnames e(b)
assert "`nm'" == "dyad dyadXdiff_age dyadXego_age_centered sizeXdiff_age_mean sizeXego_age_normalized size Intercept"
nwdynami, `base' submodel(rate) terms("inertia count | inertia proportion window(20) | ego age centered 1")
assert e(k) == 4
nwdynami, `base' submodel(choice) terms("dyadXdiff age | dyadXego age centered | sizeXdiff age mean | sizeXego age squared | dyad")
assert e(k) == 5 & e(ll) < 0
* a joining-only version of a group effect has no variation: the model cannot be fitted
rcof "nwdynami, `base' submodel(rate) terms(dyadXdiff age 1)" == 0
* refusals
rcof "nwdynami, `base' submodel(choice) terms(dyadXdiff)" == 198
rcof "nwdynami, `base' submodel(choice) terms(dyadXdiff age max_squared)" == 198
rcof "nwdynami, `base' submodel(rate) terms(sizeXego age foo)" == 198
rcof "nwdynami, `base' submodel(rate) terms(dyad window(5))" == 198
rcof "nwdynami, `base' submodel(choice) terms(dyadXego nosuch)" == 111
* simulation reads the new effects
nwdynami, `base' submodel(rate) terms("intercept 1 | dyadXdiff age | sizeXego age centered | inertia window(10)")
nwdynami, `base' submodel(choice) terms("dyadXdiff age | sizeXdiff age | dyad")
nwdynamisim, nsim(2) frame(simg) seed(5)
frame simg: assert _N > 10
* a term that is collinear with the others (here inertia is the indicator of being in a group, as every actor in a group has interacted with all
* its members) is shown as omitted and the output says why; a model without such a term gets no note
tempfile __lg
capture log close __om
quietly log using "`__lg'", text replace name(__om)
nwdynami, `base' submodel(rate) terms("intercept 1 | inertia window(50)")
quietly log close __om
assert el(e(b), 1, 2) == 0 & el(e(V), 2, 2) == 0
local __found 0
tempname __fh
file open `__fh' using "`__lg'", read text
file read `__fh' __line
while r(eof) == 0 {
	if strpos(`"`macval(__line)'"', "left out") & strpos(`"`macval(__line)'"', "collinearity") local __found 1
	file read `__fh' __line
}
file close `__fh'
assert `__found' == 1
quietly log using "`__lg'", text replace name(__om)
nwdynami, `base' submodel(rate) terms("inertia window(50)")
quietly log close __om
local __found 0
file open `__fh' using "`__lg'", read text
file read `__fh' __line
while r(eof) == 0 {
	if strpos(`"`macval(__line)'"', "left out") local __found 1
	file read `__fh' __line
}
file close `__fh'
assert `__found' == 0
di as text "ALL OK test_nwdynami_gaps"
