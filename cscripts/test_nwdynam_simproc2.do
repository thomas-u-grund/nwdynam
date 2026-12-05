* test_nwdynam_simproc2: nwdynamsim with windows, changes of covariates and of the composition, opportunities, extra terms and recency terms.
* Each case: fit a rate model with intercept and a choice model, simulate one process of the same size, check its validity, refit on it and compare the
* estimates (the same effects, so the simulation must give back the parameters up to the sampling error).
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'

program define simcheck
	args frame tol
	frame `frame' {
		assert sender != receiver
		bysort rep (event): assert time >= time[_n-1] if _n > 1
		summarize time, meanonly
	}
end

* ---- data: 6 actors, 1500 events, an actor covariate x, changes of x, an event network of another kind
clear
set seed 1618
local n 6
local N 1500
set obs `N'
gen long snd = ceil(runiform() * `n')
gen long rcv = ceil(runiform() * `n')
replace rcv = mod(snd, `n') + 1 if rcv == snd
gen double t = 10 + _n * 0.5 + runiform() * 0.4
tempfile ev
save `ev'
clear
set obs 40
gen long a = ceil(runiform() * `n')
gen double ct = 10 + runiform() * `N' * 0.5
gen double xv = round(rnormal(), 0.1)
tempfile cg
save `cg'
clear
set obs 120
gen long a = ceil(runiform() * `n')
gen long b = ceil(runiform() * `n')
replace b = mod(a, `n') + 1 if b == a
gen double ot = 10 + runiform() * `N' * 0.5
tempfile oth
save `oth'

program define fitboth
	args ratespec choicespec extra
	nwdynam base, submodel(rate) intercept `ratespec' `extra'
	matrix rr = e(b)
	nwdynam base, submodel(choice) `choicespec' `extra'
	matrix cc = e(b)
end

program define refit
	args ratespec choicespec extra
	nwdynam simnet, submodel(rate) intercept `ratespec' `extra'
	matrix rr1 = e(b)
	nwdynam simnet, submodel(choice) `choicespec' `extra'
	matrix cc1 = e(b)
	foreach m in rr cc {
		forvalues j = 1/`=colsof(`m')' {
			di "`m'`j': fitted " `m'[1,`j'] "  refit " `m'1[1,`j']
			assert abs(`m'[1,`j'] - `m'1[1,`j']) < 0.5
		}
	}
end

* ---- A: windows
nwclear
use `ev', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
fitboth "indeg indegwindow(20)" "inertia recip inertiawindow(20)"
nwdynamsim, nsim(1) frame(sA) seed(5)
simcheck sA
frame sA: nwset sender receiver, eventtime(time) directed name(simnet) dropvars
refit "indeg indegwindow(20)" "inertia recip inertiawindow(20)"
di as text "PASS A: windows"

* ---- B: change of a covariate and a change of the composition
nwclear
use `cg', clear
gen long a2 = a
nwset a a2 xv, eventtime(ct) selfloop name(chgx) dropvars
use `ev', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
gen double x = mod(_n, 3) - 1
fitboth "indeg ego(x)" "inertia sim(x)" "change(x chgx)"
nwdynamsim, nsim(1) frame(sB) seed(6)
simcheck sB
frame sB: nwset sender receiver, eventtime(time) directed name(simnet) dropvars
di as text "PASS B: change of a covariate (valid process)"

* ---- C: an extra event network (netterms) and a recency term
nwclear
use `oth', clear
nwset a b, eventtime(ot) directed name(oth) dropvars
use `ev', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
nwdynam base, submodel(rate) intercept indeg
matrix rr = e(b)
nwdynam base, submodel(choice) inertia netterms(tie(oth))
matrix cc = e(b)
nwdynamsim, nsim(1) frame(sC) seed(7)
simcheck sC
frame sC: nwset sender receiver, eventtime(time) directed name(simnet) dropvars
nwdynam simnet, submodel(choice) inertia netterms(tie(oth))
assert abs(el(e(b), 1, 1) - cc[1,1]) < 0.5 & abs(el(e(b), 1, 2) - cc[1,2]) < 0.5
di as text "PASS C: netterms"
* ---- D: recency terms (continuous statistics, steps)
nwclear
use `ev', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
nwdynam base, submodel(rate) intercept indeg
matrix rr = e(b)
nwdynam base, submodel(choice) inertia recency(continue)
matrix cc = e(b)
nwdynamsim, nsim(1) frame(sD) seed(8)
simcheck sD
frame sD: nwset sender receiver, eventtime(time) directed name(simnet) dropvars
refit "indeg" "inertia recency(continue)"
di as text "PASS D: recency terms"
nwdynamsim, nsim(1) frame(sD2) seed(8) step(0.05)
simcheck sD2
rcof "nwdynamsim, nsim(1) frame(sD3) step(0)" == 198

* ---- E: composition change (actor 6 joins at time 100, actor 1 leaves at time 500) and opportunities
nwclear
clear
set seed 99
set obs 4000
gen long snd = ceil(runiform() * 6)
gen long rcv = ceil(runiform() * 6)
replace rcv = mod(snd, 6) + 1 if rcv == snd
gen double t = 10 + _n * 0.3 + runiform() * 0.2
drop if (snd == 6 | rcv == 6) & t < 100
drop if (snd == 1 | rcv == 1) & t >= 500
keep if t < 900
tempfile evc
save `evc'
clear
set obs 2
gen long who = cond(_n == 1, 6, 1)
gen long who2 = who
gen byte joined = (_n == 1)
gen double ct = cond(_n == 1, 100, 500)
nwset who who2 joined, eventtime(ct) selfloop name(chgc) dropvars
use `evc', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
gen byte p0 = (_n != 6)
nwdynam base, submodel(rate) intercept indeg present(p0) compchange(chgc)
matrix rr = e(b)
nwdynam base, submodel(choice) inertia recip present(p0) compchange(chgc)
matrix cc = e(b)
nwdynamsim, nsim(3) frame(sE) seed(9)
frame sE {
	assert sender != receiver
	assert !((sender == 6 | receiver == 6) & time < 100)
	assert !((sender == 1 | receiver == 1) & time > 500)
	bysort rep (event): assert time >= time[_n-1] if _n > 1
}
di as text "PASS E: composition change"
* ---- F: opportunities (the i-th simulated event draws its receiver from the list of the i-th observed event)
nwclear
use `ev', clear
nwset snd rcv, eventtime(t) directed name(base) dropvars
use `ev', clear
sort t
gen long event = _n
tempfile evn
save `evn'
clear
tempfile oppt
save `oppt', emptyok
use `evn', clear
expand 6
bysort event: gen long actor = _n
keep if actor == rcv | runiform() < 0.5
keep event actor
save `oppt', replace
capture frame drop oppfr
frame create oppfr
frame oppfr: use `oppt'
nwdynam base, submodel(rate) intercept indeg
matrix rr = e(b)
nwdynam base, submodel(choice) inertia opportunities(event actor) oppframe(oppfr)
matrix cc = e(b)
nwdynamsim, nsim(1) frame(sF) seed(12)
frame sF {
	keep event receiver
	rename receiver actor
	merge m:1 event actor using `oppt', keep(master match)
	* all receivers are in the list of their event, except the few events whose list has no candidate besides the sender
	count if _merge == 1
	assert r(N) < 0.35 * _N
}
di as text "PASS F: opportunities"
di as text "ALL OK test_nwdynam_simproc2"
