* test_nwdynam_simproc: nwdynamsim, the whole event process (waiting times, senders, receivers) from a rate model with intercept and a choice model
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'

clear
set seed 2718
set obs 1500
gen long snd = ceil(runiform() * 6)
gen long rcv = ceil(runiform() * 6)
replace rcv = mod(snd, 6) + 1 if rcv == snd
gen double t = 100 + _n * 0.7 + runiform() * 0.3
nwset snd rcv, eventtime(t) directed name(base) dropvars
quietly nwdynam base, submodel(rate) intercept indeg
matrix r0 = e(b)
quietly nwdynam base, submodel(choice) inertia recip
matrix c0 = e(b)

* errors
rcof "nwdynamsim, nsim(0) frame(s1)" == 198
nwdynamsim, nsim(2) frame(s1) seed(7)
assert r(N) == 1500
frame s1 {
	assert _N == 3000
	assert sender != receiver
	bysort rep (event): assert time > time[_n-1] if _n > 1
	tempfile one
	save `one'
}
nwdynamsim, nsim(2) frame(s1) seed(7) replace
frame s1 {
	cf _all using `one'
}
rcof "nwdynamsim, nsim(2) frame(s1) seed(7)" == 110

* recovery: refit on one simulated process of the same size
nwdynamsim, nsim(1) frame(s2) seed(11)
frame s2: nwset sender receiver, eventtime(time) directed name(simnet) dropvars
quietly nwdynam simnet, submodel(rate) intercept indeg
matrix r1 = e(b)
quietly nwdynam simnet, submodel(choice) inertia recip
matrix c1 = e(b)
foreach m in r c {
	forvalues j = 1/`=colsof(`m'0)' {
		di "`m'`j': fitted " `m'0[1,`j'] "  refit " `m'1[1,`j']
		assert abs(`m'0[1,`j'] - `m'1[1,`j']) < 0.5
	}
}
di as text "ALL OK test_nwdynam_simproc"
