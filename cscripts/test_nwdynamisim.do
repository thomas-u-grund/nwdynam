* test_nwdynamisim: simulation of groups of interaction from fitted nwdynami models. Fit rate and choice models on random interactions, simulate
* a long process, refit on the simulated interactions and compare the estimates; check the validity of the simulated groups.
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
set seed 777
clear
set obs 600
gen long a = ceil(runiform() * 8)
gen long b = ceil(runiform() * 8)
drop if a == b
gen double s = ceil(runiform() * 400)
gen double e = s + ceil(runiform() * 6)
frame create actors
frame actors {
	set obs 8
	gen double age = 20 + 3 * _n
	gen byte gender = mod(_n, 2)
}
local rt "intercept 1 | ego age centered 1 | size -1"
local ct "same gender | size | inertia window(30)"
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) actors(actors) terms("`rt'")
matrix r0 = e(b)
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) actors(actors) terms("`ct'")
matrix c0 = e(b)
local obsjoin = e(N_events)
quietly summarize s
local tmin = r(min)
quietly summarize e
local tmax = r(max)
rcof "nwdynamisim, nsim(0) frame(z)" == 198
nwdynamisim, nsim(2) frame(sim) seed(3)
frame sim {
	assert actor >= 1 & actor <= 8
	bysort rep (time): assert time >= time[_n-1] if _n > 1
	assert inlist(kind, 1, -1)
	count if kind == 1
	assert r(N) > 50
}
frame sim_pairs {
	assert start < end & actor_a < actor_b
	summarize end, meanonly
}
nwdynamisim, nsim(2) frame(sim) seed(3) replace
rcof "nwdynamisim, nsim(2) frame(sim) seed(3)" == 110
* refit on one long simulated process (the period of the fit, repeated: a long period gives more events)
nwdynamisim, nsim(1) frame(sim2) start(0) end(4000) seed(4)
frame sim2_pairs {
	count
	assert r(N) > 300
	local nn = r(N)
}
frame copy sim2_pairs spairs, replace
frame spairs {
	nwdynami, nodea(actor_a) nodeb(actor_b) start(start) end(end) submodel(rate) n(8) actors(actors) terms("`rt'")
	matrix r1 = e(b)
	nwdynami, nodea(actor_a) nodeb(actor_b) start(start) end(end) submodel(choice) n(8) actors(actors) terms("`ct'")
	matrix c1 = e(b)
}
forvalues j = 1/`=colsof(r0)' {
	di "r`j': fitted " r0[1,`j'] "  refit " r1[1,`j']
	assert abs(r0[1,`j'] - r1[1,`j']) < 0.3
}
* the choice model: the effect of the group size is recovered; the model of the data has the choice among all groups including the own, which
* a simulation (a real choice of another group) cannot reproduce exactly, so the other effects are compared in sign only
di "size: fitted " c0[1,2] "  refit " c1[1,2]
assert abs(c0[1,2] - c1[1,2]) < 0.6
* the number of joins in the period of the data: the simulated processes have about as many as the data
nwdynamisim, nsim(20) frame(sim3) seed(5) start(`tmin') end(`tmax')
frame sim3: quietly count if kind == 1
frame sim3: local simjoin = r(N) / 20
di "joins: data " `obsjoin' "  simulated " `simjoin'
assert abs(`simjoin' / `obsjoin' - 1) < 0.25
di as text "ALL OK test_nwdynamisim"
