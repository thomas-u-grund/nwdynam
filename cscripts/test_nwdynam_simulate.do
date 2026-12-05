* test_nwdynam_simulate: estat simulate and estat gof (choice sub-model)
cscript
capture program drop nwinstall
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_dynam.do

clear
set obs 60
gen long sender = .
gen long receiver = .
gen double t = _n
mata:
mata set matastrict off
rseed(20261207)
for (i=1; i<=60; i++) {
	pair = runiformint(1, 2, 1, 6)
	if (runiform(1,1) < 0.4) pair[1] = 1
	if (runiform(1,1) < 0.3) pair[2] = 2
	while (pair[1] == pair[2]) pair = runiformint(1, 2, 1, 6)
	st_store(i, "sender", pair[1])
	st_store(i, "receiver", pair[2])
}
end
nwset sender receiver, eventtime(t) directed name(g) dropvars
nwload g, xvars
gen double cz = mod(_n * 7, 5)
gen cx = mod(_n, 2)

* 1. a model without history effects: the simulated receivers have the model probabilities of the events (exact in distribution)
nwdynam g, alter(cz) same(cx) seed(1)
estat eventprob, frame(pr) replace
estat simulate, nsim(20000) seed(3) frame(sim) replace
assert r(nsim) == 20000
frame pr: describe, short
frame pr: list in 1/3
frame sim: assert _N == 20000 * 60
frame sim {
	* observed share of each candidate for events 1, 20 and 60
	foreach ev in 1 20 60 {
		forvalues c = 1/6 {
			quietly count if event == `ev' & receiver == `c'
			local sh = r(N) / 20000
			frame pr: quietly summarize p if event == `ev' & actorid == `c'
			local pm = r(mean)
			if r(N) > 0 assert abs(`sh' - `pm') < 0.025
		}
	}
}
di as text "PASS simulate = model probabilities (no history effects)"

* 2. a model with history effects: the log probability of a simulated sequence equals the log likelihood of that sequence at the estimates
nwdynam g, inertia recip indeg totaldeg seed(1)
mata: ev = dynam_sim_events()
mata: ll = J(0, 1, .); R = dynam_sim_run(3, 12345, ll)
local fr0 = c(frame)
mata: st_framecurrent("__nwdynam_fit")
forvalues rp = 1/3 {
	mata: for (i = 1; i <= rows(ev); i++) st_store(44 + 5 * (i - 1), 1, R[`rp', i])
	mata: junk = dynam_post_run(0, 0)
	local lleval = real("`__nwdynam_ll'")
	mata: st_local("llsim", strofreal(ll[`rp'], "%25.17g"))
	assert reldif(`lleval', `llsim') < 1e-10
}
mata: st_framecurrent("`fr0'")
di as text "PASS simulate: log probability of the simulated sequence = evaluated likelihood"

* 3. gof
nwdynam g, inertia recip indeg seed(1)
estat gof, nsim(100) seed(5)
matrix G = r(gof)
assert rowsof(G) == 5 & colsof(G) == 5
forvalues k = 1/5 {
	assert G[`k', 1] < . & G[`k', 2] < . & G[`k', 4] > 0 & G[`k', 4] <= 1 & G[`k', 5] > 0 & G[`k', 5] <= 1
}
* reproducible with a seed
estat gof, nsim(100) seed(5)
assert mreldif(G, r(gof)) < 1e-12
di as text "PASS gof"

* 4. refused
nwdynam g, submodel(rate)
rcof "estat simulate, nsim(5) frame(x)" == 198
rcof "estat gof, nsim(50)" == 198
di as text "ALL OK test_nwdynam_simulate"
