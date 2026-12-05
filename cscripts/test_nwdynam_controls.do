* test_nwdynam_controls: case-control sampling of the risk set, controls(#) (choice sub-model)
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
set obs 200
gen long sender = .
gen long receiver = .
gen double t = _n
mata:
mata set matastrict off
rseed(20261206)
for (i=1; i<=200; i++) {
	pair = runiformint(1, 2, 1, 8)
	if (runiform(1,1) < 0.4) pair[1] = 1
	if (runiform(1,1) < 0.3) pair[2] = 2
	while (pair[1] == pair[2]) pair = runiformint(1, 2, 1, 8)
	st_store(i, "sender", pair[1])
	st_store(i, "receiver", pair[2])
}
E = st_data(., ("sender", "receiver", "t"))
end
nwset sender receiver, eventtime(t) directed name(g) dropvars

* 1. all other actors as controls = the full risk set
nwdynam g, inertia recip indeg seed(1)
matrix bfull = e(b)
local llfull = e(ll)
nwdynam g, inertia recip indeg controls(6) seed(1)
assert mreldif(bfull, e(b)) < 1e-9
assert reldif(`llfull', e(ll)) < 1e-9
assert e(controls) == 6
nwdynam g, inertia recip indeg controls(20) seed(1)
assert mreldif(bfull, e(b)) < 1e-9
di as text "PASS controls = all"

* 2. a sample of 2 controls: the sets have the realised receiver and 2 others, and the fit equals opportunities() with the same sets
set seed 7
mata: O = dynam_sample_opp(E, 8, 2)
mata: assert(all(rowsum(O) :== 3))
mata: ord = order((E[., 3], (1::rows(E))), (1, 2))
mata: for (i = 1; i <= 200; i++) assert(O[i, E[ord[i], 2]] == 1 & O[i, E[ord[i], 1]] == 0)
nwdynam g, inertia recip indeg controls(2) seed(7)
matrix bc = e(b)
local llc = e(ll)
frame create oppf
frame oppf {
	quietly {
		set obs 1
		gen long ev = .
		gen long act = .
		mata: idx = selectindex(vec(O') :== 1); st_addobs(rows(idx) - 1)
		mata: st_store(., "ev", ceil(idx :/ 8)); st_store(., "act", mod(idx :- 1, 8) :+ 1)
	}
}
nwdynam g, inertia recip indeg opportunities(ev act) oppframe(oppf) seed(7)
assert mreldif(bc, e(b)) < 1e-9
assert reldif(`llc', e(ll)) < 1e-9
assert mreldif(bc, bfull) > 1e-3
di as text "PASS controls = opportunities() of the same sets"

* 3. the sampled fit is close to the full fit (consistent, uniform sampling): within a few standard errors
nwdynam g, inertia recip indeg controls(3) seed(11)
matrix bs = e(b)
matrix Vs = e(V)
forvalues k = 1/3 {
	assert abs(bs[1, `k'] - bfull[1, `k']) < 4 * sqrt(Vs[`k', `k'])
}
di as text "PASS controls = estimates near the full fit"

* 4. refused
rcof "nwdynam g, submodel(rate) controls(2)" == 198
rcof "nwdynam g, controls(0)" == 198
rcof "nwdynam g, controls(x)" == 198
di as text "ALL OK test_nwdynam_controls"
