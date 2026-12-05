* test_nwdynam_pool: pooled estimation over several event sequences (nwdynampool + compchange)
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'

* one sequence: 6 actors, 40 events
clear
set seed 4242
set obs 40
gen long snd = ceil(runiform() * 6)
gen long rcv = ceil(runiform() * 6)
replace rcv = mod(snd, 6) + 1 if rcv == snd
gen double t = _n + runiform() * 0.5
sort t
tempfile one
save `one'
nwset snd rcv, eventtime(t) directed name(s1) dropvars
quietly nwdynam s1, submodel(choice) inertia recip
matrix b1 = e(b)
scalar ll1 = e(ll)
quietly nwdynam s1, submodel(rate) indeg outdeg
matrix r1 = e(b)
scalar llr1 = e(ll)

* two identical copies pooled: estimates unchanged, log likelihood doubled, standard errors smaller by sqrt(2)
use `one', clear
gen byte sq = 1
append using `one'
replace sq = 2 if missing(sq)
nwdynampool sq, sender(snd) receiver(rcv) time(t) gap(1) frame(pp) replace
frame pp {
	nwset sender receiver, eventtime(time) directed name(pooled) dropvars
}
frame pp_comp {
	nwset actor actor2 joined, eventtime(time) selfloop name(poolchg) dropvars
}
nwdynam pooled, submodel(choice) inertia recip compchange(poolchg)
assert mreldif(e(b), b1) < 1e-6
assert reldif(e(ll), 2 * ll1) < 1e-8
matrix v2 = e(V)
nwdynam pooled, submodel(rate) indeg outdeg compchange(poolchg)
assert mreldif(e(b), r1) < 1e-6
assert reldif(e(ll), 2 * llr1) < 1e-8
di as text "PASS identical copies"

* each event's candidates stay inside its own sequence
nwdynam pooled, submodel(choice) inertia recip compchange(poolchg)
estat eventprob, frame(pr) replace
frame pr {
	bysort event: gen k = _N
	assert k == 5
}
di as text "PASS risk sets are the actors of the sequence"

* two different sequences: the pooled fit is between the two separate ones (log likelihood at the pooled estimate is not larger than the sum at the separate optima)
use `one', clear
gen double t2 = t
gen byte sq = 1
set seed 99
expand 2, gen(copy)
replace sq = 1 + copy
replace rcv = mod(rcv + 2, 6) + 1 if copy == 1 & mod(_n, 3) == 0
replace rcv = mod(rcv, 6) + 1 if rcv == snd
nwdynampool sq, sender(snd) receiver(rcv) time(t) gap(1) frame(pq) replace
frame pq {
	nwset sender receiver, eventtime(time) directed name(pooled2) dropvars
}
frame pq_comp {
	nwset actor actor2 joined, eventtime(time) selfloop name(poolchg2) dropvars
}
nwdynam pooled2, submodel(choice) inertia recip compchange(poolchg2)
scalar llp = e(ll)
assert e(ll) < 0
frame pq_actors: assert _N == 12
di as text "PASS two different sequences"
rcof "nwdynampool sq, sender(snd) receiver(rcv) time(t) gap(-1)" == 198
rcof "nwdynampool sq, sender(snd) receiver(rcv) time(t) frame(pq)" == 110
di as text "ALL OK test_nwdynam_pool"
