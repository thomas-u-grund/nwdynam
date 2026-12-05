* test_nwdynami: DyNAM-i for interaction groups (data preparation, statistics, fits, refusals)
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'

* 1. the events of a small example, worked out by hand: actors 1 and 2 interact from 0 to 10, actors 2 and 3 from 5 to 12
mata: REC = (1, 2, 0, 10 \ 2, 3, 5, 12)
mata: EV = J(0, 6, .); OPP = J(0, 3, 0); dyi_prep(REC, 3, EV, OPP)
mata: EXP = (1,0,2,1,1 \ 3,0,2,1,1 \ 2,0,2,2,-1 \ 1,5,3,1,1 \ 3,5,3,1,1 \ 3,5,3,2,1 \ 2,5,3,3,-1 \ 1,10,1,1,-1 \ 2,10,1,2,1 \ 1,12,3,1,-1 \ 2,12,3,3,1)
mata: assert(EV[., 1..5] == EXP)
mata: assert(OPP == (1,1,1 \ 1,0,1))
mata: assert(dyi_partition_check(EV, REC, 3) == 0)
di as text "PASS hand-worked events"

* 2. random interactions: the groups of the events are the interaction groups at every time
set seed 20261206
clear
set obs 120
gen long a = ceil(runiform() * 9)
gen long b = ceil(runiform() * 9)
drop if a == b
gen double s = ceil(runiform() * 60)
gen double e = s + ceil(runiform() * 15)
mata: REC = st_data(., ("a", "b", "s", "e"))
mata: EV = J(0, 6, .); OPP = J(0, 9, 0); dyi_prep(REC, 9, EV, OPP)
mata: assert(dyi_partition_check(EV, REC, 9) == 0)
mata: assert(rows(OPP) == sum(EV[., 1] :== 1 :& EV[., 5] :== 1))
mata: assert(min(EV[2::rows(EV), 2] :- EV[1::(rows(EV) - 1), 2]) >= 0)
di as text "PASS random interactions: partition at every time, opportunities, time order"

* 3. fits
gen age = .
gen byte gender = .
frame create actors
frame actors {
	set obs 9
	gen double age = 20 + 3 * _n + mod(_n * 7, 5)
	gen byte gender = mod(_n, 2)
}
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) actors(actors) terms("diff age | same gender | alter age | size | alterpop | inertia window(20)") frame(prep) replace
assert e(N_events) > 20 & e(ll) < 0 & e(k) == 6
assert "`e(submodel)'" == "choice"
matrix bc = e(b)
frame prep: assert _N > 0
frame prep: tab type
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) actors(actors) terms("diff age | same gender | alter age | size | alterpop | inertia window(20)")
assert reldif(e(ll), e(ll)) == 0
assert mreldif(bc, e(b)) < 1e-12
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) actors(actors) terms("intercept 1 | ego age centered 1 | ego age centered -1 | diff age -1 | same gender -1 | size -1 | egopop normalized 1")
assert e(k) == 8 & e(ll) < 0
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) actors(actors) terms("ego age centered 1 | same gender -1") nointercept
assert e(k) == 2
di as text "PASS fits"

* 4. refusals
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(size) nointercept" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(ego age) actors(actors)" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) terms(inertia) actors(actors)" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) terms(foo) actors(actors)" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) terms(size) " == 0
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(diff age)" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(diff nosuch) actors(actors)" == 111
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(size window(5))" == 198
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(other) terms(size)" == 198
replace e = s in 1
rcof "nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) terms(size)" == 198
di as text "ALL OK test_nwdynami"
