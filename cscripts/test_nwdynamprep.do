* test_nwdynamprep: nwdynamprep (event table + actor table + covariate-change table) gives the same network, covariates and fit as the
* step-by-step preparation with nwset, a merge and nwset of the change events.
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
clear
set seed 4711
set obs 120
gen str2 snd = "a" + string(ceil(runiform() * 6))
gen str2 rcv = "a" + string(ceil(runiform() * 6))
replace rcv = "a" + string(mod(real(substr(snd, 2, .)), 6) + 1) if rcv == snd
gen double t = _n * 0.5 + 0.25 * floor(runiform() * 2)
sort t
tempfile ev
save `ev'
clear
set obs 6
gen str2 actor = "a" + string(_n)
gen double x = round(rnormal(), 0.01)
gen byte g = 1 + mod(_n, 3)
tempfile act
save `act'
clear
set obs 15
gen str2 actor = "a" + string(ceil(runiform() * 6))
gen double when = round(runiform() * 60 * 4) / 4
gen double newx = round(rnormal(), 0.01)
tempfile chg
save `chg'

* step by step
use `chg', clear
gen str2 actor2 = actor
nwset actor actor2 newx, eventtime(when) selfloop name(chg_x) dropvars
use `ev', clear
nwset snd rcv, eventtime(t) directed name(net) dropvars
rename _nwnode actor
merge 1:1 actor using `act', keep(match master) nogen
rename actor _nwnode
nwdynam net, submodel(rate) outdeg ego(x) change(x chg_x) intercept
matrix b1 = e(b)
scalar ll1 = e(ll)

* with nwdynamprep
nwclear
use `ev', clear
frame create actf
frame actf: use `act'
frame create chgf
frame chgf: use `chg'
nwdynamprep, sender(snd) receiver(rcv) time(t) name(net2) actors(actf actor) changes(chgf actor when newx x)
assert "`r(vars)'" == "x g"
assert "`r(change)'" == "x chg_x"
nwdynam net2, submodel(rate) outdeg ego(x) change(`r(change)') intercept
assert mreldif(e(b), b1) < 1e-10 & reldif(e(ll), ll1) < 1e-10
di as text "PASS: nwdynamprep agrees with the step-by-step preparation"

* without covariates; undirected; errors
nwclear
use `ev', clear
nwdynamprep, sender(snd) receiver(rcv) time(t) name(net3)
nwdynam net3, submodel(choice) inertia recip
use `ev', clear
rcof "nwdynamprep, sender(snd) receiver(rcv) time(t) name(net4) changes(chgf actor when newx)" == 198
use `ev', clear
rcof "nwdynamprep, sender(snd) receiver(rcv) time(t) name(net4) actors(nosuch actor)" == 111
di as text "ALL OK test_nwdynamprep"
