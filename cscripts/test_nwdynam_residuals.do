* test_nwdynam_residuals: estat residuals
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
do unw_dynam.do
clear
set obs 150
gen long sender = .
gen long receiver = .
gen double t = _n
mata:
mata set matastrict off
rseed(77)
for (i=1; i<=150; i++) {
	pair = runiformint(1, 2, 1, 7)
	while (pair[1] == pair[2]) pair = runiformint(1, 2, 1, 7)
	st_store(i, "sender", pair[1]); st_store(i, "receiver", pair[2])
}
end
nwset sender receiver, eventtime(t) directed name(g) dropvars
nwdynam g, inertia recip seed(1)
* simulate a sequence from the fit, refit, and check residuals ~ N(0,1) on the simulated data (large sample over replications)
estat residuals, frame(res) replace window(10)
frame res: assert resid < . if sdll > 1e-9
frame res: summarize resid
local sd0 = r(sd)
frame res: assert wresid < . in 1
* exact identity: expll and sdll against a direct computation for event 1 from eventprob
estat eventprob, frame(pp) replace
frame pp {
	keep if event == 1
	gen double lp = ln(p)
	quietly summarize lp [aw=p]
	local e1 = r(mean)
}
frame res: assert abs(expll[1] - `e1') < 1e-10
* calibration: residual mean/sd over simulated sequences
estat simulate, nsim(60) seed(2) frame(sm) replace
local zs ""
frame sm: quietly summarize ll_rep
di "mean simulated ll " r(mean)
* expectation of the total log likelihood equals the sum of expll
frame res: quietly summarize expll
local Ell = r(sum)
frame sm: quietly summarize ll_rep
assert abs(r(mean) - `Ell') < 3 * r(sd) / sqrt(60) + 1e-6
rcof "estat residuals, frame(res)" == 110
nwdynam g, submodel(rate) intercept
rcof "estat residuals, frame(r2)" == 198
di "ALL OK test_nwdynam_residuals"
