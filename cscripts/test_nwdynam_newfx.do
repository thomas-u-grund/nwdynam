* test_nwdynam_newfx: totaldeg, decay options and recency(): nwdynam against clogit with statistics computed here by plain loops
* (the choice sub-model is a conditional logit with one stratum per event; the rate sub-model one over all actors).
* Needs plugin protocol 6. Distinct times; 6 actors, 150 events (rseed 20261205).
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

local n 6
local N 150
clear
set obs `N'
gen long sender = .
gen long receiver = .
gen double t = _n
mata:
mata set matastrict off
rseed(20261205)
for (i=1; i<=150; i++) {
	// a skewed choice makes the statistics vary
	pair = runiformint(1, 2, 1, 6)
	if (runiform(1,1) < 0.4) pair[1] = 1
	if (runiform(1,1) < 0.3) pair[2] = 2
	while (pair[1] == pair[2]) pair = runiformint(1, 2, 1, 6)
	st_store(i, "sender", pair[1])
	st_store(i, "receiver", pair[2])
}
end
mata: E = st_data(., ("sender", "receiver", "t"))
nwset sender receiver, eventtime(t) directed name(g) dropvars

* statistics: one row per (event, candidate), computed from the events before the event
capture mata: mata drop xt_long()
mata:
mata set matastrict off
// kind: 1 choice (candidates j != sender), 2 rate (all actors are candidates, chosen = sender)
// columns: ev cand chosen totdeg dinertia drecip dindeg doutdeg rcont rss rsr rrs rrr
real matrix xt_long(real matrix E, real scalar n, real scalar kind, real scalar hl)
{
	N = rows(E)
	lam = ln(2) / hl
	R = J(0, 13, .)
	for (i = 1; i <= N; i++) {
		s = E[i,1]; r = E[i,2]; ti = E[i,3]
		A = J(n, n, 0)
		DI = J(n, n, 0)
		last = J(n, n, .)
		lsent = J(n, 1, .)
		lrecv = J(n, 1, .)
		for (e = 1; e < i; e++) {
			a = E[e,1]; b = E[e,2]
			A[a,b] = 1
			DI[a,b] = DI[a,b] + exp(-lam * (ti - E[e,3]))
			last[a,b] = E[e,3]; lsent[a] = E[e,3]; lrecv[b] = E[e,3]
		}
		for (j = 1; j <= n; j++) {
			if (kind == 1 & j == s) continue
			x = (kind == 1 ? j : j)    // the actor whose statistics enter: receiver j (choice) or sender j (rate)
			td = colsum(A)[x] + rowsum(A)[x]
			if (kind == 1) {
				di = DI[s,j]; dr = DI[j,s]
				di2 = colsum(DI)[j]; do2 = rowsum(DI)[j]
				rc = (last[s,j] < . ? 1 / (ti - last[s,j] + 1) : 0)
				rs1 = (lsent[s] < . ? 1 / (ti - lsent[s] + 1) : 0)
				rs2 = (lsent[j] < . ? 1 / (ti - lsent[j] + 1) : 0)
				rr1 = (lrecv[s] < . ? 1 / (ti - lrecv[s] + 1) : 0)
				rr2 = (lrecv[j] < . ? 1 / (ti - lrecv[j] + 1) : 0)
				R = R \ (i, j, (j == r), td, di, dr, di2, do2, rc, rs1, rs2, rr1, rr2)
			}
			else R = R \ (i, j, (j == s), td, ., ., ., ., ., (lsent[j] < . ? 1 / (ti - lsent[j] + 1) : 0), ., (lrecv[j] < . ? 1 / (ti - lrecv[j] + 1) : 0), .)
		}
	}
	return(R)
}
end

* compare one nwdynam fit with a clogit: names = column names of e(b), vars = clogit variables
capture program drop cmpfit
program cmpfit
	args tag names vars
	local nb : word count `names'
	matrix B = e(b)
	local ll = e(ll)
	quietly clogit chosen `vars', group(ev)
	forvalues k = 1/`nb' {
		local nm : word `k' of `names'
		local v : word `k' of `vars'
		local b1 = B[1, colnumb(B, "`nm'")]
		local b2 = _b[`v']
		assert reldif(`b1', `b2') < 1e-5
	}
	assert reldif(`ll', e(ll)) < 1e-8
	di as text "PASS `tag': nwdynam = clogit"
end

mata: R = xt_long(E, 6, 1, 3)
preserve
clear
mata: st_addobs(rows(R)); st_addvar("double", ("ev","cand","chosen","totdeg","dinertia","drecip","dindeg","doutdeg","rcont","rss","rsr","rrs","rrr")); st_store(., ., R)
tempfile L1
save `L1'
restore

* 1. totaldeg of the receiver
nwdynam g, totaldeg seed(1)
preserve
use `L1', clear
cmpfit "choice totaldeg" "totaldeg" "totdeg"
restore

* 2. decayed counts, half-life 3
nwdynam g, inertiadecay(3) recipdecay(3) indegdecay(3) outdegdecay(3) seed(1)
preserve
use `L1', clear
cmpfit "choice decay" "decayinertia_hl3 decayrecip_hl3 decayindeg_hl3 decayoutdeg_hl3" "dinertia drecip dindeg doutdeg"
restore

* 3. recency effects
nwdynam g, recency(continue sendreceiver receivereceiver) seed(1)
preserve
use `L1', clear
cmpfit "choice recency" "recencycontinue recencysendreceiver recencyreceivereceiver" "rcont rsr rrr"
restore

* 4. all together with netterms() spelling
nwdynam g, totaldeg recency(continue) netterms(decayinertia(g, halflife(3))) seed(1)
preserve
use `L1', clear
cmpfit "choice mix" "totaldeg recencycontinue decayinertia_hl3" "totdeg rcont dinertia"
restore

* 5. rate sub-model: total degree of the sender
mata: R2 = xt_long(E, 6, 2, 3)
nwdynam g, submodel(rate) totaldeg seed(1)
preserve
clear
mata: st_addobs(rows(R2)); st_addvar("double", ("ev","cand","chosen","totdeg","d1","d2","d3","d4","r1","r2","r3","r4","r5")); st_store(., ., R2)
cmpfit "rate totaldeg" "totaldeg" "totdeg"
restore

* 5b. rate sub-model: recency of the sender
nwdynam g, submodel(rate) totaldeg recency(sendsender receivesender) seed(1)
preserve
clear
mata: st_addobs(rows(R2)); st_addvar("double", ("ev","cand","chosen","totdeg","d1","d2","d3","d4","r1","rss","r3","rrs","r5")); st_store(., ., R2)
cmpfit "rate recency" "totaldeg recencysendsender recencyreceivesender" "totdeg rss rrs"
restore

* 6. what is refused
rcof "nwdynam g, submodel(rate) recency(continue)" == 198
rcof "nwdynam g, recency(sendsender)" == 198
rcof "nwdynam g, submodel(rate) intercept recency(sendsender)" == 198
rcof "nwdynam g, submodel(choice_coordination) totaldeg" == 198
rcof "nwdynam g, inertiadecay(0)" == 198
rcof "nwdynam g, recency(never)" == 198
rcof "nwdynam g, netterms(decayinertia(g))" == 198
rcof "nwdynam g, netterms(recencycontinue(g, window(3)))" == 198
di as text "ALL OK test_nwdynam_newfx"
