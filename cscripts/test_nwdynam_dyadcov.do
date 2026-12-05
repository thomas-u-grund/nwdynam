* test_nwdynam_dyadcov: a dyadic covariate that changes over time (event network with values) as tie(net, weighted) in netterms()
* Checked against a conditional logit on statistics that are computed here: the value of the dyad at the time of the event (the last
* change before the event; changes at the time of an event are seen by later events only).
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
mata: mata set matastrict off
mata:
real matrix xt_dyad(real matrix E, real matrix C, real scalar n, real scalar accumulate)
{
	real matrix A, D, L
	real scalar i, j, c, N, row, s, g0
	N = rows(E)
	A = J(n, n, 0)
	D = J(n, n, 0)
	L = J(N * (n - 1), 5, .)
	row = 0
	c = 1
	g0 = 1
	for (i = 1; i <= N; i++) {
		if (i > 1) if (E[i, 3] != E[i - 1, 3]) {
			g0 = i
		}
		/* state before the time of the event: the covariate changes strictly before it */
		while (c <= rows(C)) {
			if (C[c, 3] < E[i, 3]) {
				if (accumulate) D[C[c, 1], C[c, 2]] = D[C[c, 1], C[c, 2]] + C[c, 4]
				else D[C[c, 1], C[c, 2]] = C[c, 4]
				c++
			}
			else break
		}
		s = E[i, 1]
		for (j = 1; j <= n; j++) {
			if (j == s) continue
			row++
			L[row, .] = (i, j, (j == E[i, 2]), A[s, j], D[s, j])
		}
		/* the dependent network: events of a group of equal times are seen after the group */
		if (i == N) A[E[i, 1], E[i, 2]] = 1
		else if (E[i + 1, 3] != E[i, 3]) {
			for (j = g0; j <= i; j++) A[E[j, 1], E[j, 2]] = 1
		}
	}
	return(L)
}
end

clear
set seed 31415
set obs 90
gen long snd = ceil(runiform() * 6)
gen long rcv = ceil(runiform() * 6)
replace rcv = mod(snd, 6) + 1 if rcv == snd
gen double t = _n * 2 + runiform()
tempfile ev
save `ev'
* the covariate: 40 changes of dyad values at random times, replacing the value
clear
set obs 40
gen long a = ceil(runiform() * 6)
gen long b = ceil(runiform() * 6)
replace b = mod(a, 6) + 1 if b == a
gen double ct = runiform() * 180
gen double val = ceil(runiform() * 5)
tempfile cv
save `cv'
foreach acc in 0 1 {
	nwclear
	use `ev', clear
	nwset snd rcv, eventtime(t) directed name(dep) dropvars
	use `cv', clear
	nwset a b val, eventtime(ct) directed name(covn) dropvars
	if `acc' == 0 nwdynam dep, submodel(choice) inertia netterms(tie(covn, weighted)) replacenets(covn)
	else nwdynam dep, submodel(choice) inertia netterms(tie(covn, weighted))
	matrix bn = e(b)
	local ll = e(ll)
	use `ev', clear
	mata: E = st_data(., ("snd", "rcv", "t"))
	use `cv', clear
	mata: C = st_data(., ("a", "b", "ct", "val")); C = C[order(C[., 3], 1), .]
	mata: st_matrix("LONG", xt_dyad(E, C, 6, `acc'))
	clear
	svmat double LONG
	clogit LONG3 LONG4 LONG5, group(LONG1)
	matrix bi = e(b)
	assert mreldif(bn, bi) < 1e-5
	assert reldif(`ll', e(ll)) < 1e-8
	di as text "PASS dyad covariate, " cond(`acc', "values added (default)", "values replace (replacenets)")
}
rcof "nwdynam dep, submodel(choice) inertia replacenets(covn)" == 198
di as text "ALL OK test_nwdynam_dyadcov"
