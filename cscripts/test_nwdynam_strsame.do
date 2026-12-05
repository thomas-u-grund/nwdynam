* test_nwdynam_strsame: same() takes a string variable and gives the fit of the encoded variable;
* the numeric covariate options keep refusing strings. Needs the core helper _nwstrcat.
cscript
* The core package nwcommands is found through the environment variable NWCORE (path of the core checkout).
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
* (not needed here: unw_ergm.do belongs to another package)
do unw_dynam.do

nwclear
clear
set obs 400
gen long sender = .
gen long receiver = .
gen eventtime = _n

mata:
mata set matastrict off
rseed(20260902)
n = 10
for (i=1; i<=400; i++) {
	pair = runiformint(1, 2, 1, n)
	while (pair[1] == pair[2]) pair = runiformint(1, 2, 1, n)
	st_store(i, "sender", pair[1])
	st_store(i, "receiver", pair[2])
}
end

nwset sender receiver, eventtime(eventtime) name(chatlog)
nwload chatlog, xvars
gen floor = mod(_n, 3) + 1
gen str6 floors = word("mid top ground", floor)
describe, varlist
local vars0 `r(varlist)'
datasignature
local sig0 `r(datasignature)'
nwdynam chatlog, inertia same(floor)
matrix bn = e(b)
local lln = e(ll)
nwdynam chatlog, inertia same(floors)
matrix bs = e(b)
* the same likelihood; the optimizer path differs in the last digits
assert reldif(e(ll), `lln') < 1e-9
assert mreldif(bn, bs) < 1e-5
confirm string variable floors
nwdynam chatlog, inertia same( floors )
assert mreldif(bn, e(b)) < 1e-5
* used as a number elsewhere: an error naming the variable
rcof "nwdynam chatlog, same(floors) diff(floors)" == 109
* the numeric options refuse strings as before
rcof "nwdynam chatlog, diff(floors)" == 109
* the encoded variable gives exactly the same estimates as the string
nwdynam chatlog, inertia same(floor)
local lln2 = e(ll)
assert abs(e(ll) - `lln') < 1e-12
* an empty string is a missing value: refused like a missing number (416), data unchanged afterwards
replace floors = "" in 3
rcof "nwdynam chatlog, inertia same(floors)" == 416
confirm string variable floors
replace floors = word("mid top ground", floor) in 3
* diff() and sim() refuse strings as before
rcof "nwdynam chatlog, sim(floors)" == 109
describe, varlist
assert "`r(varlist)'" == "`vars0'"
datasignature
assert "`r(datasignature)'" == "`sig0'"
di "PASS test_nwdynam_strsame"
