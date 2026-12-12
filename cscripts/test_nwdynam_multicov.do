cscript

* Several variables in one covariate option: alter(x y), ego(x y), same(g h), diff(), sim(), tertius(): one effect per variable, each with
* its own coefficient (goldfish: the effect repeated with another variable). The coefficient of the first variable keeps the effect
* slot of the option, every further variable is a coefficient effect_variable behind the other effects.
*  1. goldfish 1.6.12 (dev/multicov, made by dev/dynam_multicov_crosscheck.R; the test needs no R): choice, rate, rate with intercept,
*     choice_coordination, change() with lists, windows, tertiusagg, two-mode; estimates, standard errors and ll to 1e-6
*     (choice_coordination 1e-5, its standard errors 10%)
*  2. identity: one variable per option gives the numbers of nwdynam 1.13.2 bit for bit (dev/multicov/identity_ref.dta)
*  3. consistency: order of the variables, fix() of a coefficient to 0 = the model without that variable, estat, nwdynamsim, oppframe,
*     controls, present, string variables in same()
*  4. error paths
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
capture adopath ++ `"`nwcore'/lib"'
adopath ++ `"`c(pwd)'"'
adopath ++ `"`c(pwd)'/lib"'
adopath ++ `"`c(pwd)'/lib/plugins/macos"'
global MCDIR `"`c(pwd)'/dev/multicov"'

* ---- 1. goldfish
quietly do dev/dynam_multicov_crosscheck.do
mcall
di as result "PASS: several variables per covariate option agree with goldfish"

* ---- 2. identity with the one-variable calls of nwdynam 1.13.2
quietly do dev/dynam_multicov_identity.do
mcid check

* ---- 3. consistency
capture program drop samecoef
program samecoef
	* samecoef b1 b2 names: the coefficients of the two fits agree by name
	args m1 m2 tol
	local nm : colnames `m1'
	foreach c of local nm {
		local d = abs(el(`m1', 1, colnumb(`m1', "`c'")) - el(`m2', 1, colnumb(`m2', "`c'")))
		if `d' > `tol' * (1 + abs(el(`m1', 1, colnumb(`m1', "`c'")))) {
			di as error "coefficient `c' differs: " el(`m1', 1, colnumb(`m1', "`c'")) " vs " el(`m2', 1, colnumb(`m2', "`c'"))
			exit 9
		}
	}
end

* the order of the variables in a list does not change the model
mcload m01 0 1
foreach spec in "submodel(choice) inertia alter(x y z)|alter(z x y)" "submodel(choice) inertia same(g h) sim(x)|same(h g)" ///
	"submodel(choice) inertia tertius(x y z)|tertius(z y x)" "submodel(choice) inertia tertius(x y) ignorerep(tertius)|tertius(y x)" ///
	"submodel(choice) inertia tertius(x y) tertiusagg(min)|tertius(y x)" "submodel(choice) inertia diff(x y z)|diff(y z x)" {
	gettoken a b : spec, parse("|")
	local b = substr("`b'", 2, .)
	local a2 = ustrregexra("`a'", "(alter|same|tertius|diff)\([^)]*\)", "`b'")
	quietly nwdynam net, `a'
	matrix m1 = e(b)
	local l1 = e(ll)
	quietly nwdynam net, `a2'
	matrix m2 = e(b)
	assert reldif(e(ll), `l1') < 1e-8
	samecoef m1 m2 1e-5
}
mcload m04 0 1
foreach spec in "submodel(rate) indeg ego(x y z)|ego(z x y)" "submodel(rate) indeg tertius(x y z)|tertius(y z x)" {
	gettoken a b : spec, parse("|")
	local b = substr("`b'", 2, .)
	local a2 = ustrregexra("`a'", "(ego|tertius)\([^)]*\)", "`b'")
	quietly nwdynam net, `a'
	matrix m1 = e(b)
	local l1 = e(ll)
	quietly nwdynam net, `a2'
	matrix m2 = e(b)
	assert reldif(e(ll), `l1') < 1e-8
	samecoef m1 m2 1e-5
}
mcload m05 0 1
quietly nwdynam net, submodel(rate) indeg ego(x y z) intercept
matrix m1 = e(b)
local l1 = e(ll)
quietly nwdynam net, submodel(rate) indeg ego(y z x) intercept
matrix m2 = e(b)
assert reldif(e(ll), `l1') < 1e-8
samecoef m1 m2 1e-5
mcload m06 0 0
quietly nwdynam net, submodel(choice_coordination) inertia alter(x y) same(g h)
matrix m1 = e(b)
local l1 = e(ll)
quietly nwdynam net, submodel(choice_coordination) inertia alter(y x) same(h g)
matrix m2 = e(b)
assert reldif(e(ll), `l1') < 1e-6
samecoef m1 m2 1e-4
di as result "PASS: the order of the variables of a list does not change the model (choice, rate, rate with intercept, coordination)"

* names and e(effects)
mcload m01 0 1
quietly nwdynam net, inertia same(g h) alter(x y)
assert "`e(effects)'" == "inertia same_g alter_x same_h alter_y"
assert "`: colnames e(b)'" == "inertia same_g alter_x same_h alter_y"
assert "`: rownames e(V)'" == "inertia same_g alter_x same_h alter_y"
quietly nwdynam net, inertia same(g) alter(x)
assert "`e(effects)'" == "inertia same alter"
di as result "PASS: coefficient names (a single variable keeps the plain name)"

* fix(): a coefficient fixed at 0 = the model without the variable (the others agree)
foreach spec in "submodel(choice) inertia alter(x y)|alter(x)|alter_y" "submodel(choice) inertia same(g h) alter(x)|same(g) alter(x)|same_h" ///
	"submodel(choice) inertia tertius(x y)|tertius(x)|tertius_y" "submodel(choice) inertia diff(x z) sim(y)|diff(x) sim(y)|diff_z" {
	tokenize `"`spec'"', parse("|")
	local full `1'
	local part `3'
	local fx `5'
	local red = ustrregexra("`full'", "(alter|same|tertius|diff|sim)\([^)]*\)", "")
	local red = ustrregexra("`red'", "\s+", " ")
	quietly nwdynam net, `red' `part'
	matrix m1 = e(b)
	local l1 = e(ll)
	quietly nwdynam net, `full' fix(`fx'=0)
	assert reldif(e(ll), `l1') < 1e-7
	matrix m2 = e(b)
	assert el(m2, 1, colnumb(m2, "`fx'")) == 0
	* the other coefficients in the same order (the names differ: a single variable keeps the plain name)
	local p = colnumb(m2, "`fx'")
	local j1 = 0
	forvalues j2 = 1/`=colsof(m2)' {
		if `j2' == `p' continue
		local ++j1
		assert abs(el(m1, 1, `j1') - el(m2, 1, `j2')) < 1e-5
	}
}
mcload m04 0 1
quietly nwdynam net, submodel(rate) indeg ego(x)
local l1 = e(ll)
quietly nwdynam net, submodel(rate) indeg ego(x y) fix(ego_y=0)
assert reldif(e(ll), `l1') < 1e-7
mcload m05 0 1
quietly nwdynam net, submodel(rate) indeg ego(x) intercept
local l1 = e(ll)
quietly nwdynam net, submodel(rate) indeg ego(x z) intercept fix(ego_z=0)
assert reldif(e(ll), `l1') < 1e-7
mcload m06 0 0
quietly nwdynam net, submodel(choice_coordination) inertia alter(x) tertius(y)
local l1 = e(ll)
quietly nwdynam net, submodel(choice_coordination) inertia alter(x z) tertius(y) fix(alter_z=0)
assert reldif(e(ll), `l1') < 1e-5
di as result "PASS: fix(effect_variable = 0) is the model without that variable (choice, rate, rate with intercept, coordination)"

* estat after a fit with lists; the log likelihoods of the events add up
mcload m01 0 1
quietly nwdynam net, inertia same(g h) alter(x y) tertius(x z)
estat ic
assert abs(r(aic) - (-2 * e(ll) + 2 * colsof(e(b)))) < 1e-9
estat eventlik, frame(mcev)
assert abs(r(ll_events) - e(ll)) < 1e-8
estat eventprob, frame(mcpr)
frame mcpr: collapse (sum) p, by(event)
frame mcpr: assert abs(p - 1) < 1e-12
frame drop mcev
frame drop mcpr
estat outliers, method(iqr) parameter(1) frame(mcol)
frame drop mcol
mcload m05 0 1
quietly nwdynam net, submodel(rate) indeg ego(x y z) intercept
estat eventlik, frame(mcev)
assert abs(r(ll_events) - e(ll)) < 1e-8
frame drop mcev
mcload m06 0 0
quietly nwdynam net, submodel(choice_coordination) inertia alter(x y) same(g h)
estat eventlik, frame(mcev)
assert abs(r(ll_events) - e(ll)) < 1e-8
frame drop mcev
di as result "PASS: estat ic / eventlik / eventprob / outliers after a fit with several variables"

* nwdynamsim: a rate model with intercept and a choice model, both with lists
mcload m05 0 1
quietly nwdynam net, submodel(rate) indeg ego(x y) intercept
quietly nwdynam net, submodel(choice) inertia alter(x y) same(g h)
capture frame drop mcsim
nwdynamsim, nsim(2) frame(mcsim) seed(7)
frame mcsim: assert _N > 0
frame drop mcsim
di as result "PASS: nwdynamsim after fits with several variables"

* simulation consistency of the plugin evaluation: the likelihood of the second fit equals the one of a fresh call (state is not shared)
quietly nwdynam net, inertia alter(x y z)
local l1 = e(ll)
quietly nwdynam net, inertia alter(x y z)
assert e(ll) == `l1'

* oppframe: every actor available at every event = the model without opportunities
mcload m01 0 1
quietly nwdynam net, inertia alter(x y) same(g h)
matrix m1 = e(b)
local l1 = e(ll)
local nev = e(N)
local nn = e(nodes)
capture frame drop oppf
frame create oppf
frame oppf {
	quietly set obs `=`nev' * `nn''
	generate long ev = ceil(_n / `nn')
	generate long act = mod(_n - 1, `nn') + 1
}
quietly nwdynam net, inertia alter(x y) same(g h) opportunities(ev act) oppframe(oppf)
assert reldif(e(ll), `l1') < 1e-8
matrix m2 = e(b)
samecoef m1 m2 1e-5
frame drop oppf
di as result "PASS: oppframe() with lists (all actors available = the model without opportunities)"

* controls(): reproducible with a seed, runs with lists
quietly nwdynam net, inertia alter(x y) controls(4) seed(11)
matrix m1 = e(b)
quietly nwdynam net, inertia alter(x y) controls(4) seed(11)
assert mreldif(m1, e(b)) == 0
assert "`: colnames e(b)'" == "inertia alter_x alter_y"
di as result "PASS: controls() with lists"

* present(): everybody present = no present()
quietly nwdynam net, inertia alter(x y)
local l1 = e(ll)
quietly nwdynam net, inertia alter(x y) present(pres)
assert reldif(e(ll), `l1') < 1e-12
di as result "PASS: present() with lists"

* string variable in a same() list: the model with the encoded variable
mcload m01 0 1
quietly generate str3 sg = "c" + string(g)
quietly nwdynam net, inertia same(sg h)
matrix m1 = e(b)
local l1 = e(ll)
assert "`: type sg'" == "str3"
quietly nwdynam net, inertia same(g h)
assert reldif(e(ll), `l1') < 1e-12
assert "`e(effects)'" == "inertia same_g same_h"
quietly nwdynam net, inertia same(h sg)
assert reldif(e(ll), `l1') < 1e-8
assert "`: type sg'" == "str3"
di as result "PASS: string variables in a same() list"

* change() with a variable that only an additional position uses, and a variable used by two options
mcload m07 0 1
quietly nwdynam net, inertia alter(x y) change(y chg_y)
assert "`e(effects)'" == "inertia alter_x alter_y"
matrix m1 = e(b)
quietly nwdynam net, inertia alter(x y) change(x chg_x y chg_y)
assert mreldif(m1, e(b)) > 1e-4
quietly nwdynam net, inertia alter(x y) same(g h) change(x chg_x y chg_y g chg_g h chg_h)
di as result "PASS: change() with lists (variables of any position)"

* composition change (present(), compchange()) and change() together with a list: the goldfish-verified cases of dev/comp with one more
* variable whose coefficient is fixed at 0 give the numbers of goldfish for the model without it (1e-6; coordination 1e-5)
global COMPDIR `"`c(pwd)'/dev/comp"'
quietly do dev/dynam_comp_crosscheck.do
capture program drop cmpfix
program cmpfix
	args id tol
	frame gf: quietly summarize estimate if case == "`id'" & term == "ll"
	local gll = r(mean)
	assert reldif(e(ll), `gll') < `tol'
	frame gf: generate long __rn = _n
	frame gf: quietly summarize __rn if case == "`id'" & term != "ll"
	frame gf: local r0 = r(min)
	frame gf: local kg = r(N)
	forvalues j = 1/`kg' {
		frame gf: local gb = estimate[`=`r0' + `j' - 1']
		assert abs(el(e(b), 1, `j') - `gb') / (1 + abs(`gb')) < `tol'
	}
	frame gf: drop __rn
	assert colsof(e(b)) == `kg' + 1
end
quietly runcase c07 choice "inertia alter(x y) change(x chg_x) fix(alter_y=0)" 1
cmpfix c07 1e-6
assert "`: colnames e(b)'" == "inertia alter_x alter_y"
quietly runcase c06 rate "indeg ego(x y) intercept change(x chg_x) fix(ego_y=0)" 1
cmpfix c06 1e-6
quietly runcase c05 choice_coordination "inertia sim(x) alter(x y) fix(alter_y=0)" 0
cmpfix c05 1e-5
quietly runcase c02 choice "inertia same(g y) alter(x) fix(same_y=0)" 1
cmpfix c02 1e-6
* the same cases with the new variable free: the fit runs, the events add up to the log likelihood
quietly runcase c07 choice "inertia alter(x y) change(x chg_x)" 1
estat eventlik, frame(mcev)
assert abs(r(ll_events) - e(ll)) < 1e-8
frame drop mcev
di as result "PASS: present(), compchange() and change() with lists (the goldfish-verified cases of dev/comp with a further variable at 0)"

* ---- 4. error paths
capture program drop rcof
program rcof
	args cmd rc
	capture `cmd'
	if _rc != `rc' {
		di as error "`cmd': expected r(`rc'), got r(" _rc ")"
		exit 9
	}
end
mcload m01 0 1
generate double xcopy = x
generate double xmiss = y
quietly replace xmiss = . in 3
generate str3 xs = "a"
* duplicates in a list
rcof "nwdynam net, inertia alter(x x)" 198
rcof "nwdynam net, inertia same(g h g)" 198
rcof "nwdynam net, inertia alter(x y x)" 198
* the same variable under two options is allowed
quietly nwdynam net, inertia alter(x y) diff(x)
assert "`e(effects)'" == "inertia diff_x alter_x alter_y" | "`e(effects)'" == "inertia diff alter_x alter_y"
* a missing value in a later variable, a string variable in an option other than same()
rcof "nwdynam net, inertia alter(x xmiss)" 416
rcof "nwdynam net, inertia alter(x xs)" 109
rcof "nwdynam net, inertia diff(x xs)" 109
rcof "nwdynam net, inertia same(xs) alter(xs)" 109
* a variable that does not exist
rcof "nwdynam net, inertia alter(x nosuchvar)" 111
* sub-model rules apply to every variable of the list
rcof "nwdynam net, inertia ego(x y)" 198
rcof "nwdynam net, submodel(rate) alter(x y)" 198
rcof "nwdynam net, submodel(rate) same(g h)" 198
rcof "nwdynam net, submodel(rate) diff(x y) indeg" 198
rcof "nwdynam net, submodel(choice_coordination) ego(x y)" 198
* window options and lists
rcof "nwdynam net, inertia tertius(x y) tertiuswindow(5)" 198
rcof "nwdynam net, inertia alter(x y) tertiuswindow(5)" 198
rcof "nwdynam net, inertia tertius(x y) tertiusagg(foo)" 198
* change(): a variable of a list, a variable that no option uses
rcof "nwdynam net, inertia alter(x y) change(z chg_x)" 198
rcof "nwdynam net, inertia alter(x y) change(x)" 198
* opportunities and covariate lists
rcof "nwdynam net, inertia alter(x y) opportunities(g h)" 198
* more than 24 additional variables
forvalues i = 1/26 {
	quietly generate double zz`i' = x * `i' + y
}
rcof "nwdynam net, inertia alter(zz1 zz2 zz3 zz4 zz5 zz6 zz7 zz8 zz9 zz10 zz11 zz12 zz13 zz14 zz15 zz16 zz17 zz18 zz19 zz20 zz21 zz22 zz23 zz24 zz25 zz26)" 198
* coefficient names cut at 32 characters that become equal
quietly generate double abcdefghijklmnopqrstuvwxyz_1 = x
quietly generate double abcdefghijklmnopqrstuvwxyz_2 = y
rcof "nwdynam net, inertia alter(abcdefghijklmnopqrstuvwxyz_1 abcdefghijklmnopqrstuvwxyz_2)" 198
di as result "PASS: error paths of lists (duplicates, missing values, string variables, sub-model rules, windows, change(), opportunities, limits, long names)"

* two-mode rules apply to every variable of a list
mcload t01 1 1
rcof "nwdynam net, inertia same(x y)" 198
rcof "nwdynam net, inertia diff(x y)" 198
rcof "nwdynam net, submodel(rate) tertius(x y)" 198
rcof "nwdynam net, inertia alter(x y) inertiawindow(5)" 198
quietly nwdynam net, inertia alter(x y)
assert "`e(effects)'" == "inertia alter_x alter_y"
di as result "PASS: two-mode rules for lists"

* ---- 5. the note which variable a one-variable covariate term stands for (names unchanged; e(covvars); output line; replay)
mcload m01 0 1
quietly nwdynam net, inertia same(g) alter(x)
assert "`e(effects)'" == "inertia same alter"
assert "`e(covvars)'" == "same=g alter=x"
tempfile nlog
quietly log using `"`nlog'"', text replace name(covnote)
nwdynam net, inertia same(g) alter(x)
estimates replay
quietly log close covnote
tempname fh
local found 0
file open `fh' using `"`nlog'"', read text
file read `fh' line
while r(eof) == 0 {
	if strpos(`"`line'"', "Covariate terms: same = g; alter = x.") local ++found
	file read `fh' line
}
file close `fh'
assert `found' == 2
* several variables: no note for that option, the note for the others; none at all without covariate options
quietly nwdynam net, inertia same(g h) alter(x)
assert "`e(covvars)'" == "alter=x"
quietly nwdynam net, inertia
assert "`e(covvars)'" == ""
* rate and choice_coordination
mcload m04 0 1
quietly nwdynam net, submodel(rate) indeg ego(x) tertius(x z)
assert "`e(covvars)'" == "ego=x"
di as result "PASS: covariate-term note (e(covvars), header line, replay)"
