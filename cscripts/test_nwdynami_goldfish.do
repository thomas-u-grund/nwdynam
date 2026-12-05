* test_nwdynami_goldfish: the DyNAM-i statistics and likelihoods against goldfish (needs R with goldfish; "not run" without)
* Runs dev/dynami_goldfish_export.R, which prepares the RFID data with goldfish's defineGroups_interaction and estimates a rate and a choice
* model; the same prepared events are then fitted with dyi_run() and Stata's poisson / clogit. Estimates and log likelihoods must agree.
cscript
capture program drop nwinstall
local nwcore : env NWCORE
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do unw_dynam.do
local out `"`c(tmpdir)'/nwdynami_gf"'
capture mkdir `"`out'"'
capture erase `"`out'/estimates.csv"'
quietly shell Rscript dev/dynami_goldfish_export.R "`out'" > /dev/null 2>&1
capture confirm file `"`out'/estimates.csv"'
if _rc {
	di as text "NOT RUN: R with the package goldfish is not available"
	exit 0
}
tempfile d1 e1 p1 o1
local trio "dependent.events exogenous.events interaction.updates"
local k 0
foreach nm of local trio {
	local ++k
	import delimited using `"`out'/`nm'.csv"', clear stringcols(2 3)
	gen typ = `k'
	replace sender = subinstr(sender, "Actor", "", .)
	replace receiver = subinstr(receiver, "Actor", "", .)
	replace receiver = subinstr(receiver, "Group", "", .)
	destring sender receiver, replace
	keep typ time sender receiver increment order
	save `"`out'/ev`k'.dta"', replace
}
use `"`out'/ev1.dta"', clear
append using `"`out'/ev2.dta"'
append using `"`out'/ev3.dta"'
sort order
mata: EV = st_data(., ("typ", "time", "sender", "receiver", "increment"))
import delimited using `"`out'/participants.csv"', clear
sort actor
mata: ATT = st_data(., ("age", "gender", "group", "level")); n = rows(ATT)
import delimited using `"`out'/known.csv"', clear
mata: K = st_data(., .); K = K[1::n, 1::n]
mata: lines = cat(st_local("out") + "/opp.txt"); OPP = J(rows(lines), n, 0)
mata: for (i = 1; i <= rows(lines); i++) OPP[i, strtoreal(tokens(lines[i]))] = J(1, cols(tokens(lines[i])), 1)
import delimited using `"`out'/estimates.csv"', clear
mata: GE = st_data(., "coef"); GL = st_data(., "ll"); GM = st_sdata(., "model")
* rate
mata: EFF = ("intercept","0","","1","0" \ "ego","1","centered","1","0" \ "ego","1","centered","-1","0" \ "diff","1","averaged_sum","-1","0" \ "diff","4","averaged_sum","-1","0" \ "same","2","proportion","-1","0" \ "same","3","proportion","-1","0" \ "tie","1","proportion","-1","0" \ "size","0","identity","-1","0" \ "egopop","0","normalized","1","0" \ "egopop","0","normalized","-1","0")
mata: RR = dyi_run("rate", EV, OPP, ATT, K, EFF, n, 5000, J(1, 0, .))
mata: st_matrix("RR", RR)
clear
svmat double RR
generate double lnexp = ln(max(RR4, 1e-200))
poisson RR3 RR5-RR15, offset(lnexp)
matrix b = e(b)
local llr = e(ll)
quietly summarize lnexp if RR3 == 1, meanonly
local llr = `llr' - r(sum)
mata: gr = select(GE, GM :== "rate")
mata: br = st_matrix("b"); br = br[12], br[1..11]
mata: assert(max(abs(br' - gr)) < 2e-4)
mata: assert(abs(`llr' - select(GL, GM :== "rate")[1]) < 2e-3)
di as text "PASS rate model equals goldfish (11 effects and the intercept)"
* choice
mata: EFF = ("diff","1","averaged_sum","","0" \ "diff","4","averaged_sum","","0" \ "same","2","proportion","","0" \ "same","3","proportion","","0" \ "alter","1","mean","","0" \ "tie","1","proportion","","0" \ "size","0","identity","","0" \ "alterpop","0","mean_normalized","","0" \ "inertia","0","mean","","1" \ "inertia","0","mean","","2")
mata: RR = dyi_run("choice", EV, OPP, ATT, K, EFF, n, 5000, (60, 300))
mata: st_matrix("RR", RR)
clear
svmat double RR
clogit RR3 RR5-RR14, group(RR1)
matrix b = e(b)
mata: gc = select(GE, GM :== "choice")
mata: assert(max(abs(st_matrix("b")' - gc)) < 2e-4)
mata: assert(abs(`=e(ll)' - select(GL, GM :== "choice")[1]) < 2e-3)
di as text "PASS choice model equals goldfish (10 effects, two windows)"
di as text "ALL OK test_nwdynami_goldfish"
