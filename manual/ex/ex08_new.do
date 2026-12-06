* Chapters 5, 6, 9, 12 and 14 to 16: total degree, decay, recency, case-control sampling, goldfish options, simulation, data preparation, pooled estimation, interaction groups
do setup.doh
* rating: a second event network with a value for every event (the value 1 to 4 is a rating that changes over time)
* rating: a second event network with a value for every event (a rating from 1 to 4 that changes over time); the events are prepared before the networks are made
quietly {
    nwwebuse manufacturing, nwclear
    keep if t < 5
    replace t = t + 0.001 * mod(_n, 7)
    gen double value = 1 + mod(_n, 4)
    keep if mod(_n, 3) == 0
    levelsof sender, local(a) clean
    levelsof receiver, local(b) clean
    local seen : list a | b
    tempfile rt
    save `rt'
    nwwebuse manufacturing_nodes, nwclear
    levelsof label, local(everyone) clean
    local without : list everyone - seen
    local ratingmiss
    foreach e of local without {
        local ratingmiss `ratingmiss',`e'
    }
    local ratingmiss = substr("`ratingmiss'", 2, .)
}
quietly nwwebuse manufacturing_nodes, nwclear
tempfile actors
quietly save `actors'
mkmail 5
*# nw_totaldeg
nwdynam mail, inertia recip totaldeg
*# nw_decay
nwdynam mail, inertia recip inertiadecay(1) indegdecay(1)
*# nw_recency
nwdynam mail, inertia recip recency(continue sendreceiver)
*# nw_recency_rate
nwdynam mail, submodel(rate) indeg recency(sendsender)
*# nw_controls
nwdynam mail, inertia recip indeg controls(20) seed(1)
*# nw_transform
nwdynam mail, weightedinertia recip indeg
nwdynam mail, weightedinertia recip indeg transform(weightedinertia sqrt)
*# nw_fix
nwdynam mail, inertia recip indeg fix(recip=0.5)
display "fixed: " e(fixed)
*# nw_score
nwdynam mail, inertia recip indeg scorefrom(3.8) scoreto(4.5)
*# nw_tertiusagg
nwload mail, xvars
gen long row = _n
gen label = _nwnode
quietly merge m:1 label using `actors', keep(master match) nogenerate
sort row
nwdynam mail, inertia tertius(level) tertiusagg(max)
*# nw_replace
quietly {
    use `rt', clear
    nwset sender receiver value, directed eventtime(t) name(rating)
    nwaddnodes rating, nodenames(`ratingmiss')
}
nwdynam mail, inertia recip netterms(tie(rating, weighted)) replacenets(rating)
*# nw_replace_incr
nwdynam mail, inertia recip netterms(tie(rating, weighted))
*# ps_simulate
nwdynam mail, inertia recip indeg
estat simulate, nsim(2) frame(simchoice) seed(1)
frame simchoice: list rep event sender receiver time in 1/5
*# ps_gof
estat gof, nsim(100) seed(1)
*# ps_residuals
estat residuals, frame(res)
frame res: summarize resid
estat residuals, frame(res2) window(1) replace
*# sm_process
nwdynam mail, submodel(rate) intercept indeg outdeg
estimates store ratefit
nwdynam mail, inertia recip indeg
nwdynamsim, nsim(20) frame(sim) seed(1)
return list
frame sim: summarize time
frame sim: list rep event sender receiver time in 1/4
*# sm_check
* the share of repeated pairs among the events, observed and simulated
nwdynam mail, inertia recip indeg
estat eventlik, frame(evl)
frame evl {
    bysort sender receiver (event): gen byte repeated = _n > 1
    summarize repeated
}
frame sim {
    bysort rep sender receiver (event): gen byte repeated = _n > 1
    summarize repeated
}
*# np_prep
clear
set seed 12
set obs 90
gen str3 from = "p" + string(ceil(runiform() * 6))
gen str3 to = "p" + string(ceil(runiform() * 6))
drop if from == to
gen double t = runiform() * 100
sort t
replace t = _n + t / 1000
frame create people
frame people {
    set obs 6
    gen str3 person = "p" + string(_n)
    gen byte dept = mod(_n, 2)
}
frame create moves
frame moves {
    set obs 2
    gen str3 person = "p" + string(_n)
    gen double when = 40 * _n
    gen byte newdept = 1 - mod(_n, 2)
}
nwdynamprep, sender(from) receiver(to) time(t) name(team1) actors(people person) changes(moves person when newdept dept)
return list
local ch `r(change)'
nwdynam team1, inertia recip same(dept) change(`ch')
*# np_pool
clear
set seed 5
set obs 150
gen team = ceil(_n / 50)
gen long from = ceil(runiform() * 5)
gen long to = ceil(runiform() * 5)
drop if from == to
bysort team: gen double t = _n + runiform() / 2
nwdynampool team, sender(from) receiver(to) time(t) frame(pp) replace
frame pp: nwset sender receiver, eventtime(time) directed name(pooled) dropvars
frame pp_comp: nwset actor actor2 joined, eventtime(time) selfloop name(chg) dropvars
nwdynam pooled, submodel(choice) inertia recip compchange(chg)
*# dy_data
clear
set seed 777
set obs 600
gen long a = ceil(runiform() * 8)
gen long b = ceil(runiform() * 8)
drop if a == b
gen double s = ceil(runiform() * 400)
gen double e = s + ceil(runiform() * 6)
frame create actors
frame actors {
    set obs 8
    gen double age = 20 + 3 * _n
    gen byte gender = mod(_n, 2)
}
list a b s e in 1/4
*# dy_rate
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(rate) actors(actors) terms("intercept 1 | ego age centered 1 | size -1")
*# dy_choice
nwdynami, nodea(a) nodeb(b) start(s) end(e) submodel(choice) actors(actors) terms("same gender | size | inertia window(30)")
*# dy_sim
nwdynamisim, nsim(2) frame(isim) seed(3)
return list
frame isim: list rep time actor kind group size in 1/6
frame isim_pairs: list in 1/4
