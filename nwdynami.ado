*! version 1.14.0  12dec2026 nwdynami: dynamic network actor models for interaction groups (DyNAM-i)
* Copyright (C) 2026 Thomas U. Grund
* nwdynami is free software under the GNU General Public License, version 3 (file LICENSE). It follows the model "DyNAMi" of the R package
* goldfish (Hoffman, Block, Snijders and Stadtfeld 2020; James Hollway, Christoph Stadtfeld, Marion Hoffman, Alvaro Uzaheta and contributors; GPL (>= 3)).
capture program drop nwdynami
program define nwdynami, eclass
	version 14
	syntax [if] [in] , NODEA(varname numeric) NODEB(varname numeric) START(varname numeric) END(varname numeric) ///
		SUBmodel(string) TERMS(string) [ACTORS(name) N(integer 0) NOINTercept FRAme(name) REPLACE Level(cilevel) ]
	_nwdynam_libcheck
	local submodel = lower("`submodel'")
	if !inlist("`submodel'", "rate", "choice") {
		di as err "submodel() must be rate or choice"
		exit 198
	}
	if "`submodel'" == "choice" & "`nointercept'" != "" {
		di as err "nointercept applies to the rate sub-model only"
		exit 198
	}
	marksample touse
	quietly count if `touse'
	if r(N) == 0 error 2000
	quietly summarize `nodea' if `touse'
	local mx = r(max)
	local mn = r(min)
	quietly summarize `nodeb' if `touse'
	local mx = max(`mx', r(max))
	local mn = min(`mn', r(min))
	if `n' == 0 local n = `mx'
	if `mx' > `n' | `mn' < 1 {
		di as err "the actor numbers in nodea() and nodeb() must be integers from 1 to n (n() is `n')"
		exit 198
	}
	capture assert `nodea' == floor(`nodea') & `nodeb' == floor(`nodeb') if `touse'
	if _rc {
		di as err "the actor numbers in nodea() and nodeb() must be integers"
		exit 198
	}
	capture assert `nodea' != `nodeb' if `touse'
	if _rc {
		di as err "an interaction needs two different actors"
		exit 198
	}
	capture assert `start' < `end' if `touse'
	if _rc {
		di as err "every interaction needs start() < end()"
		exit 198
	}
	if `"`frame'"' != "" {
		capture confirm name `frame'
		if _rc {
			di as err "frame(): {bf:`frame'} is not a valid frame name"
			exit 198
		}
		capture confirm frame `frame'
		if !_rc & "`replace'" == "" {
			di as err "frame {bf:`frame'} already exists; use option {bf:replace}"
			exit 110
		}
	}
	tempname EFF REC ATT NETS EV OPP RR lab WIN B V
	local fr0 = c(frame)
	// the effects
	mata: __nwi_attnv = J(1, 0, ""); __nwi_netnv = J(1, 0, ""); `WIN' = J(1, 0, .); `lab' = J(0, 1, "")
	mata: `EFF' = dyi_parseterms(`"`terms'"', "`submodel'", __nwi_attnv, __nwi_netnv, `WIN', `lab')
	mata: st_local("__nwi_attn", invtokens(__nwi_attnv)); st_local("__nwi_netn", invtokens(__nwi_netnv))
	// actor attributes
	if "`__nwi_attn'" != "" {
		if "`actors'" == "" {
			di as err "the effects use the actor variables {bf:`__nwi_attn'}: give the frame with one row per actor in {bf:actors()}"
			mata: mata drop `EFF' __nwi_attnv __nwi_netnv `WIN' `lab'
			exit 198
		}
		capture frame `actors': confirm variable `__nwi_attn'
		if _rc {
			di as err "the variables {bf:`__nwi_attn'} must be in frame {bf:`actors'}"
			mata: mata drop `EFF' __nwi_attnv __nwi_netnv `WIN' `lab'
			exit 111
		}
		frame `actors': local __nwi_nact = _N
		if `__nwi_nact' != `n' {
			di as err "frame {bf:`actors'} has `__nwi_nact' rows but there are `n' actors (one row per actor, in the order of the actor numbers)"
			mata: mata drop `EFF' __nwi_attnv __nwi_netnv `WIN' `lab'
			exit 198
		}
		frame `actors': mata: `ATT' = st_data(., tokens("`__nwi_attn'"))
		mata: st_local("__nwi_hasmiss", strofreal(hasmissing(`ATT')))
		if `__nwi_hasmiss' {
			di as err "the actor variables must not have missing values"
			exit 416
		}
	}
	else mata: `ATT' = J(`n', 0, 0)
	// networks
	mata: `NETS' = J(`n', 0, 0)
	foreach nm of local __nwi_netn {
		_nwsyntax `nm', other(__nwi_net_) max(1)
		if `__nwi_net_nodes' != `n' {
			di as err "network {bf:`nm'} has `__nwi_net_nodes' actors but there are `n' actors"
			exit 198
		}
		mata: `NETS' = `NETS', (*(`__nwi_net_netobj'->get_matrix()) :> 0) :& (*(`__nwi_net_netobj'->get_matrix()) :!= .)
	}
	// the interactions and the events
	mata: `REC' = st_data(., ("`nodea'", "`nodeb'", "`start'", "`end'"), "`touse'")
	mata: `EV' = J(0, 6, .); `OPP' = J(0, `n', 0)
	mata: dyi_prep(`REC', `n', `EV', `OPP')
	mata: st_local("__nwi_nev", strofreal(rows(`EV')))
	mata: st_local("__nwi_njoin", strofreal(rows(`OPP')))
	mata: st_local("__nwi_ndep", strofreal(sum(`EV'[., 1] :== 1)))
	if "`frame'" != "" {
		capture frame drop `frame'
		frame create `frame'
		frame `frame' {
			quietly set obs `__nwi_nev'
			quietly generate byte type = .
			quietly generate double time = .
			quietly generate long actor = .
			quietly generate long group = .
			quietly generate int increment = .
			mata: st_store(., ("type", "time", "actor", "group", "increment"), `EV'[., 1..5])
			label define __nwi_type 1 "dependent" 2 "exogenous" 3 "past interaction"
			label values type __nwi_type
		}
	}
	// the statistics
	mata: `RR' = dyi_run("`submodel'", `EV'[., 1..5], `OPP', `ATT', `NETS', `EFF', `n', 5000, `WIN')
	mata: st_local("__nwi_nrow", strofreal(rows(`RR')))
	mata: st_local("__nwi_p", strofreal(rows(`EFF')))
	tempname tab
	frame create `tab'
	frame `tab' {
		quietly set obs `__nwi_nrow'
		forvalues k = 1/`__nwi_p' {
			quietly generate double _x`k' = .
		}
		quietly generate double _id = .
		quietly generate double _y = .
		quietly generate double _e = .
		quietly generate double _a = .
		mata: st_store(., "_id", `RR'[., 1]); st_store(., "_a", `RR'[., 2]); st_store(., "_y", `RR'[., 3]); st_store(., "_e", `RR'[., 4])
		forvalues k = 1/`__nwi_p' {
			mata: st_store(., "_x`k'", `RR'[., `=4 + `k''])
		}
		local xv ""
		forvalues k = 1/`__nwi_p' {
			local xv "`xv' _x`k'"
		}
		if "`submodel'" == "rate" {
			quietly generate double _lnexp = ln(max(_e, 1e-200))
			capture quietly poisson _y `xv', offset(_lnexp) `=cond("`nointercept'" != "", "noconstant", "")'
			local rc = _rc
		}
		else {
			capture quietly clogit _y `xv', group(_id)
			local rc = _rc
		}
		if `rc' == 0 {
			matrix `B' = e(b)
			matrix `V' = e(V)
			local ll = e(ll)
			local ndf = e(df_m)
			local conv = e(converged)
			if "`submodel'" == "rate" {
				quietly summarize _lnexp if _y == 1, meanonly
				local ll = `ll' - r(sum)
			}
			local nev = cond("`submodel'" == "rate", `__nwi_ndep', `__nwi_njoin')
		}
	}
	local fail = `rc'
	// the labels
	if `fail' == 0 {
		mata: st_local("__nwi_labs", invtokens(`lab''))
		local cn ""
		local k 0
		foreach l of local __nwi_labs {
			local ++k
			local l = substr("`l'", 1, 32)
			local cn `cn' `l'
		}
		local names ""
		if "`submodel'" == "rate" & "`nointercept'" == "" local cn `cn' Intercept
		matrix colnames `B' = `cn'
		matrix rownames `V' = `cn'
		matrix colnames `V' = `cn'
		matrix roweq `V' = ""
		matrix coleq `V' = ""
		matrix coleq `B' = ""
	}
	if !`fail' {
		mata: dyi_store_last("`submodel'", `EFF', `ATT', `NETS', `WIN', `n', st_matrix("`B'"), (min(`REC'[., 3]), max(`REC'[., 4])))
	}
	capture frame drop `tab'
	capture mata: mata drop `EFF' `REC' `ATT' `NETS' `EV' `OPP' `RR' `WIN' `lab' __nwi_attnv __nwi_netnv
	if `fail' exit `fail'
	ereturn post `B' `V', obs(`nev')
	ereturn local cmd "nwdynami"
	ereturn local submodel "`submodel'"
	ereturn local terms `"`terms'"'
	ereturn local title "DyNAM-i, `submodel' sub-model"
	ereturn scalar ll = `ll'
	ereturn scalar N_events = `nev'
	ereturn scalar n_actors = `n'
	ereturn scalar n_interactions = _N
	ereturn scalar k = `: colsof e(b)'   // `: colsof e()' and copies of e() matrices: under a caller of version 15 or older, colsof(e(b)) and el(e(V),..) stop with r(509)
	ereturn scalar df_m = `ndf'
	ereturn scalar converged = `conv'
	if "`submodel'" == "rate" ereturn scalar N_dep = `__nwi_ndep'
	di
	di as txt "DyNAM-i, `submodel' sub-model" _col(50) "Events: " as res `nev'
	di as txt "Actors: " as res `n' as txt _col(50) "Log likelihood: " as res %10.4f `ll'
	ereturn display, level(`level')
	// terms that Stata left out of the fit: say why
	tempname __nwi_bb __nwi_vv
	matrix `__nwi_bb' = e(b)
	matrix `__nwi_vv' = e(V)
	local __nwi_om ""
	local __nwi_cn : colnames `__nwi_bb'
	forvalues __nwi_k = 1/`: word count `__nwi_cn'' {
		if `__nwi_bb'[1, `__nwi_k'] == 0 & `__nwi_vv'[`__nwi_k', `__nwi_k'] == 0 local __nwi_om `__nwi_om' `: word `__nwi_k' of `__nwi_cn''
	}
	if "`__nwi_om'" != "" {
		di as txt "{p 0 6 2}Note: {bf:`__nwi_om'} left out (shown as omitted) because of collinearity: its statistic is a constant or can be written from the other terms and the intercept in these data. For example {bf:inertia} equals the indicator of being in a group when every actor has already interacted with all the members of the group they are in. The other estimates are those of the model without the term.{p_end}"
	}
	if "`frame'" != "" di as txt "Prepared events (dependent, exogenous, past interaction) in frame " as res "`frame'" as txt "."
end
