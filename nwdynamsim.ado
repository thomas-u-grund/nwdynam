*! version 1.12.0 (unreleased) nwdynamsim: simulate the whole event process (waiting times, senders, receivers) from fitted nwdynam models
* Copyright (C) 2026 Thomas U. Grund
* nwdynamsim is free software under the GNU General Public License, version 3 (file LICENSE).
capture program drop nwdynamsim
program define nwdynamsim, rclass
	version 14
	syntax , NSim(integer) FRAme(name) [SEED(integer -1) RATEPAR(name) CHOICEPAR(name) STEP(string) REPLACE]
	_nwdynam_libcheck
	foreach k in rate choice {
		capture confirm frame __nwdynam_last_`k'
		if _rc {
			di as err "{p 0 0 2}nwdynamsim needs a fitted rate model with {bf:intercept} and a fitted choice model of the same network: fit {bf:nwdynam, submodel(rate) intercept ...} and {bf:nwdynam, submodel(choice) ...} first (the last of each is used).{p_end}"
			exit 301
		}
	}
	if "`step'" != "" {
		capture confirm number `step'
		if _rc | real("`step'") <= 0 {
			di as err "step(): a positive time"
			exit 198
		}
	}
	if `nsim' < 1 | `nsim' > 100000 {
		di as err "nsim() must be between 1 and 100000"
		exit 198
	}
	capture confirm name `frame'
	if _rc {
		di as err "frame(): {bf:`frame'} is not a valid frame name"
		exit 198
	}
	capture confirm frame `frame'
	if !_rc {
		if "`replace'" == "" {
			di as err "frame {bf:`frame'} already exists; use option {bf:replace}"
			exit 110
		}
		if "`frame'" == "`c(frame)'" {
			di as err "frame(): {bf:`frame'} is the current frame"
			exit 198
		}
		frame drop `frame'
	}
	tempname tr tc
	if "`ratepar'" != "" matrix `tr' = `ratepar'
	else matrix `tr' = __nwdynam_theta_rate
	if "`choicepar'" != "" matrix `tc' = `choicepar'
	else matrix `tc' = __nwdynam_theta_choice
	if `seed' >= 0 set seed `seed'
	local sd = floor(runiform() * 2147483647)
	local fr = c(frame)
	tempname tab
	frame create `tab'
	capture noisily {
		mata: __nwdynam_pp = dynam_sim_proc(`nsim', `sd', st_matrix("`tr'"), st_matrix("`tc'"), `=cond("`step'" == "", ".", "`step'")')
		mata: st_local("__nN", strofreal(cols(__nwdynam_pp) / 3))
		frame `tab' {
			mata: st_addobs(`nsim' * `__nN')
			mata: (void) st_addvar("long", ("rep", "event", "sender", "receiver")); (void) st_addvar("double", "time")
			mata: __nwdynam_ix = (1::(`nsim' * `__nN'))
			mata: st_store(., "rep", ceil(__nwdynam_ix :/ `__nN'))
			mata: st_store(., "event", mod(__nwdynam_ix :- 1, `__nN') :+ 1)
			mata: st_store(., "sender", vec(__nwdynam_pp[., 1..`__nN']'))
			mata: st_store(., "receiver", vec(__nwdynam_pp[., (`__nN' + 1)..(2 * `__nN')]'))
			mata: st_store(., "time", vec(__nwdynam_pp[., (2 * `__nN' + 1)..(3 * `__nN')]'))
		}
	}
	local rc = _rc
	capture mata: mata drop __nwdynam_pp __nwdynam_ix
	capture frame change `fr'
	if `rc' {
		capture frame drop `tab'
		exit `rc'
	}
	frame copy `tab' `frame'
	capture frame drop `tab'
	di as txt "Simulated " as res `nsim' as txt " event processes of " as res `__nN' as txt " events each (sender, receiver and time) in frame " as res "`frame'" as txt "."
	return scalar nsim = `nsim'
	return scalar N = `__nN'
	return local frame "`frame'"
end
