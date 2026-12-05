*! version 1.12.0 (unreleased) nwdynamisim: simulate groups of interaction from fitted nwdynami models (DyNAM-i)
* Copyright (C) 2026 Thomas U. Grund
* nwdynamisim is free software under the GNU General Public License, version 3 (file LICENSE).
capture program drop nwdynamisim
program define nwdynamisim, rclass
	version 14
	syntax , NSim(integer) FRAme(name) [START(real -9999999) END(real -9999999) SEED(integer -1) REPLACE]
	_nwdynam_libcheck
	if `nsim' < 1 | `nsim' > 10000 {
		di as err "nsim() must be between 1 and 10000"
		exit 198
	}
	capture confirm frame `frame'
	if !_rc {
		if "`replace'" == "" {
			di as err "frame {bf:`frame'} already exists; use option {bf:replace}"
			exit 110
		}
	}
	capture confirm frame `frame'_pairs
	if !_rc & "`replace'" == "" {
		di as err "frame {bf:`frame'_pairs} already exists; use option {bf:replace}"
		exit 110
	}
	if `seed' >= 0 set seed `seed'
	local t0 = cond(`start' == -9999999, ., `start')
	local t1 = cond(`end' == -9999999, ., `end')
	mata: __nwi_EVL = J(0, 6, .); __nwi_PRS = J(0, 5, .)
	capture noisily mata: dyi_simulate(`nsim', `t0', `t1', __nwi_EVL, __nwi_PRS)
	if _rc {
		local rc = _rc
		capture mata: mata drop __nwi_EVL __nwi_PRS
		exit `rc'
	}
	capture frame drop `frame'
	capture frame drop `frame'_pairs
	frame create `frame'
	frame `frame' {
		mata: st_addobs(rows(__nwi_EVL))
		quietly generate long rep = .
		quietly generate double time = .
		quietly generate long actor = .
		quietly generate byte kind = .
		quietly generate long group = .
		quietly generate long size = .
		mata: st_store(., ("rep", "time", "actor", "kind", "group", "size"), __nwi_EVL)
		label define __nwi_kind 1 "join" -1 "leave"
		label values kind __nwi_kind
	}
	frame create `frame'_pairs
	frame `frame'_pairs {
		mata: st_addobs(rows(__nwi_PRS))
		quietly generate long rep = .
		quietly generate long actor_a = .
		quietly generate long actor_b = .
		quietly generate double start = .
		quietly generate double end = .
		mata: st_store(., ("rep", "actor_a", "actor_b", "start", "end"), __nwi_PRS)
	}
	mata: st_numscalar("__nwi_ne", rows(__nwi_EVL)); st_numscalar("__nwi_np", rows(__nwi_PRS))
	capture mata: mata drop __nwi_EVL __nwi_PRS
	di as txt "Simulated " as res `nsim' as txt " processes: " as res scalar(__nwi_ne) as txt " joins and leaves in frame " as res "`frame'" as txt ", " as res scalar(__nwi_np) as txt " interactions of pairs in frame " as res "`frame'_pairs" as txt "."
	return scalar nsim = `nsim'
	return scalar events = scalar(__nwi_ne)
	return scalar pairs = scalar(__nwi_np)
	scalar drop __nwi_ne __nwi_np
end
