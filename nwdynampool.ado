*! version 1.12.0 (unreleased) nwdynampool: prepare several event sequences for one pooled nwdynam fit
* Copyright (C) 2026 Thomas U. Grund
* nwdynampool is free software under the GNU General Public License, version 3 (file LICENSE).
capture program drop nwdynampool
program define nwdynampool
	version 14
	syntax varname(numeric) [if] [in] , SENDER(varname) RECEIVER(varname) TIME(varname numeric) [VALUE(varname numeric) GAP(real 1) FRAme(name) REPLACE]
	local seqvar `varlist'
	if `gap' <= 0 {
		di as err "gap() must be positive"
		exit 198
	}
	if "`frame'" == "" local frame pool
	capture confirm name `frame'
	if _rc {
		di as err "frame(): {bf:`frame'} is not a valid frame name"
		exit 198
	}
	foreach f in `frame' `frame'_comp `frame'_actors {
		capture confirm frame `f'
		if !_rc {
			if "`replace'" == "" {
				di as err "frame {bf:`f'} already exists; use option {bf:replace}"
				exit 110
			}
			if "`f'" == "`c(frame)'" {
				di as err "frame {bf:`f'} is the current frame"
				exit 198
			}
			frame drop `f'
		}
	}
	marksample touse, novarlist
	markout `touse' `seqvar' `sender' `receiver' `time', strok
	quietly count if `touse'
	if r(N) == 0 error 2000
	tempfile ev
	preserve
	quietly keep if `touse'
	tempvar sq s1 s2 t0 t1 off dur
	quietly egen long `sq' = group(`seqvar')
	quietly summarize `sq', meanonly
	local S = r(max)
	// the actors: one number per sequence and original actor
	capture confirm numeric variable `sender'
	local snum = (_rc == 0)
	tempvar so ro
	if `snum' {
		quietly generate double `so' = `sender'
		quietly generate double `ro' = `receiver'
	}
	else {
		quietly generate str244 `so' = `sender'
		quietly generate str244 `ro' = `receiver'
	}
	tempfile aa
	quietly {
		keep `sq' `so' `ro' `time' `seqvar' `value'
		save `ev'
		keep `sq' `so'
		rename `so' orig
		tempfile a1
		save `a1'
		use `ev', clear
		keep `sq' `ro'
		rename `ro' orig
		append using `a1'
		duplicates drop
		sort `sq' orig
		generate long actor = _n
		save `aa'
		use `ev', clear
		rename `so' orig
		merge m:1 `sq' orig using `aa', keepusing(actor) nogenerate
		rename actor sender
		rename orig sorig
		rename `ro' orig
		merge m:1 `sq' orig using `aa', keepusing(actor) nogenerate
		rename actor receiver
		rename orig rorig
		// shifted times: each sequence starts when the previous one has ended plus the gap
		bysort `sq': egen double `t0' = min(`time')
		bysort `sq': egen double `t1' = max(`time')
		generate double `dur' = `t1' - `t0'
		sort `sq'
		by `sq': generate double `off' = `dur'[1] if _n == 1
		by `sq': replace `off' = `off'[1]
		// cumulative offset: sum of (duration + gap) of the earlier sequences
		tempname M
		matrix `M' = J(`S', 2, 0)
		forvalues k = 1/`S' {
			summarize `dur' if `sq' == `k', meanonly
			matrix `M'[`k', 1] = r(mean)
		}
		generate double stime = .
		generate double __start = .
		local acc 0
		forvalues k = 1/`S' {
			replace stime = `time' - `t0' + `acc' if `sq' == `k'
			replace __start = `acc' if `sq' == `k'
			local acc = `acc' + `=`M'[`k', 1]' + `gap'
		}
		rename `seqvar' seq
		keep sender receiver stime seq sorig rorig __start `value'
		rename stime time
		sort time sender receiver
		tempfile evout
		save `evout'
		// the composition events: absent before everything, present during the sequence, absent after it
		use `aa', clear
		generate double __s = .
		save `aa', replace
		use `evout', clear
		collapse (min) tmin = time (max) tmax = time, by(seq)
		generate long `sq' = _n
		tempfile bounds
		save `bounds'
		use `aa', clear
		drop __s
		merge m:1 `sq' using `bounds', nogenerate
		rename orig origid
		save `aa', replace
		generate double t_leave0 = -`gap'
		generate double t_join = tmin
		generate double t_leave1 = tmax + `gap' / 2
		tempfile comp0
		keep actor t_leave0 t_join t_leave1
		reshape long t_, i(actor) j(kind) string
		generate byte joined = (kind == "join")
		rename t_ time
		generate long actor2 = actor
		keep actor actor2 joined time
		sort time actor
		tempfile compout
		save `compout'
		use `aa', clear
		keep actor `sq' origid
		rename `sq' seqno
		tempfile actout
		save `actout'
	}
	restore
	frame create `frame'
	frame `frame' {
		quietly use `evout', clear
		drop __start
	}
	frame create `frame'_comp
	frame `frame'_comp {
		quietly use `compout', clear
	}
	frame create `frame'_actors
	frame `frame'_actors {
		quietly use `actout', clear
	}
	di as txt "Pooled " as res `S' as txt " sequences: " as res `=_N' as txt " events"
	di as txt "{p 2 2 2}Frames {bf:`frame'} (events: sender, receiver, time, seq), {bf:`frame'_comp} (joins and leaves: actor, actor2, joined, time) and {bf:`frame'_actors} (actor, seqno, origid). Declare the events and the changes with {help nwset} and fit with {cmd:nwdynam} {it:net}{cmd:, ... compchange(}{it:changenet}{cmd:)}.{p_end}"
end
