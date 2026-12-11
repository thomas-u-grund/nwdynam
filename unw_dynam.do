/*
 * Copyright (C) 2026 Thomas U. Grund
 * This file is part of nwdynam, a Stata package derived from the R package 'goldfish' (James Hollway, Christoph Stadtfeld, Marion Hoffman, Alvaro Uzaheta and contributors; GPL (>= 3)).
 * nwdynam is free software: you can redistribute it and/or modify it under the terms of the GNU General
 * Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
 * that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 * or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
 */
/*
	unw_dynam.do -- Mata part of nwdynam (Dynamic Network Actor Models, derived from the R package goldfish).

	Every fit runs in the compiled plugin native/dynam_sim.c: choice, rate, rate with intercept and choice_coordination, with
	their effects, windows, weighted effects, two-mode networks, opportunities() and tie(). This file prepares the event stream
	(DynamState: events sorted by time, simultaneous events grouped as in goldfish), writes the model into the plugin's data
	frame (class DynamNat), runs Mata's optimize() on the plugin evaluator and returns the estimates to the ado file. There is no
	Mata fallback: when the plugin is missing or too old the command stops (r(601), r(3495)).

	The Mata evaluators that carried the likelihoods before (verified against goldfish; the effect definitions and their history are
	documented there) are reference code of the test suite only: cscripts/ref_dynam_mata.do. The plugin is tested against them.
*/

capture mata: mata drop DynamState()
capture mata: mata drop dynam_sample_opp()
capture mata: mata drop dynam_sim_run()
capture mata: mata drop dynam_sim_proc()
capture mata: mata drop dynam_sim_events()
capture mata: mata drop dynam_sim_stats()
capture mata: mata drop dynam_node_rows()
capture mata: mata drop dynam_change_rows()
capture mata: mata drop dynam_comp_rows()
capture mata: mata drop dynam_check_presence()
capture mata: mata drop DynamNativePluginFilename()
capture mata: mata drop DynamNativePluginSubdir()
capture mata: mata drop DynamNativePluginPath()
capture mata: mata drop DynamNativeAvailable()
capture mata: mata drop DynamNat()
capture mata: mata drop DYNAM_PROTOCOL_NEEDED()
capture mata: mata drop dynam_nat_eval()
capture mata: mata drop dynam_nat_eval_nr()
capture mata: mata drop dynam_nat_eval_d1()
capture mata: mata drop dynam_nat_optimize()
capture mata: mata drop dynam_nat_optimize0()
capture mata: mata drop dynam_nat_warm()
capture mata: mata drop dynam_rateint_accept()
capture mata: mata drop dynam_rateint_newton()
capture mata: mata drop DynamFitUnit1()
capture mata: mata drop DynamFitRateUnit1()
capture mata: mata drop DynamChoiceFitMulti()
capture mata: mata drop DynamRateFitMulti()
capture mata: mata drop DynamRateInterceptFitMulti()







capture mata: mata drop DynamCoordFitMulti()
capture mata: mata drop dynam_parse_terms()
capture mata: mata drop dynam_xt_nets()
capture mata: mata drop dynam_xt_vars()
capture mata: mata drop dynam_xt_labels()
capture mata: mata drop dynam_xlayer()
capture mata: mata drop dynam_xblob()
capture mata: mata drop dynam_nx()
capture mata: mata drop dynam_nxc()
capture mata: mata drop dynam_fit_meta()
capture mata: mata drop dynam_post_run()
capture mata: mata drop dynam_post_ic()
capture mata: mata drop dynam_post_table()
capture mata: mata drop dynam_post_prob()
capture mata: mata drop dynam_post_rank()
capture mata: mata drop dynam_post_rate()
capture mata: mata drop dynam_post_series()
capture mata: mata drop dynam_post_plugin()
capture mata: mata drop dynam_fit_id()

mata:
mata set matastrict off


/*
	DynamState -- the sorted event stream. Deliberately simpler than
	unw_rem.do's own RemState (no cumulative degree accumulator
	matrices precomputed up front) - the choice sub-model's own three
	v1 effects are all functions of a single incrementally-maintained
	BINARY tie matrix (see dynam_choice_loglik_grad_unit1() below), not
	of raw per-actor event counts the way REM's NODSnd/NIDRec are, so
	there is nothing analogous to build_degree_accumulators() to
	precompute here.
*/
class DynamState {
	real matrix events     // nevents x 4: (sender, receiver, time, value), SORTED ascending by time; value 1 when the
	                       // network has no event values (as goldfish, the value is the increment of the tie)
	real scalar n          // number of actors
	real scalar nevents
	real colvector gfirst  // for each event: row of the first event of its group of equal times (its own row if sequential)
	real scalar sequential // 1 = events with equal times are processed one after another (old behaviour)
	real scalar ngroups    // number of distinct time groups
	real scalar nativevalued // 1 = the native kernel gets the event values (v5): some value is 0 or below

	void init()
}

/*
	dynam_node_rows(): for every node name, its row in the label column lab of the data (0 when absent, -1 when the
	label occurs more than once). Used by nwdynam.ado to match per-actor covariates to the actors by label.
*/
real colvector dynam_node_rows(string rowvector names, string colvector lab)
{
	transmorphic A
	real colvector pos
	real scalar k

	A = asarray_create("string", 1)
	for (k = 1; k <= rows(lab); k++) {
		if (asarray_contains(A, lab[k])) asarray(A, lab[k], -1)
		else asarray(A, lab[k], k)
	}
	pos = J(cols(names), 1, 0)
	for (k = 1; k <= cols(names); k++) {
		if (asarray_contains(A, names[k])) pos[k] = asarray(A, names[k])
	}
	return(pos)
}

/*
	dynam_change_rows(): the change events of one time-varying covariate as rows (covariate row, actor, time, new value), sorted by
	time (the row order of the event list breaks ties). ev = event list of the change network (id, id, time, value) with the
	actor ids of that network, chgnames = its node names, mainnames = the node names of the fitted network, init = the values
	at the start (one per actor of the fitted network), slots = the covariate rows (1..7) that use the variable. With
	increment = 1 the values are increments of the current value (goldfish: increment), else new values (replace). Stops with
	r(198) for an event whose sender is not its receiver, an actor that is not an actor of the fitted network or a missing value.
*/
real matrix dynam_change_rows(real matrix ev, string rowvector chgnames, string rowvector mainnames, real rowvector init,
		real scalar increment, real rowvector slots, string scalar netname, string scalar varname) {
	real colvector ord, pos
	real matrix e, out
	real rowvector cur
	real scalar k, a, v, q
	transmorphic A

	if (rows(ev) == 0) return(J(0, 4, 0))
	if (cols(ev) < 4) {
		errprintf("{p 0 0 2}nwdynam: change(): %s has no event values; declare it with a value variable ({bf:nwset id id value, eventtime(time)}): the value is the new value of %s (or its increment with option increment).{p_end}\n", netname, varname)
		exit(198)
	}
	A = asarray_create("string", 1)
	for (k = 1; k <= cols(mainnames); k++) asarray(A, mainnames[k], k)
	e = ev[., 1..4]
	ord = order((e[., 3], (1::rows(e))), (1, 2))
	e = e[ord, .]
	pos = J(rows(e), 1, 0)
	for (k = 1; k <= rows(e); k++) {
		if (e[k, 1] != e[k, 2]) {
			errprintf("{p 0 0 2}nwdynam: change(): an event of %s has sender %s and receiver %s; a change event names one actor (sender = receiver), for example {bf:nwset id id value, eventtime(time) selfloop}.{p_end}\n", netname, chgnames[e[k, 1]], chgnames[e[k, 2]])
			exit(198)
		}
		if (missing(e[k, 4])) {
			errprintf("{p 0 0 2}nwdynam: change(): an event of %s has a missing value.{p_end}\n", netname)
			exit(198)
		}
		if (!asarray_contains(A, chgnames[e[k, 1]])) {
			errprintf("{p 0 0 2}nwdynam: change(): actor %s of %s is not an actor of the fitted network (actors are matched by label).{p_end}\n", chgnames[e[k, 1]], netname)
			exit(198)
		}
		pos[k] = asarray(A, chgnames[e[k, 1]])
	}
	cur = init
	out = J(rows(e) * cols(slots), 4, .)
	for (k = 1; k <= rows(e); k++) {
		a = pos[k]
		v = (increment ? cur[a] + e[k, 4] : e[k, 4])
		cur[a] = v
		for (q = 1; q <= cols(slots); q++) out[(k - 1) * cols(slots) + q, .] = (slots[q], a, e[k, 3], v)
	}
	return(out)
}

/*
	dynam_comp_rows(): composition change. ev = event list of the composition network (id, id, time, value) with the actor ids of that
	network, chgnames = its node names, mainnames = node names of the fitted network, init = presence at the start (one 0/1 value
	per actor of the fitted network; empty = everybody is present), netname for messages. The value of an event is the new presence
	of the actor (1 = joins, 0 = leaves; goldfish: replace = TRUE / FALSE); sender = receiver. Returns rows (8, actor, time, value)
	sorted by time (the row order of the event list breaks ties) and, when init is given, rows (9, actor, ., value) for every actor.
	Stops with r(198) for an event whose sender is not its receiver, an actor that is not an actor of the fitted network, a missing
	value or a value other than 0 and 1.
*/
real matrix dynam_comp_rows(real matrix ev, string rowvector chgnames, string rowvector mainnames, real rowvector init,
		string scalar netname) {
	real colvector ord, pos
	real matrix e, out
	real scalar k, n
	transmorphic A

	n = cols(mainnames)
	out = J(0, 4, 0)
	if (cols(init) > 0) out = (J(n, 1, 9), (1::n), J(n, 1, .), init')
	if (rows(ev) == 0) return(out)
	if (cols(ev) < 4) {
		errprintf("{p 0 0 2}nwdynam: compchange(): %s has no event values; declare it with a value variable ({bf:nwset id id value, eventtime(time) selfloop}): 1 = the actor joins, 0 = the actor leaves.{p_end}\n", netname)
		exit(198)
	}
	A = asarray_create("string", 1)
	for (k = 1; k <= n; k++) asarray(A, mainnames[k], k)
	e = ev[., 1..4]
	ord = order((e[., 3], (1::rows(e))), (1, 2))
	e = e[ord, .]
	pos = J(rows(e), 1, 0)
	for (k = 1; k <= rows(e); k++) {
		if (e[k, 1] != e[k, 2]) {
			errprintf("{p 0 0 2}nwdynam: compchange(): an event of %s has sender %s and receiver %s; a composition change names one actor (sender = receiver), for example {bf:nwset id id value, eventtime(time) selfloop}.{p_end}\n", netname, chgnames[e[k, 1]], chgnames[e[k, 2]])
			exit(198)
		}
		if (missing(e[k, 4]) | (e[k, 4] != 0 & e[k, 4] != 1)) {
			errprintf("{p 0 0 2}nwdynam: compchange(): an event of %s has the value %s; the value must be 1 (the actor joins) or 0 (the actor leaves).{p_end}\n", netname, strofreal(e[k, 4]))
			exit(198)
		}
		if (!asarray_contains(A, chgnames[e[k, 1]])) {
			errprintf("{p 0 0 2}nwdynam: compchange(): actor %s of %s is not an actor of the fitted network (actors are matched by label).{p_end}\n", chgnames[e[k, 1]], netname)
			exit(198)
		}
		pos[k] = asarray(A, chgnames[e[k, 1]])
	}
	return(out \ (J(rows(e), 1, 8), pos, e[., 3], e[., 4]))
}

/*
	dynam_check_presence(): as goldfish, an event whose sender or receiver is absent at the time of the event is an error (the
	change events at the time of the event count: presence = the last change at or before that time). rows = the 8/9 rows of
	dynam_comp_rows(), events = the event list (sender, receiver, time, ...), names = actor names of the fitted network, chg = the
	change events of covariates (covariate row, actor, time, value; 0 x 4 when none): goldfish refuses a change event of an absent actor too.
*/
void dynam_check_presence(real matrix rows, real matrix events, string rowvector names, real matrix chg) {
	real colvector ord, pres
	real matrix pc, pin, e
	real scalar k, p, n, q
	
	n = cols(names)
	pres = J(n, 1, 1)
	pin = select(rows, rows[., 1] :== 9)
	if (rows(pin) > 0) pres[pin[., 2]] = pin[., 4]
	pc = select(rows, rows[., 1] :== 8)
	if (rows(pc) == 0 & all(pres)) return
	e = events[., 1..3]
	ord = order((e[., 3], (1::rows(e))), (1, 2))
	e = e[ord, .]
	p = 1
	for (k = 1; k <= rows(e); k++) {
		while (p <= rows(pc)) {
			if (pc[p, 3] > e[k, 3]) break
			pres[pc[p, 2]] = pc[p, 4]
			p++
		}
		if (!pres[e[k, 1]] | !pres[e[k, 2]]) {
			errprintf("{p 0 0 2}nwdynam: actor %s is not present at time %s but has an event (sender %s, receiver %s); events of an absent actor are not allowed - add its join before the event or remove the event.{p_end}\n", names[pres[e[k, 1]] ? e[k, 2] : e[k, 1]], strofreal(e[k, 3]), names[e[k, 1]], names[e[k, 2]])
			exit(198)
		}
	}
	// the change events of covariates (sorted by time already)
	pres = J(n, 1, 1)
	if (rows(pin) > 0) pres[pin[., 2]] = pin[., 4]
	p = 1
	for (k = 1; k <= rows(chg); k++) {
		if (chg[k, 1] > 7 & chg[k, 1] != 15 & chg[k, 1] < 101) continue
		while (p <= rows(pc)) {
			if (pc[p, 3] > chg[k, 3]) break
			pres[pc[p, 2]] = pc[p, 4]
			p++
		}
		if (!pres[chg[k, 2]]) {
			errprintf("{p 0 0 2}nwdynam: actor %s is not present at time %s but has a covariate change event (change()); a change event of an absent actor is not allowed - add its join before the change or remove the change.{p_end}\n", names[chg[k, 2]], strofreal(chg[k, 3]))
			exit(198)
		}
	}
}

void DynamState::init(real matrix rawevents, real scalar nn) {
	real colvector ord
	real scalar k

	// Matching unw_rem.do's own RemState::init() self-loop rejection -
	// DyNAM's choice sub-model risk set is defined over i != j
	// candidate receivers only (a sender cannot choose itself), so a
	// self-loop event has no well-defined receiver-set position and
	// must be rejected outright, not silently dropped.
	for (k=1; k<=rows(rawevents); k++) {
		if (rawevents[k,1] == rawevents[k,2]) {
			// the message goes through errprintf(): _error() fails with r(3300) on texts longer than about 110 characters
			errprintf("{p 0 0 2}nwdynam: event %s has sender == receiver (self-loop); DyNAM's choice sub-model is defined over i != j dyads only.{p_end}\n", strofreal(k))
			exit(3498)
		}
	}

	n = nn
	// get_eventlist() makes no ordering guarantee (see unw_rem.do's own
	// RemState::init() comment, verified there by reading
	// unw_core.do's nwattime_slice_event()) - the choice sub-model's
	// own incrementally-updated tie matrix requires chronological
	// order.
	// Events with the SAME time keep the order in which the network lists them: order() on the time column alone breaks
	// ties arbitrarily (it depends on the state of the random-number generator), so the same data gave different tie
	// histories and a different likelihood from run to run. The row number as second key makes the sort stable.
	ord = order((rawevents[.,3], (1::rows(rawevents))), (1, 2))
	events = rawevents[ord,.]
	nevents = rows(events)
	// column 4: the value of each event (an event list without values, from an older core, counts every event as 1)
	if (cols(events) < 4) events = (events[., 1..3], J(nevents, 1, 1))
	else events = events[., 1..4]
	// option sequential (scalar __nwdynam_sequential = 1): old behaviour, every event is its own group
	sequential = (st_numscalar("__nwdynam_sequential") == 1)
	gfirst = (1::nevents)
	if (!sequential) {
		for (k=2; k<=nevents; k++) {
			if (events[k,3] == events[k-1,3]) gfirst[k] = gfirst[k-1]
		}
	}
	ngroups = sum(gfirst :== (1::nevents))
	nativevalued = 0
}

/*
	Native (C) plugin dispatch (native/dynam_sim.c) - own dedicated
	functions, mirroring unw_ergm.do's own ErgmNative* pattern (a single
	plugin serving one command's own engine) rather than unw_core.do's
	shared NativeGraph* dispatcher (which serves several graph-algorithm
	commands sharing one plugin) - DyNAM is its own third/fourth engine,
	same "why a separate engine" reasoning the development notes already
	gives for keeping unw_dynam.do independent of unw_rem.do.

	UNLIKE ergm_mcmc.c/saom_sim.c (a full sampling/simulation loop lives
	entirely in C, called once per outer MCMC-step/ministep from Mata),
	dynam_sim.c accelerates only the log-likelihood/gradient EVALUATION
	at a given theta - Mata's own optimize() still drives the outer
	BFGS/Nelder-Mead loop unchanged (see dynam_sim.c's own header for
	why: reimplementing an optimizer in C is a real, avoidable risk this
	design does not need to take). `DynamNativeAvailable()` below
	follows the exact same "return 0, never error, caller falls back to
	Mata" contract as `ErgmNativeAvailable()`/`NativeGraphAvailable()`.

	TWO genuinely different lookup strategies are needed (harmonisation
	2026-09-02, the development notes), tried in order:
	 (1) `findfile()` on the platform-specific basename alone - what
	     actually finds the plugin after a real `net install`, which
	     flattens every package "f" line into
	     PLUS/<firstletter-of-basename>/<basename>, discarding any
	     declared subdirectory entirely (verified directly by installing
	     a real test package into a scratch PLUS directory). Distinct
	     per-platform basenames (macOS and Windows used to share the
	     bare "dynam_sim.plugin" name; only Unix had its own "_unix"
	     suffix) are exactly what let this same flat PLUS folder hold
	     all three platforms' binaries at once without collision.
	 (2) a manually-constructed path relative to nwdynam.ado's own
	     directory, `lib/plugins/<os>/<name>' - unreachable after a real
	     net install (per (1) above, since net install has no
	     subdirectory concept at all) but still needed for a raw git
	     checkout (`adopath ++ <repo-root>`, this project's own
	     dev-mode/regression-testing convention): `findfile()` does not
	     search subdirectories of a plain adopath entry (confirmed
	     directly - only PLUS's own single-letter-subfolder convention
	     gets that treatment), so the nested lib/plugins/<os>/ layout
	     the repo itself uses is invisible to strategy (1) alone.
*/
string scalar DynamNativePluginFilename(){
	string scalar os

	os = st_global("c(os)")
	// console Stata on macOS reports c(os) = "Unix"; c(machine_type) still starts with "Mac"
	if (os == "Unix" & substr(st_global("c(machine_type)"), 1, 3) == "Mac") os = "MacOSX"
	if (os == "Windows") return("dynam_sim_windows.plugin")
	if (os == "Unix") return("dynam_sim_unix.plugin")
	return("dynam_sim_macos.plugin")
}

string scalar DynamNativePluginSubdir(){
	string scalar os

	os = st_global("c(os)")
	// console Stata on macOS reports c(os) = "Unix"; c(machine_type) still starts with "Mac"
	if (os == "Unix" & substr(st_global("c(machine_type)"), 1, 3) == "Mac") os = "MacOSX"
	if (os == "Windows") return("windows")
	if (os == "Unix") return("unix")
	return("macos")
}

string scalar DynamNativePluginPath(){
	string scalar fname, found, full, dir, fn

	fname = DynamNativePluginFilename()
	found = findfile(fname)
	if (found != "") return(found)

	full = findfile("nwdynam.ado")
	if (full == "") return("")
	pathsplit(full, dir, fn)
	return(pathjoin(pathjoin(dir, "lib"),
		pathjoin("plugins", pathjoin(DynamNativePluginSubdir(), fname))))
}

real scalar DynamNativeAvailable(){
	string scalar p

	p = DynamNativePluginPath()
	if (p == "") return(0)
	return(fileexists(p))
}

/*
	Acceptance test for a Newton-Raphson fit of the with-intercept rate sub-model: at the optimum the Newton decrement
	g' (-H)^-1 g is zero, and optimize() may stop only after tolerances that round-off cannot meet at large log
	likelihoods (it then keeps taking "backed up" steps). A result is accepted when the decrement is below 1e-8, i.e.
	the log likelihood is within 1e-8 of its maximum.
*/
real scalar dynam_rateint_accept(transmorphic S_opt, real scalar errcode) {
	real rowvector g
	real matrix H, Hi

	if (errcode != 0 & errcode != 430) return(0)
	g = optimize_result_gradient(S_opt)
	H = optimize_result_Hessian(S_opt)
	if (missing(g) | missing(H)) return(0)
	Hi = invsym(-H)
	if (min(diagonal(Hi)) <= 0) return(0)
	return(g * Hi * g' < 1e-8)
}

/*
	Newton-Raphson on a concave log likelihood with analytic gradient and Hessian: the evaluator f has two argument
	slots a1, a2. optimize() gets close (and stops after a Newton decrement below 1e-11), but it only accepts a step
	that raises the log likelihood, which round-off defeats a few digits before the maximum (about 1e-8 in the
	parameters at a log likelihood of -100, worse at -400000). Explicit Newton steps, judged by the size of the gradient
	instead, then bring the gradient to round-off level. ok = 1 when a result was found; theta_hat, V (the inverse of
	minus the Hessian, i.e. the observed information as optimize_result_V_oim() would give it) and ll are then set.
*/
void dynam_rateint_newton(transmorphic f, real rowvector theta0, transmorphic a1, transmorphic a2,
		real rowvector theta_hat, real matrix V, real scalar ll, real scalar ok) {
	real rowvector t, tn, g, gn, d
	real matrix H, Hn, Hi
	real scalar y, yn, it, k, step, dec, good

	ok = 0
	t = theta0
	(*f)(2, t, a1, a2, y, g, H)
	if (missing(y) | missing(g) | missing(H)) return
	// damped Newton steps on the exact Hessian: a full step, halved until the log likelihood does not fall. The loop
	// ends when the Newton decrement g' (-H)^-1 g is below 1e-12, or 1e-13 times the size of the log likelihood where round-off
	// does not allow less (the log likelihood is then at its maximum to that precision);
	// optimize()'s own "nr" technique keeps backing up at round-off level without ever meeting its tolerances, which cost
	// up to a thousand evaluations on dense data.
	good = 0
	for (it = 1; it <= 100; it++) {
		Hi = invsym(-H)
		if (min(diagonal(Hi)) <= 0) return
		d = g * Hi
		dec = d * g'
		if (dec < max((1e-12, 1e-13 * abs(y)))) {
			good = 1
			break
		}
		step = 1
		for (k = 1; k <= 30; k++) {
			tn = t + step * d
			(*f)(2, tn, a1, a2, yn, gn, Hn)
			if (!missing(yn) & !missing(gn) & !missing(Hn)) {
				if (yn >= y) break
			}
			step = step / 2
		}
		if (k > 30) {
			// no step raises the log likelihood: only round-off is left when the decrement is already tiny
			good = (dec < 1e-8)
			break
		}
		t = tn
		y = yn
		g = gn
		H = Hn
	}
	if (!good) return
	// bring the gradient to round-off level: steps are taken while they reduce its norm
	for (it = 1; it <= 5; it++) {
		tn = t + g * invsym(-H)
		(*f)(2, tn, a1, a2, yn, gn, Hn)
		if (missing(yn) | missing(gn) | missing(Hn)) break
		if (sqrt(gn * gn') >= sqrt(g * g')) break
		t = tn
		y = yn
		g = gn
		H = Hn
	}
	V = invsym(-H)
	if (min(diagonal(V)) <= 0) return
	theta_hat = t
	ll = y
	ok = 1
}
/*
	NATIVE ENGINE. Every nwdynam fit runs in the compiled plugin (native/dynam_sim.c); there is no Mata fallback.
	class DynamNat writes the model (events, covariates, windows, masks) once per fit into the native frame
	__nwdynam_native (variable v1, "blob"; layout in the header of dynam_sim.c) and dynam_nat_eval() is the optimize()
	evaluator: one plugin call per evaluation, only theta travels (at full double precision), the result (log
	likelihood, gradient, Hessian) comes back in v2. Mata's optimize() drives the outer loop.

	The plugin must exist and speak the protocol of this package (DynamNat::open() asks it with code 99):
	  r(601)  the plugin file for this platform is not installed
	  r(3495) the installed plugin is too old for this version of nwdynam (a plugin file that cannot be loaded gets its own message)
	Both stop the command with a message; the Mata evaluators of the earlier versions survive only as reference code of
	the test suite (cscripts/ref_dynam_mata.do).
*/
class DynamNat {
	real scalar L        // length of the blob
	real scalar model    // 1 choice, 2 rate, 3 rate with intercept, 4 coordination
	real scalar Pt       // number of parameters
	real scalar isopen
	real scalar pluginver   // protocol number the compiled plugin reports
	string scalar origframe
	real matrix chg      // change events: (covariate row 1..7, or 15 = row 5 used by a windowed tertius only, actor, time, new value) of time-varying covariates, sorted by time;
	                     // rows with code 8 = composition change (8, actor, time, 1 joins / 0 leaves), code 9 = presence at the start
	                     // (9, actor, ., 0/1); unset = none

	void open()
	void close()
	void keep()
	void setup()
}

real scalar DYNAM_PROTOCOL_NEEDED() return(5)   // the oldest plugin protocol that runs a fit; fits that use totaldeg or the decay and recency terms need 6, those with the transformations square or cube 7, those with several variables in a covariate option 8

/* The system's message when the plugin file cannot be loaded (Stata prints it, e.g. "libc.so.6: version `GLIBC_2.38' not found"):
   the load is repeated with output into a scratch log. Returns "" when nothing could be read. */
string scalar DynamPluginLoadMsg(string scalar plugin)
{
	string scalar f, line, msg
	real scalar fh
	f = st_tempfilename()
	stata("capture log close __nwdynam_pl")
	stata("capture quietly log using " + char(34) + f + char(34) + ", text replace name(__nwdynam_pl)")
	stata("capture noisily program dynamnative, plugin using(" + char(34) + plugin + char(34) + ")")
	stata("capture log close __nwdynam_pl")
	msg = ""
	if (fileexists(f)) {
		fh = fopen(f, "r")
		while ((line = fget(fh)) != J(0, 0, "")) {
			line = strtrim(line)
			if (line == "" | substr(line, 1, 3) == "***" | strpos(line, "log:") == 1) continue
			if (strpos(line, "program dynamnative") > 0 | strpos(line, "capture") == 1 | strpos(line, "name:") == 1 | strpos(line, "opened on:") > 0) continue
			// a long log line is continued on the next line after "> "
			if (substr(line, 1, 2) == "> ") msg = msg + substr(line, 3)
			else msg = msg + (msg == "" ? "" : " ") + line
		}
		fclose(fh)
		unlink(f)
	}
	if (strlen(msg) > 300) msg = substr(msg, 1, 300)
	return(subinstr(subinstr(msg, "{", "("), "}", ")"))
}

void DynamNat::open() {
	string scalar p, fname, q, msg
	real scalar rc, junk, ver

	isopen = 0
	fname = DynamNativePluginFilename()
	p = DynamNativePluginPath()
	if (p == "" | !fileexists(p)) {
		errprintf("{p 0 0 2}nwdynam: the compiled plugin {bf:%s} was not found. nwdynam fits every model with this plugin and has no Mata fallback. Reinstall the package with {bf:net install nwdynam, replace} or compile the plugin on this computer with {bf:nwinstall, buildplugin(nwdynam)} (needs a C compiler: gcc and make on Linux; see https://nwcommands.org/nwdynam/install/).{p_end}\n", fname)
		exit(601)
	}
	origframe = st_framecurrent()
	stata("capture frame drop __nwdynam_native")
	stata("frame create __nwdynam_native")
	st_framecurrent("__nwdynam_native")
	isopen = 1
	st_addobs(4)
	junk = st_addvar("double", "v1")
	junk = st_addvar("double", "v2")
	q = char(34)
	stata("capture program drop dynamnative")
	stata("capture program dynamnative, plugin using(" + q + p + q + ")")
	if (st_numscalar("c(rc)") != 0 & st_numscalar("c(rc)") != 110) {
		msg = DynamPluginLoadMsg(p)
		close()
		errprintf("{p 0 0 2}nwdynam: the plugin file {bf:%s} exists but cannot be loaded on this computer%s. nwdynam fits every model with this plugin and has no Mata fallback. Compile the plugin on this computer with {bf:nwinstall, buildplugin(nwdynam)} (needs a C compiler: gcc and make on Linux; see https://nwcommands.org/nwdynam/install/).{p_end}\n", fname, (msg == "" ? "" : " (" + msg + ")"))
		exit(3495)
	}
	// the zeros after the code are for plugins of version 1, which read three numbers before they look at the code (and crash
	// on a shorter string); they answer 198 to code 99
	rc = _stata("plugin call dynamnative v1 v2, " + q + "99 0 0 0 0 0 0" + q, 1)
	ver = .
	if (rc == 0) ver = st_data(1, 2)
	if (rc != 0) ver = .
	pluginver = ver
	if (rc != 0 | !(ver == 5 | ver == 6 | ver == 7 | ver == 8)) {
		close()
		errprintf("{p 0 0 2}nwdynam: the installed plugin {bf:%s} is too old for this version of nwdynam. Update it with {bf:net install nwdynam, replace}, or compile the plugin on this computer with {bf:nwinstall, buildplugin(nwdynam)} (needs a C compiler: gcc and make on Linux; see https://nwcommands.org/nwdynam/install/).{p_end}\n", fname)
		exit(3495)
	}
}

void DynamNat::close() {
	if (isopen) {
		st_framecurrent(origframe)
		stata("capture frame drop __nwdynam_native")
		isopen = 0
	}
}

/*
	keep(): the fit succeeded; the frame with the blob stays as __nwdynam_fit (one fit at a time) for estat; bloblen and the model are
	written into the frame as characteristics
*/
void DynamNat::keep() {
	string scalar cur
	real scalar oc
	if (isopen) {
		cur = st_framecurrent()
		oc = 0
		if (st_frameexists("__nwdynam_fit")) {
			st_framecurrent("__nwdynam_fit")
			oc = strtoreal(st_global("_dta[fitcnt]"))
			if (missing(oc)) oc = 0
			st_framecurrent(cur)
		}
		st_global("_dta[fitcnt]", strofreal(oc + 1, "%12.0f"))
		st_global("_dta[bloblen]", strofreal(L, "%18.0f"))
		st_global("_dta[model]", strofreal(model))
		st_framecurrent(origframe)
		stata("capture frame drop __nwdynam_fit")
		stata("frame rename __nwdynam_native __nwdynam_fit")
		isopen = 0
	}
}

/*
	setup(): model 1 choice, 2 rate, 3 rate with intercept, 4 coordination. active = 0/1 vector of the effect slots,
	covmat = 7 x n covariate rows, win5 = windows (inertia, recip, indeg, outdeg, tertius), wgt4 = weighted flags (inertia, recip, indeg, outdeg), n1 = mode-1
	actors (0 = one-mode), oppmat (nevents x n or 0 x 0), tiemat (n x n or 0 x 0).
*/
void DynamNat::setup(real scalar model, pointer(class DynamState scalar) scalar pS, real rowvector active,
		real matrix covmat, real rowvector win5, real rowvector wgt4, real scalar n1, real matrix oppmat, real matrix tiemat) {
	real scalar nev, hasopp, hastie, M, nres, nchg, ncomp, hasinit
	real colvector gend, blob, pv, xb
	real rowvector hdr
	real scalar tstart0
	real matrix cvc, pc, pin
	real scalar nx, need, nxc
	real colvector xcb
	pointer scalar px

	if (cols(win5) == 4) win5 = (win5, 1e300)   // the window of tertius is optional
	this.model = model
	nev = (*pS).nevents
	M = cols(active)
	hasopp = (rows(oppmat) > 0)
	hastie = (rows(tiemat) > 0)
	gend = J(nev, 1, 1)
	if (nev > 1) gend[1::(nev-1)] = ((*pS).gfirst[2::nev] :== (2::nev))
	cvc = J(0, 4, 0); pc = J(0, 3, 0); pin = J(0, 2, 0)
	if (cols(chg) == 4 & rows(chg) > 0) {
		cvc = select(chg, (chg[., 1] :<= 7) :| (chg[., 1] :== 15) :| (chg[., 1] :>= 101))
		pc = select(chg, chg[., 1] :== 8)[., (2, 3, 4)]
		pin = select(chg, chg[., 1] :== 9)[., (2, 4)]
	}
	nchg = rows(cvc)
	ncomp = rows(pc)
	hasinit = (rows(pin) > 0)
	px = findexternal("__nwdynam_xblob")
	xb = J(0, 1, .)
	nx = 0
	if (px != NULL) {
		xb = (*px)
		nx = xb[2]
	}
	// additional covariate effects (several variables in one covariate option): kinds, values; written behind the rest of the blob, protocol 8
	px = findexternal("__nwdynam_covxblob")
	xcb = J(0, 1, .)
	nxc = 0
	if (px != NULL) {
		xcb = (*px)
		nxc = xcb[1]
		if (nxc < 1) nxc = 0
	}
	// protocol 6 only when a fit uses what plugins of protocol 5 cannot do (totaldeg, decay and recency terms), protocol 7 for the transformations square and cube; every other fit
	// keeps writing protocol 5, so an older plugin still runs it
	need = 5
	if ((model == 1 & M > 17) | ((model == 2 | model == 3) & M > 5) | st_numscalar("__nwdynam_xnew") == 1) need = 6
	if (max(wgt4) >= 4) need = 7
	if (nxc > 0) need = 8
	if (need > pluginver) {
		close()
		errprintf("{p 0 0 2}nwdynam: totaldeg, the decay and recency terms, the transformations square and cube and several variables in one covariate option need the newer compiled plugin of this version of nwdynam; the plugin installed for your platform is older. Reinstall the package with {bf:net install nwdynam, replace}.{p_end}\n")
		exit(3495)
	}
	tstart0 = st_numscalar("__nwdynam_tstart")
	if (rows(tstart0) == 0) tstart0 = -1e300
	else if (missing(tstart0)) tstart0 = -1e300
	hdr = (need, model, (*pS).n, nev, n1, M, hasopp, hastie, win5[1..4], wgt4, active, J(1, 20 - M, 0), nchg, ncomp, hasinit, win5[5], rows(xb), tstart0)
	blob = hdr' \ vec(((*pS).events, gend)')
	if (nchg > 0) blob = blob \ vec(cvc')
	if (ncomp > 0) blob = blob \ vec(pc')
	if (hasinit) {
		// presence at the start, one value per actor (actors without a row are present)
		pv = J((*pS).n, 1, 1)
		pv[pin[., 1]] = pin[., 2]
		blob = blob \ pv
	}
	blob = blob \ vec(covmat')
	if (hasopp) blob = blob \ vec(oppmat')
	if (hastie) blob = blob \ vec(tiemat')
	if (rows(xb) > 0) blob = blob \ xb
	if (nxc > 0) blob = blob \ xcb
	L = rows(blob)
	Pt = sum(active :!= 0) + nx + nxc + (model == 3)
	nres = 1 + Pt + Pt * Pt
	if (max((L, nres)) > st_nobs()) st_addobs(max((L, nres)) - st_nobs())
	st_store((1::L), 1, blob)
}

void dynam_nat_eval(real scalar todo, real rowvector theta, pointer(class DynamNat scalar) scalar pN,
		real scalar y, real rowvector g, real matrix H) {
	real scalar k, pt
	string scalar argstr
	real colvector res
	real rowvector fx, th

	pt = (*pN).Pt
	fx = st_matrix("__nwdynam_fix")
	th = theta
	if (rows(fx) > 0) {
		for (k = 1; k <= pt; k++) if (!missing(fx[k])) th[k] = fx[k]
	}
	argstr = "20 " + strofreal((*pN).L, "%18.0f") + " " + strofreal(min((todo, 2))) + " " + strofreal(pt)
	for (k = 1; k <= pt; k++) argstr = argstr + " " + strofreal(th[k], "%25.17g")
	stata("plugin call dynamnative v1 v2, " + char(34) + argstr + char(34))
	res = st_data((1::(1 + pt + (todo >= 2 ? pt * pt : 0))), 2)
	y = res[1]
	if (missing(y)) {
		if (todo >= 1) g = J(1, pt, .)
		if (todo >= 2) H = J(pt, pt, .)
		return
	}
	if (todo >= 1) g = res[2::(1 + pt)]'
	if (todo >= 2) H = rowshape(res[(2 + pt)::(1 + pt + pt * pt)], pt)
	// fixed parameters: no gradient, an identity block in the Hessian (the optimiser never moves them)
	if (rows(fx) > 0) {
		for (k = 1; k <= pt; k++) {
			if (missing(fx[k])) continue
			if (todo >= 1) g[k] = 0
			if (todo >= 2) {
				H[k, .] = J(1, pt, 0)
				H[., k] = J(pt, 1, 0)
				H[k, k] = -1
			}
		}
	}
}

// the same evaluator with the two argument slots of dynam_rateint_newton()
void dynam_nat_eval_nr(real scalar todo, real rowvector theta, pointer(class DynamNat scalar) scalar pN, transmorphic pAux,
		real scalar y, real rowvector g, real matrix H) {
	dynam_nat_eval(todo, theta, pN, y, g, H)
}

void dynam_nat_eval_d1(real scalar todo, real rowvector theta, pointer(class DynamNat scalar) scalar pN,
		real scalar y, real rowvector g, real matrix H) {
	dynam_nat_eval(min((todo, 1)), theta, pN, y, g, H)
}

/*
	Pre-optimisation of the coordination model (no Hessian, not concave). Mata's BFGS takes as its first step the whole gradient; for a
	statistic with large values (a degree, a count of paths) that step is far too long: exp() overflows, the log likelihood is missing and
	optimize() stops in a "flat region" (r(111)) although the model is identified. This routine is a quasi-Newton ascent with a backtracking
	line search that treats a missing log likelihood as a failed step, with an initial inverse Hessian that makes the first step one unit long.
	It returns a point close to a maximum (or the best point it reached) from which optimize() polishes and computes the variance.
*/
real rowvector dynam_nat_warm(pointer(class DynamNat scalar) scalar pN, real rowvector theta) {
	real rowvector th, thn, g, gn
	real colvector s, y, d
	real matrix Hinv, H, Id
	real scalar f, fn, ng, t, it, k, ok, sy, rho, first, gd, p

	p = cols(theta)
	Id = I(p)
	H = J(0, 0, .)
	th = theta
	dynam_nat_eval_d1(1, th, pN, f, g, H)
	if (missing(f) | missing(g)) return(theta)
	ng = sqrt(sum(g :^ 2))
	Hinv = Id * (1 / max((ng, 1)))
	first = 1
	for (it = 1; it <= 150; it++) {
		ng = sqrt(sum(g :^ 2))
		if (ng < 1e-3) break
		d = Hinv * g'
		gd = g * d
		if (gd <= 0) {
			Hinv = Id * (1 / max((ng, 1)))
			first = 1
			d = Hinv * g'
			gd = g * d
		}
		t = 1
		ok = 0
		for (k = 1; k <= 40; k++) {
			thn = th + t * d'
			dynam_nat_eval_d1(1, thn, pN, fn, gn, H)
			if (!missing(fn) & !missing(gn) & fn >= f + 1e-4 * t * gd) {
				ok = 1
				break
			}
			t = t / 2
		}
		if (!ok) {
			if (first) break
			Hinv = Id * (1 / max((ng, 1)))
			first = 1
			continue
		}
		s = (thn - th)'
		y = (g - gn)'
		sy = s' * y
		if (sy > 1e-12) {
			if (first) {
				Hinv = Id * (sy / (y' * y))
				first = 0
			}
			rho = 1 / sy
			Hinv = (Id - rho * s * y') * Hinv * (Id - rho * y * s') + rho * s * s'
		}
		th = thn
		f = fn
		g = gn
	}
	return(th)
}

/*
	Maximisation on the native evaluator. mode 0 (choice and rate, concave): Newton-Raphson from 0, else up to 8 starts of BFGS
	with the analytic Hessian (the first converged start wins, then Newton polishes it), Nelder-Mead from 0.01 as the last resort. mode 1 (coordination, not concave):
	every start is run and the best converged result is kept (see the reference evaluator for the history of that rule).
	mode 2 (rate with intercept, concave): Newton-Raphson from a data-driven start, then BFGS from it, then mode 0.
	Fills theta_hat, V, ll.
*/
void dynam_nat_optimize(pointer(class DynamNat scalar) scalar pN, real scalar mode, real rowvector theta0data,
		real rowvector theta_hat, real matrix V, real scalar ll) {
	real rowvector fx
	real scalar k
	dynam_nat_optimize0(pN, mode, theta0data, theta_hat, V, ll)
	fx = st_matrix("__nwdynam_fix")
	if (rows(fx) > 0) {
		for (k = 1; k <= cols(theta_hat); k++) {
			if (missing(fx[k])) continue
			theta_hat[k] = fx[k]
			V[k, .] = J(1, cols(V), 0)
			V[., k] = J(rows(V), 1, 0)
		}
	}
}

void dynam_nat_optimize0(pointer(class DynamNat scalar) scalar pN, real scalar mode, real rowvector theta0data,
		real rowvector theta_hat, real matrix V, real scalar ll) {
	transmorphic S_opt
	real rowvector theta0, th2
	real matrix starts, V_best, V2
	real scalar nparams, nstarts, attempt, ok, errcode, nconverged, thisval, bestval, nrok, ll2

	nparams = (*pN).Pt
	nstarts = 8
	if (mode == 0) {
		// concave: Newton-Raphson on the exact Hessian from 0; when it is not accepted (no maximum, effects that are not
		// identified) the BFGS multi-start below runs as before
		dynam_rateint_newton(&dynam_nat_eval_nr(), J(1, nparams, 0), pN, 0, theta_hat, V, ll, nrok)
		if (nrok) return
	}
	if (mode == 2) {
		dynam_rateint_newton(&dynam_nat_eval_nr(), theta0data, pN, 0, theta_hat, V, ll, nrok)
		if (nrok) return
		S_opt = optimize_init()
		optimize_init_evaluator(S_opt, &dynam_nat_eval())
		optimize_init_evaluatortype(S_opt, "d2")
		optimize_init_params(S_opt, theta0data)
		optimize_init_argument(S_opt, 1, pN)
		optimize_init_technique(S_opt, "bfgs")
		optimize_init_which(S_opt, "max")
		optimize_init_tracelevel(S_opt, "none")
		optimize_init_conv_warning(S_opt, "off")
		optimize_init_conv_maxiter(S_opt, 200)
		errcode = _optimize(S_opt)
		if (errcode == 0 & optimize_result_converged(S_opt) == 1) {
			theta_hat = optimize_result_params(S_opt)
			if (!missing(theta_hat)) {
				V = optimize_result_V_oim(S_opt)
				if (!missing(V)) {
					ll = optimize_result_value(S_opt)
					return
				}
			}
		}
		mode = 0
	}
	starts = J(nstarts, nparams, 0)
	for (attempt = 1; attempt <= nstarts; attempt++) {
		starts[attempt, .] = (runiform(1, nparams) :- 0.5) :* (0.15 * (mod(attempt - 1, nstarts) + 1))
	}
	// the first start is fixed, so that a fit without seed() is reproducible
	starts[1, .] = J(1, nparams, 0.01)
	nconverged = 0
	bestval = .
	ok = 0
	for (attempt = 1; attempt <= nstarts & (mode == 1 | ok == 0); attempt++) {
		theta0 = starts[attempt, .]
		if (mode == 1) theta0 = dynam_nat_warm(pN, theta0)
		S_opt = optimize_init()
		if (mode == 1) optimize_init_evaluator(S_opt, &dynam_nat_eval_d1())
		else optimize_init_evaluator(S_opt, &dynam_nat_eval())
		optimize_init_evaluatortype(S_opt, (mode == 1 ? "d1" : "d2"))
		optimize_init_params(S_opt, theta0)
		optimize_init_argument(S_opt, 1, pN)
		optimize_init_technique(S_opt, "bfgs")
		optimize_init_which(S_opt, "max")
		optimize_init_tracelevel(S_opt, "none")
		optimize_init_conv_warning(S_opt, "off")
		optimize_init_conv_maxiter(S_opt, (mode == 1 ? 100 : 60))
		errcode = _optimize(S_opt)
		if (mode == 1) {
			if (errcode == 0 & optimize_result_converged(S_opt) == 1) {
				thisval = optimize_result_value(S_opt)
				if (nconverged == 0 | thisval > bestval) {
					bestval = thisval
					theta_hat = optimize_result_params(S_opt)
					V_best = optimize_result_V_oim(S_opt)
				}
				nconverged = nconverged + 1
			}
		}
		else if (errcode == 0) {
			theta_hat = optimize_result_params(S_opt)
			V = optimize_result_V_oim(S_opt)
			ll = optimize_result_value(S_opt)
			ok = 1
		}
	}
	if (mode == 1 & nconverged > 0) {
		V = V_best
		ll = bestval
		return
	}
	if (ok) {
		// concave log likelihood: Newton-Raphson on the analytic Hessian from the BFGS result brings the gradient to round-off
		// level (BFGS stops at its default tolerances); the BFGS result stays when Newton does not accept
		dynam_rateint_newton(&dynam_nat_eval_nr(), theta_hat, pN, 0, th2, V2, ll2, nrok)
		if (nrok) {
			theta_hat = th2
			V = V2
			ll = ll2
		}
		return
	}
	S_opt = optimize_init()
	optimize_init_evaluator(S_opt, &dynam_nat_eval_d1())
	optimize_init_evaluatortype(S_opt, "d1")
	optimize_init_params(S_opt, J(1, nparams, 0.01))
	optimize_init_argument(S_opt, 1, pN)
	optimize_init_technique(S_opt, "nm")
	optimize_init_which(S_opt, "max")
	optimize_init_tracelevel(S_opt, "none")
	optimize_init_conv_warning(S_opt, "off")
	optimize_init_conv_maxiter(S_opt, 300)
	theta_hat = optimize(S_opt)
	V = optimize_result_V_oim(S_opt)
	ll = optimize_result_value(S_opt)
}

/* ---- the fit functions called by nwdynam.ado (signatures unchanged since 1.4.0) ---- */

void DynamChoiceFitMulti(real matrix eventmat, real scalar n, real rowvector activevec,
		real rowvector samevec, real rowvector diffvec, real rowvector simvec, real rowvector altervec,
		real rowvector tertiusvec, real rowvector egoalterint1vec, real rowvector egoalterint2vec,
		real scalar windowinertia, real scalar windowrecip, real scalar windowtertius,
		real scalar weightedinertia, real scalar weightedrecip, real scalar weightedindeg, real scalar weightedoutdeg,
		real scalar n1, real matrix oppmat, real matrix tiemat, real matrix chgmat,
		string scalar bname, string scalar vname, string scalar llname) {
	class DynamState scalar S
	class DynamNat scalar NT
	real matrix covmat, V
	real rowvector theta_hat
	real scalar ll

	S = DynamState()
	S.init(eventmat, n)
	if (sum(activevec) == 0 & dynam_nx() == 0 & dynam_nxc() == 0) _error("nwdynam: at least one effect must be selected.")
	covmat = (samevec \ diffvec \ simvec \ altervec \ tertiusvec \ egoalterint1vec \ egoalterint2vec)
	NT = DynamNat()
	NT.chg = chgmat
	NT.open()
	NT.setup(1, &S, activevec, covmat, (windowinertia, windowrecip, 1e300, 1e300, windowtertius),
		(weightedinertia, weightedrecip, weightedindeg, weightedoutdeg), n1, oppmat, tiemat)
	dynam_nat_optimize(&NT, 0, ., theta_hat, V, ll)
	NT.keep()
	st_matrix(bname, theta_hat)
	st_matrix(vname, V)
	st_numscalar(llname, ll)
}

void DynamRateFitMulti(real matrix eventmat, real scalar n, real rowvector activevec,
		real rowvector egovec, real rowvector tertiusvec, real scalar windowindeg, real scalar windowoutdeg, real scalar windowtertius,
		real scalar weightedindeg, real scalar weightedoutdeg, real scalar n1, real matrix chgmat,
		string scalar bname, string scalar vname, string scalar llname) {
	class DynamState scalar S
	class DynamNat scalar NT
	real matrix covmat, V
	real rowvector theta_hat
	real scalar ll

	S = DynamState()
	S.init(eventmat, n)
	if (sum(activevec) == 0 & dynam_nx() == 0 & dynam_nxc() == 0) _error("nwdynam: at least one effect must be selected.")
	covmat = (J(3, n, 0) \ egovec \ tertiusvec \ J(2, n, 0))
	NT = DynamNat()
	NT.chg = chgmat
	NT.open()
	NT.setup(2, &S, activevec, covmat, (1e300, 1e300, windowindeg, windowoutdeg, windowtertius),
		(0, 0, weightedindeg, weightedoutdeg), n1, J(0, 0, 0), J(0, 0, 0))
	dynam_nat_optimize(&NT, 0, ., theta_hat, V, ll)
	NT.keep()
	st_matrix(bname, theta_hat)
	st_matrix(vname, V)
	st_numscalar(llname, ll)
}

void DynamRateInterceptFitMulti(real matrix eventmat, real scalar n, real rowvector activevec,
		real rowvector egovec, real rowvector tertiusvec,
		real scalar windowindeg, real scalar windowoutdeg, real scalar windowtertius,
		real scalar weightedindeg, real scalar weightedoutdeg, real scalar n1, real matrix chgmat,
		string scalar bname, string scalar vname, string scalar llname) {
	class DynamState scalar S
	class DynamNat scalar NT
	real matrix covmat, V
	real rowvector theta_hat, theta0
	real scalar ll, nev, ttot, nrisk

	S = DynamState()
	S.init(eventmat, n)
	covmat = (J(3, n, 0) \ egovec \ tertiusvec \ J(2, n, 0))
	nev = S.nevents
	ttot = S.events[nev, 3] - S.events[1, 3]
	nrisk = (n1 > 0 ? n1 : n)
	// start: the intercept of the model without effects (events per actor and time unit), all effects 0
	theta0 = J(1, 1 + sum(activevec) + dynam_nxc(), 0)
	if (ttot > 0 & nev > 1) theta0[1] = ln((nev - 1) / (nrisk * ttot))
	NT = DynamNat()
	NT.chg = chgmat
	NT.open()
	NT.setup(3, &S, activevec, covmat, (1e300, 1e300, windowindeg, windowoutdeg, windowtertius),
		(0, 0, weightedindeg, weightedoutdeg), n1, J(0, 0, 0), J(0, 0, 0))
	dynam_nat_optimize(&NT, 2, theta0, theta_hat, V, ll)
	NT.keep()
	st_matrix(bname, theta_hat)
	st_matrix(vname, V)
	st_numscalar(llname, ll)
}

// the three-effect choice model and the two-effect rate model without options (kept as short forms)
void DynamFitUnit1(real matrix eventmat, real scalar n, string scalar bname, string scalar vname, string scalar llname) {
	DynamChoiceFitMulti(eventmat, n, (1, 1, 1, J(1, 14, 0)), J(1, n, 0), J(1, n, 0), J(1, n, 0), J(1, n, 0), J(1, n, 0), J(1, n, 0), J(1, n, 0),
		1e300, 1e300, 1e300, 0, 0, 0, 0, 0, J(0, 0, 0), J(0, 0, 0), J(0, 4, 0), bname, vname, llname)
}

void DynamFitRateUnit1(real matrix eventmat, real scalar n, string scalar bname, string scalar vname, string scalar llname) {
	DynamRateFitMulti(eventmat, n, (1, 1, 0, 0, 0), J(1, n, 0), J(1, n, 0), 1e300, 1e300, 1e300, 0, 0, 0, J(0, 4, 0), bname, vname, llname)
}

void DynamCoordFitMulti(real matrix eventmat, real scalar n, real rowvector activevec,
		real rowvector samevec, real rowvector diffvec, real rowvector simvec, real rowvector altervec,
		real rowvector tertiusvec, real rowvector egoalterint1vec, real rowvector egoalterint2vec,
		real scalar windowinertia, real scalar windowindeg, real scalar windowtertius, real scalar weightedinertia, real scalar weightedindeg,
		real matrix tiemat, real matrix chgmat,
		string scalar bname, string scalar vname, string scalar llname) {
	class DynamState scalar S
	class DynamNat scalar NT
	real matrix covmat, V
	real rowvector theta_hat
	real scalar ll

	S = DynamState()
	S.init(eventmat, n)
	if (sum(activevec) == 0 & dynam_nx() == 0 & dynam_nxc() == 0) _error("nwdynam: at least one effect must be selected.")
	covmat = (samevec \ diffvec \ simvec \ altervec \ tertiusvec \ egoalterint1vec \ egoalterint2vec)
	NT = DynamNat()
	NT.chg = chgmat
	NT.open()
	NT.setup(4, &S, activevec, covmat, (windowinertia, 1e300, windowindeg, 1e300, windowtertius), (weightedinertia, 0, weightedindeg, 0), 0, J(0, 0, 0), tiemat)
	// not concave (product of two softmax probabilities): every start is run, the best converged result is kept
	dynam_nat_optimize(&NT, 1, ., theta_hat, V, ll)
	NT.keep()
	st_matrix(bname, theta_hat)
	st_matrix(vname, V)
	st_numscalar(llname, ll)
}


/*
	Extra terms (option netterms()): effects of goldfish on networks other than the dependent network, mixed closures and
	tertiusDiff. dynam_parse_terms() splits the option text into terms and checks them; the ado file resolves the network names,
	dynam_xlayer() turns one network into a block of the plugin (its events and/or start matrix), dynam_xblob() writes the whole block.
	One row per term: (effect, network 1, network 2, attribute variable, window, weighted, ignoreRep).
*/
string matrix dynam_parse_terms(string scalar s, string scalar submodel, string scalar depname) {
	string matrix out
	string scalar t, nm, args, opts, a1, a2, rest, ow, wopt
	string rowvector aw, ow2
	real scalar i, j, depth, k, start, win, wgt, ign, nterm, two, ok
	string rowvector choiceok, coordok, onenet, twonet, newnm
	real scalar hl

	newnm = ("decayinertia", "decayrecip", "decayindeg", "decayoutdeg", "recencycontinue", "recencysendreceiver", "recencyreceivereceiver")
	choiceok = ("tie", "trans", "cycle", "commonsender", "commonreceiver", "four", "mixedtrans", "mixedcycle", "mixedcommonsender", "mixedcommonreceiver", "tertiusdiff", newnm)
	coordok = ("tie", "trans", "four", "mixedtrans", "tertiusdiff")
	onenet = ("tie", "trans", "cycle", "commonsender", "commonreceiver", "four", newnm)
	twonet = ("mixedtrans", "mixedcycle", "mixedcommonsender", "mixedcommonreceiver")
	out = J(0, 8, "")
	s = strtrim(s)
	i = 1
	while (i <= strlen(s)) {
		while (i <= strlen(s) & substr(s, i, 1) == " ") i++
		if (i > strlen(s)) break
		start = i
		while (i <= strlen(s) & substr(s, i, 1) != "(" & substr(s, i, 1) != " ") i++
		nm = strlower(substr(s, start, i - start))
		if (i > strlen(s) | substr(s, i, 1) != "(") {
			errprintf("{p 0 0 2}netterms(): {bf:%s} must be written as a term with parentheses, for example {bf:trans(friends)}.{p_end}\n", nm)
			exit(198)
		}
		depth = 0
		j = i
		while (j <= strlen(s)) {
			if (substr(s, j, 1) == "(") depth++
			if (substr(s, j, 1) == ")") {
				depth--
				if (depth == 0) break
			}
			j++
		}
		if (depth != 0) {
			errprintf("{p 0 0 2}netterms(): unbalanced parentheses after {bf:%s}.{p_end}\n", nm)
			exit(198)
		}
		t = substr(s, i + 1, j - i - 1)
		i = j + 1
		// arguments before the first top-level comma, options after it
		depth = 0; k = 0
		for (j = 1; j <= strlen(t); j++) {
			if (substr(t, j, 1) == "(") depth++
			if (substr(t, j, 1) == ")") depth--
			if (substr(t, j, 1) == "," & depth == 0) {
				k = j
				break
			}
		}
		args = strtrim(k > 0 ? substr(t, 1, k - 1) : t)
		opts = strtrim(k > 0 ? substr(t, k + 1, .) : "")
		if (submodel == "rate") {
			errprintf("{p 0 0 2}netterms() is available for submodel(choice) and submodel(choice_coordination) only: goldfish's rate sub-model has no effect on another network in this release.{p_end}\n")
			exit(198)
		}
		ok = any(nm :== (submodel == "choice" ? choiceok : coordok))
		if (!ok) {
			if (any(nm :== choiceok)) errprintf("{p 0 0 2}netterms(): {bf:%s} is not available with submodel(choice_coordination): goldfish's coordination model has only tie, trans, four, mixedtrans and tertiusdiff among these effects.{p_end}\n", nm)
			else errprintf("{p 0 0 2}netterms(): unknown term {bf:%s}; the terms are tie, trans, cycle, commonsender, commonreceiver, four, mixedtrans, mixedcycle, mixedcommonsender, mixedcommonreceiver, tertiusdiff, decayinertia, decayrecip, decayindeg, decayoutdeg and the five recency terms.{p_end}\n", nm)
			exit(198)
		}
		aw = tokens(args)
		a1 = ""; a2 = ""; ow = ""
		if (any(nm :== onenet)) {
			if (cols(aw) != 1) {
				errprintf("{p 0 0 2}netterms(): %s() takes one network, for example %s(friends).{p_end}\n", nm, nm)
				exit(198)
			}
			a1 = aw[1]
		}
		else if (any(nm :== twonet)) {
			if (cols(aw) != 2) {
				errprintf("{p 0 0 2}netterms(): %s() takes two networks, for example %s(net1 net2).{p_end}\n", nm, nm)
				exit(198)
			}
			if (aw[1] == aw[2]) {
				errprintf("{p 0 0 2}netterms(): %s() needs two different networks.{p_end}\n", nm)
				exit(198)
			}
			if (aw[1] == depname & aw[2] == depname) exit(198)
			a1 = aw[1]; a2 = aw[2]
		}
		else {
			if (cols(aw) < 1 | cols(aw) > 2) {
				errprintf("{p 0 0 2}netterms(): tertiusdiff() takes a variable and, optionally, a network: tertiusdiff(x) or tertiusdiff(x friends).{p_end}\n")
				exit(198)
			}
			ow = aw[1]
			a1 = (cols(aw) == 2 ? aw[2] : depname)
		}
		win = 1e300; wgt = 0; ign = 0; hl = .
		ow2 = tokens(opts)
		for (k = 1; k <= cols(ow2); k++) {
			wopt = strlower(ow2[k])
			if (wopt == "weighted") {
				if (!any(nm :== ("tie", "tertiusdiff"))) {
					errprintf("{p 0 0 2}netterms(): weighted is an option of tie() only; goldfish's %s counts the presence of ties.{p_end}\n", nm)
					exit(198)
				}
				wgt = 1
			}
			else if (wopt == "ignorerep") ign = 1
			else if (substr(wopt, 1, 9) == "halflife(" & any(nm :== newnm[1..4])) {
				hl = strtoreal(substr(wopt, 10, strlen(wopt) - 10))
				if (missing(hl) | hl <= 0) {
					errprintf("{p 0 0 2}netterms(): halflife() must be a positive number (in the time units of the network).{p_end}\n")
					exit(198)
				}
			}
			else if (any(nm :== newnm) & (substr(wopt, 1, 7) == "window(" | wopt == "window")) {
				errprintf("{p 0 0 2}netterms(): %s() takes no window: it counts all earlier events of the network.{p_end}\n", nm)
				exit(198)
			}
			else if (substr(wopt, 1, 7) == "window(") {
				win = strtoreal(substr(wopt, 8, strlen(wopt) - 8))
				if (missing(win) | win <= 0) {
					errprintf("{p 0 0 2}netterms(): window() must be a positive number.{p_end}\n")
					exit(198)
				}
			}
			else if (wopt == "window" & k < cols(ow2)) {
				win = strtoreal(ow2[k + 1])
				k++
				if (missing(win) | win <= 0) {
					errprintf("{p 0 0 2}netterms(): window() must be a positive number.{p_end}\n")
					exit(198)
				}
			}
			else {
				errprintf("{p 0 0 2}netterms(): unknown option {bf:%s} in %s(); the options are window(#), weighted (tie only) and ignorerep.{p_end}\n", ow2[k], nm)
				exit(198)
			}
		}
		if (any(nm :== newnm[1..4]) & missing(hl)) {
			errprintf("{p 0 0 2}netterms(): %s() needs the option halflife(#), for example %s(%s, halflife(10)).{p_end}\n", nm, nm, a1)
			exit(198)
		}
		out = out \ (nm, a1, a2, ow, strofreal(win, "%25.17g"), strofreal(wgt), strofreal(ign), (missing(hl) ? "0" : strofreal(hl, "%25.17g")))
	}
	return(out)
}

// the distinct network names of the terms other than the dependent network (in order of appearance)
string rowvector dynam_xt_nets(string matrix T, string scalar depname) {
	string rowvector r
	real scalar i, c
	r = J(1, 0, "")
	for (i = 1; i <= rows(T); i++) for (c = 2; c <= 3; c++) {
		if (T[i, c] != "" & T[i, c] != depname & !any(T[i, c] :== r)) r = r, T[i, c]
	}
	return(r)
}

string rowvector dynam_xt_vars(string matrix T) {
	string rowvector r
	real scalar i
	r = J(1, 0, "")
	for (i = 1; i <= rows(T); i++) if (T[i, 4] != "" & !any(T[i, 4] :== r)) r = r, T[i, 4]
	return(r)
}

// column labels of the terms: effect_network[_network2|_variable], at most 32 characters, letters, digits and underscores
string rowvector dynam_xt_labels(string matrix T, string scalar depname) {
	string rowvector lab
	string scalar l, c
	real scalar i, k, m
	lab = J(1, rows(T), "")
	for (i = 1; i <= rows(T); i++) {
		l = T[i, 1]
		if (T[i, 4] != "") l = l + "_" + T[i, 4]
		if (T[i, 2] != "" & !(T[i, 4] != "" & T[i, 2] == depname) & !(any(T[i, 1] :== ("decayinertia", "decayrecip", "decayindeg", "decayoutdeg", "recencycontinue", "recencysendreceiver", "recencyreceivereceiver")) & T[i, 2] == depname)) l = l + "_" + T[i, 2]
		if (T[i, 3] != "") l = l + "_" + T[i, 3]
		if (strtoreal(T[i, 5]) < 1e300) l = l + "_w" + strofreal(strtoreal(T[i, 5]), "%12.0g")
		if (strtoreal(T[i, 6]) != 0 & T[i, 1] == "tie") l = l + "_wgt"
		if (strtoreal(T[i, 7]) != 0) l = l + "_ign"
		if (strtoreal(T[i, 8]) > 0) l = l + "_hl" + strofreal(strtoreal(T[i, 8]), "%12.0g")
		c = ""
		for (k = 1; k <= strlen(l); k++) {
			m = ascii(substr(l, k, 1))
			c = c + ((m >= 48 & m <= 57) | (m >= 65 & m <= 90) | (m >= 97 & m <= 122) | m == 95 ? substr(l, k, 1) : "_")
		}
		lab[i] = substr(c, 1, 32)
	}
	for (i = 1; i <= cols(lab); i++) for (k = i + 1; k <= cols(lab); k++) if (lab[i] == lab[k]) {
		errprintf("{p 0 0 2}netterms(): the terms %g and %g would get the same column name %s; they are the same effect.{p_end}\n", i, k, lab[i])
		exit(198)
	}
	return(lab)
}

/*
	One network of the terms as a block of the plugin (ev = its event list, nm = its node names, M = its matrix, whichever istemporal needs): (hasmatrix, symmetric, ne), the ne events (sender, receiver, time, value) in the
	order of time (rows of the event list break ties) with the actors of the fitted network, then the start matrix of a static network.
	An event network starts empty; its actors are matched to the actors of the fitted network by label. A static network needs the same
	number of actors in the same order.
*/
real colvector dynam_xlayer(string scalar istemporal, string scalar directed, string scalar name, string rowvector mainnames, real matrix evin, string rowvector nm, real matrix Min, | real scalar repl) {
	real colvector ord, ids, pos
	real scalar k, n, key, cur
	transmorphic D
	real matrix ev, M
	transmorphic A
	// Mata passes arguments by reference: the caller hands over the network's own event list or matrix, which must not be
	// sorted, re-indexed or edited here (a second fit with the same event network would otherwise start from a corrupted list)
	ev = evin
	M = Min
	n = cols(mainnames)
	if (istemporal == "true") {
		if (rows(ev) == 0) return((0 \ (directed != "true") \ 0))
		if (cols(ev) < 4) ev = (ev[., 1..3], J(rows(ev), 1, 1))
		else ev = ev[., 1..4]
		A = asarray_create("string", 1)
		for (k = 1; k <= n; k++) asarray(A, mainnames[k], k)
		ord = order((ev[., 3], (1::rows(ev))), (1, 2))
		ev = ev[ord, .]
		for (k = 1; k <= rows(ev); k++) {
			if (missing(ev[k, 1]) | missing(ev[k, 2]) | missing(ev[k, 3]) | missing(ev[k, 4]) | ev[k, 1] < 1 | ev[k, 2] < 1) {
				errprintf("{p 0 0 2}netterms(): an event of %s has a missing actor, time or value.{p_end}\n", name)
				exit(416)
			}
			if (!asarray_contains(A, nm[ev[k, 1]]) | !asarray_contains(A, nm[ev[k, 2]])) {
				errprintf("{p 0 0 2}netterms(): actor %s of %s is not an actor of the fitted network (actors are matched by label).{p_end}\n", (asarray_contains(A, nm[ev[k, 1]]) ? nm[ev[k, 2]] : nm[ev[k, 1]]), name)
				exit(198)
			}
			ev[k, 1] = asarray(A, nm[ev[k, 1]])
			ev[k, 2] = asarray(A, nm[ev[k, 2]])
		}
		if (repl == 1) {
			// the values are new values of the dyad, not increments: turn them into increments (the value minus the current one)
			D = asarray_create("real", 1)
			for (k = 1; k <= rows(ev); k++) {
				key = (directed == "true" ? (ev[k, 1] - 1) * n + ev[k, 2] : (min(ev[k, 1..2]) - 1) * n + max(ev[k, 1..2]))
				cur = (asarray_contains(D, key) ? asarray(D, key) : 0)
				asarray(D, key, ev[k, 4])
				ev[k, 4] = ev[k, 4] - cur
			}
		}
		return((0 \ (directed != "true") \ rows(ev) \ vec(ev')))
	}
	if (rows(M) != n | cols(M) != n) {
		errprintf("{p 0 0 2}netterms(): the static network %s has %g actors but the fitted network has %g; a static network needs the same actors in the same order.{p_end}\n", name, rows(M), n)
		exit(198)
	}
	M = editmissing(M, 0)
	return((1 \ 0 \ 0 \ vec(M')))
}

/*
	The block of the extra terms: T = rows of dynam_parse_terms(), xnames = names of the exogenous networks in layer order (layer 0 =
	the dependent network, named depname), XL = asarray name -> block of dynam_xlayer(), vnames/XA = attribute variables and an asarray
	name -> row vector of the actor values.
*/
real colvector dynam_xblob(string matrix T, string rowvector xnames, transmorphic XL, string scalar depname, string rowvector vnames, transmorphic XA, real scalar n) {
	real colvector b, terms, attrs, lay
	real scalar i, la, lb, ty, na, xnew
	string rowvector tys
	xnew = 0
	tys = ("tie", "trans", "cycle", "commonsender", "commonreceiver", "mixedtrans", "mixedcycle", "mixedcommonsender", "mixedcommonreceiver", "tertiusdiff", "four", "decayinertia", "decayrecip", "decayindeg", "decayoutdeg", "recencycontinue", "recencysendreceiver", "recencyreceivereceiver")
	lay = J(0, 1, .)
	for (i = 1; i <= cols(xnames); i++) lay = lay \ asarray(XL, xnames[i])
	terms = J(0, 1, .)
	for (i = 1; i <= rows(T); i++) {
		ty = selectindex(tys :== T[i, 1])
		if (ty > 11) xnew = 1
		la = (T[i, 2] == depname ? 0 : selectindex(xnames :== T[i, 2]))
		lb = (T[i, 3] == "" ? -1 : (T[i, 3] == depname ? 0 : selectindex(xnames :== T[i, 3])))
		na = (T[i, 4] == "" ? 0 : selectindex(vnames :== T[i, 4]))
		terms = terms \ (ty \ la \ lb \ strtoreal(T[i, 5]) \ strtoreal(T[i, 6]) \ strtoreal(T[i, 7]) \ na \ strtoreal(T[i, 8]))
	}
	st_numscalar("__nwdynam_xnew", xnew)
	attrs = J(0, 1, .)
	for (i = 1; i <= cols(vnames); i++) attrs = attrs \ asarray(XA, vnames[i])'
	b = (cols(xnames) \ rows(T) \ cols(vnames) \ lay \ terms \ attrs)
	return(b)
}

/*
	Case-control sampling of the risk set (option controls(k)): for every event, in the chronological order of the event list, the
	realised receiver and k other candidates drawn without replacement (equal probabilities) from the other actors are available;
	the result is the events x actors 0/1 matrix of opportunities(). With uniform sampling the likelihood of the sampled sets
	gives consistent estimates without a correction (McFadden 1978); the standard errors are those of the sampled likelihood.
	Uses the random-number generator of Stata (set seed).
*/
real matrix dynam_sample_opp(real matrix events, real scalar n, real scalar k) {
	real colvector ord, s, r, cand, pick
	real matrix O
	real scalar i, m

	ord = order((events[., 3], (1::rows(events))), (1, 2))
	s = events[ord, 1]
	r = events[ord, 2]
	O = J(rows(events), n, 0)
	for (i = 1; i <= rows(events); i++) {
		O[i, r[i]] = 1
		cand = select((1::n), (1::n) :!= s[i] :& (1::n) :!= r[i])
		m = min((k, rows(cand)))
		if (m > 0) {
			pick = order(runiform(rows(cand), 1), 1)[1::m]
			O[i, cand[pick]] = J(1, m, 1)
		}
	}
	return(O)
}

/*
	Simulation of the choice sub-model after a fit (estat simulate, estat gof). The frame of the fit holds the blob; the plugin (code 50)
	draws the receivers of all events given the senders, the times and the covariates at the estimates e(b).
	dynam_sim_events(): the events of the fit as (sender, receiver, time, value) in time order. dynam_sim_run(nsim, seed, ll): the
	nsim x N matrix of the simulated receivers (actor numbers) and, in ll, the log probability of every simulated sequence.
*/
real matrix dynam_sim_events() {
	string scalar orig
	real scalar N
	real colvector b
	real matrix ev

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	N = st_data(4, 1)
	b = st_data((43::(42 + 5 * N)), 1)
	ev = rowshape(b, N)
	st_framecurrent(orig)
	return(ev[., 1..4])
}

real matrix dynam_sim_run(real scalar nsim, real scalar seed, real colvector ll) {
	string scalar orig, argstr
	real scalar L, N, Pt, k
	real rowvector theta
	real colvector res
	real matrix R

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	theta = st_matrix("e(b)")
	Pt = cols(theta)
	L = strtoreal(st_global("_dta[bloblen]"))
	N = st_data(4, 1)
	if (L + N * nsim + nsim > st_nobs()) st_addobs(L + N * nsim + nsim - st_nobs())
	argstr = "50 " + strofreal(L, "%18.0f") + " " + strofreal(nsim, "%18.0f") + " " + strofreal(Pt)
	for (k = 1; k <= Pt; k++) argstr = argstr + " " + strofreal(theta[k], "%25.17g")
	argstr = argstr + " " + strofreal(seed, "%18.0f")
	dynam_post_plugin(argstr)
	res = st_data(((L + 1)::(L + N * nsim + nsim)), 1)
	R = rowshape(res[1::(N * nsim)], nsim)
	ll = res[(N * nsim + 1)::(N * nsim + nsim)]
	st_framecurrent(orig)
	return(R)
}

/*
	Statistics of one event sequence (sender, receiver in time order, with the time): the share of events whose reverse dyad has occurred earlier
	(reciprocity), the share that repeat an earlier dyad (repetition), the share that close a transitive path (a->c, c->b earlier) and a cyclic
	path (b->c, c->a earlier), and the standard deviation of the number of events received per actor (concentration of the in-degree). Events
	with the same time do not see each other.
*/
real rowvector dynam_sim_stats(real colvector snd, real colvector rcv, real colvector tm, real scalar n) {
	real matrix A
	real scalar i, g0, j, rec, rep, trn, cyc
	real colvector indeg
	real matrix pend

	A = J(n, n, 0)
	indeg = J(n, 1, 0)
	rec = 0; rep = 0; trn = 0; cyc = 0
	g0 = 1
	for (i = 1; i <= rows(snd); i++) {
		if (i > 1) if (tm[i] != tm[i - 1]) {
			for (j = g0; j < i; j++) A[snd[j], rcv[j]] = 1
			g0 = i
		}
		rec = rec + A[rcv[i], snd[i]]
		rep = rep + A[snd[i], rcv[i]]
		trn = trn + (A[snd[i], .] * A[., rcv[i]] > 0)
		cyc = cyc + (A[rcv[i], .] * A[., snd[i]] > 0)
		indeg[rcv[i]] = indeg[rcv[i]] + 1
	}
	return((rec, rep, trn, cyc) :/ rows(snd), sqrt(variance(indeg)))
}

/*
	Process simulation (nwdynamsim): the blobs of the last rate fit (with intercept) and of the last choice fit go to the plugin (code 51) together with the parameters
	(the estimates, or the given row vectors). Returns the nsim x 3N matrix of simulated senders, receivers and times (each replication: N senders, N receivers, N times).
*/
real matrix dynam_sim_proc(real scalar nsim, real scalar seed, real rowvector thR, real rowvector thC, real scalar step)
{
	string scalar orig, argstr, q
	real scalar L1, L2, N, k, tot
	real colvector b1, b2, res

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_last_rate")
	L1 = strtoreal(st_global("_dta[bloblen]"))
	b1 = st_data((1::L1), 1)
	st_framecurrent("__nwdynam_last_choice")
	L2 = strtoreal(st_global("_dta[bloblen]"))
	b2 = st_data((1::L2), 1)
	st_framecurrent(orig)
	N = b1[4]
	if (b2[4] != N | b1[3] != b2[3]) {
		errprintf("{p 0 0 2}nwdynamsim: the last rate fit and the last choice fit are not on the same network.{p_end}\n")
		exit(198)
	}
	if (missing(step)) {
		// default step of the statistics that change continuously: a twentieth of the mean time between the observed events
		step = (b1[42 + 5 * (N - 1) + 3] - b1[42 + 3]) / (20 * N)
		if (!(step > 0)) step = 1
	}
	tot = L1 + L2 + 3 * N * nsim + 4
	stata("capture frame drop __nwdynam_simproc")
	stata("frame create __nwdynam_simproc")
	st_framecurrent("__nwdynam_simproc")
	st_addobs(tot)
	(void) st_addvar("double", ("v1", "v2"))
	st_store((1::L1), "v1", b1)
	st_store(((L1 + 1)::(L1 + L2)), "v1", b2)
	argstr = "51 " + strofreal(L1, "%18.0f") + " " + strofreal(L2, "%18.0f") + " " + strofreal(nsim, "%18.0f") + " " + strofreal(seed, "%18.0f") + " " + strofreal(step, "%25.17g") + " " + strofreal(cols(thR))
	for (k = 1; k <= cols(thR); k++) argstr = argstr + " " + strofreal(thR[k], "%25.17g")
	argstr = argstr + " " + strofreal(cols(thC))
	for (k = 1; k <= cols(thC); k++) argstr = argstr + " " + strofreal(thC[k], "%25.17g")
	dynam_post_plugin(argstr)
	res = st_data(((L1 + L2 + 1)::(L1 + L2 + 3 * N * nsim)), "v1")
	st_framecurrent(orig)
	stata("capture frame drop __nwdynam_simproc")
	return(rowshape(res, nsim))
}

// number of additional covariate effects (0 when no block is set)
real scalar dynam_nxc() {
	pointer scalar px
	px = findexternal("__nwdynam_covxblob")
	if (px == NULL) return(0)
	return(max(((*px)[1], 0)))
}

// number of extra terms (0 when no block is set)
real scalar dynam_nx() {
	pointer scalar px
	px = findexternal("__nwdynam_xblob")
	if (px == NULL) return(0)
	return((*px)[2])
}

end

/*
	AFTER THE FIT (estat). The frame __nwdynam_fit (the data blob of the last fit, kept by DynamNat::keep()) plus the per-actor labels
	(variable nm) and the position of every sorted event in the network's event list (variable ord) are all that estat needs; the
	plugin (codes 30 and 40) walks the blob again at the estimated theta and writes its rows into variable v1 BEHIND the blob (row
	bloblen + 1 on). Nothing of this changes a fit.
*/
mata:

// dynam_fit_meta(): called by nwdynam.ado after a successful fit; returns the id of the fit (also kept in the frame)
string scalar dynam_fit_meta(string vector names, real matrix rawevents) {
	string scalar orig, id
	real colvector ord
	real scalar nn, junk, cnt
	string colvector nmv

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	nmv = vec(names)
	ord = order((rawevents[., 3], (1::rows(rawevents))), (1, 2))
	nn = max((st_nobs(), rows(ord), rows(nmv)))
	if (nn > st_nobs()) st_addobs(nn - st_nobs())
	junk = st_addvar("double", "ord")
	st_store((1::rows(ord)), "ord", ord)
	junk = st_addvar("strL", "nm")
	st_sstore((1::rows(nmv)), "nm", nmv)
	cnt = strtoreal(st_global("_dta[fitcnt]"))
	id = strofreal(floor(clock(c("current_date") + " " + c("current_time"), "DMYhms")), "%20.0f") + "-" + strofreal(cnt)
	st_global("_dta[fitid]", id)
	st_framecurrent(orig)
	return(id)
}

// the id of the kept fit ("" when there is none)
string scalar dynam_fit_id() {
	string scalar orig, id
	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	id = st_global("_dta[fitid]")
	st_framecurrent(orig)
	return(id)
}

void dynam_post_plugin(string scalar argstr) {
	string scalar p, q
	real scalar rc
	p = DynamNativePluginPath()
	q = char(34)
	stata("capture program drop dynamnative")
	stata("capture program dynamnative, plugin using(" + q + p + q + ")")
	rc = _stata("plugin call dynamnative v1 v2, " + q + argstr + q, (st_global("NWDYN_DBG")=="" ? 1 : 0))
	if (rc != 0) {
		errprintf("{p 0 0 2}nwdynam: the installed plugin cannot do this (it is too old for this version of nwdynam, or the fit was lost). Reinstall the package with {bf:net install nwdynam, replace} and fit the model again.{p_end}\n")
		exit(3495)
	}
}

/*
	dynam_post_run(mode, maxvals): mode 0 = count the records only, 1 = per-event log likelihoods, 2 = also the probabilities.
	Returns the number of records (= dependent events, plus the right-censored intervals of the rate model with intercept, as
	goldfish counts them). The caller has changed to no particular frame; the frame is restored.
*/
real scalar dynam_post_run(real scalar mode, real scalar maxvals) {
	string scalar orig, argstr
	real scalar L, nrec, pstride, N, Pt, k, tot
	real rowvector theta
	real colvector res

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	theta = st_matrix("e(b)")
	Pt = cols(theta)
	L = strtoreal(st_global("_dta[bloblen]"))
	argstr = " " + strofreal(Pt)
	for (k = 1; k <= Pt; k++) argstr = argstr + " " + strofreal(theta[k], "%25.17g")
	dynam_post_plugin("30 " + strofreal(L, "%18.0f") + " 0" + argstr)
	res = st_data((1::4), 2)
	if (missing(res[1])) {
		st_framecurrent(orig)
		errprintf("{p 0 0 2}nwdynam: the log likelihood cannot be evaluated at the estimates (overflow).{p_end}\n")
		exit(498)
	}
	nrec = res[2]; N = res[3]; pstride = res[4]
	st_local("__nwdynam_ll", strofreal(res[1], "%25.17g"))
	if (mode > 0) {
		tot = L + 3 * nrec + (mode == 2 ? N * pstride : 0)
		if (mode == 2 & N * pstride > maxvals) {
			st_framecurrent(orig)
			errprintf("{p 0 0 2}nwdynam: the table of the probabilities would have %s rows (events times candidates), more than the limit of %s; use option {bf:maxrows()} to raise it.{p_end}\n", strofreal(N * pstride, "%15.0fc"), strofreal(maxvals, "%15.0fc"))
			exit(1000)
		}
		if (tot > st_nobs()) st_addobs(tot - st_nobs())
		dynam_post_plugin("30 " + strofreal(L, "%18.0f") + (mode == 2 ? " 3" : " 1") + argstr + " " + strofreal(nrec, "%18.0f"))
	}
	st_framecurrent(orig)
	return(nrec)
}

// the event table (sorted event number, position in the network's event list, time, sender, receiver, ll, [llcens]) in frame outframe
void dynam_post_table(string scalar outframe, real scalar nrec) {
	string scalar orig
	real scalar L, N, n, k, r, pend, junk, hasc, trail
	real colvector ll, typ, tim, ord, ev, sd, rv, evt, llev, llc, lt
	string colvector nm
	real matrix E

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	L = strtoreal(st_global("_dta[bloblen]"))
	N = st_numscalar("e(N)"); n = st_numscalar("e(nodes)")
	ll = st_data(((L + 1)::(L + nrec)), 1)
	typ = st_data(((L + nrec + 1)::(L + 2 * nrec)), 1)
	tim = st_data(((L + 2 * nrec + 1)::(L + 3 * nrec)), 1)
	ord = st_data((1::N), "ord")
	nm = st_sdata((1::n), "nm")
	E = colshape(st_data(((42 + 1)::(42 + 5 * N)), 1)', 5)
	llev = J(N, 1, .); llc = J(N, 1, 0); lt = J(N, 1, .)
	pend = 0; hasc = 0
	for (r = 1; r <= nrec; r++) {
		if (typ[r] > 0) {
			llev[typ[r]] = ll[r]
			llc[typ[r]] = pend
			lt[typ[r]] = tim[r]
			pend = 0
			continue
		}
		pend = pend + ll[r]
		hasc = 1
	}
	trail = pend
	st_framecurrent(outframe)
	st_addobs(N)
	junk = st_addvar("double", "event");  st_store((1::N), "event", (1::N))
	junk = st_addvar("double", "origevent"); st_store((1::N), "origevent", ord)
	junk = st_addvar("double", "time"); st_store((1::N), "time", E[., 3])
	junk = st_addvar("strL", "sender"); st_sstore((1::N), "sender", nm[E[., 1]])
	junk = st_addvar("strL", "receiver"); st_sstore((1::N), "receiver", nm[E[., 2]])
	junk = st_addvar("double", "ll"); st_store((1::N), "ll", llev)
	if (hasc) {
		junk = st_addvar("double", "llcens")
		st_store((1::N), "llcens", llc)
	}
	st_framecurrent(orig)
	st_local("__nwdynam_hascens", strofreal(hasc))
	st_local("__nwdynam_lltrail", strofreal(trail, "%25.17g"))
	st_local("__nwdynam_ncens", strofreal(nrec - N))
}

// the probabilities (goldfish: eventProbabilities) as a long table in frame outframe
void dynam_post_prob(string scalar outframe, real scalar nrec) {
	string scalar orig
	real scalar L, N, n, ps, a, b, junk, model, k, start
	real colvector pr, evt, ia, ib, keep, obs, ord, rcv, snd, tm
	string colvector nm
	real matrix E

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	L = strtoreal(st_global("_dta[bloblen]"))
	model = strtoreal(st_global("_dta[model]"))
	N = st_numscalar("e(N)"); n = st_numscalar("e(nodes)")
	nm = st_sdata((1::n), "nm")
	E = colshape(st_data(((42 + 1)::(42 + 5 * N)), 1)', 5)
	ps = (model == 4 ? n * (n - 1) / 2 : n)
	start = L + 3 * nrec
	pr = st_data(((start + 1)::(start + N * ps)), 1)
	evt = (1::N) # J(ps, 1, 1)
	if (model == 4) {
		ia = J(ps, 1, .); ib = J(ps, 1, .)
		k = 0
		for (a = 1; a <= n; a++) for (b = a + 1; b <= n; b++) {
			k++
			ia[k] = a
			ib[k] = b
		}
		ia = J(N, 1, 1) # ia; ib = J(N, 1, 1) # ib
		obs = ((ia :== E[evt, 1]) :& (ib :== E[evt, 2])) :| ((ia :== E[evt, 2]) :& (ib :== E[evt, 1]))
	}
	else {
		ia = J(N, 1, 1) # (1::n)
		obs = (ia :== E[evt, (model == 1 ? 2 : 1)])
	}
	keep = selectindex(pr :< .)
	st_framecurrent(outframe)
	st_addobs(rows(keep))
	junk = st_addvar("double", "event"); st_store((1::rows(keep)), "event", evt[keep])
	junk = st_addvar("double", "time"); st_store((1::rows(keep)), "time", E[evt[keep], 3])
	if (model == 4) {
		junk = st_addvar("strL", "actor1"); st_sstore((1::rows(keep)), "actor1", nm[ia[keep]])
		junk = st_addvar("strL", "actor2"); st_sstore((1::rows(keep)), "actor2", nm[ib[keep]])
		junk = st_addvar("double", "actor1id"); st_store((1::rows(keep)), "actor1id", ia[keep])
		junk = st_addvar("double", "actor2id"); st_store((1::rows(keep)), "actor2id", ib[keep])
	}
	else {
		junk = st_addvar("strL", "actor"); st_sstore((1::rows(keep)), "actor", nm[ia[keep]])
		junk = st_addvar("double", "actorid"); st_store((1::rows(keep)), "actorid", ia[keep])
	}
	junk = st_addvar("byte", "observed"); st_store((1::rows(keep)), "observed", obs[keep])
	junk = st_addvar("double", (model == 3 ? "lnrate" : "p")); st_store((1::rows(keep)), (model == 3 ? "lnrate" : "p"), pr[keep])
	st_framecurrent(orig)
}

// choice and choice_coordination: rank of the realised receiver (pair) among the risk set of every event by the fitted probability.
// Frame rankframe: event, time, m (size of the risk set), rank (1 = most probable, ties get the mid rank), pobs (probability of the
// realised receiver), nties (number of risk-set members with the same probability as the realised one, itself included; 1 = no tie).
// The matrix named curvename has K rows: k, share of events with rank <= k (the exact expectation under a uniformly random order within
// a tie group: the realised member holds each of the places gr+1..gr+eq with probability 1/eq, so a tie group that straddles k counts
// with the fraction (k - gr) / eq of its places up to k; deterministic, no random numbers), uniform expectation, model expectation
// (mean over events of the sum of the k largest probabilities). Needs dynam_post_run(2, .) before.
void dynam_post_rank(string scalar rankframe, string scalar curvename, real scalar nrec, real scalar K) {
	string scalar orig
	real scalar L, N, n, ps, model, start, i, a, b, s, r, kobs, pobs, gr, eq, m, k, junk
	real colvector pr, rk, mm, po, pv, srt, cs, nt
	real matrix E, curve, ev

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	L = strtoreal(st_global("_dta[bloblen]"))
	model = strtoreal(st_global("_dta[model]"))
	N = st_numscalar("e(N)"); n = st_numscalar("e(nodes)")
	E = colshape(st_data(((42 + 1)::(42 + 5 * N)), 1)', 5)
	ps = (model == 4 ? n * (n - 1) / 2 : n)
	start = L + 3 * nrec
	pr = st_data(((start + 1)::(start + N * ps)), 1)
	rk = J(N, 1, .); mm = J(N, 1, .); po = J(N, 1, .); nt = J(N, 1, .)
	curve = J(K, 4, 0)
	for (k = 1; k <= K; k++) curve[k, 1] = k
	for (i = 1; i <= N; i++) {
		pv = pr[((i - 1) * ps + 1)::(i * ps)]
		if (model == 4) {
			a = min((E[i, 1], E[i, 2])); b = max((E[i, 1], E[i, 2]))
			kobs = (a - 1) * n - a * (a - 1) / 2 + (b - a)
		}
		else kobs = E[i, 2]
		pobs = pv[kobs]
		pv = select(pv, pv :< .)
		m = rows(pv)
		if (pobs >= . | m == 0) continue
		gr = sum(pv :> pobs * (1 + 1e-12))
		eq = sum(abs(pv :- pobs) :<= 1e-12 * pobs)
		rk[i] = 1 + gr + (eq - 1) / 2
		mm[i] = m; po[i] = pobs; nt[i] = eq
		srt = sort(pv, -1)
		cs = runningsum(srt)
		for (k = 1; k <= K; k++) {
			curve[k, 3] = curve[k, 3] + min((k, m)) / m
			curve[k, 4] = curve[k, 4] + cs[min((k, m))]
			curve[k, 2] = curve[k, 2] + min((1, max((0, (k - gr) / eq))))
		}
	}
	junk = sum(rk :< .)
	if (junk > 0) curve[., 2..4] = curve[., 2..4] / junk
	st_matrix(curvename, curve)
	st_framecurrent(rankframe)
	st_addobs(N)
	junk = st_addvar("double", "event");  st_store((1::N), "event", (1::N))
	junk = st_addvar("double", "time"); st_store((1::N), "time", E[., 3])
	junk = st_addvar("double", "m"); st_store((1::N), "m", mm)
	junk = st_addvar("double", "rank"); st_store((1::N), "rank", rk)
	junk = st_addvar("double", "pobs"); st_store((1::N), "pobs", po)
	junk = st_addvar("double", "nties"); st_store((1::N), "nties", nt)
	st_framecurrent(orig)
}

// rate sub-model (without or with intercept): the expected number of events of every actor as the sum over the events of the
// probability that the actor is the sender (with intercept: the share exp(lnrate) / sum exp(lnrate), the same conditional
// probability). Frame actframe: actorid, actor, observed, expected. Frame perframe: actorid, actor, period, tlo, thi, observed,
// expected, the events being cut into nper periods of equal length in time. Needs dynam_post_run(2, .) before.
void dynam_post_rate(string scalar actframe, string scalar perframe, real scalar nrec, real scalar nper) {
	string scalar orig
	real scalar L, N, n, model, start, i, a, per, tmin, tmax, junk, rmax, tot
	real colvector pr, pv, obs, ex, tm, pj, aid, pid, ob2, ex2, lo, hi
	real matrix E, O, X
	string colvector nm

	orig = st_framecurrent()
	st_framecurrent("__nwdynam_fit")
	L = strtoreal(st_global("_dta[bloblen]"))
	model = strtoreal(st_global("_dta[model]"))
	N = st_numscalar("e(N)"); n = st_numscalar("e(nodes)")
	nm = st_sdata((1::n), "nm")
	E = colshape(st_data(((42 + 1)::(42 + 5 * N)), 1)', 5)
	start = L + 3 * nrec
	pr = st_data(((start + 1)::(start + N * n)), 1)
	tm = E[., 3]
	tmin = min(tm); tmax = max(tm)
	O = J(n, nper, 0); X = J(n, nper, 0)
	for (i = 1; i <= N; i++) {
		pv = pr[((i - 1) * n + 1)::(i * n)]
		pj = (pv :< .)
		if (model == 3) {
			rmax = max(select(pv, pj))
			pv = exp(pv :- rmax) :* pj
		}
		else pv = editmissing(pv, 0)
		tot = sum(pv)
		if (tot <= 0) continue
		pv = pv / tot
		per = (tmax > tmin ? min((nper, 1 + floor((tm[i] - tmin) / (tmax - tmin) * nper))) : 1)
		X[., per] = X[., per] + pv
		O[E[i, 1], per] = O[E[i, 1], per] + 1
	}
	obs = rowsum(O); ex = rowsum(X)
	st_framecurrent(actframe)
	st_addobs(n)
	junk = st_addvar("double", "actorid"); st_store((1::n), "actorid", (1::n))
	junk = st_addvar("strL", "actor"); st_sstore((1::n), "actor", nm)
	junk = st_addvar("double", "observed"); st_store((1::n), "observed", obs)
	junk = st_addvar("double", "expected"); st_store((1::n), "expected", ex)
	st_framecurrent(perframe)
	st_addobs(n * nper)
	aid = (1::n) # J(nper, 1, 1)
	pid = J(n, 1, 1) # (1::nper)
	lo = tmin :+ (pid :- 1) * (tmax - tmin) / nper
	hi = tmin :+ pid * (tmax - tmin) / nper
	junk = st_addvar("double", "actorid"); st_store((1::(n * nper)), "actorid", aid)
	junk = st_addvar("strL", "actor"); st_sstore((1::(n * nper)), "actor", nm[aid])
	junk = st_addvar("double", "period"); st_store((1::(n * nper)), "period", pid)
	junk = st_addvar("double", "tlo"); st_store((1::(n * nper)), "tlo", lo)
	junk = st_addvar("double", "thi"); st_store((1::(n * nper)), "thi", hi)
	junk = st_addvar("double", "observed"); st_store((1::(n * nper)), "observed", vec(O'))
	junk = st_addvar("double", "expected"); st_store((1::(n * nper)), "expected", vec(X'))
	st_framecurrent(orig)
}

// series tools on the variable ll (dependent events in the order of the table frame tabframe); kind 1 Hampel, 2 IQR, 3 Top,
// 4 change points (method 1 PELT, 2 AMOC, 3 BinSeg; moment 1 mean, 2 variance). Adds variable flag to the table frame.
// returns the error code of the plugin (0 = ok); the indices are returned in the variable flag (1 = flagged) of tabframe
real scalar dynam_post_series(string scalar tabframe, real scalar kind, real scalar method, real scalar moment, real scalar minseglen, real scalar par, real scalar window) {
	string scalar orig
	real scalar L, nd, junk, err, cnt
	real colvector x, tm, idx, flag
	real matrix tab

	orig = st_framecurrent()
	st_framecurrent(tabframe)
	x = st_data(., "ll"); tm = st_data(., "time")
	nd = rows(x)
	if (kind == 4 & window < 0) {
		// goldfish's default: the largest number of events at one time point
		window = 1; cnt = 1
		for (junk = 2; junk <= nd; junk++) {
			cnt = (tm[junk] == tm[junk - 1] ? cnt + 1 : 1)
			if (cnt > window) window = cnt
		}
		minseglen = window
		st_local("__nwdynam_window", strofreal(window))
	}
	st_framecurrent("__nwdynam_fit")
	L = strtoreal(st_global("_dta[bloblen]"))
	if (L + 3 * nd > st_nobs()) st_addobs(L + 3 * nd - st_nobs())
	st_store(((L + 1)::(L + nd)), 1, x)
	st_store(((L + nd + 1)::(L + 2 * nd)), 1, tm)
	dynam_post_plugin("40 " + strofreal(L, "%18.0f") + " " + strofreal(nd) + " " + strofreal(kind) + " " + strofreal(method) + " " + strofreal(moment) + " " + strofreal(minseglen) + " " + strofreal(par, "%25.17g") + " " + strofreal(window, "%25.17g"))
	cnt = st_data(1, 2); err = st_data(2, 2)
	idx = J(0, 1, .)
	if (err == 0 & cnt > 0) idx = st_data(((L + 2 * nd + 1)::(L + 2 * nd + cnt)), 1)
	if (rows(idx) > 0) idx = select(idx, idx :>= 1)
	if (rows(idx) > 1 & kind != 4) idx = sort(idx, 1)
	cnt = rows(idx)
	st_framecurrent(tabframe)
	flag = J(nd, 1, 0)
	if (rows(idx) > 0) flag[idx] = J(rows(idx), 1, 1)
	junk = st_addvar("byte", "flag")
	st_store(., "flag", flag)
	st_framecurrent(orig)
	if (err == 0 & cnt > 0) st_matrix("__nwdynam_idx", idx')
	else st_matrix("__nwdynam_idx", J(1, 1, .))
	st_local("__nwdynam_nidx", strofreal(err == 0 ? cnt : 0))
	return(err)
}

end

mata:
mata set matastrict off

/* ==========================================================================================================================
   DyNAM-i (goldfish: model "DyNAMi"; Hoffman, Block, Snijders and Stadtfeld 2020). Face-to-face interactions as joining and leaving of groups.
   dyi_run(): walks through the events in their order, keeps the actor x group state and the past-interaction network, and builds the rows of the
   two likelihoods from the statistics of the effects at the state before each event.
     rate    : one row per actor and interval between two events (y = 1 for the actor of a rate event, exposure = length of the interval), the
               exponential rate of an actor is exp(x'b); fitted as a Poisson regression with an offset.
     choice  : one row per candidate group of a joining event (chosen = 1 for the group that is joined); conditional logit.
   ========================================================================================================================== */
void dyi_err(string scalar msg)
{
	errprintf(msg + "\n")
	_error(198)
}

real scalar dyi_sd(real colvector x) {
	if (rows(x) < 2) return(.)
	return(sqrt(variance(x)))
}

real scalar dyi_gstat(string scalar kind, string scalar sub, real scalar i, real matrix sm, real matrix G, real colvector att, real matrix net, real colvector deg, real scalar nm, real scalar nactors)
{
	real scalar ai, mu, sd, v, m
	real colvector a, d

	/* statistics over the other members sm of the group of actor i (rows(sm) >= 1), or for size over all members nm */
	if (kind == "size") {
		if (sub == "identity") return(nm)
		if (sub == "squared") return(nm^2)
		if (sub == "dummy") return(nm > 2)
		dyi_err("size: unknown subtype " + sub)
	}
	if (kind == "dyad") {
		/* rate: the actor is in a group of two */
		if (sub != "" & sub != "identity") dyi_err("dyad: unknown subtype " + sub)
		return(nm == 2)
	}
	if (kind == "diff" | kind == "sim" | kind == "same" | kind == "alter" | kind == "dyadXdiff" | kind == "sizeXdiff") {
		a = att[sm]
		ai = att[i]
		mu = mean(att); sd = dyi_sd(att)
	}
	if (kind == "dyadXego" | kind == "sizeXego") {
		/* the actor's value times 1 (dyad: the other group has exactly one member) or the group size nm */
		ai = att[i]
		mu = mean(att); sd = dyi_sd(att)
		m = (kind == "dyadXego" ? (rows(sm) == 1) : nm)
		if (sub == "identity") return(m * ai)
		if (sub == "squared") return(m * ai^2)
		if (sub == "centered") return(m * (ai - mu))
		if (sub == "normalized") return(sd > 0 ? m * (ai - mu) / sd : 0)
		dyi_err(kind + ": unknown subtype " + sub)
	}
	if (kind == "dyadXdiff" | kind == "sizeXdiff") {
		m = (kind == "dyadXdiff" ? (rows(sm) == 1) : nm)
		if (sub == "averaged_sum") v = mean(abs(a :- ai))
		else if (sub == "mean") v = abs(mean(a) - ai)
		else if (sub == "min") v = abs(min(a) - ai)
		else if (sub == "max") v = abs(max(a) - ai)
		else dyi_err(kind + ": unknown subtype " + sub)
		return(m * v)
	}
	if (kind == "diff" | kind == "sim") {
		if (sub == "averaged_sum") v = mean(abs(a :- ai))
		else if (sub == "mean") v = abs(mean(a) - ai)
		else if (sub == "mean_squared") v = (mean(a) - ai)^2
		else if (sub == "min") v = abs(min(a) - ai)
		else if (sub == "min_squared") v = (min(a) - ai)^2
		else if (sub == "max") v = abs(max(a) - ai)
		else if (sub == "max_squared") v = (max(a) - ai)^2
		else dyi_err("diff: unknown subtype " + sub)
		return(kind == "sim" ? -v : v)
	}
	if (kind == "same") {
		if (sub == "proportion") return(mean(a :== ai))
		if (sub == "count") return(sum(a :== ai))
		if (sub == "presence") return(min(a :== ai))
		dyi_err("same: unknown subtype " + sub)
	}
	if (kind == "alter") {
		m = mean(a)
		if (sub == "mean") return(m)
		if (sub == "mean_squared") return(m^2)
		if (sub == "mean_centered") return(m - mu)
		if (sub == "mean_centered_squared") return((m - mu)^2)
		if (sub == "mean_normalized") return(sd > 0 ? (m - mu) / sd : 0)
		if (sub == "min") return(min(a))
		if (sub == "min_squared") return(min(a)^2)
		if (sub == "min_centered") return(min(a :- mu))
		if (sub == "min_centered_squared") return(min(a :- mu)^2)
		if (sub == "max") return(max(a))
		if (sub == "max_squared") return(max(a)^2)
		if (sub == "max_centered") return(max(a :- mu))
		if (sub == "max_centered_squared") return(max(a :- mu)^2)
		if (sub == "range") return(max(a) - min(a))
		dyi_err("alter: unknown subtype " + sub)
	}
	if (kind == "tie" | kind == "inertia") {
		d = net[i, sm]'
		if (sub == "count") return(sum(d :> 0))
		if (sub == "proportion") return(mean(d :> 0))
		if (sub == "presence") return(max(d :> 0))
		if (sub == "min") return(min(d))
		if (sub == "mean") return(mean(d))
		if (sub == "max") return(max(d))
		dyi_err(kind + ": unknown subtype " + sub)
	}
	if (kind == "alterpop" | kind == "alterdeg") {
		mu = mean(deg); sd = dyi_sd(deg)
		d = deg[sm]
		if (sub == "mean") return(mean(d))
		if (sub == "mean_centered") return(mean(d) - mu)
		if (sub == "mean_normalized") return(sd > 0 ? (mean(d) - mu) / sd : 0)
		if (sub == "min") return(min(d))
		if (sub == "max") return(max(d))
		dyi_err(kind + ": unknown subtype " + sub)
	}
	dyi_err("unknown DyNAM-i effect " + kind)
	return(.)
}

/* a row of effects: kind, object (attribute or network column number, 0 if none), subtype, joining (rate only) */
real scalar dyi_alone(real matrix G, real scalar i)
{
	real scalar g
	g = selectindex(G[i, .] :== 1)[1]
	return(sum(G[., g]) <= 1)
}

real rowvector dyi_ratestat_i(real scalar i, real matrix G, real matrix ATT, real matrix NETS, real matrix PAST, real matrix PW, string matrix EFF, real scalar n)
{
	real scalar e, P, g, ing, nm, k, jn, mu, sd, v, wi
	real colvector sm, deg, att, members
	real matrix net
	real rowvector out
	string scalar kind, sub

	P = rows(EFF)
	out = J(1, P, 0)
	g = selectindex(G[i, .] :== 1)[1]
	members = selectindex(G[., g] :== 1)
	nm = rows(members)
	ing = (nm > 1)
	sm = select(members, members :!= i)
	deg = rowsum(PAST)
	for (e = 1; e <= P; e++) {
		kind = EFF[e, 1]; sub = EFF[e, 3]; jn = strtoreal(EFF[e, 4])
		k = strtoreal(EFF[e, 2])
		if (kind == "intercept") {
			out[e] = (jn == 1 ? !ing : ing); continue
		}
		wi = (cols(EFF) >= 5 ? strtoreal(EFF[e, 5]) : 0)
		if (wi > 0) deg = rowsum(PW[., ((wi - 1) * n + 1)..(wi * n)])
		else deg = rowsum(PAST)
		if (kind == "ego" | kind == "egopop" | kind == "egodeg") {
			if ((jn == 1 & ing) | (jn == -1 & !ing)) continue
			if (kind == "ego") {
				att = ATT[., k]; v = att[i]; mu = mean(att); sd = dyi_sd(att)
			}
			else {
				v = deg[i]; mu = mean(deg); sd = dyi_sd(deg)
			}
			if (sub == "identity") out[e] = v
			else if (sub == "squared") out[e] = v^2
			else if (sub == "centered") out[e] = v - mu
			else if (sub == "normalized") out[e] = (sd > 0 ? (v - mu) / sd : 0)
			else dyi_err(kind + ": unknown subtype " + sub)
			continue
		}
		/* group effects of the rate: leaving only (joining = -1) */
		if (jn != -1 | !ing) continue
		att = (k > 0 & any(("diff", "same", "alter", "sim", "dyadXdiff", "dyadXego", "sizeXdiff", "sizeXego") :== kind)) ? ATT[., k] : J(n, 1, 0)
		net = (k > 0 & (kind == "tie")) ? NETS[., ((k - 1) * n + 1)..(k * n)] : (wi > 0 ? PW[., ((wi - 1) * n + 1)..(wi * n)] : PAST)
		out[e] = dyi_gstat(kind, sub, i, sm, G, att, net, deg, nm, n)
	}
	return(out)
}

real rowvector dyi_choicestat(real scalar i, real scalar j, real matrix G, real matrix ATT, real matrix NETS, real matrix PAST, real matrix PW, string matrix EFF, real scalar n)
{
	real scalar e, P, k, nm, wi
	real colvector members, sm, deg, att
	real matrix net
	real rowvector out
	string scalar kind, sub

	P = rows(EFF)
	out = J(1, P, 0)
	members = selectindex(G[., j] :== 1)
	nm = rows(members)
	if (nm == 0) return(out)
	sm = select(members, members :!= i)
	for (e = 1; e <= P; e++) {
		kind = EFF[e, 1]; sub = EFF[e, 3]; k = strtoreal(EFF[e, 2])
		wi = (cols(EFF) >= 5 ? strtoreal(EFF[e, 5]) : 0)
		if (wi > 0) deg = rowsum(PW[., ((wi - 1) * n + 1)..(wi * n)])
		else deg = rowsum(PAST)
		if (kind == "size") {
			out[e] = dyi_gstat(kind, sub, i, sm, G, J(n, 1, 0), PAST, deg, nm, n); continue
		}
		if (kind == "dyad") {
			out[e] = (nm == 1); continue
		}
		if (rows(sm) == 0) continue
		att = any(("diff", "same", "alter", "sim", "dyadXdiff", "dyadXego", "sizeXdiff", "sizeXego") :== kind) ? ATT[., k] : J(n, 1, 0)
		net = (kind == "tie") ? NETS[., ((k - 1) * n + 1)..(k * n)] : (wi > 0 ? PW[., ((wi - 1) * n + 1)..(wi * n)] : PAST)
		/* goldfish multiplies the choice effects sizeXdiff and sizeXego by the number of OTHER members of the candidate group */
		out[e] = dyi_gstat(kind, sub, i, sm, G, att, net, deg, (kind == "sizeXdiff" | kind == "sizeXego" ? rows(sm) : nm), n)
	}
	return(out)
}


/* ---- DyNAM-i simulation (nwdynamisim) ---- */
void dyi_store_last(string scalar sub, string matrix EFF, real matrix ATT, real matrix NETS, real rowvector WIN, real scalar n, real rowvector B, real rowvector trange)
{
	external transmorphic scalar __nwi_last
	external real matrix __nwi_ready
	if (rows(__nwi_ready) == 0) {
		__nwi_last = asarray_create("string", 1)
		__nwi_ready = 1
	}
	asarray(__nwi_last, sub + "_EFF", EFF)
	asarray(__nwi_last, sub + "_ATT", ATT)
	asarray(__nwi_last, sub + "_NETS", NETS)
	asarray(__nwi_last, sub + "_WIN", WIN)
	asarray(__nwi_last, sub + "_n", n)
	asarray(__nwi_last, sub + "_B", B)
	asarray(__nwi_last, sub + "_t", trange)
}

real scalar dyi_nextexpiry(real matrix HP, real scalar t, real rowvector WIN)
{
	real scalar w, k, tb, e
	tb = .
	if (rows(HP) == 0) return(tb)
	for (w = 1; w <= cols(WIN); w++) {
		for (k = 1; k <= rows(HP); k++) {
			e = HP[k, 1] + WIN[w]
			if (e > t) {
				if (missing(tb)) tb = e
				else if (e < tb) tb = e
			}
		}
	}
	return(tb)
}

/*
	dyi_simulate(): nsim processes of the groups of interaction from time t0 to t1, everybody alone at t0, from the last rate and the last choice fit of nwdynami.
	An actor alone joins a group at its rate, an actor in a group leaves it at its rate; a joining actor chooses among the other existing groups.
	The rates change when a window of the past interactions expires (the waiting time is then drawn again). Returns the events (rep, time, actor, kind 1 join / -1 leave,
	group, size of the group after the event) in EVL and the interaction spells of every pair (rep, a, b, start, end) in PRS.
*/
void dyi_simulate(real scalar nsim, real scalar t0, real scalar t1, real matrix EVL, real matrix PRS)
{
	external transmorphic scalar __nwi_last
	string matrix EFFr, EFFc
	real matrix ATTr, ATTc, NETSr, NETSc, G, PAST, PWr, PWc, HP, SP, PRSrep
	real rowvector WINr, WINc, Br, Bc, lam, sr, cands, lpc, pr, trr
	real scalar n, rep, t, tot, wait, tb, i, j, k, g, ing, own, b0, P, w, u, acc, a, b, ne, nr, np, newg
	real colvector members

	external real matrix __nwi_ready
	if (rows(__nwi_ready) == 0) {
		errprintf("{p 0 0 2}nwdynamisim needs a fitted rate model and a fitted choice model of nwdynami (the last of each is used).{p_end}\n")
		exit(301)
	}
	if (!asarray_contains(__nwi_last, "rate_B") | !asarray_contains(__nwi_last, "choice_B")) {
		errprintf("{p 0 0 2}nwdynamisim needs a fitted rate model and a fitted choice model of nwdynami (the last of each is used).{p_end}\n")
		exit(301)
	}
	EFFr = asarray(__nwi_last, "rate_EFF"); EFFc = asarray(__nwi_last, "choice_EFF")
	ATTr = asarray(__nwi_last, "rate_ATT"); ATTc = asarray(__nwi_last, "choice_ATT")
	NETSr = asarray(__nwi_last, "rate_NETS"); NETSc = asarray(__nwi_last, "choice_NETS")
	WINr = asarray(__nwi_last, "rate_WIN"); WINc = asarray(__nwi_last, "choice_WIN")
	Br = asarray(__nwi_last, "rate_B"); Bc = asarray(__nwi_last, "choice_B")
	n = asarray(__nwi_last, "rate_n")
	if (n != asarray(__nwi_last, "choice_n")) {
		errprintf("{p 0 0 2}the last rate fit and the last choice fit are not on the same actors.{p_end}\n")
		exit(198)
	}
	P = rows(EFFr)
	b0 = (cols(Br) > P ? Br[P + 1] : 0)
	trr = asarray(__nwi_last, "rate_t")
	if (missing(t0)) t0 = trr[1]
	if (missing(t1)) t1 = trr[2]
	EVL = J(0, 7, .)
	PRS = J(0, 5, .)
	for (rep = 1; rep <= nsim; rep++) {
		G = I(n)
		PAST = J(n, n, 0)
		HP = J(0, 4, .)
		SP = J(n, n, .)          // start of the current interaction of a pair (missing = none)
		t = t0
		ne = 0
		while (1) {
			PWr = (cols(WINr) > 0 ? dyi_pastw(HP, t, WINr, n) : J(n, 0, 0))
			PWc = (cols(WINc) > 0 ? dyi_pastw(HP, t, WINc, n) : J(n, 0, 0))
			lam = J(1, n, 0)
			for (i = 1; i <= n; i++) lam[i] = exp(b0 + dyi_ratestat_i(i, G, ATTr, NETSr, PAST, PWr, EFFr, n) * Br[1..P]')
			tot = sum(lam)
			wait = -ln(runiform(1, 1)) / tot
			tb = dyi_nextexpiry(HP, t, (WINr, WINc))
			if (!missing(tb) & t + wait >= tb & tb < t1) {
				t = tb
				continue
			}
			t = t + wait
			if (t >= t1) break
			u = runiform(1, 1) * tot
			acc = 0
			a = n
			for (i = 1; i <= n; i++) {
				acc = acc + lam[i]
				if (u < acc) {
					a = i
					break
				}
			}
			g = selectindex(G[a, .] :== 1)[1]
			members = selectindex(G[., g] :== 1)
			if (rows(members) <= 1) {
				// a joins another group
				cands = J(1, 0, .)
				for (j = 1; j <= n; j++) if (j != g & sum(G[., j]) > 0) cands = cands, j
				if (cols(cands) == 0) continue
				lpc = J(1, cols(cands), 0)
				for (j = 1; j <= cols(cands); j++) lpc[j] = dyi_choicestat(a, cands[j], G, ATTc, NETSc, PAST, PWc, EFFc, n) * Bc[1..rows(EFFc)]'
				pr = exp(lpc :- max(lpc))
				pr = pr :/ sum(pr)
				u = runiform(1, 1)
				acc = 0
				j = cols(cands)
				for (k = 1; k <= cols(cands); k++) {
					acc = acc + pr[k]
					if (u < acc) {
						j = k
						break
					}
				}
				j = cands[j]
				members = selectindex(G[., j] :== 1)
				for (k = 1; k <= rows(members); k++) {
					b = members[k]
					SP[min((a, b)), max((a, b))] = t
					HP = HP \ (t, a, b, 1)
					PAST[a, b] = PAST[a, b] + 1
					PAST[b, a] = PAST[b, a] + 1
				}
				G[a, .] = J(1, n, 0)
				G[a, j] = 1
				ne++
				EVL = EVL \ (rep, t, a, 1, j, rows(members) + 1, .)
			}
			else {
				// a leaves its group
				for (k = 1; k <= rows(members); k++) {
					b = members[k]
					if (b == a) continue
					i = min((a, b)); j = max((a, b))
					if (!missing(SP[i, j])) {
						if (t > SP[i, j]) PRS = PRS \ (rep, i, j, SP[i, j], t)
						SP[i, j] = .
					}
				}
				G[a, .] = J(1, n, 0)
				newg = selectindex(colsum(G) :== 0)[1]
				G[a, newg] = 1
				ne++
				EVL = EVL \ (rep, t, a, -1, g, rows(members) - 1, .)
			}
		}
		// close the open interactions at the end
		for (i = 1; i < n; i++) for (j = i + 1; j <= n; j++) if (!missing(SP[i, j])) if (t1 > SP[i, j]) PRS = PRS \ (rep, i, j, SP[i, j], t1)
	}
	EVL = EVL[., 1..6]
}

/*
  EV: one row per event in processing order: type (1 dependent, 2 exogenous, 3 past interaction), time, a, b, increment.
  OPP: one row per joining event (dependent type, increment > 0, in order) with 1 for the candidate groups.
  mode: "rate" or "choice". Returns the row matrix described above: eventid, actor/group, y, exposure, statistics.
*/
/*
  Data preparation for DyNAM-i (goldfish: defineGroups_interaction). REC: one row per interaction (actor a, actor b, start, end) of two actors
  in 1..n. At every time at which an interaction starts or ends the groups are the interaction groups of the actors (an actor is put in the
  group of its lowest-numbered interaction partner when that has a lower number, as in goldfish), and the change from the groups before to the groups
  after is written as dependent events (leaving and joining a group), exogenous events (the actor's own singleton group appears or disappears) and
  past-interaction events (the new group mates). Where goldfish draws the order of simultaneous changes at random, this uses the ascending order.
  Returns EV (type 1 dependent, 2 exogenous, 3 past interaction; time, a, b, increment: in processing order) and OPP (one row per joining event:
  1 for the groups that can be joined).
*/
real scalar dyi_freeid(real colvector cg, real scalar n)
{
	real scalar g
	for (g = 1; g <= n; g++) if (!any(cg :== g)) return(g)
	return(.)
}

void dyi_prep(real matrix REC, real scalar n, real matrix EV, real matrix OPP)
{
	real colvector times, cg, tg, sz, order0, members, prevg, avail, taken, others, mv, pgm, single0, act, gm
	real matrix A, TG
	real scalar ti, t, i, j, r, a, b, g, T, kept, newkept, newg, pg, mx, ntimes, nn, k, anyact
	real rowvector opp

	times = uniqrows(sort(REC[., 3] \ REC[., 4], 1))
	cg = (1::n)
	EV = J(0, 6, .)
	OPP = J(0, n, 0)
	order0 = 0
	for (ti = 1; ti <= rows(times); ti++) {
		t = times[ti]
		/* the groups at time t */
		A = J(n, n, 0)
		for (r = 1; r <= rows(REC); r++) {
			if (REC[r, 3] <= t & REC[r, 4] > t) {
				A[REC[r, 1], REC[r, 2]] = 1
				A[REC[r, 2], REC[r, 1]] = 1
			}
		}
		tg = J(n, 1, 0)
		g = 1
		for (a = 1; a <= n; a++) {
			nn = selectindex(A[a, .] :== 1)
			if (cols(nn) > 0) if (min(nn) < a) {
				tg[a] = tg[min(nn)]
				continue
			}
			tg[a] = g
			g++
		}
		sz = J(n, 1, 0)
		for (a = 1; a <= n; a++) sz[tg[a]] = sz[tg[a]] + 1
		/* groups of size > 1 at the start of this time (singletons are the others) */
		single0 = J(n, 1, 0)
		for (g = 1; g <= n; g++) single0[g] = (sum(cg :== g) == 1)
		taken = J(0, 1, .)
		/* the groups with more than one actor, in ascending order of their first actor */
		for (T = 1; T <= max(tg); T++) {
			if (sz[T] <= 1) continue
			members = selectindex(tg :== T)
			prevg = uniqrows(cg[members])
			avail = J(0, 1, .)
			for (j = 1; j <= rows(prevg); j++) if (!any(taken :== prevg[j])) avail = avail \ prevg[j]
			newkept = 0
			if (rows(avail) > 0) {
				gm = J(rows(avail), 1, 0)
				for (j = 1; j <= rows(avail); j++) gm[j] = sum(cg :== avail[j])
				if (max(gm) > 1) avail = select(avail, gm :> 1)
				kept = avail[1]
			}
			else {
				newkept = 1
				kept = dyi_freeid(cg, n)
			}
			taken = taken \ kept
			/* the actors that move to the kept group, previous group by previous group */
			mv = (newkept ? members : select(members, cg[members] :!= kept))
			pgm = uniqrows(cg[mv])
			for (j = 1; j <= rows(pgm); j++) {
				pg = pgm[j]
				for (k = 1; k <= rows(mv); k++) {
					a = mv[k]
					if (cg[a] != pg) continue
					newg = .
					if (!single0[pg]) {
						order0++
						EV = EV \ (1, t, a, pg, -1, order0)
						newg = dyi_freeid(cg, n)
						order0++
						EV = EV \ (2, t, a, newg, 1, order0)
						cg[a] = newg
					}
					order0++
					EV = EV \ (1, t, a, kept, 1, order0)
					OPP = OPP \ J(1, n, 0)
					OPP[rows(OPP), uniqrows(cg)'] = J(1, rows(uniqrows(cg)), 1)
					others = selectindex(cg :== kept)
					for (i = 1; i <= rows(others); i++) {
						order0++
						EV = EV \ (3, t, a, others[i], 1, order0)
					}
					cg[a] = kept
					order0++
					EV = EV \ (2, t, a, (single0[pg] ? pg : newg), -1, order0)
				}
			}
		}
		/* the actors that are alone in their new group and leave the group they are in */
		act = selectindex(sz[tg] :== 1)
		if (rows(act) > 0) {
			prevg = uniqrows(cg[act])
			for (j = 1; j <= rows(prevg); j++) {
				pg = prevg[j]
				if (sum(cg :== pg) <= 1) continue
				gm = selectindex(cg :== pg)
				mx = max(sz[tg[gm]] :> 1)
				if (mx == 0) gm = gm[2::rows(gm)]
				else gm = select(gm, sz[tg[gm]] :== 1)
				for (k = 1; k <= rows(gm); k++) {
					a = gm[k]
					order0++
					EV = EV \ (1, t, a, pg, -1, order0)
					newg = dyi_freeid(cg, n)
					cg[a] = newg
					order0++
					EV = EV \ (2, t, a, newg, 1, order0)
				}
			}
		}
	}
}

/*
  dyi_parseterms(): the effects of nwdynami as a string matrix for dyi_run(): one term per row, separated by "|" in the text:
    kind [attribute or network name] [subtype] [joining: 1 or -1] [window(#)]
  Returns EFF (kind, object number, subtype, joining, window number), lists the actor attributes (attn) and networks (netn) used, the distinct
  windows (win) and the coefficient labels. mode is "rate" or "choice".
*/
string matrix dyi_parseterms(string scalar txt, string scalar mode, string rowvector attn, string rowvector netn, real rowvector win, string colvector labs)
{
	string rowvector parts, tk
	string matrix EFF
	string scalar kind, obj, sub, jn, wtxt, lab, tok, dsub
	real scalar i, j, k, w, hasobj, isnet, ratesonly, chonly, nt
	string rowvector attrkinds, netkinds, ratekinds, chkinds, allkinds

	attrkinds = ("ego", "diff", "same", "alter", "sim", "dyadXdiff", "dyadXego", "sizeXdiff", "sizeXego")
	netkinds = ("tie")
	allkinds = ("intercept", "ego", "diff", "same", "alter", "sim", "tie", "size", "egopop", "egodeg", "alterpop", "alterdeg", "inertia", "dyad", "dyadXdiff", "dyadXego", "sizeXdiff", "sizeXego")
	parts = tokens(txt, "|")
	parts = select(parts, parts :!= "|")
	EFF = J(0, 5, "")
	attn = J(1, 0, ""); netn = J(1, 0, ""); win = J(1, 0, .)
	labs = J(0, 1, "")
	for (i = 1; i <= cols(parts); i++) {
		tk = tokens(strtrim(parts[i]))
		if (cols(tk) == 0) continue
		kind = strlower(tk[1])
		if (!any(strlower(allkinds) :== kind)) dyi_err("nwdynami: unknown effect '" + kind + "'")
		kind = allkinds[selectindex(strlower(allkinds) :== kind)[1]]
		ratesonly = any(("intercept", "ego", "egopop", "egodeg") :== kind)
		chonly = 0
		if (ratesonly & mode == "choice") dyi_err("nwdynami: effect '" + kind + "' is for the rate sub-model only")
		if (chonly & mode == "rate") dyi_err("nwdynami: effect '" + kind + "' is for the choice sub-model only")
		isnet = any(netkinds :== kind)
		hasobj = (any(attrkinds :== kind) | isnet)
		k = 2
		obj = ""
		if (hasobj) {
			if (cols(tk) < 2) dyi_err("nwdynami: effect '" + kind + "' needs a " + (isnet ? "network" : "variable of the actor frame"))
			obj = tk[2]
			k = 3
		}
		dsub = ""
		if (kind == "ego") dsub = "identity"
		else if (kind == "diff" | kind == "sim" | kind == "dyadXdiff" | kind == "sizeXdiff") dsub = "averaged_sum"
		else if (kind == "dyadXego" | kind == "sizeXego") dsub = "identity"
		else if (kind == "same") dsub = "proportion"
		else if (kind == "alter") dsub = "mean"
		else if (kind == "tie" | kind == "inertia") dsub = "proportion"
		else if (kind == "size") dsub = "identity"
		else if (kind == "egopop" | kind == "egodeg") dsub = "normalized"
		else if (kind == "alterpop" | kind == "alterdeg") dsub = "mean_normalized"
		sub = dsub
		jn = (kind == "intercept" | kind == "ego" | kind == "egopop" | kind == "egodeg") ? "1" : "-1"
		wtxt = ""
		for (j = k; j <= cols(tk); j++) {
			tok = strlower(tk[j])
			if (substr(tok, 1, 7) == "window(" & substr(tok, strlen(tok), 1) == ")") wtxt = substr(tok, 8, strlen(tok) - 8)
			else if (tok == "1" | tok == "-1") jn = tok
			else sub = tok
		}
		if (mode == "choice") jn = ""
		w = 0
		if (wtxt != "") {
			if (kind != "inertia" & kind != "alterpop" & kind != "alterdeg" & kind != "egopop" & kind != "egodeg") dyi_err("nwdynami: window() applies to the effects of the past-interaction network (inertia, alterpop, alterdeg, egopop, egodeg)")
			if (strtoreal(wtxt) >= . | strtoreal(wtxt) <= 0) dyi_err("nwdynami: window(" + wtxt + ") must be a positive number")
			w = selectindex(win :== strtoreal(wtxt))
			if (cols(w) == 0) {
				win = win, strtoreal(wtxt)
				w = cols(win)
			}
		}
		k = 0
		if (hasobj) {
			if (isnet) {
				k = selectindex(netn :== obj)
				if (cols(k) == 0) {
					netn = netn, obj
					k = cols(netn)
				}
			}
			else {
				k = selectindex(attn :== obj)
				if (cols(k) == 0) {
					attn = attn, obj
					k = cols(attn)
				}
			}
		}
		EFF = EFF \ (kind, strofreal(k), sub, jn, strofreal(w))
		lab = kind + (obj != "" ? "_" + obj : "") + (sub != dsub ? "_" + sub : "") + (jn == "-1" & any(("ego", "egopop", "egodeg") :== kind) ? "_leave" : (jn == "1" & any(("diff", "same", "alter", "sim", "tie", "size", "alterpop", "alterdeg", "inertia", "dyad", "dyadXdiff", "dyadXego", "sizeXdiff", "sizeXego") :== kind) ? "_join" : "")) + (w > 0 ? "_w" + strofreal(win[w]) : "")
		labs = labs \ lab
	}
	if (rows(EFF) == 0) dyi_err("nwdynami: give at least one effect in terms()")
	return(EFF)
}

/* number of time points at which the groups implied by the events differ from the interaction groups of the records (0 for a correct preparation) */
real scalar dyi_partition_check(real matrix EV, real matrix REC, real scalar n)
{
	real matrix G, A, same1, same2
	real colvector tg
	real scalar e, t, a, g, bad, ne, i
	real rowvector nb

	G = I(n)
	bad = 0
	ne = rows(EV)
	for (e = 1; e <= ne; e++) {
		if (EV[e, 1] != 3) G[EV[e, 3], EV[e, 4]] = G[EV[e, 3], EV[e, 4]] + EV[e, 5]
		if (any(G :< 0)) bad++
		if (e == ne) {
			t = EV[e, 2]
		}
		else if (EV[e + 1, 2] != EV[e, 2]) {
			t = EV[e, 2]
		}
		else continue
		A = J(n, n, 0)
		for (i = 1; i <= rows(REC); i++) {
			if (REC[i, 3] <= t & REC[i, 4] > t) {
				A[REC[i, 1], REC[i, 2]] = 1
				A[REC[i, 2], REC[i, 1]] = 1
			}
		}
		tg = J(n, 1, 0)
		g = 1
		for (a = 1; a <= n; a++) {
			nb = selectindex(A[a, .] :== 1)
			if (cols(nb) > 0) {
				if (min(nb) < a) {
					tg[a] = tg[min(nb)]
					continue
				}
			}
			tg[a] = g
			g++
		}
		same1 = ((tg * J(1, n, 1)) :== (J(n, 1, 1) * tg'))
		same2 = (G * G') :> 0
		if (any(same1 :!= same2)) bad++
	}
	return(bad)
}

real matrix dyi_pastw(real matrix HP, real scalar now, real rowvector WIN, real scalar n)
{
	real matrix PW, M
	real scalar w, r
	PW = J(n, n * cols(WIN), 0)
	for (w = 1; w <= cols(WIN); w++) {
		M = J(n, n, 0)
		for (r = 1; r <= rows(HP); r++) {
			if (HP[r, 1] >= now - WIN[w]) {
				M[HP[r, 2], HP[r, 3]] = M[HP[r, 2], HP[r, 3]] + HP[r, 4]
				if (HP[r, 2] != HP[r, 3]) M[HP[r, 3], HP[r, 2]] = M[HP[r, 3], HP[r, 2]] + HP[r, 4]
			}
		}
		PW[., ((w - 1) * n + 1)..(w * n)] = M
	}
	return(PW)
}

/* the past-interaction networks as they are just after time now: an interaction that began exactly a window ago has expired (dyi_pastw() still counts it) */
real matrix dyi_pastw_after(real matrix HP, real scalar now, real rowvector WIN, real scalar n)
{
	real matrix PW, M
	real scalar w, r
	PW = J(n, n * cols(WIN), 0)
	for (w = 1; w <= cols(WIN); w++) {
		M = J(n, n, 0)
		for (r = 1; r <= rows(HP); r++) {
			if (HP[r, 1] > now - WIN[w]) {
				M[HP[r, 2], HP[r, 3]] = M[HP[r, 2], HP[r, 3]] + HP[r, 4]
				if (HP[r, 2] != HP[r, 3]) M[HP[r, 3], HP[r, 2]] = M[HP[r, 3], HP[r, 2]] + HP[r, 4]
			}
		}
		PW[., ((w - 1) * n + 1)..(w * n)] = M
	}
	return(PW)
}

real matrix dyi_run(string scalar mode, real matrix EV, real matrix OPP, real matrix ATT, real matrix NETS, string matrix EFF, real scalar n, real scalar nrowsmax, real rowvector WIN)
{
	real matrix G, PAST, R, S, PW, HP, PWs
	real scalar e, ne, tprev, dt, a, b, incr, type, joink, r, i, j, P, nr, s0, nx
	real rowvector cands

	P = rows(EFF)
	G = I(n)
	PAST = J(n, n, 0)
	ne = rows(EV)
	R = J(nrowsmax, 4 + P, .)
	nr = 0
	joink = 0
	HP = J(0, 4, .)
	PW = J(n, n * max((cols(WIN), 1)), 0)
	tprev = EV[1, 2]
	for (e = 1; e <= ne; e++) {
		type = EV[e, 1]; dt = EV[e, 2] - tprev; a = EV[e, 3]; b = EV[e, 4]; incr = EV[e, 5]
		if (cols(WIN) > 0 & rows(HP) > 0) PW = dyi_pastw(HP, EV[e, 2], WIN, n)
		if (mode == "rate") {
			if (dt > 0 & cols(WIN) > 0) {
				/* a window of the past interactions expires inside the interval: the statistics change there, so the interval is split (as in goldfish) */
				s0 = tprev
				PWs = dyi_pastw_after(HP, s0, WIN, n)
				nx = dyi_nextexpiry(HP, s0, WIN)
				while (!missing(nx) & nx < EV[e, 2]) {
					if (nr + n + 2 > nrowsmax) {
						R = R \ J(nrowsmax, 4 + P, .)
						nrowsmax = 2 * nrowsmax
					}
					for (i = 1; i <= n; i++) {
						nr++
						R[nr, .] = (e, i, 0, nx - s0, dyi_ratestat_i(i, G, ATT, NETS, PAST, PWs, EFF, n))
					}
					s0 = nx
					PWs = dyi_pastw_after(HP, s0, WIN, n)
					nx = dyi_nextexpiry(HP, s0, WIN)
				}
				dt = EV[e, 2] - s0
			}
			if (type == 1) {
				if (dt > 0) {
					for (i = 1; i <= n; i++) {
						nr++
						R[nr, .] = (e, i, (i == a), dt, dyi_ratestat_i(i, G, ATT, NETS, PAST, PW, EFF, n))
					}
				}
				else {
					nr++
					R[nr, .] = (e, a, 1, 0, dyi_ratestat_i(a, G, ATT, NETS, PAST, PW, EFF, n))
				}
			}
			else if (dt > 0) {
				for (i = 1; i <= n; i++) {
					nr++
					R[nr, .] = (e, i, 0, dt, dyi_ratestat_i(i, G, ATT, NETS, PAST, PW, EFF, n))
				}
			}
		}
		else if (type == 1 & incr > 0) {
			joink++
			cands = selectindex(OPP[joink, .] :!= 0)
			for (j = 1; j <= cols(cands); j++) {
				nr++
				R[nr, .] = (joink, cands[j], (cands[j] == b), a, dyi_choicestat(a, cands[j], G, ATT, NETS, PAST, PW, EFF, n))
			}
		}
		if (type == 3) {
			HP = HP \ (EV[e, 2], a, b, incr)
			PAST[a, b] = PAST[a, b] + incr
			if (a != b) PAST[b, a] = PAST[b, a] + incr
		}
		else G[a, b] = G[a, b] + incr
		tprev = EV[e, 2]
		if (nr + n + 2 > nrowsmax) {
			R = R \ J(nrowsmax, 4 + P, .)
			nrowsmax = 2 * nrowsmax
		}
	}
	if (mode == "rate" & cols(WIN) > 0) {
		/* goldfish goes on until the last window has expired: the intervals after the last event up to each expiry are right-censored intervals of the rate model */
		s0 = tprev
		nx = dyi_nextexpiry(HP, s0, WIN)
		while (!missing(nx)) {
			PWs = dyi_pastw_after(HP, s0, WIN, n)
			if (nr + n + 2 > nrowsmax) {
				R = R \ J(nrowsmax, 4 + P, .)
				nrowsmax = 2 * nrowsmax
			}
			for (i = 1; i <= n; i++) {
				nr++
				R[nr, .] = (ne, i, 0, nx - s0, dyi_ratestat_i(i, G, ATT, NETS, PAST, PWs, EFF, n))
			}
			s0 = nx
			nx = dyi_nextexpiry(HP, s0, WIN)
		}
	}
	return(R[1::nr, .])
}

end
