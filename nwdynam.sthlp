{smcl}
{* *! version 1.14.1  12dec2026 author: Thomas Grund}{...}
{marker topic}
{helpb nwtopical##models:Statistical models (separate packages)}


{title:Title}

{p2colset 9 15 22 2}{...}
{p2col :nwdynam  {hline 2}}Dynamic Network Actor Model - choice, rate, and choice_coordination sub-models (MLE){p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 17 2}
{cmdab: nwdynam}
[{it:{help netname}}]
{cmd:,}
[{opt submodel(string)}
{opt seed(#)}
{opt ci}
{opt level(#)}
{it:display_options}
{opt sequential}
{opt inertia}
{opt recip}
{opt indeg}
{opt outdeg}
{opt trans}
{opt cycle}
{opt commonsender}
{opt commonreceiver}
{opt four}
{opt nodetrans}
{opth same(varlist)}
{opth diff(varlist)}
{opth sim(varlist)}
{opth ego(varlist)}
{opth alter(varlist)}
{opth tertius(varlist)}
{opt egoalterint(varlist)}
{opt inertiawindow(#)}
{opt recipwindow(#)}
{opt indegwindow(#)}
{opt outdegwindow(#)}
{opt tertiuswindow(#)}
{opt weightedinertia}
{opt weightedrecip}
{opt weightedindeg}
{opt weightedoutdeg}
{opt controls(#)}
{opt totaldeg}
{opt inertiadecay(#)}
{opt recipdecay(#)}
{opt indegdecay(#)}
{opt outdegdecay(#)}
{opt recency(string)}
{opt opportunities(varlist)}
{opt oppframe(framename)}
{opt tie(netname)}
{opt netterms(string)}
{opt replacenets(netlist)}
{opt transform(effect fn ...)}
{opt tertiusagg(fn)}
{opt fix(effect=value ...)}
{opt scorefrom(#)}
{opt scoreto(#)}
{opt ignorerep(string)}
{opt change(varname netname [...])}
{opt increment}
{opt present(varname)}
{opt compchange(netname)}
{opt intercept}]


{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:General}
{synopt:{opt submodel(string)}}which DyNAM sub-model to fit - {bf:choice} (the default), {bf:rate}, or {bf:choice_coordination}; see {bf:Description} below{p_end}
{synopt:{opt seed(#)}}random-number seed set before estimation, an integer between 0 and 2147483647; the default effects of the choice and the rate sub-model (without window, weighted effect,
{opt opportunities()}, {opt tie()} or two-mode network) start the optimizer from fixed values, all other effect sets from random values near zero, so the seed makes those fits reproducible{p_end}
{synopt:{opt ci}}Show the confidence intervals in the coefficient table. By default the table shows the coefficient names in full, and the intervals are left out (as with {opt noci}) at a
{cmd:set linesize} below 100, where names of up to 32 characters do not fit next to them. With {opt ci} the intervals are shown and long names are cut (e.g. {cmd:weightedine~a}){p_end}
{synopt:{opt level(#)}}confidence level of the intervals; giving it also shows them, as {opt ci}; default {cmd:level(95)} or as set by {cmd:set level}{p_end}
{synopt:{it:{help estimation_options##display_options:display_options}}}{opt noci}, {opt nopvalues}, {opt cformat(%fmt)}, {opt pformat(%fmt)}, {opt sformat(%fmt)} and the other display options of
Stata's estimation commands{p_end}
{synopt:{opt sequential}}process events with identical times one after another instead of jointly; see {bf:Events with identical times}{p_end}

{syntab:Effects (no decay - the entire prior event history counts equally)}
{synopt:{opt inertia}}choice and choice_coordination sub-models{p_end}
{synopt:{opt recip}}choice sub-model only{p_end}
{synopt:{opt indeg}}all sub-models (different meaning in choice and rate - see {bf:Description}){p_end}
{synopt:{opt outdeg}}choice and rate sub-models (different meaning in each - see {bf:Description}){p_end}
{synopt:{opt trans}}choice and choice_coordination sub-models - two-path closure (transitivity){p_end}
{synopt:{opt cycle}}choice sub-model only - two-path closure (cyclical){p_end}
{synopt:{opt commonsender}}choice sub-model only - two-path closure (common sender){p_end}
{synopt:{opt commonreceiver}}choice sub-model only - two-path closure (common receiver){p_end}
{synopt:{opt four}}choice and choice_coordination sub-models - three-path closure{p_end}
{synopt:{opt nodetrans}}all sub-models - embeddedness in transitive structures{p_end}
{synopt:{opth same(varlist)}}choice and choice_coordination sub-models - homophily on a per-actor covariate; may be a string variable; several variables, one effect each{p_end}
{synopt:{opth diff(varlist)}}choice and choice_coordination sub-models - heterophily (absolute difference) on per-actor covariates{p_end}
{synopt:{opth sim(varlist)}}choice and choice_coordination sub-models - homophily by similarity (negative absolute difference) on per-actor covariates{p_end}
{synopt:{opth ego(varlist)}}rate sub-model only - the candidate's own covariate value, no comparison{p_end}
{synopt:{opth alter(varlist)}}choice and choice_coordination sub-models - the candidate receiver's own covariate value, no comparison{p_end}
{synopt:{opth tertius(varlist)}}all sub-models - mean covariate value of the candidate's own in-neighbors{p_end}
{synopt:{opt egoalterint(varlist)}}choice and choice_coordination sub-models - interaction of the sender's and candidate's own covariate values (exactly two numeric variables){p_end}

{syntab:Windowed effects (real-time recency cutoff - self-activating, see Description)}
{synopt:{opt inertiawindow(#)}}choice and choice_coordination sub-models - recency cutoff on {opt inertia}; self-activates {opt inertia}{p_end}
{synopt:{opt recipwindow(#)}}choice sub-model only - recency cutoff on {opt recip}; self-activates {opt recip}{p_end}
{synopt:{opt indegwindow(#)}}rate and choice_coordination sub-models - recency cutoff on {opt indeg}; self-activates {opt indeg}{p_end}
{synopt:{opt outdegwindow(#)}}rate sub-model only - recency cutoff on {opt outdeg}; self-activates {opt outdeg}{p_end}
{synopt:{opt tertiuswindow(#)}}all three sub-models - recency cutoff on {opt tertius()}: only the ties of the last # time units count; needs {opt tertius()}{p_end}

{syntab:Weighted effects (tie value instead of presence - self-activating, see Description)}
{synopt:{opt weightedinertia}}choice and choice_coordination sub-models - self-activates {opt inertia}{p_end}
{synopt:{opt weightedrecip}}choice sub-model only - self-activates {opt recip}{p_end}
{synopt:{opt weightedindeg}}all three sub-models - self-activates {opt indeg}{p_end}
{synopt:{opt weightedoutdeg}}choice and rate sub-models - self-activates {opt outdeg}{p_end}

{syntab:Total degree, decayed counts and recency}
{synopt:{opt totaldeg}}choice and rate sub-models - total degree of the candidate receiver (choice) or of the sender (rate): the {opt indeg} and the {opt outdeg} statistic added; see
{bf:Total degree, decay and recency}{p_end}
{synopt:{opt inertiadecay(#)}}choice sub-model - decayed count of the events from the sender to the candidate; # is the half-life{p_end}
{synopt:{opt recipdecay(#)}}choice sub-model - decayed count of the events from the candidate to the sender{p_end}
{synopt:{opt indegdecay(#)}}choice sub-model - decayed count of all events received by the candidate{p_end}
{synopt:{opt outdegdecay(#)}}choice sub-model - decayed count of all events sent by the candidate{p_end}
{synopt:{opt recency(string)}}recency effects 1/(t - t' + 1); choice: {bf:continue}, {bf:sendreceiver}, {bf:receivereceiver}; rate: {bf:sendsender}, {bf:receivesender}{p_end}

{syntab:Opportunity restriction (choice sub-model only)}
{synopt:{opt controls(#)}}case-control sampling of the risk set: the realised receiver and # other candidates drawn at random for every event; see {bf:Case-control sampling}{p_end}
{synopt:{opt opportunities(varlist)}}per-event candidate risk-set restriction; see {bf:Description} below{p_end}
{synopt:{opt oppframe(framename)}}the frame that holds the two variables of {opt opportunities()}, so that the covariates can stay in the dataset in memory{p_end}

{syntab:Cross-network effects}
{synopt:{opt tie(netname)}}choice and choice_coordination sub-models - presence in another network, an ordinary one or one that changes over time; see {bf:Description} below{p_end}
{synopt:{opt netterms(terms)}}choice and choice_coordination sub-models - effects on other networks (tie, closure effects, mixed closures with two networks) and {opt tertiusdiff}, each with its own
{opt window()}, {opt weighted} and {opt ignorerep}; see {bf:Effects on other networks} below{p_end}
{synopt:{opt replacenets(netlist)}}event networks of {opt netterms()} whose event values are new values of the dyad (a dyadic covariate that changes over time) instead of increments{p_end}
{synopt:{opt transform(effect fn ...)}}weighted effects - apply {it:fn} ({bf:sqrt}, {bf:log1p}, {bf:square} or {bf:cube})
to the count of the named weighted effect ({bf:weightedinertia}, {bf:weightedrecip},
{bf:weightedindeg}, {bf:weightedoutdeg}); goldfish's {it:transformFun}{p_end}
{synopt:{opt tertiusagg(fn)}}{opt tertius()} - aggregate the attribute of the in-neighbours by {bf:mean} (default), {bf:sum}, {bf:max} or {bf:min}; goldfish's {it:aggregateFun}; not with
{opt tertiuswindow()}{p_end}
{synopt:{opt fix(effect=value ...)}}keep the named coefficients at the given values and estimate the others; goldfish's {it:fixedParameters}. The fixed coefficients have no standard error and are
listed in {cmd:e(fixed)}{p_end}
{synopt:{opt scorefrom(#)}}events before this time update the network but do not enter the likelihood; goldfish's {it:startTime}. Not with {opt intercept}, {opt opportunities()} or
{opt submodel(choice_coordination)}{p_end}
{synopt:{opt scoreto(#)}}events after this time are left out; goldfish's {it:endTime}{p_end}
{synopt:{opt ignorerep(effects)}}choice and choice_coordination sub-models - the named effects are set to 0 for the pairs that already have a tie in the dependent network{p_end}

{syntab:Time-varying covariates}
{synopt:{opt change(varname netname [...])}}the covariate {it:varname} changes over time; {it:netname} holds its change events (pairs, one per changing covariate); see {bf:Time-varying covariates}
below{p_end}
{synopt:{opt increment}}the values of the change events are increments of the current value instead of new values{p_end}

{syntab:Composition change}
{synopt:{opt present(varname)}}0/1 variable of the dataset: 1 = the actor is present at the start of the log, 0 = absent; default: everybody is present; see {bf:Composition change} below{p_end}
{synopt:{opt compchange(netname)}}event network of the actors who join (value 1) or leave (value 0) the network over the log; see {bf:Composition change} below{p_end}

{syntab:Intercept (rate sub-model only)}
{synopt:{opt intercept}}genuinely continuous-time competing-risks hazard; see {bf:Description} below{p_end}
{synoptline}
{p2colreset}{...}
{pstd}Typed without arguments (or with display options only: {opt ci}, {opt level()}, ...) after an {cmd:nwdynam} fit, {cmd:nwdynam} redisplays
those results; {cmd:estimates replay} works as well. Without an earlier {cmd:nwdynam} fit, {cmd:nwdynam} alone fits the
default model of the current network.{p_end}

{pstd}{bf:Event data}: every event must have a time, a sender and a receiver that are actors of the network, and a
sender different from the receiver. Events without a time or with a missing actor are refused (error 416), and so are
self-loops (error 3498); drop such rows before {help nwset}.{p_end}

{pstd}{bf:Event values}: a third variable in {help nwset} gives each event a value
({cmd:nwset sender receiver value, eventtime(time)}); without it every event has the value 1. As in {cmd:goldfish},
where the value is the {it:increment} of the event, the value of an event is added to the tie from its sender to its
receiver (on an undirected network to the tie between the two). A tie exists while its value is above 0: an event with
the value 0 creates no tie, and a negative value can remove one. The unweighted effects use whether a tie exists, the
weighted effects use the value of the tie. As in {cmd:goldfish}, the unweighted {opt indeg} and {opt outdeg} add the
sign of each tie value, so a tie whose value is below 0 counts -1 (inside a window this happens when an event with a
negative value outlives the event it cancelled). With only positive values, the unweighted effects are the same as
without values. Events with a missing value are refused (error 416).{p_end}
{pstd}Giving no effect option at all fits the default effects of the chosen sub-model ({opt inertia}, {opt recip}, {opt indeg} for choice;
{opt indeg}, {opt outdeg} for rate; {opt inertia}, {opt indeg} for choice_coordination). Giving
one or more restricts the fit to exactly those. See {bf:Effect selection} below.{p_end}


{title:Description}

{pstd}
{cmd:nwdynam} fits a Dynamic Network Actor Model (Stadtfeld & Block 2017, "Interactions, Actors,
and Time: Dynamic Network Actor Models for Relational Events," {it:Sociological Science} 4,
318-352) to a timestamped sequence of directed dyadic events - the same kind of data
{help nwrem} works on, but factored differently. DyNAM splits the process into two conditionally
independent sub-models given the event history so far: a {bf:rate} sub-model (which actor acts
next) and a {bf:choice} sub-model (given that actor, which other actor they choose - a
conditional logit over the receiver set).

{marker ties}{...}
{pstd}
{bf:Events with identical times.} As in {cmd:goldfish}, events that have exactly the same time are
{it:simultaneous}: the statistics of every event of a time point are computed from the network as it was
{it:before} that time point, and the network is updated only after the whole group has been evaluated. The order of
the rows within a group therefore does not matter (all events of the group share one risk set state; each
contributes its own term to the log likelihood). With {opt intercept}, the time between events is zero inside a group.
Windowed effects see the group at its common time. Data without tied times are not affected. Coarsening the time
stamps of a log (rounding to days, say) creates ties and changes the estimates: that is intended, and it matches
{cmd:goldfish}. {opt sequential} processes events with equal times
one after another in the order in which the network lists them, each seeing the earlier ones of its group (this is
what {help nwrem} does). A note under the header says how many events share a time point.

{pstd}
By default, both sub-models fit here use the ordinal partial likelihood (Cox-style, using only the
ORDER events happened in, never real elapsed time) - the same convention {help nwrem} already uses
throughout this package. The NO-intercept rate case (the {opt submodel(rate)} default) turns out to
be exactly this same ordinal partial likelihood, just over a different risk set than the choice
sub-model (verified against the reference R implementation on both a toy example and real data).
{opt intercept} (rate sub-model only) requests the genuinely DIFFERENT, continuous-time competing-
risks hazard variant instead - see its own paragraph below.

{pstd}
{cmd:nwdynam} requires {it:netname} to already be declared as an event-type temporal
network via {help nwset}'s {opt eventtime(varname)} option; it must be directed (or two-mode) for the choice and rate
sub-models and undirected for {opt submodel(choice_coordination)}:

	{cmd:nwset sender receiver, eventtime(t) directed name(mynet)}
	{cmd:nwdynam mynet}
	{cmd:nwdynam mynet, submodel(rate)}

{pstd}
{opt intercept} requests goldfish's own genuinely continuous-time
competing-risks hazard variant of the rate sub-model - each actor is modeled as an independent
Poisson clock with hazard {it:exp(beta'X_i(t))}, and the fitted model becomes sensitive to the
ACTUAL SCALE of elapsed real time between events (matching {it:netname}'s own {opt eventtime()}
values), not just their order - {cmd:goldfish}'s own {cmd:teaching1.Rmd} vignette: "an intercept of
-14 means a waiting time of 334 hours." Matches {cmd:goldfish}'s own convention exactly (a literal
{cmd:1} as the first formula term requests an intercept - {cmd:dep ~ 1 + indeg(net)}), confirmed
directly against {cmd:goldfish}'s own {cmd:parseIntercept()} source. Every observed event after the
FIRST contributes {it:beta'X_{s_k}} minus {it:(t_k - t_{k-1})} times the summed hazard of every
actor; the first observed event contributes only its own {it:beta'X_{s_1}} term (checked directly
against real {cmd:goldfish} - there is no assumed risk period before the first observed event).
{opt submodel(rate)} only, matching {cmd:goldfish}'s own architecture (only the rate sub-model has
ever had an intercept concept - the choice sub-model's own conditional logit has none, by
construction). {opt weightedindeg}, {opt weightedoutdeg}, and two-mode (bipartite) networks
are verified together with {opt intercept} - the same statistic swaps the
NO-intercept engine already uses turned out to compose correctly with the hazard-integral
aggregation exactly as written, confirmed by exact agreement with real {cmd:goldfish}.
{opt indegwindow()} and {opt outdegwindow()} combine with {opt intercept}: as in {cmd:goldfish}, a windowed tie
leaves the statistics at exactly {it:event_time + window}, so the hazard integral is split at these
expiry times as well as at the changes of time-varying covariates. {opt tertiuswindow()} also combines
with {opt intercept}, also with a {opt change()} of the {opt tertius()} variable. As in {cmd:goldfish}, the
observation starts with the earliest event or change of any variable and ends with the last event or with the last change
of a variable that is not only used by a windowed {opt tertius()}.

	{cmd:nwdynam mynet, submodel(rate) intercept indeg}
	{cmd:nwdynam mynet, submodel(rate) intercept outdeg ego(dept)}
	{cmd:nwdynam mynet, submodel(rate) intercept weightedoutdeg}

{pstd}
{bf:submodel(choice_coordination)} is goldfish's own THIRD sub-model (Stadtfeld, Hollway & Block
2017, "Dynamic Network Actor Models: Investigating Coordination Ties through Time,"
{it:Sociological Methodology} 47(1), 1-40) - a genuinely different likelihood from
{opt submodel(choice)}, for UNDIRECTED ("coordination") tie-formation events where neither actor
plays a privileged sender/receiver role (e.g. treaty formation, co-authorship). Requires an
UNDIRECTED, one-mode network - the opposite of {opt submodel(choice)} and {opt submodel(rate)}'s own
directed-only requirement:

	{cmd:nwset sender receiver, undirected eventtime(t) name(mynet)}
	{cmd:nwdynam mynet, submodel(choice_coordination)}

{pstd}
Mechanically, for each event, {cmd:nwdynam} computes an ordinary choice-submodel probability in
BOTH directions for every candidate pair {it:a},{it:b} - {it:p}({it:a} would choose {it:b}) and
{it:p}({it:b} would choose {it:a}) - multiplies them, and normalizes over every possible unordered
pair to get the probability that {it:a} and {it:b} form a tie together (a "multinomial-multinomial"
joint model, not a simple conditional logit). The per-effect STATISTICS themselves are identical to
{opt submodel(choice)}'s own {opt inertia}, {opt indeg}, {opt same()}, {opt diff()}, {opt sim()},
{opt alter()}, {opt nodetrans}, {opt trans}, {opt tertius()}, {opt four}, {opt egoalterint()}, and
{opt tie()} (confirmed directly against {cmd:goldfish}'s own source: every one of its own
{cmd:choice_coordination}-specific effect functions is a thin wrapper calling the identical
{opt choice}-side function) - only the AGGREGATION differs. Effect selection uses the SAME flag
names as {opt submodel(choice)} - giving nothing fits {opt inertia} and {opt indeg} together by
default. {opt recip}, {opt outdeg}, {opt cycle}, {opt commonsender}, {opt commonreceiver}, and
{opt ego()} are all rejected under {opt submodel(choice_coordination)} - {opt recip} and
{opt outdeg} because an undirected tie has no direction to reciprocate and in-degree/out-degree
coincide; {opt cycle}, {opt commonsender}, and {opt commonreceiver} because {cmd:goldfish} itself does
not register a {cmd:choice_coordination} version of them at all; {opt ego()} because it is
{opt submodel(rate)}-only, matching {opt submodel(choice)}'s own scope exactly. The terms of {opt netterms()} that
{cmd:goldfish} offers for this sub-model are {cmd:tie}, {cmd:trans}, {cmd:four}, {cmd:mixedtrans} and {cmd:tertiusdiff}.
{opt opportunities()}, {opt recipwindow()}, {opt outdegwindow()}, {opt weightedrecip}, {opt weightedoutdeg}
and two-mode networks are not supported for {opt submodel(choice_coordination)}; {opt inertiawindow()},
{opt indegwindow()}, {opt tertiuswindow()}, {opt weightedinertia} and {opt weightedindeg} are.

	{cmd:nwdynam mynet, submodel(choice_coordination) inertia}
	{cmd:nwload mynet, xvars}
	{cmd:gen dept = ...}
	{cmd:nwdynam mynet, submodel(choice_coordination) inertia same(dept)}
	{cmd:nwdynam mynet, submodel(choice_coordination) nodetrans trans}
	{cmd:nwdynam mynet, submodel(choice_coordination) tertius(dept) four}
	{cmd:gen dept2 = ...}
	{cmd:nwdynam mynet, submodel(choice_coordination) egoalterint(dept dept2)}

{pstd}
{bf:Two-mode (bipartite) networks} are supported with these effects: {opt inertia}, {opt indeg}, {opt alter()}, {opt four},
{opt egoalterint()} and {opt tertius()} (choice sub-model), and {opt outdeg} and {opt ego()} (rate sub-model),
all verified to match {cmd:goldfish} on random event logs. Declare the network via {help nwset}'s
{opt twomode} option combined with {opt eventtime()}:

	{cmd:nwset sender receiver, twomode eventtime(t) name(mynet)}
	{cmd:nwdynam mynet}

{pstd}
{cmd:nwdynam} requires every event's sender to be mode 1 and receiver to be mode 2 (never the
reverse), matching {cmd:goldfish}'s own strictly one-directional two-mode DyNAM architecture.
The covariates are one value per actor of the combined actor list (mode 1 first, then mode 2):
{opt alter()} reads the value of the receiving actor (mode 2), {opt ego()} the value of the sending actor (mode 1),
{opt egoalterint()} multiplies the sender's value of the first variable by the receiver's value of the second,
and {opt tertius()} is the mean of the values of the mode-1 actors who have a tie to the candidate.
{opt recip}, {opt outdeg} under {opt submodel(choice)}, {opt indeg} under {opt submodel(rate)}, {opt tertius()} and
{opt nodetrans} under {opt submodel(rate)}, {opt trans}, {opt cycle}, {opt commonreceiver}, {opt nodetrans},
{opt same()}, {opt diff()}, {opt sim()} and {opt commonsender} are rejected for two-mode networks:
{cmd:goldfish} itself refuses them or returns statistics of the wrong dimension. {opt change()} works
with the two-mode effects above except {opt egoalterint()}. {opt tie()}, {opt opportunities()} and every
windowed or weighted effect are not available for two-mode networks and are rejected.

{pstd}
{opt opportunities(evvar actvar)} restricts the candidate risk set PER EVENT to a caller-supplied
list of available actors - {cmd:goldfish}'s own {cmd:opportunitiesList} {cmd:estimationInit}
argument (its own documentation: "ONLY for choice models"), rejected outright under
{opt submodel(rate)}. Takes exactly two numeric variables from the CURRENT Stata dataset, at the
time {cmd:nwdynam} is called, in a genuinely different SHAPE from the covariate options above: ONE
ROW PER (event, available-actor) PAIR, not one row per actor. {it:evvar} is the event's own
sequence number (1 through the number of events in {it:netname}, matching its own chronological
event order); {it:actvar} is an actor ID (1 through the number of actors, matching {it:netname}'s
own actor order) that was available as a candidate receiver for that event. An actor not listed for
a given event is excluded from the risk set for that event only; the sender is always excluded,
whether or not it is listed (checked directly against {cmd:goldfish}'s own behavior). As in
{cmd:goldfish}, the realised receiver of every event must be listed as available for that event
(error 198 otherwise); rows with a missing value are refused (error 416). Because {opt opportunities()} needs the event/available-actor shape
and {opt same()}, {opt diff()}, {opt sim()}, {opt alter()}, {opt tertius()} and
{opt egoalterint()} each need the one-row-per-actor shape, put the opportunities data in a separate frame
and name it in {opt oppframe(framename)}: the covariates stay in the dataset in memory, the two variables of
{opt opportunities()} are read from the frame. Without {opt oppframe()} the combination stops with error 198.
{opt change()} together with {opt opportunities()} also needs {opt oppframe()}.

	{cmd:frame create opps}
	{cmd:frame opps: use opportunities, clear}
	{cmd:nwdynam mynet, inertia same(dept) opportunities(evvar actvar) oppframe(opps)}

	{cmd:nwdynam mynet, inertia opportunities(evvar actvar)}

{pstd}
{opt tie(netname)} reads whether a tie exists in ANOTHER, already-declared network (a tie is present when its value is greater than 0;
negative values are not ties) - goldfish's own {cmd:tie(network, ...)} effect, {it:s(i,j,t,x) = I(x_ij>0)},
identical in shape to {opt inertia} but reading another network instead of the dependent network's own event history.
{it:netname} is either an ORDINARY (non-{opt eventtime()}) network with exactly the same number of actors as the network being fit, in the
same row/index order (row/index correspondence, not label matching, the same convention {opt same()} and {opt diff()} use), or a network
declared with {opt eventtime()}, which starts empty and changes with its events, exactly like the dependent network (its actors are matched
to the actors of the fitted network by label). Valid under {opt submodel(choice)} and {opt submodel(choice_coordination)}, matching
{cmd:goldfish}'s own effect table; rejected under {opt submodel(rate)}. The value of the tie, a window and {opt ignorerep} are options of the
term {cmd:tie()} in {opt netterms()}, see {bf:Effects on other networks}.

	{cmd:nwset, mat(staticmat) name(covnet) directed}
	{cmd:nwdynam mynet, tie(covnet)}
	{cmd:nwdynam mynet, inertia tie(covnet)}
	{cmd:nwdynam treaties, submodel(choice_coordination) tie(covnet)}

{pstd}
{bf:Effect selection}: each sub-model has a fixed roster of effects, documented below. By default
{cmd:nwdynam} fits a default set of effects of the chosen sub-model together - {opt inertia},
{opt recip}, {opt indeg} for {bf:choice}; {opt indeg}, {opt outdeg} for {bf:rate}; {opt inertia}, {opt indeg} for
{bf:choice_coordination}. For a two-mode network the defaults are {opt inertia}, {opt indeg} (choice) and {opt outdeg} (rate). Passing one or
more effect options restricts the fit to exactly that subset instead, matching {help nwrem}'s own
per-effect-flag convention. An effect option that does not apply to the chosen {opt submodel()}
is rejected with a clear error rather than silently ignored.

{pstd}
{bf:Definitions of the default statistics}: let {it:A}(i,j) be 1 if the tie from i to j exists at the time of the event (some earlier event from i to j has not been
cancelled; within a window, an event of that pair within the window) and 0 otherwise. The statistics of the unweighted effects are built from these 0/1 tie indicators, as in {cmd:goldfish}. They are
{bf:not} counts of earlier events: a pair that interacted five times has the same {opt inertia} and {opt recip} as a pair that interacted once.

{p2colset 9 24 26 2}{...}
{p2col:{bf:inertia}}{it:A}(sender, candidate): 1 or 0 (an indicator){p_end}
{p2col:{bf:recip}}{it:A}(candidate, sender): 1 or 0 (an indicator){p_end}
{p2col:{bf:indeg}}sum over actors h of {it:A}(h, candidate): the number of {it:distinct} actors with a tie to the candidate, not the number of events; in the rate sub-model the candidate is the actor
itself{p_end}
{p2col:{bf:outdeg}}sum over actors h of {it:A}(candidate, h): the number of distinct actors the candidate has a tie to{p_end}
{p2col:{bf:trans}, {bf:cycle}, {bf:commonsender}, {bf:commonreceiver}}the number of third actors k that complete the two-path (for {bf:trans}, the sum over k of {it:A}(sender, k) {it:A}(k,
candidate)): a count of paths of tie indicators, so
0, 1, 2, ...; {bf:four} counts the three-paths through two distinct third actors in the same way{p_end}
{p2col:{bf:nodetrans}}for the candidate, the number of its ties that are closed by a two-path from the same actor (a count of transitive triads in which the candidate is the source){p_end}
{p2colreset}{...}

{pstd}
Each effect is a count of ties, never of events, until a weighted option is given: {opt weightedinertia}, {opt weightedrecip}, {opt weightedindeg} and {opt weightedoutdeg} replace the 0/1 indicator
{it:A}(i,j) of that one effect by the tie value, the sum of the values of the earlier events of the pair (every event has the value 1 when no event values are given, so the weighted effect then counts
the earlier events). The closure effects have no weighted form. A tie with a negative value counts -1 in the unweighted {opt indeg} and {opt outdeg}; see {bf:Event values}.

{pstd}
{bf:submodel(choice)} structural effects - given the realized sender, a conditional logit over
every other actor as the candidate receiver:

{p2colset 9 20 22 2}{...}
{p2col:{bf:inertia}}whether the sender has ever sent to this candidate before (binary){p_end}
{p2col:{bf:recip}}whether this candidate has ever sent to the sender before (binary){p_end}
{p2col:{bf:indeg}}the candidate's own in-degree - count of distinct actors who have ever sent to
them before{p_end}
{p2col:{bf:outdeg}}the candidate's own out-degree - count of distinct actors they have ever sent
to{p_end}
{p2colreset}{...}

{pstd}
{bf:submodel(choice)} two- and three-path closure effects - each counts paths through the
DEPENDENT network itself linking the sender, the candidate, and a third actor ({cmd:goldfish}'s
own default when no other network is named; the same effects through another network, and the two-network
"mixed" variants, are terms of {opt netterms()}, see {bf:Effects on other networks}):

{p2colset 9 20 22 2}{...}
{p2col:{bf:trans}}two-paths sender -> third actor -> candidate{p_end}
{p2col:{bf:cycle}}two-paths candidate -> third actor -> sender{p_end}
{p2col:{bf:commonsender}}two-paths from a common third actor to both sender and candidate{p_end}
{p2col:{bf:commonreceiver}}two-paths from both sender and candidate to a common third actor{p_end}
{p2col:{bf:four}}three-paths sender -> k <- l -> candidate, for two DISTINCT third actors k, l{p_end}
{p2col:{bf:nodetrans}}the candidate's own embeddedness in transitive structures (a property of the
candidate alone, not a sender/candidate comparison - available under both sub-models, like
{opt indeg} and {opt outdeg}){p_end}
{p2colreset}{...}

{pstd}
{opt inertia}, {opt recip}, {opt same()}, {opt diff()}, {opt sim()}, {opt trans}, {opt cycle},
{opt commonsender}, and {opt commonreceiver} are genuinely choice-only - this is a structural fact
about the two sub-models, not an arbitrary restriction: each is a DYADIC statistic comparing the
realized sender against a specific candidate receiver (e.g. {opt recip} asks whether THIS
candidate has a recent tie back to THIS sender; {opt trans}, {opt cycle}, {opt commonsender}, and
{opt commonreceiver} each ask about a two-path linking sender and candidate specifically), but
{opt submodel(rate)} has no candidate-receiver role at all - it is a single-actor hazard over
which actor acts next, so a dyadic comparison has no second actor to compare against. {opt indeg},
{opt outdeg}, and {opt nodetrans} are the exception because they are NOT dyadic - each is a
property of a single actor (their own in-degree, out-degree, or embeddedness), equally
well-defined whether that actor is playing the rate sub-model's own candidate-sender role or the
choice sub-model's own candidate-receiver role, so the SAME option name is reused deliberately for
all three (matching {cmd:goldfish}'s own convention, where the effect's own "type" - ego or alter -
is inferred from context rather than given a separate name per sub-model). {opt four} is
choice-only for a different reason - it needs two DISTINCT third actors (k and l) to close a
genuine three-path, a shape that only makes sense relative to a specific sender/candidate pair, not
a single actor's own standing.

{pstd}
{bf:submodel(choice)} attribute effects - each reads a per-actor covariate from its own
{opt same()}, {opt diff()}, {opt sim()}, or {opt alter()} option (independent variables, not
forced to share one, exactly like {help nwrem}'s own {opt covsnd()}, {opt covrec()},
{opt covint()}):

{p2colset 9 20 22 2}{...}
{p2col:{bf:same}}whether sender and candidate have the SAME covariate value{p_end}
{p2col:{bf:diff}}absolute difference between sender's and candidate's own values{p_end}
{p2col:{bf:sim}}negative absolute difference - mathematically exactly {cmd:-diff} on the same
variable, so combining {opt diff()} and {opt sim()} on the SAME variable is not identified{p_end}
{p2col:{bf:alter}}the candidate's own value alone, no comparison to the sender{p_end}
{p2col:{bf:egoalterint}}the sender's own covariate 1 value TIMES the candidate's own covariate 2
value - an interaction, not a comparison; needs exactly two variables{p_end}
{p2colreset}{...}

{pstd}
{bf:submodel(rate)} effects - a conditional logit over every actor (all {it:n}, not {it:n}-1)
as the candidate next sender:

{p2colset 9 20 22 2}{...}
{p2col:{bf:indeg}}the candidate's own in-degree - "ego" type, their own standing{p_end}
{p2col:{bf:outdeg}}the candidate's own out-degree - "ego" type{p_end}
{p2col:{bf:nodetrans}}the candidate's own embeddedness in transitive structures - "ego" type{p_end}
{p2col:{bf:ego}}the candidate's own covariate value alone, no comparison{p_end}
{p2colreset}{...}

{pstd}
{opt tertius(varname)} is available under BOTH sub-models (like {opt indeg}, {opt outdeg}, and
{opt nodetrans} - a property of a single actor, not a sender/candidate comparison): the MEAN
covariate value of the candidate's own in-neighbors on the DEPENDENT network itself (everyone who
has ever contacted them) - {cmd:goldfish}'s own "alter type" (choice) / "ego type" (rate)
{cmd:tertius()} effect, default aggregation (mean) only. An actor with no in-neighbors yet is
imputed as 0 - checked directly against {cmd:goldfish}'s own actual behavior (its own
documentation describes a different imputation rule, "the average of the aggregate values of
nodes with in-neighbors," but that is NOT what {cmd:goldfish} 1.6.12 itself does at estimation
time; 0 is what was verified).

{pstd}
{opt ego()} is {opt alter()}'s own rate-sub-model counterpart under {cmd:goldfish}'s own different
name for it - both are "this candidate's own static covariate value, no comparison to anyone,"
just named for whichever sub-model's own candidate role it modifies (the potential next sender for
{opt ego()}; the potential receiver for {opt alter()}). There is no separate rate-side {opt alter()}
to add - {opt ego()} already is it.

{pstd}
{bf:Windowed effects}: by default {opt inertia}, {opt recip} (choice sub-model) and {opt indeg},
{opt outdeg} (rate sub-model) look back over the entire prior event history with no time limit.
{opt inertiawindow(#)}, {opt recipwindow(#)}, {opt indegwindow(#)}, {opt outdegwindow(#)} each
restrict their own effect independently to a real-time recency cutoff instead - only the events within {it:#}
time units of the current event count, and a tie is present if the summed value of these events is above 0 (with
positive values: if an event of that pair happened within the window). This is {cmd:goldfish}'s
{opt window} argument, which removes the value of each event again at its time + {it:#}; an event exactly {it:#} time
units before the current event still counts (a hard cutoff, not a decaying weight; a tie can expire once too much time
has passed, even though it was present a moment earlier). {it:#} is a positive number, in the same time units as the network's own
{opt eventtime()} values. Each window option on its own both selects its own effect and sets its
window - no separate {opt inertia}, {opt recip}, {opt indeg}, or {opt outdeg} flag is needed (the
same convention {help nwergm}'s own {opt gwesp(real)} uses). {opt inertiawindow()} and
{opt recipwindow()} apply under {opt submodel(choice)} ({opt inertiawindow()} also under
{opt submodel(choice_coordination)}); {opt indegwindow()} applies under {opt submodel(rate)} and
{opt submodel(choice_coordination)}, {opt outdegwindow()} under {opt submodel(rate)} only ({opt indeg} means something different
in each sub-model - see {bf:Effect selection} above - so its own window option is likewise
sub-model-specific). {opt tertiuswindow(#)} limits {opt tertius()} to the ties of the last {it:#} time units
(all three sub-models). All windows are fully independent of each other - a model can use different
values for each.

	{cmd:nwdynam mynet, inertiawindow(604800)}
	{cmd:nwdynam mynet, inertiawindow(604800) recipwindow(86400)}
	{cmd:nwdynam mynet, submodel(rate) indegwindow(604800) outdegwindow(86400)}

{pstd}
{bf:Weighted effects}: by default {opt inertia}, {opt recip}, {opt indeg}, and {opt outdeg} each
use tie PRESENCE (does the tie exist, yes or no). {opt weightedinertia}, {opt weightedrecip},
{opt weightedindeg}, {opt weightedoutdeg} switch that same effect to the VALUE of the tie instead: the sum of the
values of all prior events of that pair ({opt weightedindeg}: of all ties to the actor; {opt weightedoutdeg}: of all
ties from the actor) - {cmd:goldfish}'s {opt weighted = TRUE} argument. Without event values every event counts 1, so
the weighted effects count the prior events. Self-activating, the same convention
as the window options above - {opt weightedinertia} alone both selects {opt inertia} and switches
it to the tie value. {opt weightedindeg} and {opt weightedoutdeg} apply under BOTH sub-models (unlike
{opt indegwindow()} and {opt outdegwindow()}, which are {opt submodel(rate)} options). Under
{opt submodel(choice_coordination)} {opt weightedinertia} and {opt weightedindeg} are available. A weighted effect combined with that same effect's
window uses the summed value of the events within the window, as in {cmd:goldfish}.

	{cmd:nwdynam mynet, weightedinertia}
	{cmd:nwdynam mynet, weightedinertia weightedrecip}
	{cmd:nwdynam mynet, submodel(rate) weightedindeg weightedoutdeg}
	{cmd:nwdynam mynet, weightedinertia inertiawindow(604800)}

{pstd}
{opt same()}, {opt diff()}, {opt sim()}, {opt ego()}, {opt alter()}, and {opt egoalterint()} have
no window option at all, matching {cmd:goldfish}'s own effect signatures exactly (checked directly
against {cmd:goldfish}'s own documentation, not omitted by oversight) - windowing is a real-time
recency FILTER ON TIES (has this dyad had a recent event?), but these six effects read a per-actor
covariate value, which has no "most recent occurrence" to filter on in the first place. {opt inertia}, {opt recip}, {opt indeg}, and
{opt outdeg} are windowable because each is genuinely tie-based (their own value depends on the
event history), which these six are not. {opt tertius()} DOES read the event history (it is a
mean over the candidate's own in-neighbors), so it is windowable in {cmd:goldfish}'s own table
({opt tertiuswindow()}).

{pstd}
Covariate options ({opt same()}, {opt diff()}, {opt sim()}, {opt ego()}, {opt alter()},
{opt tertius()}, {opt egoalterint()}) are read from the current Stata dataset at the time
{cmd:nwdynam} is called - not the event-level dataset {it:netname} itself was declared from. When the
dataset has the node-label variable {bf:_nwnode} (as after {help nwload}'s {opt xvars} option), each
actor is matched to its row by label, whatever the sort order of the data; every actor must have
exactly one row. Without {bf:_nwnode} the dataset must have exactly one row per actor, in
{it:netname}'s own actor order. A missing covariate value is refused (error 416). Use
{help nwload}'s {opt xvars} option first:

	{cmd:nwload mynet, xvars}
	{cmd:gen floor = ...}
	{cmd:nwdynam mynet, same(floor)}

{pstd}
{opt same()} also takes a string variable, because only whether two actors share a value matters. The variable is
encoded for the fit (levels in alphabetical order) and put back afterwards, so the data in memory are unchanged and
the estimates equal those of the encoded variable. An empty string counts as a missing value and is refused
(error 416), like a missing number. The other covariate options use the values as numbers and refuse a string
variable (error 109), also when the same string variable is given to {opt same()}. Needs a current nwcommands (the
helper {cmd:_nwstrcat}); without it the command stops with a message.

{pstd}
Every effect is evaluated fresh at each event from the event history strictly prior to that
event (no lookahead). The covariate effects use the covariate values of the dataset, which hold
for the whole log unless {opt change()} lets them change over time (next section).

{pstd}
{bf:Effects on other networks.} {opt netterms(terms)} adds effects of {cmd:goldfish} that read other networks than the dependent network,
or that have their own window, to the sub-models {bf:choice} and {bf:choice_coordination}. The terms are written as in {cmd:goldfish}, separated by
spaces, each one {it:effect}({it:networks} [, {it:options}]); a network is the name of a network declared with {help nwset}: the fitted network
itself (the same effect with its own window or {opt ignorerep}), an ordinary network, or a network declared with {opt eventtime()} that changes
over time with its events (it starts empty; its actors are matched to the actors of the fitted network by label; an ordinary network must have the
same actors in the same order as the fitted network). The coefficients of the terms follow those of the other effects, in the order of the
terms, and are named after them ({cmd:trans_friends}, {cmd:tie_adv_wgt}, {cmd:mixedtrans_net_adv}, ...).

{p2colset 9 38 40 2}{...}
{p2col:{bf:tie}({it:net})}whether the tie {it:i}->{it:j} exists in {it:net} (option {opt weighted}: its value){p_end}
{p2col:{bf:trans}({it:net})}two-paths {it:i}->{it:k}->{it:j} in {it:net}{p_end}
{p2col:{bf:cycle}({it:net})}two-paths {it:j}->{it:k}->{it:i} (choice only){p_end}
{p2col:{bf:commonsender}({it:net})}two-paths {it:i}<-{it:k}->{it:j} (choice only){p_end}
{p2col:{bf:commonreceiver}({it:net})}two-paths {it:i}->{it:k}<-{it:j} (choice only){p_end}
{p2col:{bf:four}({it:net})}three-paths {it:i}->{it:k}<-{it:l}->{it:j}{p_end}
{p2col:{bf:mixedtrans}({it:net1 net2})}two-paths {it:i}->{it:k} in {it:net1} and {it:k}->{it:j} in {it:net2}{p_end}
{p2col:{bf:mixedcycle}({it:net1 net2})}{it:k}->{it:i} in {it:net1} and {it:j}->{it:k} in {it:net2} (choice only){p_end}
{p2col:{bf:mixedcommonsender}({it:net1 net2})}{it:k}->{it:i} in {it:net1} and {it:k}->{it:j} in {it:net2}, counted in both directions of the pair (choice only){p_end}
{p2col:{bf:mixedcommonreceiver}({it:net1 net2})}{it:i}->{it:k} in {it:net1} and {it:j}->{it:k} in {it:net2}, counted in both directions of the pair (choice only){p_end}
{p2col:{bf:tertiusdiff}({it:var} [{it:net}])}the absolute difference between the covariate of the sender and the mean covariate of the in-neighbours of the candidate in {it:net}
(default: the fitted network); a candidate without in-neighbour gets the mean of the statistics of the others{p_end}
{p2colreset}{...}

{pstd}
A network declared with {opt eventtime()} and a value changes the dyad by its value: the value of the tie is the sum of the values of its events up to that time. For a
dyadic covariate that changes over time and whose events give the new value of the dyad ({it:i}->{it:j} is now 3, later 5), name the network in {opt replacenets()}: each
value then replaces the earlier one, and {cmd:tie(}{it:net}{cmd:, weighted)} reads the current value.

{pstd}
Options after a comma: {opt window(#)} counts only the events of the last # time units (as {opt inertiawindow()}); {opt weighted}
(only {cmd:tie}) uses the value of the tie instead of its presence; {opt ignorerep} sets the statistic to 0 for the pairs that already have
a tie in the dependent network (goldfish: {cmd:ignoreRep = TRUE}). A mixed term needs two different networks; either of them may be the fitted
network, or both may be other networks. In {cmd:choice_coordination} only {cmd:tie}, {cmd:trans}, {cmd:four}, {cmd:mixedtrans} and
{cmd:tertiusdiff} exist, as in {cmd:goldfish}. The effects of the dependent network that the other options give ({opt trans},
{opt four}, ...) can be combined with {opt ignorerep(effects)}: the named effects are set to 0 for the pairs that already have a tie in the
dependent network ({opt inertia} and the covariate effects have no such argument in {cmd:goldfish}; the rate sub-model is not available:
{cmd:goldfish} accepts {cmd:ignoreRep} there but the statistic it then computes depends on an internal array layout).
Events of other networks at the time of an event of the dependent network are seen by the following events only, as for covariate changes. With a window,
{cmd:goldfish} starts the statistic at 0 whatever the network holds at the start, and so does {cmd:nwdynam}. The terms are not
available for two-mode networks, with {opt submodel(rate)} or for a covariate with {opt change()}.

	{cmd:nwdynam chat, inertia netterms(tie(advice) trans(advice))}
	{cmd:nwdynam chat, inertia netterms(tie(advice, weighted window(30)) mixedtrans(chat advice))}
	{cmd:nwdynam chat, inertia netterms(tertiusdiff(dept) four(advice, ignorerep))}
	{cmd:nwdynam chat, indeg trans ignorerep(trans)}

{marker newfx}{...}
{bf:Total degree, decay and recency}

{pstd}
{opt totaldeg} adds one effect whose statistic is the {opt indeg} statistic plus the {opt outdeg} statistic of the actor: the number of
distinct actors with a tie to or from the actor ({opt weightedindeg} and {opt weightedoutdeg} sum the tie values instead; the windows of
{opt indegwindow()} and {opt outdegwindow()} apply as for those effects). In {opt submodel(choice)} the actor is the candidate receiver, in
{opt submodel(rate)} the sender. It is not available for two-mode networks or {opt submodel(choice_coordination)}.

{pstd}
{opt inertiadecay(#)}, {opt recipdecay(#)}, {opt indegdecay(#)} and {opt outdegdecay(#)} (choice sub-model) replace the 0/1 or distinct-actor
counts by the sum over all earlier events of {it:value} * exp(-ln(2) * (t - t_e) / #), where t is the time of the event being explained, t_e the time
of an earlier event and # the half-life in the time units of the network: an event one half-life ago counts half as much as one that has just
happened. The statistics use only the events of the network. They are not available together with a window, and they are separate effects
(coefficients {bf:decayinertia_hl}{it:#} and so on), so they can be combined with {opt inertia} and the other effects. The same terms are
available in {opt netterms()} as {cmd:decayinertia(}{it:netname}{cmd:, halflife(}{it:#}{cmd:))}, {cmd:decayrecip()}, {cmd:decayindeg()} and
{cmd:decayoutdeg()}.

{pstd}
{opt recency()} adds statistics of the form 1/(t - t' + 1), where t' is the time of the last earlier event of a kind and the statistic is 0 when
there is none. In the choice sub-model, {bf:continue} uses the last event from the sender to the candidate, {bf:sendreceiver} the last event the
candidate sent and {bf:receivereceiver} the last event the candidate received. (The recency of the sender is the same for every candidate and
therefore has no effect in the choice sub-model.) In the rate sub-model, {bf:sendsender} uses the last event the sender sent and {bf:receivesender} the
last event the sender received; this is not available with {opt intercept}. The coefficients are named {bf:recencycontinue}, {bf:recencysendreceiver},
{bf:recencyreceivereceiver}, {bf:recencysendsender} and {bf:recencyreceivesender}. Events at the same time count as simultaneous,
as everywhere in {cmd:nwdynam}. These effects are not part of {cmd:goldfish}; they are in the manner of the recency and memory statistics of the R package
{cmd:remstats}. They are checked against conditional logit fits of independently computed statistics, not against that package.

{marker controls}{...}
{bf:Case-control sampling}

{pstd}
For event logs with many actors, {opt controls(#)} replaces the full set of candidate receivers of every event by the realised
receiver and # other actors drawn at random without replacement (all with the same probability; the sender is never drawn). The
likelihood of the sampled sets is that of a conditional logit and gives consistent estimates; they are less efficient than the
estimates from the full risk set, and the standard errors are those of the sampled likelihood. With {opt controls(#)} at least as large
as the number of other actors the result is the full fit. {opt seed()} makes the draw reproducible. The option is for the choice
sub-model of one-mode networks and cannot be combined with {opt opportunities()}; {cmd:e(controls)} holds #. An actor that is absent
(see {opt present()} and {opt compchange()}) is dropped from the sampled set.

{marker multicov}{...}
{pstd}
{bf:Several variables in one covariate option.} {opt same()}, {opt diff()}, {opt sim()}, {opt alter()}, {opt ego()} and
{opt tertius()} take a list of numeric variables ({opt same()} also string variables). Every variable is an effect of its
own with its own coefficient, as when {cmd:goldfish} repeats an effect with another variable
({cmd:alter(nodes$gender) + alter(nodes$status)}); the sender, candidate and risk set of each effect are those of the option.
For example, gender and status as covariates of the candidate receiver, and country and field as homophily terms:

	{cmd:nwdynam mynet, inertia alter(gender status) same(country field)}

{pstd}
The coefficients are named {it:option}_{it:variable} ({cmd:alter_gender}, {cmd:alter_status}, {cmd:same_country}, {cmd:same_field}) as soon as
an option has more than one variable; with one variable the name is just {cmd:alter}, {cmd:same}, and the output
says which variable it stands for in a line under the header ({cmd:Covariate terms: same = country; alter = gender}, also in {bf:e(covvars)}). The first variable of a list takes the place of the option among the other effects; the
other variables follow after all the other effects, in the order of the options {opt same()}, {opt diff()}, {opt sim()},
{opt alter()}, {opt ego()}, {opt tertius()} and of the lists. Names longer than 32 characters are cut. A variable twice in one list
is refused (error 198); the same variable under two options is fine ({cmd:alter(x) diff(x)}), also {cmd:same(g) alter(g)}.
Each option keeps its rules: {opt same()}, {opt diff()}, {opt sim()} and {opt alter()} belong to the choice and
choice_coordination sub-models, {opt ego()} to the rate sub-model, {opt tertius()} to all three; the restrictions of two-mode networks
hold for every variable of a list. {opt fix()} names a coefficient by its name ({cmd:fix(alter_status=0)}); a coefficient fixed at 0 gives
the model without that variable. {opt tertiuswindow()} needs {opt tertius()} with one variable. {opt egoalterint()} stays at exactly two variables.
At most 24 variables beyond the first of each option are allowed in one call. With {opt change()} every variable of
a list can be given (see below), and {opt controls()}, {opt opportunities()} with {opt oppframe()}, {opt present()}, {opt ignorerep(tertius)}
and {opt tertiusagg()} work as with one variable ({opt ignorerep()} and {opt tertiusagg()} apply to every {opt tertius()} variable).
The estimates are the same whatever the order of the variables in a list; only the order of the rows changes. After the fit
{cmd:estat} and {cmd:nwdynamsim} use all effects.

{marker tvc}{...}
{pstd}
{bf:Time-varying covariates.} As in {cmd:goldfish} (attribute change events linked to the nodes with
{cmd:linkEvents()}), a covariate may change while the events happen. The values in the dataset are the
values at the start of the log; the changes are an event list of their own, declared with {help nwset} as
an event network whose events name one actor (sender and receiver are the same actor) and carry the new
value of the covariate as the event value:

	{cmd:nwload mynet, xvars}
	{cmd:preserve}
	{cmd:use floorchanges, clear}                   // variables: id, time, newfloor
	{cmd:gen id2 = id}
	{cmd:nwset id id2 newfloor, eventtime(time) selfloop name(floorchg)}
	{cmd:restore}
	{cmd:nwdynam mynet, inertia same(floor) change(floor floorchg)}

{pstd}
{opt change()} takes pairs of a covariate variable of the dataset and the name of its change network; several
covariates change with {cmd:change(floor floorchg grade gradechg)}. The variable (any variable of a list in an option) must be used by
{opt same()}, {opt diff()}, {opt sim()}, {opt ego()}, {opt alter()}, {opt tertius()} or
{opt egoalterint()}; every effect that reads it then sees the value that holds at the time of each event, in
the choice, the rate (also with {opt intercept}) and the choice_coordination sub-model. Actors are matched by
label (an actor of the change network that is not an actor of {it:netname} stops the command with error 198);
the change events need not be sorted, and a covariate is changed by one network. The value of a change event is
the new value; with {opt increment} it is added to the value the actor has at that time (in the order of time,
and of the rows of the change network for equal times), as the {cmd:increment} column of {cmd:goldfish}. A
change takes effect for the events after it: an event at exactly the time of a change still sees the old value,
because {cmd:goldfish} evaluates the events of a time point before the other event lists. Changes before the
first and after the last event are allowed (they matter for {opt tertius()} and the estimated rates). With
{opt intercept} the observation period reaches from the first to the last event of either list, as in
{cmd:goldfish}, and a change splits the time between two events (the rates of the actors change at that
moment). The change network needs a value variable ({help nwset}: a variable after the two actor variables);
without it every change sets the value 1. Missing values of the starting values stay an error (416);
{opt change()} cannot be combined with {opt opportunities()} (both need the data in memory in a different layout)
and, like the covariate options, does not apply to two-mode networks.

{pstd}
{bf:Verified} against the R package {cmd:goldfish} (CRAN, {cmd:stocnet/goldfish}) fit on its own bundled
{cmd:Social_Evolution} dataset (84 actors, 439 phone-call events): both implementations reach the same
log-likelihood surface for every sub-model, structural subset, attribute effect and windowed configuration
tested, with matching coefficients to within 1e-2. The two-mode support, {opt opportunities()},
{opt submodel(choice_coordination)} with its effects, {opt tie()}, {opt intercept} and the weighted effects were
each compared with {cmd:goldfish} on small hand-traceable event sequences; the package's tests repeat these comparisons.

{marker comp}{...}
{pstd}
{bf:Composition change.} As in {cmd:goldfish} (the node attribute {cmd:present}, changed with
{cmd:linkEvents(nodes, changeEvent = ..., attribute = "present")}), actors may join or leave the network while the
events happen. An actor who is absent is not in the risk set: it cannot be a sender (rate sub-model: it is left out of the
hazard and of the normalisation), nor a receiver (choice sub-model: it is not among the candidates), nor a member of a pair of
the choice_coordination sub-model. Its statistics are still computed, and its earlier ties still count for the degrees of the
others. {opt present()} gives the presence at the start of the log (a variable of the dataset with the values 1 and 0, one row per
actor, matched like the covariates; the default is that everybody is present). {opt compchange()} names an event network
declared with {help nwset} that holds the joins and leaves, one actor per event (sender and receiver are the same actor) and the
new presence as the event value, 1 = the actor joins, 0 = the actor leaves:

	{cmd:nwset id id2 joined, eventtime(time) selfloop name(membership)}     // id2 = copy of id, joined = 1 or 0
	{cmd:nwdynam mynet, inertia indeg present(member0) compchange(membership)}

{pstd}
A change takes effect for the events at its time and after it: an actor who joins at exactly the time of an event can take part
in that event, an actor who leaves at exactly the time of an event cannot (unlike the covariate changes of {opt change()}).
Several changes of one actor at one time: the later row wins. Changes before the first and after the last event are allowed;
an actor who is absent during the whole log (but is an actor of {it:netname}) is simply not in any risk set. An event whose
sender or receiver is absent at its time is an error (198), as in {cmd:goldfish}; so is a change event of a covariate
({opt change()}) for an actor who is absent at that time. Actors are matched by label (an actor of the change network that is
not an actor of {it:netname} stops the command with error 198), and an actor with no event of its own at all must be added to the
network first ({help nwaddnodes}) when it is to be in the risk sets; times that must coincide exactly must be stored in the same way
(the same variable type) in both event lists. With {opt submodel(rate)} and {opt intercept} the whole waiting time that ends at an
event is exposed to the actors who are present at the end of it (the leave of an actor at the time of the event, or earlier in
the waiting time, removes it from the whole waiting time; a join at the end adds it to the whole), as in {cmd:goldfish}. In a
two-mode network the senders (mode 1) matter for the rate and the receivers (mode 2) for the choice sub-model. With
{opt opportunities()} the risk set is the intersection of the opportunities and the present actors. {opt present()} cannot be
combined with {opt opportunities()} (both need the data in memory in a different layout); an actor who is absent at the start can
then be given a leave event before the first event of the log. Missing values and values other than 0 and 1 in {opt present()}
or in the change network stop the command with error 198. {opt compchange()} and {opt present()} work together with
{opt change()}.

{marker estat}{...}
{pstd}
{bf:Postestimation.} After {cmd:nwdynam}, {cmd:estat ic} reports the log likelihood, the log likelihood per event, AIC and BIC;
{cmd:estat eventlik} and {cmd:estat eventprob} give the log likelihood and the model probabilities of every event;
{cmd:estat outliers} flags events with an unusually low log likelihood; {cmd:estat changepoints} looks for regime changes in the
log likelihood over the event sequence; {cmd:estat choiceplot} and {cmd:estat rateplot} draw how well the fitted model predicts who is chosen as receiver
(rank of the realised receiver among the risk set) and who sends (observed against expected events per actor and per period); these two are additions of this package. The others offer what goldfish
offers after estimation ({cmd:logLik}, {cmd:AIC}, {cmd:BIC},
{cmd:returnIntervalLogL}, {cmd:returnEventProbabilities}, {cmd:examineOutliers}, {cmd:examineChangepoints}), with the same definitions and
defaults, and everything is computed natively. See {help nwdynam_estat}. The change point methods (PELT, AMOC, binary segmentation) follow
the R package {it:changepoint} (Killick, Haynes, Eckley, Fearnhead and Lee; GPL).

{marker native}{...}
{pstd}
Every fit runs in the compiled plugin of the package ({cmd:dynam_sim}): the log likelihood, the gradient and
the Hessian of all sub-models, effects, windows, weighted effects, two-mode networks, {opt opportunities()} and {opt tie()}
are evaluated natively, and Mata's optimizer calls the plugin for each evaluation. There is no slower fallback.
If the plugin file of your platform is not installed, {cmd:nwdynam} stops with return code 601 and says which file is
missing; if the installed plugin is older than the {cmd:.ado} files (or cannot be loaded), it stops with return code 3495.
Reinstall the package with {bf:net install nwdynam, replace} (and restart Stata) in both cases.


{title:Examples}

{pstd}Fit a DyNAM choice sub-model on a made-up log of 200 events among eight actors, in which some events repeat an earlier pair and some answer the event before:{p_end}

	{cmd:. nwclear}
	{cmd:. clear}
	{cmd:. set seed 3}
	{cmd:. set obs 200}
	{cmd:. generate t = _n}
	{cmd:. generate sender = 1 + floor(8 * runiform())}
	{cmd:. generate receiver = 1 + mod(sender + floor(7 * runiform()), 8)}
	{cmd:. generate u = runiform()}
	{cmd:. replace sender = sender[_n-5] if u < 0.3 & _n > 5}
	{cmd:. replace receiver = receiver[_n-5] if u < 0.3 & _n > 5}
	{cmd:. generate s = sender}
	{cmd:. replace sender = receiver[_n-1] if u > 0.8 & _n > 1}
	{cmd:. replace receiver = s[_n-1] if u > 0.8 & _n > 1}
	{cmd:. drop u s}
	{cmd:. nwset sender receiver, eventtime(t) directed name(chat)}
	{cmd:. nwdynam chat}

{pstd}Fit the rate sub-model on the same event log:{p_end}

	{cmd:. nwdynam chat, submodel(rate)}

{pstd}Fit only a subset of the choice sub-model's own effects:{p_end}

	{cmd:. nwdynam chat, inertia}

{pstd}Add a homophily effect alongside the structural effects:{p_end}

	{cmd:. nwload chat, xvars}
	{cmd:. generate dept = _n <= 4}
	{cmd:. nwdynam chat, inertia recip indeg same(dept)}

{pstd}The same homophily effect with the department as a string variable:{p_end}

	{cmd:. generate str6 deptname = cond(dept, "sales", "tech")}
	{cmd:. nwdynam chat, inertia recip indeg same(deptname)}

{pstd}Several covariates in one option, one coefficient each (the candidate's age and its tenure, homophily on the department and on a second grouping):{p_end}

	{cmd:. generate tenure = mod(5 * _n, 11)}
	{cmd:. generate site = mod(_n, 3)}
	{cmd:. nwdynam chat, inertia alter(age tenure) same(dept site)}

{pstd}Total degree, decayed counts (half-life 20 time units) and recency of the candidate:{p_end}

	{cmd:. nwdynam chat, totaldeg inertiadecay(20) recency(continue)}

{pstd}Does a per-actor covariate on its own predict how often an actor initiates the next event:{p_end}

	{cmd:. nwdynam chat, submodel(rate) ego(dept)}

{pstd}Does a candidate receiver's own out-degree predict whether they get chosen (the choice
sub-model's own {opt outdeg}, distinct from the rate sub-model's own {opt outdeg} above):{p_end}

	{cmd:. nwdynam chat, inertia outdeg}

{pstd}Restrict inertia to a real-time recency window ({opt inertiawindow()} alone selects {opt inertia}):{p_end}

	{cmd:. nwdynam chat, inertiawindow(3)}

{pstd}Give inertia and reciprocity genuinely different recency windows in the same model:{p_end}

	{cmd:. nwdynam chat, inertiawindow(3) recipwindow(5)}

{pstd}Restrict the rate sub-model's in-degree effect to a real-time recency window
({opt indegwindow()} alone selects {opt indeg}):{p_end}

	{cmd:. nwdynam chat, submodel(rate) indegwindow(3)}

{pstd}Give in-degree and out-degree genuinely different recency windows in the rate sub-model:{p_end}

	{cmd:. nwdynam chat, submodel(rate) indegwindow(3) outdegwindow(5)}

{pstd}Does closing a two-path (transitivity) predict the next tie, alongside inertia:{p_end}

	{cmd:. nwdynam chat, inertia trans}

{pstd}Is a candidate more likely to be chosen the more embedded they are in transitive structures
(available under either sub-model):{p_end}

	{cmd:. nwdynam chat, nodetrans}
	{cmd:. nwdynam chat, submodel(rate) nodetrans}

{pstd}Does a candidate's own well-connected friends (high average department) predict being
chosen:{p_end}

	{cmd:. nwdynam chat, tertius(dept)}

{pstd}Does the sender's own department moderate how much the candidate's own department matters:{p_end}

	{cmd:. generate age = 20 + mod(7 * _n, 13)}
	{cmd:. nwdynam chat, alter(age) egoalterint(dept dept)}

{pstd}Restrict the candidate risk set to only those actors actually available at each event (a
dataset with one row per event and available actor, here event numbers 1-200 and actor numbers 1-8; all
eight actors are available at every event):{p_end}

	{cmd:. clear}
	{cmd:. set obs 1600}
	{cmd:. generate evvar = ceil(_n / 8)}
	{cmd:. generate actvar = mod(_n - 1, 8) + 1}
	{cmd:. nwdynam chat, inertia opportunities(evvar actvar)}

{pstd}Fit the choice_coordination sub-model on an UNDIRECTED event log (a coordination/mutual-tie
network - {opt submodel(choice_coordination)} requires {opt nwset ..., undirected}):{p_end}

	{cmd:. clear}
	{cmd:. set seed 4}
	{cmd:. set obs 200}
	{cmd:. generate t = _n}
	{cmd:. generate sender = 1 + floor(8 * runiform())}
	{cmd:. generate receiver = 1 + mod(sender + floor(7 * runiform()), 8)}
	{cmd:. generate u = runiform()}
	{cmd:. replace sender = sender[_n-5] if u < 0.4 & _n > 5}
	{cmd:. replace receiver = receiver[_n-5] if u < 0.4 & _n > 5}
	{cmd:. drop u}
	{cmd:. nwset sender receiver, undirected eventtime(t) name(treaties)}
	{cmd:. nwdynam treaties, submodel(choice_coordination) inertia}
	{cmd:. nwload treaties, xvars}
	{cmd:. generate dept = _n <= 4}
	{cmd:. nwdynam treaties, submodel(choice_coordination) inertia same(dept)}

{pstd}Does whether two actors already have a formal agreement in a SEPARATE, static network
predict a tie in {cmd:chat}, alongside {opt inertia} ({it:covnet} is a made-up network with
the same actors in the same order as {cmd:chat}):{p_end}

	{cmd:. nwrandom 8, prob(0.3) name(covnet)}
	{cmd:. nwdynam chat, inertia tie(covnet)}

{pstd}Fit the genuinely continuous-time WITH-INTERCEPT rate sub-model, sensitive to the real
elapsed time between events, not just their order (combining {opt intercept} with
{opt weightedoutdeg} or a two-mode network is also verified and supported;
{opt indegwindow()} and {opt outdegwindow()} are not, see {bf:Description} above):{p_end}

	{cmd:. nwdynam chat, submodel(rate) intercept indeg}
	{cmd:. nwdynam chat, submodel(rate) intercept weightedoutdeg}


{title:Stored results}

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{bf:e(N)}}number of events{p_end}
{synopt:{bf:e(nodes)}}number of actors{p_end}
{synopt:{bf:e(ntimes)}}number of distinct time points{p_end}
{synopt:{bf:e(ll)}}log likelihood at the MLE{p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{bf:e(cmd)}}{bf:nwdynam}{p_end}
{synopt:{bf:e(version)}}release of {cmd:nwdynam} that produced the results{p_end}
{synopt:{bf:e(title)}}sub-model-specific title string{p_end}
{synopt:{bf:e(depvar)}}name of the event network fit{p_end}
{synopt:{bf:e(submodel)}}{bf:choice}, {bf:rate} or {bf:choice_coordination}{p_end}
{synopt:{bf:e(effects)}}space-separated list of the effects actually fit, in their fixed order (a covariate option with several variables: {it:option}_{it:variable}){p_end}
{synopt:{bf:e(covvars)}}the covariate options with one variable and their variable, {it:option}{bf:=}{it:variable} pairs separated by spaces (for example {bf:same=hiphop alter=gender}); empty when there are none{p_end}
{synopt:{bf:e(ncompchange)}}number of join/leave events (only with {opt present()} or {opt compchange()}){p_end}
{synopt:{bf:e(compchange)}}name of the join/leave network; {bf:e(present)} the variable of the presence at the start{p_end}
{synopt:{bf:e(ties)}}{bf:none} (all times distinct), {bf:simultaneous} or {bf:sequential} (option){p_end}
{synopt:{bf:e(unidentified)}}effects without a usable standard error (missing, zero or above 100); empty when all are identified{p_end}
{synopt:{bf:e(header)}}heading of the results table{p_end}
{synopt:{bf:e(fitid)}}identifier of the fit whose data {cmd:estat} reads{p_end}
{synopt:{bf:e(estat_cmd)}}{bf:nwdynam_estat}{p_end}

{p2col 5 20 24 2: Matrices}{p_end}
{synopt:{bf:e(b)}}coefficient vector (columns named per {bf:e(effects)}; with {opt intercept} the first is {bf:Intercept}){p_end}
{synopt:{bf:e(V)}}variance-covariance matrix (observed information){p_end}


{marker plugin}{...}
{title:Compiled plugin and Mata library}

{pstd}
{cmd:net install} installs the compiled plugins (macOS, Linux and Windows) and the compiled Mata library of {cmd:nwdynam}.

{pstd}
{bf:Plugin.} If the plugin of your platform is missing, older than the {cmd:.ado} files or does not work on your computer, compile it there with
{cmd:nwinstall, buildplugin(nwdynam)}. It fetches the C source, compiles it with the C compiler of your computer (macOS, Linux and Windows) and installs the
plugin. Restart Stata afterwards. {help nwinstall##buildplugin:nwinstall} says which compiler is needed. The C source also comes with
{cmd:net get nwdynam, from(https://raw.githubusercontent.com/thomas-u-grund/nwdynam/main)}, which copies it into the current directory, and is in the folder
{cmd:native/} of the repository at {browse "https://github.com/thomas-u-grund/nwdynam"}.

{pstd}
{bf:Mata library.} If the Mata library of {cmd:nwdynam} (lnwdynam.mlib) does not load in your Stata, for example with r(3499) because a newer Stata built it,
build it with your own Stata: {cmd:nwinstall, buildmata(nwdynam)}. Restart Stata afterwards. The library is compiled against the core library, so if the core
library does not load either, use {cmd:nwinstall, buildmata(all)}. The build clears the data and the Mata objects in memory. See {help nwinstall##buildmata:nwinstall}.


{marker manual}{...}
{title:Manual}

{pstd}
A user manual (PDF in the {cmd:manual} folder of the package source) is archived at Zenodo, {browse "https://doi.org/10.5281/zenodo.24398099":doi:10.5281/zenodo.24398099}, all versions. Please cite it
by that address and report the package version printed by {cmd:nwdynam version}.
{p_end}


{marker version}{...}
{marker provenance}{...}
{title:Version}

{p 8 17 2}
{cmd:nwdynam version}
{p_end}

{pstd}
{cmd:nwdynam version} displays the installed release of {cmd:nwdynam}, the version of the {cmd:nwcommands} core, the license and the version of the R package that the results were compared with, and
the native plugin in use. It stores the release in {cmd:r(version)} and {cmd:r(date)}, the core version in {cmd:r(core)}, the plugin in {cmd:r(plugin)}, the R package
it was compared with in {cmd:r(reference)}, and the license in {cmd:r(license)}. After estimation, the release that
produced the results is in {cmd:e(version)}; quote it when reporting an analysis. {cmd:nwversion} lists the core and all installed model packages.
{p_end}


{title:Author}

{pstd}
Thomas U. Grund, RWTH Aachen University{break}
{browse "https://github.com/thomas-u-grund/nwdynam"}


{* try-it-first: begin}{...}
{title:Try it first}

{pstd}
A short exercise in the browser introduces the idea before the command
(about five minutes, no Stata needed). The last step of the exercise runs the same network in Stata:{p_end}
{p 8 10 2}{browse "https://nwcommands.org/play/dynam-choices/":Who acts, and whom do they choose?}:
After 40 messages, who writes next, and to whom?
Then read {browse "https://nwcommands.org/nwdynam/tutorial-1-first-dynam/":nwdynam Tutorial 1: A first DyNAM}.{p_end}

{* try-it-first: end}{...}

{title:Also see}

{p 4 14 2}Help: {help nwdynam_estat}, {help nwset}, {help nwattime}, {help nwrem}, {help nwergm}, {help nwsaom}{p_end}

{hline}
{pstd}{it:nwdynam version 1.14.1, 12 December 2026}{p_end}{* nwversion}
