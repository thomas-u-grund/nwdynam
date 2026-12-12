{smcl}
{* *! version 1.14.0  12dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwdynam" "help nwdynam"}{...}
{viewerjumpto "Syntax" "nwdynami##syntax"}{...}
{viewerjumpto "Effects" "nwdynami##effects"}{...}
{viewerjumpto "Examples" "nwdynami##examples"}{...}
{title:Title}

{p2colset 5 17 19 2}{...}
{p2col :{cmd:nwdynami} {hline 2}}Dynamic network actor models for interaction groups (DyNAM-i){p_end}
{p2colreset}{...}

{marker syntax}{...}
{title:Syntax}

{p 8 16 2}{cmd:nwdynami} {ifin} {cmd:,} {opt nodea(var)} {opt nodeb(var)} {opt start(var)} {opt end(var)} {opt sub:model(rate|choice)} {opt terms(string)}
[{opt actors(framename)} {opt n(#)} {opt noint:ercept} {opt fra:me(name)} {opt replace} {opt l:evel(#)}]{p_end}

{title:Description}

{pstd}
{cmd:nwdynami} fits the dynamic network actor model for face-to-face interactions (DyNAM-i; Hoffman, Block, Snijders and Stadtfeld 2020). The data are
interactions between two actors with a start and an end time, for example the contacts recorded by badges. At every time, the actors who interact
with each other form a group; an actor who interacts with nobody is alone. The model describes how actors join and leave groups: in the {bf:rate}
sub-model every actor has an exponential rate at which it joins a group (when alone) or leaves one (when in a group), and in the {bf:choice}
sub-model an actor who joins chooses among the existing groups, including the actors that are alone, with a multinomial logit on the characteristics of the group.

{pstd}
All 32 combinations of effect and sub-model of the goldfish model {it:DyNAMi} are available (14 effects of the choice sub-model and 18 of the rate sub-model; see {bf:Effects}).

{pstd}
The command works on the interactions in memory, one row per interaction: {opt nodea()} and {opt nodeb()} are the actor numbers (integers from 1 to the number of
actors, which is the largest number unless {opt n()} gives it), {opt start()} and {opt end()} the times, with {it:start} < {it:end}. From the interactions it builds the
events of the model: an actor leaves a group, an actor joins a group, and the other changes of the groups that follow from these (the actor's own group of one appears or
disappears); it also records the earlier interactions between actors (the past-interaction network). The prepared events are
stored in {opt frame()} when that is given: {bf:type} (1 dependent, 2 exogenous, 3 past interaction), {bf:time}, {bf:actor}, {bf:group}, {bf:increment}.

{pstd}
Actors with the same group position at the same time are put into groups as in goldfish: an actor is placed in the group of its interaction partner with the lowest number when that number
is lower than its own, so groups are the cliques of the interactions in the usual case. When several changes happen at the same time, they are processed in the order
of the actor numbers.

{marker options}{...}
{title:Options}

{phang}{opt submodel(rate|choice)} the sub-model. The rate model uses all joining and leaving events; the choice model uses the joining events and their candidate groups.

{phang}{opt terms(string)} the effects, separated by {bf:|}; see below.

{phang}{opt actors(framename)} frame with one row per actor, in the order of the actor numbers, holding the actor variables that the effects use.

{phang}{opt nointercept} (rate only) leaves out the general intercept, which the rate model otherwise contains.

{phang}{opt frame(name)} keeps the prepared events in a frame ({opt replace} overwrites it).

{marker effects}{...}
{title:Effects}

{pstd}
Each effect is written {it:kind} [{it:variable or network}] [{it:subtype}] [{it:1|-1}] [{bf:window(}{it:#}{bf:)}]. In the rate sub-model the number {bf:1} makes an
effect apply to joining, {bf:-1} to leaving (defaults below). Actor variables come from {opt actors()}; networks are nwcommands networks with the same number of actors.
The statistics of the group effects are taken over the other members of the group of the actor (rate model, leaving) or of the candidate group (choice model); a group with no other member gives 0.

{p2colset 5 22 24 2}{...}
{p2col :{bf:intercept}}rate: 1 when the actor is alone (joining) or in a group (leaving); default joining{p_end}
{p2col :{bf:ego} {it:var}}rate: the actor's value; {it:subtype} identity, squared, centered, normalized; default joining{p_end}
{p2col :{bf:diff} {it:var}}difference to the members; averaged_sum (default), mean, mean_squared, min, min_squared, max, max_squared{p_end}
{p2col :{bf:sim} {it:var}}minus the difference, same subtypes as diff{p_end}
{p2col :{bf:same} {it:var}}equal to the members; proportion (default), count, presence{p_end}
{p2col :{bf:alter} {it:var}}the members' values; mean (default), mean_squared, mean_centered, mean_centered_squared, mean_normalized, min, max, range, and squared or centered versions of min and
max{p_end}
{p2col :{bf:tie} {it:network}}ties of the actor to the members; proportion (default), count, presence, min, mean, max{p_end}
{p2col :{bf:size}}the group size; identity (default), squared, dummy (more than two members){p_end}
{p2col :{bf:egopop}, {bf:egodeg}}rate: the actor's number of earlier interaction partners (past-interaction network degree); normalized (default), identity, centered; default joining{p_end}
{p2col :{bf:alterpop}, {bf:alterdeg}}the members' degrees in the past-interaction network; mean_normalized (default), mean, mean_centered, min, max{p_end}
{p2col :{bf:inertia}}the actor's earlier interactions with the members; proportion (default), count, presence, min, mean, max{p_end}
{p2col :{bf:dyad}}choice: 1 when the candidate is a group of one actor; rate: 1 when the actor is in a group of two (leaving){p_end}
{p2col :{bf:dyadXdiff} {it:var}}{bf:diff} when the other group has exactly one member (rate: the actor is in a group of two), else 0; averaged_sum (default), mean, min, max{p_end}
{p2col :{bf:dyadXego} {it:var}}the actor's value when the other group has exactly one member (rate: the actor is in a group of two), else 0; identity (default), squared, centered, normalized{p_end}
{p2col :{bf:sizeXdiff} {it:var}}{bf:diff} times the number of other members (rate: times the size of the actor's group); averaged_sum (default), mean, min, max{p_end}
{p2col :{bf:sizeXego} {it:var}}the actor's value times the number of other members (rate: times the size of the actor's group); identity (default), squared, centered, normalized{p_end}
{p2colreset}{...}

{pstd}
{bf:window(}{it:#}{bf:)} limits the past-interaction network to the interactions that began less than # time units before; it applies to inertia, alterpop, alterdeg, egopop and egodeg.
In the rate sub-model the intervals between events are split where a window expires, so that the statistics change there.
In the rate sub-model the effects of the groups (all except {bf:intercept}, {bf:ego}, {bf:egopop} and {bf:egodeg}) apply to leaving ({bf:-1}, the default); joining ({bf:1}) gives a statistic of 0.

{pstd}
The rate sub-model is fitted as a Poisson regression of the events on the statistics with the length of the intervals between events as exposure, and the choice sub-model as a
conditional logit over the candidate groups; the log likelihood, standard errors and tests are those of these models.

{marker examples}{...}
{title:Examples}

{phang2}{cmd:. nwdynami, nodea(nodea) nodeb(nodeb) start(start) end(end) submodel(choice) actors(actors) terms("diff age | same gender | size | inertia window(60)")}{p_end}
{phang2}{cmd:. nwdynami, nodea(nodea) nodeb(nodeb) start(start) end(end) submodel(rate) actors(actors) terms("intercept 1 | ego age centered 1 | diff age -1 | same gender -1 | size -1")}{p_end}

{title:Stored results}

{pstd}{cmd:e(N_events)} (events used), {cmd:e(n_actors)}, {cmd:e(n_interactions)}, {cmd:e(ll)}, {cmd:e(k)}, {cmd:e(converged)}, {cmd:e(submodel)}, {cmd:e(terms)}; the usual {cmd:e(b)} and {cmd:e(V)}.

{title:References}

{pstd}Hoffman, M., P. Block, T. Elmer, and C. Stadtfeld. 2020. A model for the dynamics of face-to-face interactions in social groups. Network Science 8(S1): S4-S25.{p_end}
{pstd}Elmer, T., K. Chaitanya, P. Purwar, and C. Stadtfeld. 2019. The validity of RFID badges measuring face-to-face interactions. Behavior Research Methods 51(5): 2120-2138.{p_end}

{hline}
{pstd}{it:nwdynam version 1.14.0, 12 December 2026}{p_end}{* nwversion}
