{smcl}
{* *! version 1.14.0  12dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwdynami" "help nwdynami"}{...}
{title:Title}

{p2colset 5 22 24 2}{...}
{p2col :{cmd:nwdynamisim} {hline 2}}Simulate groups of interaction from fitted DyNAM-i models{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}{cmd:nwdynamisim} {cmd:,} {opt ns:im(#)} {opt fra:me(name)} [{opt start(#)} {opt end(#)} {opt seed(#)} {opt replace}]

{title:Description}

{pstd}
{cmd:nwdynamisim} simulates the groups in which actors interact over time from the last {cmd:nwdynami, submodel(rate)} fit and the last {cmd:nwdynami, submodel(choice)} fit. Everybody is alone
at the start. Each actor has the rate {it:exp(x'b)} of its rate model; the actor alone joins a group, the actor in a group leaves it. A joining actor chooses among the other existing groups with the
probabilities of the choice model (its own group, which is one of the alternatives of the fitted choice model, is not drawn: a join always changes the group). The past interactions (and their windows)
are updated by the simulated events; the waiting time is drawn again when a window expires.

{pstd}
The events go to the frame {it:frame} (one row per join or leave: {it:rep}, {it:time}, {it:actor}, {it:kind}, {it:group}, {it:size} of the group after the event) and the interactions of the pairs of
actors to
the frame {it:frame}{cmd:_pairs} ({it:rep}, {it:actor_a}, {it:actor_b}, {it:start}, {it:end}), which {cmd:nwdynami} reads again.

{title:Options}

{phang}{opt nsim(#)} number of simulated processes, 1 to 10000.{p_end}
{phang}{opt frame(name)} frame for the events; {it:name}{cmd:_pairs} receives the pairs.{p_end}
{phang}{opt start(#)}, {opt end(#)} period of the simulation; default the period of the fitted interactions.{p_end}
{phang}{opt seed(#)} random-number seed. {opt replace} replaces existing frames.{p_end}

{title:Stored results}

{pstd}{cmd:r(nsim)}, {cmd:r(events)}, {cmd:r(pairs)}.

{title:Author}

{pstd}Thomas U. Grund

{hline}
{pstd}{it:nwdynam version 1.14.0, 12 December 2026}{p_end}{* nwversion}
