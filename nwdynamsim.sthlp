{smcl}
{* *! version 1.12.0 (unreleased)}{...}
{vieweralsosee "nwdynam" "help nwdynam"}{...}
{vieweralsosee "nwdynam_estat" "help nwdynam_estat"}{...}
{title:Title}

{p2colset 5 20 22 2}{...}
{p2col :{cmd:nwdynamsim} {hline 2}}Simulate whole event processes from a rate model and a choice model{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}{cmd:nwdynamsim} {cmd:,} {opt ns:im(#)} {opt fra:me(name)} [{opt seed(#)} {opt ratepar(matname)} {opt choicepar(matname)} {opt replace}]

{title:Description}

{pstd}
{cmd:nwdynamsim} simulates the complete event process of a network: the waiting time to each next event, its sender and its receiver. It uses the last
{cmd:nwdynam, submodel(rate) intercept} fit and the last {cmd:nwdynam, submodel(choice)} fit, which must be on the same network. Each event waits an exponential time
with the total rate of all actors, the sender is drawn in proportion to the actors' rates, and the receiver from the choice probabilities of that sender, all in the
network that the simulated events have produced so far. The process starts at the time of the first observed event and has as many events as the fitted network.
The simulation is not available when the fits use windows, recency effects, changes of covariates or of the composition, opportunities, or {opt netterms()}.

{title:Options}

{phang}{opt nsim(#)} number of simulated processes, 1 to 100000.{p_end}
{phang}{opt frame(name)} frame that receives one row per simulated event: {it:rep}, {it:event}, {it:sender}, {it:receiver} (actor numbers) and {it:time}.{p_end}
{phang}{opt seed(#)} sets the random-number seed.{p_end}
{phang}{opt ratepar(matname)}, {opt choicepar(matname)} row vectors of parameters to simulate from instead of the estimates (same order as the fit).{p_end}
{phang}{opt replace} replaces an existing frame.{p_end}

{title:Example}

{phang2}{cmd:. nwdynam mynet, submodel(rate) intercept indeg}{p_end}
{phang2}{cmd:. nwdynam mynet, submodel(choice) inertia recip}{p_end}
{phang2}{cmd:. nwdynamsim, nsim(100) frame(sim) seed(1)}{p_end}

{title:Stored results}

{pstd}{cmd:r(nsim)}, {cmd:r(N)} (events per process), {cmd:r(frame)}.

{title:Author}

{pstd}Thomas U. Grund
