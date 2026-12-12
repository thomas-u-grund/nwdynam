{smcl}
{* *! version 1.14.0  12dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwdynam" "help nwdynam"}{...}
{vieweralsosee "nwdynam_estat" "help nwdynam_estat"}{...}
{title:Title}

{p2colset 5 20 22 2}{...}
{p2col :{cmd:nwdynamsim} {hline 2}}Simulate whole event processes from a rate model and a choice model{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}{cmd:nwdynamsim} {cmd:,} {opt ns:im(#)} {opt fra:me(name)} [{opt seed(#)} {opt step(#)} {opt ratepar(matname)} {opt choicepar(matname)} {opt replace}]

{title:Description}

{pstd}
{cmd:nwdynamsim} simulates the complete event process of a network: the waiting time to each next event, its sender and its receiver. It uses the last
{cmd:nwdynam, submodel(rate) intercept} fit and the last {cmd:nwdynam, submodel(choice)} fit, which must be on the same network. Each event waits an exponential time
with the total rate of all actors, the sender is drawn in proportion to the actors' rates, and the receiver from the choice probabilities of that sender, all in the
network that the simulated events have produced so far. The process starts at the time of the first observed event and has as many events as the fitted network.
The windows, the changes of covariates and of the composition ({opt change()}, {opt present()}, {opt compchange()}), the extra terms of {opt netterms()} and the
recency and decay terms of the fits are respected. Where the rates change at a known time (a tie leaves a window, a covariate changes, an actor joins or leaves, an event of
another network happens) the waiting time is drawn again from there. A choice model with {opt opportunities()} draws the receiver of the {it:i}th simulated event from the list of the
{it:i}th observed event (from all other actors when that list has no one but the simulated sender). Recency and decay terms change continuously: they are held constant over
steps of {opt step()} time units, so these simulations are approximations that improve as the step gets shorter.

{title:Options}

{phang}{opt nsim(#)} number of simulated processes, 1 to 100000.{p_end}
{phang}{opt frame(name)} frame that receives one row per simulated event: {it:rep}, {it:event}, {it:sender}, {it:receiver} (actor numbers) and {it:time}.{p_end}
{phang}{opt seed(#)} sets the random-number seed.{p_end}
{phang}{opt step(#)} step for recency and decay terms; default one twentieth of the mean time between the observed events.{p_end}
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

{hline}
{pstd}{it:nwdynam version 1.14.0, 12 December 2026}{p_end}{* nwversion}
