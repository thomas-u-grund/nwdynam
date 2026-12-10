{smcl}
{* *! version 1.13.2  10dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwdynam" "help nwdynam"}{...}
{title:Title}

{p2colset 5 20 22 2}{...}
{p2col :{cmd:nwdynampool} {hline 2}}Prepare several event sequences for one pooled {helpb nwdynam} fit{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}{cmd:nwdynampool} {it:seqvar} {ifin} {cmd:,} {opt sender(var)} {opt receiver(var)} {opt time(var)} [{opt value(var)} {opt gap(#)} {opt fra:me(name)} {opt replace}]{p_end}

{title:Description}

{pstd}
{cmd:nwdynampool} lets one set of effects be estimated from several independent event sequences, for example the e-mails of several teams. The data in memory have one
row per event with the sequence in {it:seqvar}, the actors in {opt sender()} and {opt receiver()} (numbers or strings, unique within a sequence) and the time. Every
sequence has its own actors and its own clock. The command puts the sequences one after the other on a common time axis (each sequence keeps its own time differences; a sequence begins
{opt gap()} time units, default 1, after the previous one has ended) and numbers the actors of all sequences 1, 2, ...

{pstd}
It creates three frames: {it:frame}, the events (sender, receiver, time, seq, and the value variable if given); {it:frame}{bf:_comp}, the joins and leaves of the actors (actor, actor2, joined, time):
every actor is absent from the start, present from the first event of its sequence and absent after its last; and {it:frame}{bf:_actors}, which actor number is which actor of which sequence (to merge
actor
variables). Declare the events and the changes with {helpb nwset} and fit with the composition-change option of {cmd:nwdynam}; the actors who are absent are not in the risk set, so the
likelihood is the sum of the likelihoods of the sequences with common parameters:

{phang2}{cmd:. nwdynampool team, sender(from) receiver(to) time(t) frame(pp) replace}{p_end}
{phang2}{cmd:. frame pp: nwset sender receiver, eventtime(time) directed name(pooled) dropvars}{p_end}
{phang2}{cmd:. frame pp_comp: nwset actor actor2 joined, eventtime(time) selfloop name(chg) dropvars}{p_end}
{phang2}{cmd:. nwdynam pooled, submodel(choice) inertia recip compchange(chg)}{p_end}

{pstd}
Actor variables (for {opt same()}, {opt diff()}, ...) are given for the actors of the pooled network, matched by actor number; build them from {it:frame}{bf:_actors}. With {opt submodel(rate)} and
{opt intercept}, the waiting time to the first event of a sequence
includes the gap; use a small {opt gap()} (smaller than the time units of interest) in that case.

{title:Options}

{phang}{opt sender(var)}, {opt receiver(var)}, {opt time(var)} the event variables; {opt value(var)} an event value that is carried over; {opt gap(#)} the spacing between sequences (default 1);
{opt frame(name)} the name of the frames (default {bf:pool}); {opt replace} overwrites existing frames.

{hline}
{pstd}{it:nwdynam version 1.13.2, 10 December 2026}{p_end}{* nwversion}
