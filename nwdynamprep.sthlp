{smcl}
{* *! version 1.13.1  10dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwdynam" "help nwdynam"}{...}
{vieweralsosee "nwdynampool" "help nwdynampool"}{...}
{title:Title}

{p2colset 5 21 23 2}{...}
{p2col :{cmd:nwdynamprep} {hline 2}}Prepare event, actor and covariate-change tables for {helpb nwdynam}{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}{cmd:nwdynamprep} {ifin} {cmd:,} {opt send:er(var)} {opt rec:eiver(var)} {opt tim:e(var)} {opt name(name)} [{opt val:ue(var)} {opt und:irected} {opt actors(frame idvar)}
{opt chan:ges(specs)}]

{title:Description}

{pstd}
{cmd:nwdynamprep} does in one step what a dynamic network analysis needs before {cmd:nwdynam}: it declares the events in memory (one row per event) as an event network
with {helpb nwset} {opt eventtime()}, adds actor covariates from a second table, and turns tables of covariate changes into event networks for {opt change()}. It is the
counterpart of goldfish's {it:defineNodes}, {it:linkEvents} and {it:defineDependentEvents}. Like {cmd:nwset}, it replaces the dataset in memory by the node dataset, and the networks it makes must not
exist yet ({helpb nwclear}).

{title:Options}

{phang}{opt sender()}, {opt receiver()}, {opt time()} the variables of the event table; {opt value()} the event value (weights); {opt undirected} undirected events.{p_end}
{phang}{opt name()} the name of the event network.{p_end}
{phang}{opt actors(frame idvar)} a frame with one row per actor: {it:idvar} holds the actor names (as in the sender and receiver variables), the other variables become actor covariates.{p_end}
{phang}{opt changes(specs)} one or more specifications {it:frame actorvar timevar valuevar variablename}, separated by {bf:|}: the frame holds the new values of the covariate {it:variablename} of an
actor at a time.
The event network {bf:chg_}{it:variablename} is made for each, in a frame called {bf:nwdp_chg_}{it:variablename} (it stays); {cmd:r(change)} holds the pairs for {cmd:nwdynam}'s {opt change()}.{p_end}

{title:Example}

{phang2}{cmd:. nwdynamprep, sender(from) receiver(to) time(t) name(mail) actors(people person) changes(moves person when newdept dept)}{p_end}
{phang2}{cmd:. nwdynam mail, submodel(choice) inertia same(dept) change(`r(change)')}{p_end}

{title:Stored results}

{pstd}{cmd:r(name)}, {cmd:r(vars)} (the covariates added), {cmd:r(change)}.

{title:Author}

{pstd}Thomas U. Grund

{hline}
{pstd}{it:nwdynam version 1.13.1, 10 December 2026}{p_end}{* nwversion}
