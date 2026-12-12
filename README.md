# nwdynam

<!--version-->**Version 1.14.1** (released 12 December 2026)<!--/version-->

Dynamic network actor models (DyNAM) for Stata, after the R package `goldfish`. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwdynam` fits dynamic network actor models (Stadtfeld and Block 2017) to relational event data declared as an event network with `nwset ..., eventtime()`. Each event is split into two decisions: a **rate** model (which actor acts next) and a **choice** model (whom the actor picks), each with its own effects and coefficients.

- Sub-models: choice, rate (ordinal partial likelihood, or with an intercept the continuous-time hazard) and choice_coordination for undirected events.
- Effects: inertia, reciprocity, degrees, closure effects, covariate effects, decayed counts, windows, effects through other networks (also mixed closures), time-varying covariates, composition change, two-mode effects, case-control sampling of the choice risk set.
- `nwdynami`: dynamic actor models for face-to-face interaction groups (DyNAMi). `nwdynampool`: pooled estimation over several event sequences. `nwdynamsim` and `nwdynamisim`: simulation.
- Postestimation: `estat ic`, `estat gof`, `estat residuals`, `estat eventlik`, `estat eventprob`, `estat outliers`, `estat changepoints`, `estat simulate`.
- The likelihood, gradient and Hessian of every fit are evaluated in a native plugin.

## Install

Install the core package first, then nwdynam (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwdynam, from(https://raw.githubusercontent.com/thomas-u-grund/nwdynam/main/) replace
```

`nwdynam` needs nwcommands (core) version 3.52.0 or later. `nwinstall, modelpkg(nwdynam)` installs it from within the core, and `nwinstall, everything` installs the core and all seven model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwdynam/vX.Y.Z/)` (the tags are listed under Releases). `nwdynam version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwdynam)` and `nwinstall, buildmata(nwdynam)` rebuild them.

## Example

Emails in a manufacturing company (shipped with the core): the first five days of the log. Which effects explain whom an employee writes to?

```stata
. nwwebuse manufacturing, nwclear
. keep if t < 5
. nwset sender receiver, directed eventtime(t) name(mail)
. nwdynam mail, inertia recip
```

```
------------------------------------------------------------
Dynamic Network Actor Model - choice sub-model (MLE)
Network: mail                          Actors: 102
Events: 631                            Log likelihood: -2.23e+03
Note: 3 events share a time point with an earlier event; events with equal
times are simultaneous (as in goldfish).
------------------------------------------------------------
-----------------------------------------------------
        mail | Coefficient  Std. err.      z    P>|z|
-------------+---------------------------------------
     inertia |    2.17019   .1305484    16.62   0.000
       recip |   2.430208   .1370921    17.73   0.000
-----------------------------------------------------
```

The choice sub-model is the default; `submodel(rate)` fits the rate model. Only the 102 employees who appear in these five days are actors here; the website tutorial adds the others as isolates.

## Compared with goldfish

`nwdynam` follows `goldfish` 1.6.12 and is not a replacement for it: goldfish is the reference implementation and the more complete program. Coefficients, standard errors and log likelihoods agree with goldfish 1.6.12 on its bundled Social Evolution data, on the manufacturing email data of the tutorials, and on random and hand-built event logs for the effect families listed above (the scripts are in `dev/`). For `nwdynami`, all 32 combinations of effect and sub-model of goldfish's DyNAMi model are available (14 choice, 18 rate). In the speed comparison on simulated logs of 200 to 20,000 events, `nwdynam` was faster than goldfish in all 30 timed cases of choice and rate models; the [speed page](https://nwcommands.org/nwdynam/speed/) has the method and the times. What `nwdynam` lacks is listed in `help nwdynam` and on the page [nwdynam and goldfish](https://nwcommands.org/nwdynam/r-goldfish/), a guide with a translation table for goldfish users.

## Documentation

- Manual (PDF with the worked examples): `manual/nwdynam_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.24398099>.
- Help in Stata: `help nwdynam` once installed.
- Website: <https://nwcommands.org/nwdynam/> (what it is, install, tutorials, how to cite)
- Tutorials: <https://nwcommands.org/tutorials/nwdynam/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.24398099>, together with the package version printed by `nwdynam version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with the R package `goldfish` are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwdynam/issues). Please include the output of `nwdynam version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
