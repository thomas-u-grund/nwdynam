*! version 1.12.0 (unreleased) nwdynamprep: event table, actor table and covariate-change tables to a network ready for nwdynam
* Copyright (C) 2026 Thomas U. Grund
* nwdynamprep is free software under the GNU General Public License, version 3 (file LICENSE).
capture program drop nwdynamprep
program define nwdynamprep, rclass
	version 14
	syntax [if] [in], SENDer(varname) RECeiver(varname) TIMe(varname) NAME(name) [VALue(varname numeric) UNDirected ACTors(string) CHANges(string asis) EVENTFrame(name)]
	// the events are the observations of the current dataset; nwset then replaces it by the node dataset, as nwset does
	marksample touse, novarlist
	quietly count if `touse'
	if r(N) == 0 {
		di as error "no observations"
		error 2000
	}
	local chgspecs `"`changes'"'
	// parse "frame actor time value var | frame actor time value var"
	local nspec 0
	while `"`chgspecs'"' != "" {
		gettoken one chgspecs : chgspecs, parse("|")
		if `"`one'"' == "|" continue
		local one = trim(`"`one'"')
		if `"`one'"' == "" continue
		if `: word count `one'' != 5 {
			di as error "{p 0 0 2}changes(): give {it:frame actorvar timevar valuevar variablename}, separate several with |.{p_end}"
			error 198
		}
		local ++nspec
		tokenize `one'
		local cf`nspec' `1'
		local ca`nspec' `2'
		local ct`nspec' `3'
		local cv`nspec' `4'
		local cn`nspec' `5'
		capture confirm frame `1'
		if _rc {
			di as error "changes(): frame {bf:`1'} does not exist"
			error 111
		}
		foreach v in `2' `3' `4' {
			capture frame `1': confirm variable `v'
			if _rc {
				di as error "changes(): variable {bf:`v'} is not in frame {bf:`1'}"
				error 111
			}
		}
	}
	local actframe ""
	local actid ""
	if `"`actors'"' != "" {
		if `: word count `actors'' != 2 {
			di as error "{p 0 0 2}actors(): give {it:frame idvar}; the other variables of the frame become actor covariates.{p_end}"
			error 198
		}
		local actframe : word 1 of `actors'
		local actid : word 2 of `actors'
		capture frame `actframe': confirm variable `actid'
		if _rc {
			di as error "actors(): frame {bf:`actframe'} or its variable {bf:`actid'} does not exist"
			error 111
		}
	}
	// the change networks first (they are made in frames of their own), then the event network
	forvalues i = 1/`nspec' {
		// the change network lives in a frame of its own, which stays (as with nwdynampool)
		local tf "nwdp_chg_`cn`i''"
		capture frame drop `tf'
		frame copy `cf`i'' `tf'
		frame `tf' {
			generate `ca`i''_nwdp2 = `ca`i''
			nwset `ca`i'' `ca`i''_nwdp2 `cv`i'', eventtime(`ct`i'') selfloop name(chg_`cn`i'') dropvars
		}
		local chgopt "`chgopt' `cn`i'' chg_`cn`i''"
	}
	local vv ""
	if "`value'" != "" local vv "`value'"
	quietly keep if `touse'
	nwset `sender' `receiver' `vv', eventtime(`time') `=cond("`undirected'" != "", "undirected", "directed")' name(`name') dropvars
	local vars ""
	if "`actframe'" != "" {
		tempname af
		frame copy `actframe' `af'
		frame `af' {
			rename `actid' _nwdp_label
			capture confirm string variable _nwdp_label
			if _rc tostring _nwdp_label, replace force
			quietly ds _nwdp_label, not
			local vars `r(varlist)'
			tempfile actdta
			quietly save `actdta'
		}
		frame drop `af'
		capture confirm string variable _nwnode
		if _rc {
			tostring _nwnode, generate(_nwdp_label) force
		}
		else generate str244 _nwdp_label = _nwnode
		quietly merge 1:1 _nwdp_label using `actdta', keep(match master) nogen
		drop _nwdp_label
	}
	return local vars "`vars'"
	return local change `"`=trim("`chgopt'")'"'
	return local name "`name'"
	if "`chgopt'" != "" di as txt "Network " as res "`name'" as txt " is ready; use {bf:change(`=trim("`chgopt'")')} in nwdynam for the covariates that change."
	else di as txt "Network " as res "`name'" as txt " is ready."
end
