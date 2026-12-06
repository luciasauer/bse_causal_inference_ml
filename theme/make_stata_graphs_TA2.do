* Build tool: the Stata graphs shown in the "Stata" tabs of TA2_slides.qmd, drawn
* with the slide scheme (theme/scheme-bse.scheme: ivory background, magma colours).
* Run from TA2/slides/:   do ../../theme/make_stata_graphs_TA2.do
clear all
set more off
adopath + "../../theme"
set scheme bse
graph set window fontface "Helvetica Neue"

local W  width(1800)
local SC mcolor("140 41 129%30") msymbol(circle) msize(small) mlwidth(none)
local LN lineopts(lcolor("222 73 104") lwidth(thick))
local CI ciopts(fcolor("244 182 194%70") lwidth(none))

* ---------------- Density estimation (auto) ----------------
use "../data/auto.dta", clear
histogram price, bin(10) title("Histogram: 10 bins")
graph export "figures/stata_hist_bin10.png", replace `W'
histogram price, width(2000) density title("Histogram: bin width 2000")
graph export "figures/stata_hist_w2000.png", replace `W'
kdensity price, kernel(epan) title("Kernel density: Epanechnikov, plug-in h") ///
    lcolor("59 15 112") lwidth(thick)
graph export "figures/stata_kdensity.png", replace `W'
kdensity price, kernel(epan) bwidth(500) normal ///
    title("Kernel density: h = 500 vs Normal") lcolor("59 15 112") lwidth(thick) ///
    normopts(lcolor("222 73 104") lwidth(thick) lpattern(dash))
graph export "figures/stata_kdensity_bw500.png", replace `W'

* ---------------- Nonparametric regression (nlsw88) ----------------
use "../data/nlsw88.dta", clear
scatter wage tenure, `SC' title("Raw scatter: wage vs tenure")
graph export "figures/scatter_raw.png", replace `W'

binscatter wage tenure, nq(20) colors(bsepurple bsepink) ///
    title("Binscatter: 20 bins")
graph export "figures/bin_basic.png", replace `W'

binscatter wage tenure, controls(age) colors(bsepurple bsepink) ///
    title("Binscatter: controlling for age")
graph export "figures/bin_basic_controls.png", replace `W'

binscatter wage tenure, nq(20) by(union) ///
    colors(bsepurple bsepink) ///
    title("Binscatter: by union status")
graph export "figures/bscat_union.png", replace `W'

lpoly wage tenure, degree(0) kernel(epan) ci `SC' `LN' `CI' ///
    title("Nadaraya-Watson Estimator") subtitle("Local constant, degree = 0") ///
    xtitle("tenure") ytitle("wage") legend(off)
graph export "figures/nw_default.png", replace `W'

quietly sum tenure
local range = r(max) - r(min)
local h_small  = `range' / 40
local h_medium = `range' / 20
local h_large  = `range' / 5
quietly sum wage
local ymin = r(min)
local ymax = r(max)
foreach s in small medium large {
    lpoly wage tenure, degree(0) ci bwidth(`h_`s'') `SC' `LN' `CI' ///
        title("h = `s'") yscale(range(`ymin' `ymax')) ytitle("") ///
        legend(off) note("") name(nw_`s', replace) nodraw
}
graph combine nw_small nw_medium nw_large, ///
    title("Bias-Variance Trade-off: Effect of Bandwidth") rows(1) ycommon imargin(tiny)
graph export "figures/nw_bandwidth_comparison.png", replace `W'

lpoly wage tenure, degree(1) ci `SC' `LN' `CI' ///
    title("Local Linear Regression") subtitle("Degree = 1 (default)") ///
    xtitle("tenure") ytitle("wage") legend(off)
graph export "figures/ll_default.png", replace `W'

lpoly wage tenure, degree(0) generate(x_nw m_nw) nograph
lpoly wage tenure, degree(1) generate(x_ll m_ll) nograph
twoway (scatter wage tenure, `SC') ///
       (line m_nw x_nw, lcolor("252 137 97") lwidth(thick)) ///
       (line m_ll x_ll, lcolor("59 15 112") lwidth(thick)), ///
       legend(order(2 "NW (degree 0)" 3 "Local Linear (degree 1)" 1 "Data") rows(1)) ///
       title("NW vs Local Linear") xtitle("tenure") ytitle("wage")

npregress kernel wage tenure
npgraph, title("Local Linear using npregress") ///
    msymbol(circle) mcolor("140 41 129%30") msize(small) mlwidth(none) ///
    lineopts(lcolor("222 73 104") lwidth(thick))
graph export "figures/npregress_plot.png", replace `W'

* ---------------- Robinson (hprice3) ----------------
use "../data/hprice3.dta", clear
semipar lprice larea lland rooms bath age if y81==1, ///
    nonpar(ldist) robust partial(lambda_res) nograph
* same graph semipar draws (lpolyci of the partial residuals), in slide colours
quietly lpoly lambda_res ldist if y81==1, degree(1) nograph
twoway (lpolyci lambda_res ldist if y81==1, bwidth(`r(bwidth)') degree(1) ///
            fcolor("244 182 194%70") alwidth(none) clcolor("222 73 104") clwidth(thick)) ///
       (scatter lambda_res ldist if y81==1, mcolor("59 15 112%70") mlwidth(none)), ///
       legend(off) title("ldist non parametric") xtitle("ldist") ytitle("{&lambda}(ldist)")
graph export "figures/semipar.png", replace `W'
