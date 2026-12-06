********************************************************************************
* TA2 · Nonlinear panels, nonparametric and semiparametric regression
* Causal Inference & ML · Barcelona School of Economics
*
*   1. Nonlinear panel data models
*   2. Nonparametric density estimation
*   3. Nonparametric regression: binscatter, Nadaraya-Watson & local linear
*   4. Semiparametric regression: Robinson difference estimator
*
* Author: Lucia Sauer · February 2026
* Run from the TA2/ folder:   cd ".../TA2"   then   do TA2.do
********************************************************************************
clear all
set more off

* User-written packages (installed only if missing)
foreach pkg in binscatter semipar {
    capture which `pkg'
    if _rc ssc install `pkg', replace
}
capture which binsreg                     // binsreg is not on SSC
if _rc net install binsreg, from("https://raw.githubusercontent.com/nppackages/binsreg/master/stata") replace


********************************************************************************
* 1. NONLINEAR PANEL DATA MODELS
*    CRIME4 (Wooldridge): North Carolina counties, 1981-1987
********************************************************************************
use "data/crime4.dta", clear           // = bcuse crime4
xtset county year                         // county identifier, year = 81 to 87

* Binary outcome: high crime = more than 4 crimes per 100 residents per year
gen high_crime = (crmrte > 0.04)
label variable high_crime "Crime rate > 4 per 100 persons"
tab high_crime year

* Within-county variation (needed for FE)
bysort county: egen crime_sd = sd(high_crime)
count if crime_sd > 0 & !missing(crime_sd)    // obs. in counties that switch (14 x 7)
count if crime_sd == 0                        // obs. in counties that never switch

*-------------------------------------------------------------------------------
* Linear probability model with county fixed effects
* Research question: what determines whether a county has high crime?
* Predictors: arrest probability, conviction probability, police per capita,
*             population density, construction wage
*-------------------------------------------------------------------------------
xtreg high_crime lprbarr lprbconv lpolpc ldensity lwcon, fe vce(cluster county)
estimates store lpm_fe

* Predicted probabilities, including the county effect (xbu = xb + u_i)
predict p_lpm if e(sample), xbu
summarize p_lpm
count if p_lpm < 0                        // predicted probabilities below 0
count if p_lpm > 1 & !missing(p_lpm)      // predicted probabilities above 1
count if (p_lpm < 0 | p_lpm > 1) & !missing(p_lpm)
di "Percentage outside [0,1]: " r(N) / e(N) * 100 "%"

/* DISCUSSION
  Advantages of LPM:
  - Easy interpretation: coefficients are marginal effects
  - Consistent if strict exogeneity holds
  - Controls for county-specific time-invariant factors
  Disadvantages:
  - Predicted probabilities can be < 0 or > 1
  - Heteroskedasticity by construction
  - Constant marginal effects (unrealistic)
  - Linear relationship assumed (may not fit binary outcomes well)
*/

*-------------------------------------------------------------------------------
* Nonlinear models: the incidental parameters problem
* - In principle we would estimate 90 county FE, each with only T = 7 obs.
* - As N -> infinity with T fixed, the standard FE logit is INCONSISTENT
*   (bias of order O(1/T) ~ 1/7 ~ 14%).
* Solution: the conditional logit eliminates the county FE by conditioning on
* the sufficient statistic S_i = sum_t y_it, so beta is estimated consistently
* without estimating alpha_i. Only counties with variation (0 < S_i < T)
* contribute to the likelihood.
*-------------------------------------------------------------------------------
xtlogit high_crime lprbarr lprbconv lpolpc ldensity lwcon, fe or
estimates store clogit_fe
* Odds ratios: OR = 1 no effect; OR > 1 increases the odds of high crime;
*              OR < 1 decreases the odds of high crime
di "Groups with variation: " e(N_g)


********************************************************************************
* 2. NONPARAMETRIC DENSITY ESTIMATION: car prices
********************************************************************************
use "data/auto.dta", clear             // = sysuse auto
sum price, detail                         // price in dollars, range ~ 3,291 to 15,906

*-------------------------------------------------------------------------------
* Histograms: number of bins vs bin width
*-------------------------------------------------------------------------------
histogram price, bin(10) density title("Histogram: 10 bins") name(hist10, replace)
histogram price, bin(20) density title("Histogram: 20 bins") name(hist20, replace)
histogram price, bin(50) density title("Histogram: 50 bins") name(hist50, replace)
graph combine hist10 hist20 hist50, rows(1) name(hist_bins, replace)

histogram price, width(2000) density title("Histogram: width = 2000") name(hist_wide, replace)
histogram price, width(1000) density title("Histogram: width = 1000") name(hist_med, replace)
histogram price, width(500)  density title("Histogram: width = 500")  name(hist_narrow, replace)
graph combine hist_wide hist_med hist_narrow, rows(1) name(hist_widths, replace)

*-------------------------------------------------------------------------------
* Silverman's plug-in bandwidth, computed by hand
*-------------------------------------------------------------------------------
quietly sum price, detail
local n = r(N)
local sigma_robust = min(r(sd), (r(p75) - r(p25)) / 1.349)
di "Robust sigma: " `sigma_robust'

* Epanechnikov version: delta = 1.7188 (from table)
local h_epan = 1.364 * 1.7188 * `sigma_robust' * `n'^(-0.2)
di "Silverman's bandwidth (Epanechnikov): " `h_epan'

* Rule-of-thumb version (0.9): this is Stata's kdensity default
local h = 0.9 * `sigma_robust' * `n'^(-0.2)
di "Rule-of-thumb bandwidth (0.9 version): " `h'

*-------------------------------------------------------------------------------
* Three bandwidths: h/2, h, 2h  ->  the bias-variance trade-off
*-------------------------------------------------------------------------------
local h_half   = `h' / 2
local h_double = `h' * 2
kdensity price, kernel(epan) bwidth(`h')        generate(x1 f1) nograph
kdensity price, kernel(epan) bwidth(`h_half')   generate(x2 f2) nograph
kdensity price, kernel(epan) bwidth(`h_double') generate(x3 f3) nograph
twoway (line f2 x2, lwidth(medium)) (line f1 x1, lwidth(thick)) (line f3 x3, lwidth(medium)), ///
    legend(order(1 "h/2 (undersmoothed)" 2 "h (plug-in)" 3 "2h (oversmoothed)")) ///
    title("Bias-Variance Trade-off") subtitle("Epanechnikov kernel") ///
    xtitle("Price") ytitle("Density") name(bandwidth_compare, replace)
/* INTERPRETATION
  - h/2: HIGH VARIANCE, LOW BIAS - wiggly, captures details but noisy
  - h:   BALANCED - plug-in optimizes the bias-variance trade-off
  - 2h:  LOW VARIANCE, HIGH BIAS - smooth but may miss features
*/

*-------------------------------------------------------------------------------
* Three kernels, same plug-in bandwidth
*-------------------------------------------------------------------------------
kdensity price, kernel(epan)  generate(x_epan f_epan)   nograph
kdensity price, kernel(gauss) generate(x_gauss f_gauss) nograph
kdensity price, kernel(bi)    generate(x_bi f_bi)       nograph
twoway (line f_epan x_epan) (line f_gauss x_gauss, lpattern(dash)) (line f_bi x_bi, lpattern(dot)), ///
    legend(order(1 "Epanechnikov" 2 "Gaussian" 3 "Biweight")) ///
    title("Comparison of Kernel Functions") subtitle("All using plug-in bandwidth") ///
    xtitle("Price") ytitle("Density") name(kernel_compare, replace)
/* INTERPRETATION
  - All three kernels produce VERY SIMILAR results
  - Confirms theory: kernel choice matters LESS than bandwidth choice
  - Epanechnikov is theoretically optimal but the gain is small
*/

* Compare with the Normal distribution
kdensity price, kernel(epan) normal


********************************************************************************
* 3. NONPARAMETRIC REGRESSION: wage on tenure (NLSW 1988)
********************************************************************************
use "data/nlsw88.dta", clear           // = sysuse nlsw88

*-------------------------------------------------------------------------------
* Binned scatter plots
* 1. divide tenure into 20 bins  2. mean of wage in each bin  3. plot the means
*-------------------------------------------------------------------------------
scatter wage tenure                               // unreadable with large N
binscatter wage tenure, nq(20)
binscatter wage tenure, controls(age)             // FWL: residualise on controls
* Problem: assumes linearity in the controls -> misleading if this is false
binscatter wage tenure, nq(20) by(union)          // heterogeneity by group

* Cattaneo et al. (2024): data-driven bins, confidence intervals and bands
capture noisily binsreg wage tenure age, ci(3 3) cb(3 3)

*-------------------------------------------------------------------------------
* Nadaraya-Watson (local constant)
* At each x0: weights K((x_i - x0)/h), then m(x0) = sum K_i y_i / sum K_i,
* i.e. min sum [y_i - b0]^2 K((x_i - x0)/h)
*-------------------------------------------------------------------------------
lpoly wage tenure, degree(0) kernel(epan) ci ///
    title("Nadaraya-Watson Estimator") subtitle("Local constant, degree = 0") ///
    xtitle("tenure") ytitle("wage") name(nw_default, replace)
* Each point = weighted average of nearby wages; bandwidth = Stata's default

* Effect of the bandwidth (bias-variance trade-off)
quietly sum tenure
local range = r(max) - r(min)
local h_small  = `range' / 40             // undersmoothed
local h_medium = `range' / 20             // balanced
local h_large  = `range' / 5              // oversmoothed
di "Bandwidths: small " `h_small' ", medium " `h_medium' ", large " `h_large'
foreach s in small medium large {
    lpoly wage tenure, degree(0) ci bwidth(`h_`s'') title("h = `s'") ///
        ytitle("") legend(off) name(nw_`s', replace)
}
graph combine nw_small nw_medium nw_large, rows(1) ycommon imargin(tiny) ///
    title("Bias-Variance Trade-off: Effect of Bandwidth") name(bandwidth_comparison, replace)
/* INTERPRETATION
  - Small h:  wiggly, high variance, low bias (overfits)
  - Medium h: smooth, balanced bias-variance
  - Large h:  very smooth, low variance, high bias (underfits)
*/

*-------------------------------------------------------------------------------
* Local linear regression
* At each x0: min sum [y_i - b0 - b1 (x_i - x0)]^2 K((x_i - x0)/h)
* Returns m(x0) = b0 and the derivative m'(x0) = b1
*-------------------------------------------------------------------------------
lpoly wage tenure, degree(1) ci ///
    title("Local Linear Regression") subtitle("Degree = 1 (default)") ///
    xtitle("tenure") ytitle("wage") name(ll_default, replace)
* Fits a local LINE (not a constant): better at the boundaries, adapts to the slope

* NW vs local linear on the same graph
lpoly wage tenure, degree(0) generate(x_nw m_nw) nograph
lpoly wage tenure, degree(1) generate(x_ll m_ll) nograph
twoway (scatter wage tenure, mcolor(%30) msize(small)) ///
       (line m_nw x_nw, lwidth(medthick)) (line m_ll x_ll, lwidth(medthick)), ///
       legend(order(2 "NW (degree 0)" 3 "Local Linear (degree 1)" 1 "Data")) ///
       title("NW vs Local Linear") xtitle("tenure") ytitle("wage") name(nw_vs_ll, replace)
* Middle: very similar. Boundaries: LL has less bias -> default in most software.

*-------------------------------------------------------------------------------
* npregress: local linear with cross-validated bandwidth
* Reports the average marginal effect, better inference, more covariates/options
*-------------------------------------------------------------------------------
npregress kernel wage tenure
estimates store np_ll
npgraph, title("Local Linear using npregress") name(npregress_plot, replace)
* Bootstrap SEs take some time, but are useful:
* npregress kernel wage tenure, vce(bootstrap, reps(200))

* Marginal effects (derivative) at different points
margins, at(tenure=(5 10 20 30)) dydx(tenure) vsquish
* E.g. dy/dx = 0.186 at tenure = 10: around 10 years, one more year of tenure is
* associated with about +0.186 in the hourly wage. Shows whether returns are
* constant or diminishing.


********************************************************************************
* 4. SEMIPARAMETRIC REGRESSION: Robinson (1988) difference estimator
*    lprice = X'beta + lambda(ldist) + u     (houses sold in 1981)
********************************************************************************
use "data/hprice3.dta", clear          // = bcuse hprice3
semipar lprice larea lland rooms baths age if y81==1, ///
    nonpar(ldist) robust ci title("ldist non parametric") ///
    xtitle("ldist") ytitle("{&lambda}(ldist)")
