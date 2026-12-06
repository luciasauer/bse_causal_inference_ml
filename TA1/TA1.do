********************************************************************************
* TA1 · Panel Data Analysis: Static and Dynamic Models
* Causal Inference & ML · Barcelona School of Economics
*
*   Part I:  Static panel data models (Grunfeld data)
*   Part II: Dynamic panel data models (Arellano-Bond with abdata)
*
* Author: Lucia Sauer · January 2026
* Run from the TA1/ folder:   cd ".../TA1"   then   do TA1.do
********************************************************************************
clear all
set more off
set seed 12345                     // reproducibility (wild bootstrap)

* User-written packages (installed from SSC only if missing)
foreach pkg in ftools reghdfe ivreg2 ranktest xtoverid xttest3 outreg2 boottest xtabond2 {
    capture which `pkg'
    if _rc ssc install `pkg', replace
}
capture which xtserial             // xtserial comes from the Stata Journal
if _rc net install st0039, from("http://www.stata-journal.com/software/sj3-2/")


********************************************************************************
* PART I: STATIC PANEL DATA MODELS (GRUNFELD DATA)
********************************************************************************
use "data/grunfeld.dta", clear  // = webuse grunfeld
describe
list company year invest mvalue kstock in 1/5

* Panel structure: 10 firms x 20 years, strongly balanced
xtset company year

* Descriptive statistics: pooled, then within and between variation
summarize invest mvalue kstock
xtsum invest mvalue kstock
* invest: between SD (198.8) > within SD (106.2) -> most variation is across
* firms, so firm-specific characteristics (c_i) matter. FE only uses the
* within variation; RE uses both.


*-------------------------------------------------------------------------------
* Estimation methods
*-------------------------------------------------------------------------------

* Pooled OLS (ignores the panel structure: c_i stays in the error)
reg invest mvalue kstock, robust

* Fixed effects (within estimator)
xtreg invest mvalue kstock, fe robust
estimates store FE_robust

* Same coefficients with the dummy-variable approach (LSDV)
reg invest mvalue kstock i.company, vce(cluster company)

* Random effects (GLS estimator): assumes Cov(c_i, X_it) = 0
xtreg invest mvalue kstock, re robust
estimates store RE_robust


*-------------------------------------------------------------------------------
* Fixed effects vs random effects: Hausman test
* H0: Cov(c_i, X_it) = 0 -> both consistent, RE efficient
* H1: Cov(c_i, X_it) != 0 -> only FE consistent
*-------------------------------------------------------------------------------

* Standard Hausman test (requires non-robust estimation)
quietly xtreg invest mvalue kstock, fe
estimates store FE
quietly xtreg invest mvalue kstock, re
estimates store RE
hausman FE RE, sigmamore
* This test assumes homoskedasticity and no clustering. If violated, use a
* robust version:

* Robust Hausman test (Wooldridge's approach / Mundlak)
* Step 1: within-transformed (demeaned) variables
bysort company: egen mean_mvalue = mean(mvalue)
bysort company: egen mean_kstock = mean(kstock)
gen dm_mvalue = mvalue - mean_mvalue
gen dm_kstock = kstock - mean_kstock
* Step 2: RE regression with the demeaned variables added
xtreg invest mvalue kstock dm_mvalue dm_kstock, re robust
* Step 3: test whether the demeaned variables are jointly zero
test dm_mvalue dm_kstock
drop mean_mvalue mean_kstock dm_mvalue dm_kstock

* Alternative: xtoverid (overidentification test, cluster-robust)
quietly xtreg invest mvalue kstock, re robust
xtoverid
* Same statistic as the Mundlak test above (chi2(2) = 7.32, p = 0.026): with
* cluster-robust inference we reject RE, unlike the standard test (p = 0.34).


*-------------------------------------------------------------------------------
* Clustered standard errors
* Point estimates stay the same; only the standard errors (inference) change.
*-------------------------------------------------------------------------------
quietly xtreg invest mvalue kstock, fe
estimates store FE_nocl            // no clustering (INCORRECT for panel data)
quietly xtreg invest mvalue kstock, fe robust
estimates store FE_robust_only     // after xtreg, robust = cluster by panel
quietly xtreg invest mvalue kstock, fe vce(cluster company)
estimates store FE_cluster         // CORRECT: heterosk. AND serial correlation
estimates table FE_nocl FE_robust_only FE_cluster, se stats(N) ///
    title("Comparing Standard Errors")

* Few clusters (G = 10): wild cluster bootstrap
* (the current SSC build of boottest needs Stata 19+; capture keeps the do-file running)
quietly reg invest mvalue kstock, vce(cluster company)
capture noisily boottest mvalue, cluster(company) reps(999)

* Two clustering dimensions: firm and year
reghdfe invest mvalue kstock, absorb(company) vce(cluster company year)


*-------------------------------------------------------------------------------
* Two-way fixed effects (entity and time)
*-------------------------------------------------------------------------------
xtreg invest mvalue kstock i.year, fe robust
testparm i.year                    // are the year dummies jointly significant?

* Same models with reghdfe
reghdfe invest mvalue kstock, absorb(company) vce(cluster company)        // entity FE
reghdfe invest mvalue kstock, absorb(company year) vce(cluster company)   // two-way FE


*-------------------------------------------------------------------------------
* Diagnostic tests
*-------------------------------------------------------------------------------
quietly xtreg invest mvalue kstock, fe
xttest3                            // groupwise heteroskedasticity (H0: homoskedastic)
xtserial invest mvalue kstock      // serial correlation (H0: no first-order autocorr.)


*-------------------------------------------------------------------------------
* Summary comparison table (all with clustered SEs)
*-------------------------------------------------------------------------------
quietly reg invest mvalue kstock, vce(cluster company)
estimates store OLS
quietly xtreg invest mvalue kstock, fe vce(cluster company)
estimates store FE_final
quietly xtreg invest mvalue kstock, re vce(cluster company)
estimates store RE_final
quietly reghdfe invest mvalue kstock, absorb(company year) vce(cluster company)
estimates store TWFE
estimates table OLS FE_final RE_final TWFE, ///
    star stats(N r2 r2_w r2_b r2_o) title("Comparison of Panel Data Estimators")

* Export to LaTeX with outreg2
quietly reg invest mvalue kstock, vce(cluster company)
outreg2 using panel_results.tex, replace ctitle(Pooled OLS) ///
    addtext(Firm FE, No, Year FE, No, Clustered SEs, Yes)
quietly xtreg invest mvalue kstock, fe vce(cluster company)
outreg2 using panel_results.tex, append ctitle(FE) ///
    addtext(Firm FE, Yes, Year FE, No, Clustered SEs, Yes)
quietly xtreg invest mvalue kstock, re vce(cluster company)
outreg2 using panel_results.tex, append ctitle(RE) ///
    addtext(Firm FE, --, Year FE, No, Clustered SEs, Yes)
quietly reghdfe invest mvalue kstock, absorb(company year) vce(cluster company)
outreg2 using panel_results.tex, append ctitle(Two-Way FE) ///
    addtext(Firm FE, Yes, Year FE, Yes, Clustered SEs, Yes)


********************************************************************************
* PART II: DYNAMIC PANEL DATA MODELS (ARELLANO-BOND)
* n_it = c_i + rho n_i,t-1 + X_it' beta + e_it   (UK firms, 1976-1984)
********************************************************************************
use "data/abdata.dta", clear    // = webuse abdata
describe
xtset id year

*-------------------------------------------------------------------------------
* Naive estimators
*-------------------------------------------------------------------------------

* Pooled OLS
reg n nL1 nL2 w wL1 k kL1 kL2 ys ysL1 ysL2 yr*, cluster(id)
estimates store dyn_ols
* Coefficient on nL1 should be > 1: upward bias from the omitted c_i

* Random effects
xtreg n nL1 nL2 w wL1 k kL1 kL2 ys ysL1 ysL2 yr*, re cluster(id)
estimates store dyn_re
* Even with RE, nL1 is correlated with c_i -> inconsistent

* Fixed effects (Nickell bias)
xtreg n nL1 nL2 w wL1 k kL1 kL2 ys ysL1 ysL2 yr*, fe cluster(id)
estimates store dyn_fe
* The within transformation creates a mechanical correlation between the
* demeaned lag and the demeaned error. Nickell bias ~ -1/T: nL1 biased downward.

*-------------------------------------------------------------------------------
* Arellano-Bond Difference GMM (consistent)
*-------------------------------------------------------------------------------
xtabond2 n nL1 nL2 w wL1 k kL1 kL2 ys ysL1 ysL2 yr*, ///
    gmm(L.(n w k), lag(2 .)) ///   endogenous: lags 2, 3, ... as instruments
    iv(L(0/2).ys yr*)        ///   exogenous: standard instruments
    noleveleq                ///   difference equation only
    robust small
estimates store ab
* Key diagnostics:
* - AR(2) test: want p-value > 0.05 (no 2nd-order serial correlation)
* - Hansen test: want p-value > 0.05 (instruments are valid)
* - # instruments: should be <= # groups

*-------------------------------------------------------------------------------
* Comparison of all estimators
*-------------------------------------------------------------------------------
estimates table dyn_ols dyn_re dyn_fe ab, ///
    star stats(N ar2p hansenp) title("Dynamic Panel Models: Comparison of Estimators")
* Expected pattern: rho_FE < rho_AB < rho_OLS/RE
