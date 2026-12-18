// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;
using namespace arma;

// -----------------------------------------------------------------------
// Helper: compute Ij for infected farm `jlok` at month column `t`
// Ij = I + min(eta*I, 1)*S - ny*I  (matches reference model_functions.R Ij())
// -----------------------------------------------------------------------
inline double compute_Ij(const mat& Infected, const mat& Suscept,
                          uword jlok, uword t, double eta_t, double ny) {
    double I = Infected(jlok, t);
    double S = Suscept(jlok, t);
    if (!std::isfinite(I) || !std::isfinite(S)) return 0.0;
    double etaI = std::min(eta_t * I, 1.0);
    return I + etaI * S - ny * I;
}

// -----------------------------------------------------------------------
// Helper: compute lambdait for ALL susceptible farms in `ilok`
// from a single infected source farm `jlok` at month `t`.
// Returns a vec of length ilok.n_elem.
//
// Pre-computed fixed inputs (constant across all sims and while-loop steps
// for the same month, except Infected/Suscept which change on new infections):
//   lambdajz_mat[j,t] = exp(tauN*logA[j,t] + tauW*logV[j,t])
//   lambdaix_mat[i,t] = exp(betaN*logA[i,t] + betaW*logV[i,t])
//   deltaiSusc_mat[i,t] = aLaksOgOrret[i,t] > 0  (static, from original data)
//   dist_mat[i,j] = distance from farm i to farm j
//   company_mat[i,t] = integer company ID (0 = NA/unknown)
//   eta_vec[m] = eta for calendar month m (0-indexed, months 0-11)
//   cal_months[t] = calendar month index (0-based, 0-11) for sim month t
//   lambdabt_vec[t] = exp(psi0 + psi1 * tminusentilen[t])  [per-month]
// -----------------------------------------------------------------------
vec compute_lambdait(
    const uvec& ilok, uword jlok, uword t, int i_step,
    const mat& Infected, const mat& Suscept,
    const mat& lambdajz_mat, const mat& lambdaix_mat,
    const mat& deltaiSusc_mat, const mat& dist_mat,
    const cube& contact_cube,
    const imat& company_mat, const vec& eta_vec,
    const ivec& cal_months,
    const vec& lambdabt_vec, double phi, double phiC, double phiF,
    double alpha_p, double gamma_p, double theta0, double zeta, double ny) {

    uword n_sus = ilok.n_elem;

    // Calendar month (0-based) for eta lookup
    int cal = cal_months[(uword)i_step];  // 0-11
    double eta_t = eta_vec[(uword)cal];

    // Ij and lambdajz for source farm j (scalar)
    double Ij_j  = compute_Ij(Infected, Suscept, jlok, t, eta_t, ny);
    double ljz_j = lambdajz_mat(jlok, t);
    double ljz_Ij = ljz_j * Ij_j;

    // --- Distance + hydro contact component ---
    // When hij is known: (phiC * dist_term + hij) * ljz_Ij
    // When hij is NA/NaN (Distance_only or missing pair): phiF * dist_term * ljz_Ij
    vec d = arma::vec(dist_mat.col(jlok)).elem(ilok);
    vec dist_comp(n_sus);
    for (uword k = 0; k < n_sus; k++) {
        double dist_term_k = std::exp(-phi * std::pow(d[k], alpha_p) / alpha_p);
        double hij = contact_cube(ilok[k], jlok, t);
        if (std::isfinite(hij)) {
            dist_comp[k] = (phiC * dist_term_k + hij) * ljz_Ij;
        } else {
            dist_comp[k] = phiF * dist_term_k * ljz_Ij;
        }
    }

    // --- Contact component (same-company) ---
    // gamma * (company_i == company_j) * ljz_Ij
    int comp_j = company_mat(jlok, t);
    vec cont_comp(n_sus, fill::zeros);
    for (uword k = 0; k < n_sus; k++) {
        int comp_i = company_mat(ilok[k], t);
        if (comp_i > 0 && comp_j > 0 && comp_i == comp_j)
            cont_comp[k] = gamma_p * ljz_Ij;
    }

    // --- Previous infection component ---
    // zeta * 1(farm was infected in any of the past 6 months + current)
    // i_step is 0-based; tamed window = [max(0, i_step-6), i_step]
    int t_start = std::max(0, i_step - 6);
    vec prev_inf(n_sus, fill::zeros);
    for (uword k = 0; k < n_sus; k++) {
        uword farm = ilok[k];
        for (int m = t_start; m <= i_step; m++) {
            double v = Infected(farm, (uword)m);
            if (std::isfinite(v) && v > 0.0) {
                prev_inf[k] = zeta;
                break;
            }
        }
    }

    // --- deltaiSusc and lambdaix for susceptible farms ---
    vec delta_i = arma::vec(deltaiSusc_mat.col(t)).elem(ilok);
    vec lix_i   = arma::vec(lambdaix_mat.col(t)).elem(ilok);

    // Combined: delta_i * lambdabt[t] * lambdaix_i * (dist + contact + prev + other)
    return delta_i % lix_i * lambdabt_vec[(uword)i_step] % (dist_comp + cont_comp + prev_inf + theta0);
}

// -----------------------------------------------------------------------
// Main exported function: run a single simulation iteration.
//
// Inputs:
//   aLaksOgOrret_sim  n_lok x n_mnd  — copy per iter, NA (NaN) for stamped-out
//   Infected          n_lok x n_mnd  — initial state pre-set (I0 at lokStart)
//   Suscept           n_lok x n_mnd  — initial state pre-set (1-I0 at lokStart)
//   Recovered         n_lok x n_mnd  — all zeros initially
//   [fixed matrices]  pre-computed in R before any sim loop
//   cal_months        length n_mnd, 0-based calendar month (0=Jan … 11=Dec)
//   lambdabt_vec      length n_mnd, exp(psi0 + psi1 * tminusentilen[t])
//   lokStart_idx      0-based row index of the starting farm
//   seed              integer passed to set.seed() before GetRNGstate(); use
//                     NA_integer_ (default) to continue from the current R RNG
//                     state — useful for sequential runs where the caller sets
//                     the seed once.  Pass an explicit integer for reproducible
//                     per-iteration results, e.g. when running in parallel.
//
// Returns a List with updated Infected, Suscept, Recovered, aLaksOgOrret_sim.
// -----------------------------------------------------------------------
// TODO: lokStart_idx is unused. The caller sets the start farm's initial
// state in Infected/Suscept before the call. Drop it (here and in
// run_one_sim_r()'s lokStart_0idx) or document it as unused.
// Keep comments out of the signature: Rcpp::compileAttributes() cannot parse them.
// [[Rcpp::export]]
List run_one_sim_cpp(
    arma::mat aLaksOgOrret_sim,
    arma::mat Infected,
    arma::mat Suscept,
    arma::mat Recovered,
    const arma::mat&  lambdajz_mat,
    const arma::mat&  lambdaix_mat,
    const arma::mat&  deltaiSusc_mat,
    const arma::mat&  dist_mat,
    const arma::cube& contact_cube,
    const arma::imat& company_mat,
    const arma::vec&  eta_vec,
    const arma::ivec& cal_months,
    const arma::vec&  lambdabt_vec,
    double phi, double phiC, double phiF,
    double alpha_p, double gamma_p,
    double theta0, double zeta, double ny, double kappa0, double I0,
    int antallTestes, int tidTilUtslaktet,
    int lokStart_idx,
    int seed = NA_INTEGER
) {
    if (seed != NA_INTEGER) {
        Rcpp::Function set_seed_r("set.seed");
        set_seed_r(seed);
    }
    GetRNGstate();

    uword n_lok = (uword)Infected.n_rows;
    uword n_mnd = (uword)Infected.n_cols;
    double kappa_const = std::exp(kappa0);

    // ---- Main month loop --------------------------------------------------------
    for (uword i = 0; i < n_mnd; i++) {

        // Find infected and susceptible farm indices for this month
        std::vector<uword> inf_v, sus_v;
        for (uword k = 0; k < n_lok; k++) {
            double v = Infected(k, i);
            if (std::isfinite(v) && v > 0.0) inf_v.push_back(k);
            else if (std::isfinite(v) && v == 0.0) sus_v.push_back(k);
        }

        // ---- Gillespie while-event loop -----------------------------------------
        double lengdeImnd = 0.0;
        while (lengdeImnd < 1.0) {
            if (inf_v.empty()) break;

            uvec LokInfisert    = arma::conv_to<uvec>::from(inf_v);
            uvec LokIkkeInfisert = arma::conv_to<uvec>::from(sus_v);
            uword n_inf = LokInfisert.n_elem;
            uword n_sus = LokIkkeInfisert.n_elem;

            // tidTilSmitte[sus, inf] and tidTilOppdaget[inf]
            // Initialise to large value (no event)
            const double BIG = 1e15;
            mat tidTilSmitte(n_sus, n_inf, fill::value(BIG));
            vec tidTilOppdaget(n_inf, fill::value(BIG));

            for (uword jj = 0; jj < n_inf; jj++) {
                uword jlok = LokInfisert[jj];

                // Transmission times to all susceptible farms
                if (n_sus > 0) {
                    vec lambda_vals = compute_lambdait(
                        LokIkkeInfisert, jlok, i, (int)i,
                        Infected, Suscept,
                        lambdajz_mat, lambdaix_mat, deltaiSusc_mat,
                        dist_mat, contact_cube, company_mat, eta_vec, cal_months,
                        lambdabt_vec, phi, phiC, phiF, alpha_p, gamma_p, theta0, zeta, ny);

                    // Draw n_sus Exp(1) samples, divide by rate
                    NumericVector e1 = Rcpp::rexp(n_sus, 1.0);
                    for (uword k = 0; k < n_sus; k++) {
                        double lv = lambda_vals[k];
                        if (std::isfinite(lv) && lv > 0.0)
                            tidTilSmitte(k, jj) = lengdeImnd + e1[k] / lv;
                    }
                }

                // Detection time
                double kappa_val = kappa_const * Infected(jlok, i);
                // Guard probably unnecessary: exp(kappa0)*I is always positive finite
                // for any realistic kappa0 (would need kappa0 > ~709 to overflow).
                if (std::isfinite(kappa_val) && kappa_val > 0.0)
                    tidTilOppdaget[jj] = lengdeImnd + R::rexp(1.0 / kappa_val);
            }

            // Find minimum event time across all infection and detection times
            double min_detect = inf_v.empty()             ? BIG : tidTilOppdaget.min();
            double min_infect = (n_sus == 0 || n_inf == 0) ? BIG : tidTilSmitte.min();
            double minimumTid = std::min({min_detect, min_infect, 10.0});

            if (minimumTid >= 1.0) {
                lengdeImnd = 1.0;  // no event this month, exit while loop
            } else {
                lengdeImnd = minimumTid;

                // Check if this is a detection event
                bool is_detection = false;
                for (uword jj = 0; jj < n_inf; jj++) {
                    if (std::abs(tidTilOppdaget[jj] - minimumTid) < 1e-14) {
                        is_detection = true;
                        break;
                    }
                }

                if (!is_detection && n_sus > 0) {
                    // Infection event: find susceptible farm(s) with row-min == minimumTid
                    vec row_min = arma::min(tidTilSmitte, 1);  // min across columns → per row
                    for (uword k = 0; k < n_sus; k++) {
                        if (std::abs(row_min[k] - minimumTid) < 1e-14) {
                            uword new_inf = LokIkkeInfisert[k];
                            Infected(new_inf, i) = I0;
                            Suscept(new_inf, i)  = 1.0 - I0;
                            inf_v.push_back(new_inf);
                            sus_v.erase(std::remove(sus_v.begin(), sus_v.end(), new_inf),
                                        sus_v.end());
                        }
                    }
                    std::sort(inf_v.begin(), inf_v.end());
                }
            }
        }  // end while event loop

        // Recompute LokInfisert after while loop (may have grown)
        inf_v.clear();
        for (uword k = 0; k < n_lok; k++) {
            double v = Infected(k, i);
            if (std::isfinite(v) && v > 0.0) inf_v.push_back(k);
        }
        if (inf_v.empty()) continue;

        // ---- Stamping out and SIR update (only when not at last month) ----------
        if (i + 1 >= n_mnd) continue;

        uword ttUtslakt = i + (uword)tidTilUtslaktet;  // 0-based future month index

        // Calendar month for this time step (0-based)
        double eta_t = eta_vec[(uword)cal_months[i]];

        for (uword jlok : inf_v) {
            // --- Stamping out ---
            if (ttUtslakt < n_mnd) {
                double preval = Infected(jlok, i);
                if (std::isfinite(preval) && R::rbinom(antallTestes, preval) > 0) {
                    for (uword m = ttUtslakt; m < n_mnd; m++) {
                        aLaksOgOrret_sim(jlok, m) = arma::datum::nan;
                        Infected(jlok, m)          = arma::datum::nan;
                        Suscept(jlok, m)           = arma::datum::nan;
                    }
                }
            }

            // --- SIR state update for next month ---
            // Skip if this farm was just stamped out (next month is now NaN)
            double next_fish = aLaksOgOrret_sim(jlok, i + 1);
            if (!std::isfinite(next_fish)) continue;

            double I_curr = Infected(jlok, i);
            double S_curr = Suscept(jlok, i);
            if (!std::isfinite(I_curr) || !std::isfinite(S_curr)) continue;

            double active    = (next_fish > 0.0) ? 1.0 : 0.0;
            double eta_tIjt  = std::max(0.0, std::min(eta_t * I_curr, 1.0));
            double I_next    = active * ((1.0 - ny) * I_curr + eta_tIjt * S_curr);
            double S_next    = active * (1.0 - eta_tIjt) * S_curr;
            double R_next    = active * (1.0 - I_next - S_next);

            Infected(jlok, i + 1)  = I_next;
            Suscept(jlok, i + 1)   = S_next;
            Recovered(jlok, i + 1) = R_next;
        }
    }  // end for months

    PutRNGstate();

    return List::create(
        Named("Infected")          = Infected,
        Named("Suscept")           = Suscept,
        Named("Recovered")         = Recovered,
        Named("aLaksOgOrret_sim")  = aLaksOgOrret_sim
    );
}

// -----------------------------------------------------------------------
// Diagnostic: report ALTREP status and zero-copy flag for an R object.
// Used by tests to verify mori shared memory is ALTREP-backed on Linux.
//   is_altrep : TRUE if x is an ALTREP object (e.g. mori::share() on Linux)
//   zero_copy : TRUE if ALTREP data pointer was already available without
//               forcing a copy (DATAPTR_OR_NULL returned non-NULL)
// On Windows, mori materializes to a plain REALSXP so both are FALSE.
// -----------------------------------------------------------------------
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List inspect_altrep_cpp(SEXP x) {
    bool is_altrep = (bool)ALTREP(x);
    bool zero_copy = false;
    if (is_altrep) {
        const void* lazy_ptr = DATAPTR_OR_NULL(x);
        zero_copy = (lazy_ptr != nullptr);
    }
    return Rcpp::List::create(
        Rcpp::Named("is_altrep") = is_altrep,
        Rcpp::Named("zero_copy") = zero_copy
    );
}
