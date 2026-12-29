// MOTET: mutational processes shared by several modalities (count tables such
// as SBS96, DBS78 and IND83). Each process has one log-normal activity per
// sample, one signature in each modality, and a distribution over the
// modalities. The activities are correlated across processes. See ?motet.
//
// This file is part of musicatk, free software under the GNU Lesser General
// Public License, version 3 (see the DESCRIPTION file).
//
// Any number of modalities, at least two. There are K processes, and modality
// m has D[m] motifs. As in motive.stan, all signatures are one unconstrained
// vector, 'psi_free', mapped to simplexes by simplex_segments_lp()
// (include/simplex_segments.stan), because D differs between modalities.

functions {
#include /include/simplex_segments.stan
}

data {
  int<lower=2> M;                   // modalities
  int<lower=2> N;                   // samples
  int<lower=2> K;                   // processes
  array[M] int<lower=2> D;          // motifs per modality
  vector<lower=0>[sum(D)] alpha;    // Dirichlet concentration of psi, modality by modality
  vector<lower=0>[M] theta;         // Dirichlet concentration of epsilon
  real<lower=0> m0;                 // inverse-Gamma shape of mu
  real<lower=0> m1;                 // inverse-Gamma scale of mu
  real<lower=0> s0;                 // Gamma shape of sigma
  real<lower=0> s1;                 // Gamma rate of sigma
  real<lower=0> r0;                 // LKJ shape of the correlation
  vector<lower=0>[N] coverage;      // offset of each sample; all 1 when it is off
  // Each modality's motifs x samples table in column-major order (motif
  // fastest, then sample), the modalities one after another
  array[N * sum(D)] int<lower=0> counts;
  int<lower=0, upper=1> use_jacobian;  // 1, except to compare log densities
}

transformed data {
  int P = 0;                        // free values of all signatures
  int Q = 0;                        // values of all signatures
  matrix[K, N] log_coverage = rep_matrix(to_row_vector(log(coverage)), K);
  // Where each modality starts, minus 1, in 'alpha', 'counts' and 'psi'
  array[M] int alpha_start;
  array[M] int count_start;
  array[M] int psi_start;
  {
    int a = 0;
    int c = 0;
    for (m in 1:M) {
      alpha_start[m] = a;
      count_start[m] = c;
      psi_start[m] = Q;
      a += D[m];
      c += N * D[m];
      Q += K * D[m];
      P += K * (D[m] - 1);
    }
  }
}

parameters {
  matrix[K, N] Z;                   // standardized log activities
  vector<lower=0>[K] mu;            // mean activity of each process
  vector<lower=0>[K] sigma;         // coefficient of variation of activities
  cholesky_factor_corr[K] L;        // Cholesky factor of the correlation
  vector[P] psi_free;               // signatures, unconstrained
  array[K] simplex[M] epsilon;      // share of each modality in each process
}

transformed parameters {
  // Signatures: each process's D[m] values in turn, modality by modality
  vector[Q] psi = simplex_segments_lp(psi_free, rep_array(K, M), D,
                                      use_jacobian);
  // Activities (expected mutations over all modalities): processes x samples
  matrix[K, N] lambda;
  {
    vector[K] log1p_sigma2 = log1p(square(sigma));
    vector[K] mu_tilde = log(mu) - 0.5 * log1p_sigma2;
    vector[K] sigma_tilde = sqrt(log1p_sigma2);
    lambda = exp(rep_matrix(mu_tilde, N)
                 + diag_pre_multiply(sigma_tilde, L) * Z
                 + log_coverage);
  }
}

model {
  target += std_normal_lpdf(to_vector(Z));
  target += lkj_corr_cholesky_lpdf(L | r0);
  target += inv_gamma_lpdf(mu | m0, m1);
  target += gamma_lpdf(sigma | s0, s1);
  for (k in 1:K) {
    target += dirichlet_lpdf(epsilon[k] | theta);
  }
  for (m in 1:M) {
    vector[D[m]] alpha_m = segment(alpha, alpha_start[m] + 1, D[m]);
    // motifs x processes
    matrix[D[m], K] psi_m = to_matrix(
      segment(psi, psi_start[m] + 1, K * D[m]), D[m], K
    );
    for (k in 1:K) {
      target += dirichlet_lpdf(col(psi_m, k) | alpha_m);
    }
    target += poisson_lpmf(
      segment(counts, count_start[m] + 1, N * D[m])
      | to_vector(psi_m * diag_pre_multiply(to_vector(epsilon[, m]), lambda))
    );
  }
}

generated quantities {
  // Correlation of the log activities
  matrix[K, K] correlation = multiply_lower_tri_self_transpose(L);
  // Log-likelihood of all counts, for the approximate marginal likelihood
  real log_lik = 0;
  for (m in 1:M) {
    matrix[D[m], K] psi_m = to_matrix(
      segment(psi, psi_start[m] + 1, K * D[m]), D[m], K
    );
    log_lik += poisson_lpmf(
      segment(counts, count_start[m] + 1, N * D[m])
      | to_vector(psi_m * diag_pre_multiply(to_vector(epsilon[, m]), lambda))
    );
  }
}
