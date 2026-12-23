// MOTIVE: mutational signatures fitted jointly on several modalities (count
// tables such as SBS96, DBS78 and IND83), with log-normal exposures that are
// correlated across all signatures of all modalities. See ?motive.
//
// This file is part of musicatk, free software under the GNU Lesser General
// Public License, version 3 (see the DESCRIPTION file).
//
// Any number of modalities. Each modality m has K[m] signatures over D[m]
// motifs. Stan can't declare a ragged array of simplexes, so all signatures
// are one unconstrained vector, 'psi_free', mapped to simplexes by
// simplex_segments_lp(), a copy of Stan 2.32's stick-breaking transform.
// Joint index j = 1..S runs over all S = sum(K) signatures, modality by
// modality.

functions {
  // All signatures, each a simplex over its modality's motifs, stored one
  // after another: modality 1's signatures, then modality 2's, and so on.
  // Each signature takes D[m] - 1 values of 'psi_free'. Adds the log of the
  // transform's Jacobian to target when 'use_jacobian' is 1, as Stan does
  // for a built-in simplex.
  vector simplex_segments_lp(vector psi_free, array[] int K, array[] int D,
                             int use_jacobian) {
    int n_modalities = size(K);
    int n_values = 0;
    for (m in 1:n_modalities) {
      n_values += K[m] * D[m];
    }
    vector[n_values] psi;
    int pos = 1;
    int pos_free = 1;
    for (m in 1:n_modalities) {
      for (k in 1:K[m]) {
        real stick = 1;
        for (d in 1:(D[m] - 1)) {
          real u = psi_free[pos_free] - log(D[m] - d);
          psi[pos] = stick * inv_logit(u);
          if (use_jacobian) {
            // log(z) + log(1 - z) + log(stick), z = inv_logit(u)
            target += log(stick) - log1p_exp(-u) - log1p_exp(u);
          }
          stick -= psi[pos];
          pos += 1;
          pos_free += 1;
        }
        psi[pos] = stick;
        pos += 1;
      }
    }
    return psi;
  }
}

data {
  int<lower=1> M;                   // modalities
  int<lower=2> N;                   // samples
  array[M] int<lower=1> K;          // signatures per modality
  array[M] int<lower=2> D;          // motifs per modality
  vector<lower=0>[sum(D)] alpha;    // Dirichlet concentration, modality by modality
  array[M] real<lower=0> m0;        // inverse-Gamma shape of mu
  array[M] real<lower=0> m1;        // inverse-Gamma scale of mu
  array[M] real<lower=0> s0;        // Gamma shape of sigma
  array[M] real<lower=0> s1;        // Gamma rate of sigma
  real<lower=0> r0;                 // LKJ shape of the correlation
  // Each modality's motifs x samples table in column-major order (motif
  // fastest, then sample), the modalities one after another
  array[N * sum(D)] int<lower=0> counts;
  int<lower=0, upper=1> use_jacobian;  // 1, except to compare log densities
}

transformed data {
  int S = sum(K);                   // all signatures
  int P = 0;                        // free values of all signatures
  int Q = 0;                        // values of all signatures
  // Where each modality starts, minus 1, in the joint index, 'alpha',
  // 'counts' and 'psi'
  array[M] int joint_start;
  array[M] int alpha_start;
  array[M] int count_start;
  array[M] int psi_start;
  {
    int j = 0;
    int a = 0;
    int c = 0;
    for (m in 1:M) {
      joint_start[m] = j;
      alpha_start[m] = a;
      count_start[m] = c;
      psi_start[m] = Q;
      j += K[m];
      a += D[m];
      c += N * D[m];
      Q += K[m] * D[m];
      P += K[m] * (D[m] - 1);
    }
  }
}

parameters {
  matrix[S, N] Z;                   // standardized log exposures
  vector<lower=0>[S] mu;            // mean exposure of each signature
  vector<lower=0>[S] sigma;         // coefficient of variation of exposures
  cholesky_factor_corr[S] L;        // Cholesky factor of the correlation
  vector[P] psi_free;               // signatures, unconstrained
}

transformed parameters {
  // Signatures: each signature's D[m] values in turn
  vector[Q] psi = simplex_segments_lp(psi_free, K, D, use_jacobian);
  // Exposures (expected mutation counts): signatures x samples
  matrix[S, N] lambda;
  {
    vector[S] log1p_sigma2 = log1p(square(sigma));
    vector[S] mu_tilde = log(mu) - 0.5 * log1p_sigma2;
    vector[S] sigma_tilde = sqrt(log1p_sigma2);
    lambda = exp(rep_matrix(mu_tilde, N)
                 + diag_pre_multiply(sigma_tilde, L) * Z);
  }
}

model {
  target += std_normal_lpdf(to_vector(Z));
  target += lkj_corr_cholesky_lpdf(L | r0);
  for (m in 1:M) {
    vector[D[m]] alpha_m = segment(alpha, alpha_start[m] + 1, D[m]);
    // motifs x signatures
    matrix[D[m], K[m]] psi_m = to_matrix(
      segment(psi, psi_start[m] + 1, K[m] * D[m]), D[m], K[m]
    );
    target += inv_gamma_lpdf(segment(mu, joint_start[m] + 1, K[m])
                             | m0[m], m1[m]);
    target += gamma_lpdf(segment(sigma, joint_start[m] + 1, K[m])
                         | s0[m], s1[m]);
    for (k in 1:K[m]) {
      target += dirichlet_lpdf(col(psi_m, k) | alpha_m);
    }
    target += poisson_lpmf(
      segment(counts, count_start[m] + 1, N * D[m])
      | to_vector(psi_m * block(lambda, joint_start[m] + 1, 1, K[m], N))
    );
  }
}

generated quantities {
  // Correlation of the log exposures
  matrix[S, S] correlation = multiply_lower_tri_self_transpose(L);
  // Log-likelihood of all counts, for the approximate marginal likelihood
  real log_lik = 0;
  for (m in 1:M) {
    matrix[D[m], K[m]] psi_m = to_matrix(
      segment(psi, psi_start[m] + 1, K[m] * D[m]), D[m], K[m]
    );
    log_lik += poisson_lpmf(
      segment(counts, count_start[m] + 1, N * D[m])
      | to_vector(psi_m * block(lambda, joint_start[m] + 1, 1, K[m], N))
    );
  }
}
