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
