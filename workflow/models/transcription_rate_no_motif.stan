data {
  int<lower=0> P; // number of minimal correction effects
  int<lower=0> E; // number of TREs (including controls)
  int<lower=0> N; // total number of paired DNA - RNA readouts
  int<lower=1> N_DISPERSION_GROUPS;

  array[N] int<lower=1, upper=E> to_tre; 
  array[N] int<lower=1, upper=N_DISPERSION_GROUPS> to_dispersion_index;
  array[N] int<lower=0, upper=1> is_ctrl;
  array[N] int<lower=1, upper=P> to_correction_factor;

  array[N] int<lower=0> R;
  vector[N] d;
  vector[N] S_r;

  int<lower=0> N_c;
  array[N_c] int<lower=0> R_c;
  vector[N_c] d_c;
  vector[N_c] S_r_c;
  array[N_c] int<lower=1, upper=N_DISPERSION_GROUPS> to_dispersion_index_c;
}

parameters {
  // shared parameters
  vector[P] correction_factor;

  // candidate parameters
  vector<lower=0>[N_DISPERSION_GROUPS] disp_r;
  vector[E] alpha;
}

model {
  alpha ~ normal(0, 2);
  correction_factor ~ normal(0, 2);
  disp_r ~ exponential(1);

  R ~ neg_binomial_2_log(
    log(S_r) +
    log(d) + 
    correction_factor[to_correction_factor] + 
    alpha[to_tre],
    disp_r[to_dispersion_index]
  );

  R_c ~ neg_binomial_2_log(
    log(S_r_c) +
    log(d_c) + 
    correction_factor[to_correction_factor_c],
    disp_r[to_dispersion_index_c]
  );
}
