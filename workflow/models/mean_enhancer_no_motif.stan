data {
  int<lower=0> P; // number of minimal correction effects
  int<lower=0> E; // number of TREs (including controls)
  int<lower=0> N; // total number of paired DNA - RNA readouts

  int<lower=0> N_ALPHA_MOTIF;
  int<lower=1> N_EFFECTS;
  int N_EFFECT_MOTIF;
  int<lower=1> N_DISPERSION_GROUPS;

  array[E] int<lower=1, upper=N_ALPHA_MOTIF> tre_to_motif;
  array[N] int<lower=1, upper=E> to_tre; 
  array[N_EFFECTS] int<lower=1, upper=N_EFFECT_MOTIF> effect_to_motif_x_treatment;
  array[N] int<lower=1, upper=N_DISPERSION_GROUPS> to_dispersion_index;

  array[N] int<lower=0> R;
  vector[N] S_r;

  int n_w;
  int n_v;
  int n_u;
  vector[n_w] Xw;
  array[n_v] int Xv;
  array[n_u] int Xu;
  int Xm;
  int Xn;

  int y_n_w;
  int y_n_v;
  int y_n_u;
  vector[y_n_w] Yw;
  array[y_n_v] int Yv;
  array[y_n_u] int Yu;
  int Ym;
  int Yn;

  // new model inputs
  int N_d;
  int M;
  array[N_d] int<lower=0> D;
  vector[N_d] S_d;
  array[N_d] int<lower=1, upper=E * M> to_tre_and_batch_dna;
  array[N] int to_tre_and_batch_rna;
  array[N_d] int<lower=1, upper=E> to_tre_dna;
}

parameters {
  // shared parameters
  vector[P] correction_factor;
  vector[E * M] intercept;

  // candidate parameters
  vector<lower=0>[E] disp_r;
  vector<lower=0>[E] disp_d;

  vector[E] alpha;
  // vector<lower=0>[N_ALPHA_MOTIF] sigma2_alpha;
  // vector[N_ALPHA_MOTIF] motif_transcription_rate;

  vector[N_EFFECTS] beta;
  // vector<lower=0>[N_EFFECT_MOTIF] sigma2_beta;
  // vector[N_EFFECT_MOTIF] motif_effect;
}

model {
  alpha ~ normal(0, 2);
  beta ~ normal(0, 2);

  correction_factor ~ normal(0, 2);
  disp_r ~ exponential(1);
  disp_d ~ exponential(1);
  intercept ~ normal(0, 2);

  D ~ neg_binomial_2_log(
    log(S_d) + 
    intercept[to_tre_and_batch_dna],
    disp_d[to_tre_dna]
  );

  R ~ neg_binomial_2_log(
    log(S_r) +
    intercept[to_tre_and_batch_rna] + 
    alpha[to_tre] + 
    csr_matrix_times_vector(Xm, Xn, Xw, Xv, Xu, beta) + 
    csr_matrix_times_vector(Ym, Yn, Yw, Yv, Yu, correction_factor),
    disp_r[to_tre]
  );
}
