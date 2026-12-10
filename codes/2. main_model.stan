// ============================================================
// model by generation : 
//   week k; first generatation; g = 2k-1、 second generatation; g = 2k
//   K_k^{(j)} = diag(s_g) eps_k M'/rho(M')
//   s_g = 1 - (c/N) Σ_{h<g} μ_h P(g-h) - immune_k
//   observed ：Y_k ~ Poisson(μ_{2k-1} + μ_{2k})
// ============================================================
functions {
  // immunity by infections during analysis period
  vector J_gen(int g, array[] vector gen, vector P_g, vector n_pop, real d_bias) {
    vector[4] J = rep_vector(0, 4);
    for (h in 1:(g - 1))
      J += d_bias * P_g[g - h] * (gen[h] ./ n_pop);
    return J;
  }

  // calculation 
  //   week 1: devided observed equally
  array[] vector sim_gen(vector eps_v, array[] matrix Mn, array[] int step_id,
                         matrix immune, vector P_g, vector n_pop, real d_bias,
                         vector y1, int T) {
    array[2 * T] vector[4] gen;
    gen[1] = 0.5 * y1;
    gen[2] = 0.5 * y1;
    for (k in 2:T) {
      matrix[4, 4] M_k = Mn[step_id[k - 1]];   
      int g1 = 2 * k - 1;
      vector[4] s1;
      vector[4] s2;
      // μ_{2k-1}  ←  calculate from second geeneration in previous week
      s1 = fmax(1 - immune[k]' - J_gen(g1, gen, P_g, n_pop, d_bias), 0);
      gen[g1] = diag_pre_multiply(s1, eps_v[k] * M_k) * gen[g1 - 1];
      // μ__{2k} ←  calculate from first generation in same week
      s2 = fmax(1 - immune[k]' - J_gen(g1 + 1, gen, P_g, n_pop, d_bias), 0);
      gen[g1 + 1] = diag_pre_multiply(s2, eps_v[k] * M_k) * gen[g1];
    }
    return gen;
  }

  //suceptible fraction by generation
  array[] vector s_gen(array[] vector gen, matrix immune, vector P_g,
                       vector n_pop, real d_bias, int T) {
    array[2 * T] vector[4] s;
    for (g in 1:(2 * T)) {
      int k = (g + 1) %/% 2;
      s[g] = fmax(1 - immune[k]' - J_gen(g, gen, P_g, n_pop, d_bias), 0);
    }
    return s;
  }

  // weekly cases = sum of 2 generations 
  array[] vector to_week(array[] vector gen, int T) {
    array[T] vector[4] mu;
    for (k in 1:T) mu[k] = gen[2 * k - 1] + gen[2 * k];
    return mu;
  }

  // R_k = rho(K_k)
  real rho_K(vector s, real eps_k, matrix Mn_k) {
    return max(get_real(eigenvalues(diag_pre_multiply(s, eps_k * Mn_k))));
  }
  
  //  J_gen: immunity owing to infectio during analysis period 
  array[] vector J_path(array[] vector gen, vector P_g, vector n_pop,
                        real d_bias, int T) {
    array[2 * T] vector[4] J;
    for (g in 1:(2 * T))
      J[g] = J_gen(g, gen, P_g, n_pop, d_bias);
    return J;
  }
}

data {
  int<lower=2> T;                          // week
  int<lower=1> S;                          // step (A, B, C)
  array[T] int<lower=1, upper=S> step_id;
  matrix<lower=0>[4, 4] M;                 // original NGM from Sung-mok el al.,
  array[T, 4] int<lower=0> Y;              // origianl 

  // --- suceptibles ---
  matrix<lower=0, upper=1>[T, 4] immune;   // immunity function H_a (k)
  vector<lower=0>[4] n_pop;
  real<lower=0> eta;                       // waning rate per day（0.005）
  real<lower=0> d_bias;                     // diagnositc bias = 4 　
  int<lower=0> lag_inf;                    // infection immunity; starts from date of infection

  // --- counterfactual ---
  int<lower=0> C;
  matrix<lower=0>[T, C] reduction;

  // --- cummulative  ---
  vector<lower=0, upper=1>[4] cfr;
  int<lower=1, upper=T> sum_start;
}

transformed data {
  // P(d) = exp(-eta*3.5*(d - lag))（d ≥ lag）
  vector[2 * T] P_g;
  vector[4] y1 = to_vector(Y[1]);
  for (d in 1:(2 * T))
    P_g[d] = (d >= lag_inf) ? exp(-eta * 3.5 * (d - lag_inf)) : 0;
}

parameters {
  vector<lower=0>[T - 1] eps_free;         // eps_2, ..., eps_T
  array[S] vector<lower=0>[3] q;           // (alpha, beta, gamma)
}

transformed parameters {
  vector[T] eps = append_row(eps_free[1], eps_free);   // eps_1 = eps_2

  array[S] matrix[4, 4] Mn;
  for (s in 1:S) {
    vector[4] Q = append_row(q[s], 1.0);
    matrix[4, 4] Mp = diag_pre_multiply(Q, M);
    Mn[s] = Mp / max(get_real(eigenvalues(Mp)));
  }

  array[2 * T] vector[4] gen = sim_gen(eps, Mn, step_id, immune, P_g,
                                       n_pop, d_bias, y1, T);
  array[T] vector[4] mu = to_week(gen, T);
}

model {
  eps_free ~ lognormal(0, 1);
  for (s in 1:S) q[s] ~ lognormal(0, 1);

  for (k in 2:T) {
    if (min(mu[k]) <= 0) reject("mu <= 0 : k = ", k);
    Y[k] ~ poisson(mu[k]);
  }
}

generated quantities {
  vector[S] alpha_s;
  vector[S] beta_s;
  vector[S] gamma_s;

  // --- observed  ---
  vector[2 * T] R;                             //  R_g = rho(K_g)
  array[T, 4] int y_rep;
  vector[4] cum_obs = rep_vector(0, 4);
  vector[4] death_obs_age;
  real death_obs;
  
  // --- suceptible fraction （CF） ---
  array[2 * T] vector[4] s_hat = s_gen(gen, immune, P_g, n_pop, d_bias, T);
  array[2 * T] vector[4] J_hat;            //  immunity owing to infectio during analysis period 
  array[2 * T] vector[4] s_raw;            // raw  s = 1 - immune - J
  
  // --- counterfactual ---
  matrix[T, C] eps_cf;
  matrix[2 * T, C] R_cf;
  array[C, T] vector[4] mu_cf;
  array[C, 2 * T] vector[4] s_hat_cf;
  array[C, T, 4] int y_rep_cf;
  array[C] vector[4] cum_cf;
  array[C] vector[4] death_cf_age;
  vector[C] death_cf;
  vector[C] death_diff;
  array[C, 2 * T] vector[4] gen_cf_out;
  // --- suceptible fraction （CF） ---
  array[C, 2 * T] vector[4] J_hat_cf;
  array[C, 2 * T] vector[4] s_raw_cf;

  for (s in 1:S) {
    alpha_s[s] = q[s, 1];
    beta_s[s]  = q[s, 2];
    gamma_s[s] = q[s, 3];
  }

 //---observed-----
 J_hat = J_path(gen, P_g, n_pop, d_bias, T);
  for (g in 1:(2 * T))
    s_raw[g] = 1 - immune[(g + 1) %/% 2]' - J_hat[g];

   // R_g per generation 
  for (g in 1:(2 * T)) {
    int k  = (g + 1) %/% 2;
    int Mi = step_id[max(k - 1, 1)];
    R[g] = rho_K(s_hat[g], eps[k], Mn[Mi]);
  }

  // weekly cases 
  for (k in 1:T) {
    y_rep[k] = poisson_rng(mu[k]);
    if (k >= sum_start) cum_obs += mu[k];
  }
  //deaths
  death_obs_age = cum_obs .* cfr;
  death_obs     = sum(death_obs_age);

  //---- CF -------
  for (c in 1:C) {
    array[2 * T] vector[4] gen_cf;
    eps_cf[:, c] = eps .* reduction[:, c];
    gen_cf       = sim_gen(eps_cf[:, c], Mn, step_id, immune, P_g,
                           n_pop, d_bias, y1, T);
    gen_cf_out[c] = gen_cf;
    J_hat_cf[c]   = J_path(gen_cf, P_g, n_pop, d_bias, T);
    for (g in 1:(2 * T))
      s_raw_cf[c, g] = 1 - immune[(g + 1) %/% 2]' - J_hat_cf[c, g];
    mu_cf[c]     = to_week(gen_cf, T);
    s_hat_cf[c]  = s_gen(gen_cf, immune, P_g, n_pop, d_bias, T);

    // R_g^CF per generation 
    for (g in 1:(2 * T)) {
      int k  = (g + 1) %/% 2;
      int Mi = step_id[max(k - 1, 1)];
      R_cf[g, c] = rho_K(s_hat_cf[c, g], eps_cf[k, c], Mn[Mi]);
    }

    // weekly cases 
    cum_cf[c] = rep_vector(0, 4);
    for (k in 1:T) {
      y_rep_cf[c, k] = poisson_rng(mu_cf[c, k]);
      if (k >= sum_start) cum_cf[c] += mu_cf[c, k];
    }
    //deaths 
    death_cf_age[c] = cum_cf[c] .* cfr;
    death_cf[c]     = sum(death_cf_age[c]);
    death_diff[c]   = death_cf[c] - death_obs;
    }
}
