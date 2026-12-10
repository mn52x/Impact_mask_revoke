functions {
 
   // 式(9): m_{k+1} = K_{k+1} (I + K_{k+1}) K_k (I + K_k)^{-1} m_k
  vector next_m(vector m_k, matrix K_k, matrix K_k1, matrix I) {
    matrix[4, 4] E_K_inv = inverse(I + K_k);   // (I + K_k)^{-1}
    return K_k1 * (I + K_k1) * K_k * E_K_inv * m_k;
  }

  // fix_end までは mu_fit、そこから先は前週の推定値で逐次計算
  //   Rv を差し替えれば counterfactual にもそのまま使える
  array[] vector run_seq(array[] vector mu_fit, vector eps_v,
                       matrix s_obs, vector n_pop, vector sero,
                       array[] matrix Mn, array[] int step_id,
                       int fix_end, matrix I) {
    int T = size(mu_fit);
    array[T] vector[4] mu;
    vector[4] cum_i = (1 - sero - s_obs[fix_end]') .* n_pop;   // fix_end 週開始時点の観察累積
    for (k in 1:fix_end) mu[k] = mu_fit[k];
    for (k in fix_end:(T - 1)) {
      matrix[4, 4] M_k = Mn[step_id[k]];
      vector[4] cum_next = cum_i + mu[k];                        // k+1週開始時点の累積
      vector[4] s_k  = fmax(1 - cum_i    ./ n_pop - sero, 0);
      vector[4] s_k1 = fmax(1 - cum_next ./ n_pop - sero, 0);
      matrix[4, 4] K_k  = diag_pre_multiply(s_k,  eps_v[k]     * M_k);
      matrix[4, 4] K_k1 = diag_pre_multiply(s_k1, eps_v[k + 1] * M_k);
      mu[k + 1] = next_m(mu[k], K_k, K_k1, I);
      cum_i = cum_next;
    }
    return mu;
  }
  // mu の経路から各週の感受性割合 s_k を再構成（出力・R_k 計算用）
  array[] vector s_path(array[] vector mu, matrix s_obs, vector n_pop,
                        vector sero, int fix_end) {
    int T = size(mu);
    array[T] vector[4] s;
    vector[4] cum_i = (1 - sero - s_obs[fix_end]') .* n_pop;
    for (k in 1:fix_end) s[k] = s_obs[k]';
    for (k in (fix_end + 1):T) {
      cum_i += mu[k - 1];
      s[k] = fmax(1 - cum_i ./ n_pop - sero, 0);
    }
    return s;
  }

  // R_k = rho(K_k) = rho(diag(s_k) eps_k Mn)
  real rho_K(vector s_k, real eps_k, matrix Mn_k) {
    return max(get_real(eigenvalues(diag_pre_multiply(s_k, eps_k * Mn_k))));
  }
}


data {
  int<lower=2> T;                          // 週数
  int<lower=1> S;                          // 期間数 (A, B, C = 3)
  array[T] int<lower=1, upper=S> step_id;  // 各週の期間番号
  matrix<lower=0>[4, 4] M;                 // 基準の次世代行列
  array[T, 4] int<lower=0> Y;              // 観察値（年齢4群、整数）
  int<lower=1, upper=T> fix_end;           // 逐次計算に分岐する週

  // --- 感受性人口 ---
  matrix<lower=0, upper=1>[T, 4] s_obs;    // 観察値の累積から計算した s_k（R側で作成）
  vector<lower=0>[4] n_pop;                // 年齢群人口
  vector<lower=0, upper=1>[4] sero;        // 期初の既感染（免疫）割合

  // --- counterfactual ---
  int<lower=0> C;                          // シナリオ数
  matrix<lower=0>[T, C] reduction;         // omega_k^CF / omega_k

  // --- 累積・死亡数 ---
  vector<lower=0, upper=1>[4] cfr;         // 年齢別CFR（割合）
  int<lower=1, upper=T> sum_start;         // 累積を取り始める週
}


transformed data {
  matrix[4, 4] I = identity_matrix(4);
}

parameters {
  vector<lower=0>[T - 1] eps_free;         // epsilon_2, ..., epsilon_T
  array[S] vector<lower=0>[3] q;           // q[s] = (alpha, beta, gamma)
}

transformed parameters {
  vector[T] eps = append_row(eps_free[1], eps_free);   // epsilon_1 = epsilon_2

  // 式(10)(11): 正規化NGM  M' / rho(M')
  array[S] matrix[4, 4] Mn;
  for (s in 1:S) {
    vector[4] Q = append_row(q[s], 1.0);              // (alpha, beta, gamma, 1)
    matrix[4, 4] Mp = diag_pre_multiply(Q, M);        // diag(Q) M
    Mn[s] = Mp / max(get_real(eigenvalues(Mp)));
  }

  // 推定用: 前週の観察値から1週先を予測（s_k は観察値の累積ベース）
  array[T] vector[4] mu_fit;
  mu_fit[1] = to_vector(Y[1]);
  for (k in 1:(T - 1)) {
    matrix[4, 4] M_k  = Mn[step_id[k]];               // 境界では前の週の行列
    matrix[4, 4] K_k  = diag_pre_multiply(s_obs[k]',     eps[k]     * M_k);
    matrix[4, 4] K_k1 = diag_pre_multiply(s_obs[k + 1]', eps[k + 1] * M_k);
    mu_fit[k + 1] = next_m(to_vector(Y[k]), K_k, K_k1, I);
  }
}

model {
  eps_free ~ lognormal(0, 1);
  for (s in 1:S) q[s] ~ lognormal(0, 1);

  // 式(13): ポアソン尤度
  for (k in 2:T) {
    if (min(mu_fit[k]) <= 0) reject("mu_fit <= 0 : k = ", k);
    Y[k] ~ poisson(mu_fit[k]);
  }
}

generated quantities {
  // ---------- 1. パラメータ ----------
  vector[S] alpha_s;
  vector[S] beta_s;
  vector[S] gamma_s;
  vector[T] R;                             // R_k = rho(K_k)（観察値ベースの s_k）

  // ---------- 2. 推定（観察シナリオ） ----------
  array[T] vector[4] mu_seq;               // 期待値
  array[T] vector[4] s_hat;                // mu_seq に沿った感受性割合
  vector[T] R_seq;                         // mu_seq に沿った R_k
  array[T, 4] int y_rep;                   // 予測区間用
  array[T, 4] int y_rep_fit;               // 1週先予測（mu_fit）の予測区間
  vector[4] cum_obs;                       // 期間累積感染者数（期待値）
  vector[4] death_obs_age;
  real death_obs;

  // ---------- 3. counterfactual ----------
  matrix[T, C] eps_cf;                     // epsilon_k^CF
  matrix[T, C] R_cf;                       // R_k^CF = rho(K_k^CF)
  array[C, T] vector[4] mu_cf;
  array[C, T] vector[4] s_hat_cf;
  array[C, T, 4] int y_rep_cf;
  array[C] vector[4] cum_cf;
  array[C] vector[4] death_cf_age;
  vector[C] death_cf;
  vector[C] death_diff;                    // CF − 観察シナリオ

  for (s in 1:S) {
    alpha_s[s] = q[s, 1];
    beta_s[s]  = q[s, 2];
    gamma_s[s] = q[s, 3];
  }

  // --- 観察シナリオ ---
  mu_seq = run_seq(mu_fit, eps, s_obs, n_pop, sero, Mn, step_id, fix_end, I);
  s_hat  = s_path(mu_seq, s_obs, n_pop, sero, fix_end);
  cum_obs = rep_vector(0, 4);
  for (k in 1:T) {
    R[k]     = rho_K(s_obs[k]', eps[k], Mn[step_id[k]]);
    R_seq[k] = rho_K(s_hat[k],  eps[k], Mn[step_id[k]]);
    y_rep[k]     = poisson_rng(mu_seq[k]);
    y_rep_fit[k] = poisson_rng(mu_fit[k]);
    if (k >= sum_start) cum_obs += mu_seq[k];
  }
  death_obs_age = cum_obs .* cfr;
  death_obs     = sum(death_obs_age);

  // --- counterfactual シナリオ ---
  for (c in 1:C) {
    eps_cf[:, c] = eps .* reduction[:, c];             // epsilon^CF = epsilon * omega^CF / omega
    mu_cf[c]    = run_seq(mu_fit, eps_cf[:, c], s_obs, n_pop, sero,
                          Mn, step_id, fix_end, I);
    s_hat_cf[c] = s_path(mu_cf[c], s_obs, n_pop, sero, fix_end);
    cum_cf[c] = rep_vector(0, 4);
    for (k in 1:T) {
      R_cf[k, c] = rho_K(s_hat_cf[c, k], eps_cf[k, c], Mn[step_id[k]]);
      y_rep_cf[c, k] = poisson_rng(mu_cf[c, k]);
      if (k >= sum_start) cum_cf[c] += mu_cf[c, k];
    }
    death_cf_age[c] = cum_cf[c] .* cfr;
    death_cf[c]     = sum(death_cf_age[c]);
    death_diff[c]   = death_cf[c] - death_obs;
  }
}
