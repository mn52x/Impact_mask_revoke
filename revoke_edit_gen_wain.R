library(cmdstanr)
library(dplyr); library(tidyr); library(stringr)
library(ggplot2); library(posterior); library(tibble)
library(patchwork)
rm(list = ls())

setwd("~/Library/CloudStorage/Dropbox/Nagata_maskrevoke_2024/Edit_counterfactual/reconstruct")
data <- read.csv("tokyo_case_wave9.csv")
pop  <- read.csv("tokyo_pop_2023.csv")
CFR <- read.csv("CFR_yamanashi.csv")
sero <- read.csv("sero_4age_BQvalue.csv")
vac_week <- read.csv("vaccine_weekly_4age.csv")

age_lab <- c("0-19", "20-39", "40-59", "60+")

#save as data column 
obs_0019 <- as.numeric(data$org_0019)
obs_2039 <- as.numeric(data$org_2039)
obs_4059 <- as.numeric(data$org_4059)
obs_60 <- as.numeric(data$org_60)

n_0019 <-  pop[, "X19"]
n_2039 <- pop[, "X2039"]
n_4059 <- pop[, "X4059"]
n_60 <- pop[, "X60"]

#  original value as observed
Y <- cbind(as.numeric(data$org_0019),
           as.numeric(data$org_2039),
           as.numeric(data$org_4059),
           as.numeric(data$org_60))
Y <- round(Y)
storage.mode(Y) <- "integer"

T <- nrow(data)

#
fix_end <- 3   # 2023/4/17

# ============================================================
#  immunty function H_a (k) ; other than immune population owing to infection during study period
# ============================================================
eta   <- 0.005          # the waning rate of vaccine effectiveness per day（Sasanami et al., 2023）
eta_w <- eta * 7        # reduction rate per week 
# vaccine effect for vaccination during period（Link-Gelles R et al, 2023, MMWR）
m_vac <- c(a0019 = 0.49,  # 18-49y value
           a2039 = 0.49,  # 18-49y value
           a4059 = 0.40,  # 50-64y value
           a60   = 0.43   # 65≥ value
           )
lag_v <- 2              # get protection 2 weeks after vaccination u , then reduce protection

age4 <- c("a0019", "a2039", "a4059", "a60")
npop <- c(n_0019, n_2039, n_4059, n_60)
stopifnot(length(m_vac) == 4, all(names(m_vac) == age4))

# ---- 1. The proportion of age group a that was immune owing to prior infection and vaccination, p_0
#------（ADB at Apr 5,2023/ against BQ1.1/ infection and vaccination） ----------
#   population-weighted 
p0 <- c(a0019 = sero[, "X19"], # 20s values
        a2039 = sero[, "X2039"], 
        a4059 = sero[, "X4059"], 
        a60 = sero[, "X60"])   
#i0 <- i0 * exp(eta * 2)                                 
stopifnot(!anyNA(p0), all(p0 > 0 & p0 < 1))
imm_pre <- outer(exp(- eta_w * (0:(T - 1))), p0)         # T × 4、first week  = p0

# ---- 2. vaccination durig analysis period ----
#   P_v(d) = 0 (d < 2)、exp(-7ηd(-2)) (d ≥ 2)   d = k - u（
vac_week$date <- as.Date(vac_week$date)           
model_dates   <- as.Date(data$date)                # 2023-4-3

# data の週に合わせて並べる（日付で突き合わせ）
idx <- match(model_dates, vac_week$date)
stopifnot(!anyNA(idx))                             # data の全週が CSV にあるか

n_vac <- as.matrix(vac_week[idx, c("a0019", "a2039", "a4059", "a60")])  # ← 列名合わせる
stopifnot(nrow(n_vac) == T, !anyNA(n_vac))

lag_v <- 2                                         # 接種から免疫発現までの週数
P_v <- function(d) ifelse(d >= lag_v, exp(- eta_w * (d - lag_v)), 0)

imm_vac <- matrix(0, nrow = T, ncol = 4, dimnames = list(NULL, age4))
for (k in (lag_v + 1):T) {                         # 発現は早くても3週目から
  for (u in 1:(k - lag_v)) {                       # k - u ≥ 2 の週だけ足す
    imm_vac[k, ] <- imm_vac[k, ] + m_vac * n_vac[u, ] * P_v(k - u) / npop
  }
}

# ---- total immunity----------
immune <- imm_pre + imm_vac
colnames(immune) <- age4
stopifnot(all(immune >= 0 & immune < 1))

immune_df <- data.frame(week = 1:T,
                        date = as.Date("2023-04-03") + 7 * (0:(T - 1)),
                        pre = imm_pre, vac = imm_vac, immune = immune)
write.csv(immune_df, "immune_weekly_4age_preBA_CDC.csv", row.names = FALSE)

#-----original NGM from Sung-mok el al.,
A <- matrix(
  c(0.69, 0.11, 0.14, 0.04, 
    0.37, 0.87, 0.52, 0.24, 
    0.34, 0.38, 0.51, 0.22, 
    0.11, 0.22, 0.28, 0.50), 
  nrow = 4, ncol = 4, byrow = TRUE
)
eig_vals <- eigen(A)$values
max_eig <- max(eig_vals)
A_norm <- A/max_eig #normalize

# step for matrix Q (diag(alpha, beta, gamma, 1))
step_id <- as.integer(cut(1:T, breaks = c(0, 17, 23, T)))   # 1=A, 2=B, 3=C
stopifnot(!anyNA(step_id))

##--- Mask effect: eta ------
#maskeffect vector
maskeffect <- 0.287682072451781 #Leech et al.,
mask_obs <- data$mask_obs
mask_25 <- data$mask_25
mask_50 <- data$mask_50
mask_75 <- data$mask_75
mask_keep <- data$mask_keep

effect_obs <- exp(-maskeffect * mask_obs )
effect_25 <- exp(-maskeffect * mask_25 )
effect_50 <- exp(-maskeffect * mask_50 )
effect_75 <- exp(-maskeffect * mask_75 )
effect_keep <- exp(-maskeffect * mask_keep )

linear_effect <- 0.29010989
effect_25_linear <- 1 - linear_effect * mask_25
obs_linear <- 1 - linear_effect * mask_obs

quad_effect_1 <- 0.036144578
quad_effect_2 <- 0.215900031
effect_25_quad <- 1 - quad_effect_1 * mask_25 - quad_effect_2 * ((mask_25) ^ 2)
effect_obs_quad <- 1 - quad_effect_1 * mask_obs - quad_effect_2 * ((mask_obs) ^ 2)
 
#counterfactual scenario eta reduction
reduction <- cbind(keep = effect_keep / effect_obs,
                   m75  = effect_75   / effect_obs,
                   m50  = effect_50   / effect_obs,
                   m25  = effect_25   / effect_obs,
                   linear25 = effect_25_linear / obs_linear,
                   quad25 =effect_25_quad / effect_obs_quad
                  )
scen_lab <- c("observed", colnames(reduction))

# CFR
cfr_0019 <- CFR[, "X19"]
cfr_2039 <- CFR[, "X2039"]
cfr_4059 <- CFR[, "X4059"]
cfr_60 <- CFR[, "X60"]
cfr_vec <- c(cfr_0019, cfr_2039, cfr_4059, cfr_60)
stopifnot(length(cfr_vec) == 4)

#starting cumulative：
sum_start <- 4   # 2023/4/24

#initial values
init_fun <- function() list(
  eps_free = rep(1.1, T - 1),   # R ≈ 1.1 になるよう s で割る
  q        = matrix(1.1, nrow = 3, ncol = 3)
)

#stanにわたす
stan_data <- list(
  T         = T,
  S         = 3,
  step_id   = step_id,
  M         = A_norm,
  Y         = Y,
  
  #population 
  n_pop = c(n_0019, n_2039, n_4059, n_60),
  d_bias = 4,  #diagnositc bias: 4 times observed 
  lag_inf = 0,
  
  #immune 
  immune   =  immune,
  eta     = eta,
  
  fix_end   = fix_end,
  C         = ncol(reduction),
  reduction = unname(reduction),
  cfr       = cfr_vec,
  sum_start = sum_start
)

#fit
mod <- cmdstan_model("revoke_reconst_gen.stan")

fit <- mod$sample(
  data            = stan_data,
  init            = init_fun,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1000,
  seed            = 123
)

fit$diagnostic_summary()

# ---- save data  ------------------------------------------------
out_dir <- "fit_results_preBQ_CDC_1"
dir.create(out_dir, showWarnings = FALSE)
tag <- format(Sys.time(), "%Y%m%d_%H%M")            

# 1. fit 全体（全ドロー・診断・メタデータを含む）
fit$save_object(file = file.path(out_dir, paste0("fit_", tag, ".rds")))

# 2. 再現用：入力データ・初期値関数・Stanコード・実行環境
saveRDS(list(stan_data  = stan_data,
             init_fun   = init_fun,
             stan_code  = mod$code(),
             seed       = 123,
             cmdstan    = cmdstanr::cmdstan_version(),
             session    = sessionInfo()),
        file.path(out_dir, paste0("inputs_", tag, ".rds")))

# 3. （任意）CmdStan の出力CSVも残す
fit$save_output_files(dir = out_dir, basename = paste0("draws_", tag))
