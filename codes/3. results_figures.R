#run "prepare_stan" and "main_model" to get sampiling result before this code 

library(ggplot2); library(dplyr); library(patchwork)
library(cmdstanr); library(tidyr); library(stringr); library(tibble)

stan_data <- inputs$stan_data
data <- read.csv("tokyo_case_wave9.csv")

# set data
T         <- stan_data$T
Y         <- stan_data$Y
immune    <- stan_data$immune
cfr_vec   <- stan_data$cfr
sum_start <- stan_data$sum_start

reduction <- stan_data$reduction
colnames(reduction) <- c("keep", "m75", "m50", "m25", "linear25", "quad25")   # 作成時と同じ順番

age_lab  <- c("0-19", "20-39", "40-59", "60+")
scen_lab <- c("observed", colnames(reduction))

q95 <- function(x) quantile(x, probs = c(0.025, 0.975))

week_dates <- as.Date(data$date)                    

# variable names  "x[i,j]" / "x[c,i,j]"  to column 
tidy_summary <- function(var, idx_names, ...) {
  fit$summary(var, "mean", "median", q95, ...) |>
    mutate(idx = str_match(variable, "\\[(.*)\\]")[, 2]) |>
    separate(idx, into = idx_names, sep = ",", convert = TRUE)
}

#  g → week / generation（1 or 2）/ date
add_gen_info <- function(df) {
  df |>
    mutate(week       = (gen + 1) %/% 2,
           generation = ifelse(gen %% 2 == 1, 1L, 2L),          # 1 = first date of week , 2 = 3.5th date of week
           date       = week_dates[week] + ifelse(generation == 1, 0, 3.5))
}

# ---- parameters  ----------------------------------------------
par_vars <- c("eps", "R", "alpha_s", "beta_s", "gamma_s")
if ("sigma_p" %in% fit$metadata()$stan_variables) par_vars <- c(par_vars, "sigma_p")

par_tab <- fit$summary(par_vars, "mean", "median", "sd", q95, "rhat", "ess_bulk")
write.csv(par_tab, "param_summary.csv", row.names = FALSE)

# ---- estimated values ：mu), y_rep ----------
mu_obs <- tidy_summary("mu", c("week", "age")) |>
  rename(mu_mean = mean, mu_median = median, mu_lwr = `2.5%`, mu_upr = `97.5%`)
pi_obs <- tidy_summary("y_rep", c("week", "age")) |>
  select(week, age, pi_lwr = `2.5%`, pi_upr = `97.5%`)
est_obs <- left_join(mu_obs, pi_obs, by = c("week", "age")) |>
  mutate(scenario = "observed") |>
  select(-variable)

mu_cf <- tidy_summary("mu_cf", c("scen", "week", "age")) |>
  rename(mu_mean = mean, mu_median = median, mu_lwr = `2.5%`, mu_upr = `97.5%`)
pi_cf <- tidy_summary("y_rep_cf", c("scen", "week", "age")) |>
  select(scen, week, age, pi_lwr = `2.5%`, pi_upr = `97.5%`)
est_cf <- left_join(mu_cf, pi_cf, by = c("scen", "week", "age")) |>
  mutate(scenario = colnames(reduction)[scen]) |>
  select(-variable, -scen)

est_all <- bind_rows(est_obs, est_cf) |>
  mutate(age = factor(age_lab[age], levels = age_lab),
         scenario = factor(scenario, levels = scen_lab),
         date = week_dates[week]) |>
  arrange(scenario, age, week)

# ---- total : sum draws and summarize -----------------
summ_total <- function(var, scen_idx = NULL) {
  dm <- fit$draws(var, format = "draws_matrix")
  out <- lapply(seq_len(T), function(k) {
    cols <- if (is.null(scen_idx)) paste0(var, "[", k, ",", 1:4, "]")
    else paste0(var, "[", scen_idx, ",", k, ",", 1:4, "]")
    tot <- rowSums(dm[, cols, drop = FALSE])
    c(week = k, mean = mean(tot), median = median(tot),
      lwr = unname(quantile(tot, 0.025)), upr = unname(quantile(tot, 0.975)))
  })
  as_tibble(do.call(rbind, out))
}

total_one <- function(scen_name, scen_idx = NULL) {
  mu_var <- if (is.null(scen_idx)) "mu"    else "mu_cf"
  pi_var <- if (is.null(scen_idx)) "y_rep" else "y_rep_cf"
  mu_t <- summ_total(mu_var, scen_idx) |>
    rename(mu_mean = mean, mu_median = median, mu_lwr = lwr, mu_upr = upr)
  pi_t <- summ_total(pi_var, scen_idx) |>
    select(week, pi_lwr = lwr, pi_upr = upr)
  left_join(mu_t, pi_t, by = "week") |>
    mutate(scenario = scen_name, age = "Total")
}

est_total <- bind_rows(
  total_one("observed"),
  lapply(seq_along(colnames(reduction)),
         function(c) total_one(colnames(reduction)[c], c))
) |>
  mutate(date = week_dates[week])

est_all <- bind_rows(
  est_all |> mutate(age = as.character(age), scenario = as.character(scenario)),
  est_total
) |>
  mutate(age = factor(age, levels = c(age_lab, "Total")),
         scenario = factor(scenario, levels = scen_lab)) |>
  arrange(scenario, age, week)

write.csv(est_all, "weekly_estimates_with_CrI_PI.csv", row.names = FALSE)

# ---- infections by generation ----------------------------------------
gen_obs <- tidy_summary("gen", c("gen", "age")) |>
  mutate(scenario = "observed") |>
  select(-variable)

gen_list <- list(gen_obs)
if ("gen_cf" %in% fit$metadata()$stan_variables) {            # GQ に gen_cf を足した場合
  gen_cf <- tidy_summary("gen_cf", c("scen", "gen", "age")) |>
    mutate(scenario = colnames(reduction)[scen]) |>
    select(-variable, -scen)
  gen_list <- c(gen_list, list(gen_cf))
}

gen_all <- bind_rows(gen_list) |>
  rename(lwr = `2.5%`, upr = `97.5%`) |>
  add_gen_info() |>
  mutate(age = factor(age_lab[age], levels = age_lab),
         scenario = factor(scenario, levels = scen_lab)) |>
  select(scenario, age, gen, week, generation, date, mean, median, lwr, upr) |>
  arrange(scenario, age, gen)
write.csv(gen_all, "generation_infections.csv", row.names = FALSE)

# check：sum of 2 generations is same as mu in week 
gen_all |>
  filter(scenario == "observed") |>
  group_by(age, week) |>
  summarise(gen_sum = sum(mean), .groups = "drop") |>
  left_join(est_all |> filter(scenario == "observed") |>
              select(age, week, mu_mean), by = c("age", "week")) |>
  mutate(diff = gen_sum - mu_mean) |>
  summarise(max_abs_diff = max(abs(diff)))

# ---- cumulative cases and deaths----------------------------
dr <- fit$draws(c("cum_obs", "death_obs_age", "death_obs",
                  "cum_cf", "death_cf_age", "death_cf", "death_diff"),
                format = "draws_matrix")

summ_cols <- function(cols) {
  x <- dr[, cols, drop = FALSE]
  tibble(est = apply(x, 2, median),
         lwr = apply(x, 2, quantile, 0.025),
         upr = apply(x, 2, quantile, 0.975))
}

cum_death_tab <- bind_rows(lapply(seq_along(scen_lab), function(s) {
  if (s == 1) {
    cum_v   <- paste0("cum_obs[", 1:4, "]")
    death_v <- paste0("death_obs_age[", 1:4, "]")
    tot_d   <- "death_obs"
  } else {
    c_i     <- s - 1
    cum_v   <- paste0("cum_cf[", c_i, ",", 1:4, "]")
    death_v <- paste0("death_cf_age[", c_i, ",", 1:4, "]")
    tot_d   <- paste0("death_cf[", c_i, "]")
  }
  cum_tot <- rowSums(dr[, cum_v, drop = FALSE])
  cases  <- bind_rows(summ_cols(cum_v),
                      tibble(est = median(cum_tot),
                             lwr = quantile(cum_tot, 0.025),
                             upr = quantile(cum_tot, 0.975)))
  deaths <- bind_rows(summ_cols(death_v), summ_cols(tot_d))
  tibble(scenario   = scen_lab[s],
         age        = c(age_lab, "Total"),
         CFR        = c(cfr_vec, NA),
         cases_est  = cases$est,  cases_lwr  = cases$lwr,  cases_upr  = cases$upr,
         deaths_est = deaths$est, deaths_lwr = deaths$lwr, deaths_upr = deaths$upr)
}))
cum_death_tab
write.csv(cum_death_tab, "cumulative_cases_deaths_with_CrI.csv", row.names = FALSE)

# ---- CF − fit : diff in deaths ----------------------------------------
diff_tab <- fit$summary("death_diff", "mean", "median", q95) |>
  mutate(scenario = colnames(reduction))
diff_tab
write.csv(diff_tab, "death_difference_vs_observed.csv", row.names = FALSE)

# ---- CF − fit ：cumulative cases and deaths ----------------------
dr_all <- fit$draws(c("cum_obs", "cum_cf", "death_obs_age", "death_cf_age"),
                    format = "draws_matrix")

summ_diff <- function(cf, obs) {
  cf  <- as.numeric(cf)
  obs <- as.numeric(obs)
  d   <- cf - obs                                    # diff in draw
  rel <- ifelse(obs > 0, 100 * d / obs, NA_real_)    # if obs is 0, NA
  
  q <- function(x, p) if (all(is.na(x))) NA_real_ else unname(quantile(x, p, na.rm = TRUE))
  m <- function(x)    if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  
  tibble(diff_mean   = mean(d),
         diff_median = median(d),
         diff_lwr    = q(d, 0.025),
         diff_upr    = q(d, 0.975),
         #rel_mean    = m(rel),
         rel_median = q(rel, 0.5),
         rel_lwr     = q(rel, 0.025),
         rel_upr     = q(rel, 0.975))
}

diff_tab_case_death <- bind_rows(lapply(seq_along(colnames(reduction)), function(c) {
  bind_rows(lapply(c("cases", "deaths"), function(outcome) {
    obs_v <- if (outcome == "cases") paste0("cum_obs[", 1:4, "]")
    else                    paste0("death_obs_age[", 1:4, "]")
    cf_v  <- if (outcome == "cases") paste0("cum_cf[", c, ",", 1:4, "]")
    else                    paste0("death_cf_age[", c, ",", 1:4, "]")
    
    by_age <- bind_rows(lapply(1:4, function(a) {
      summ_diff(dr_all[, cf_v[a]], dr_all[, obs_v[a]]) |> mutate(age = age_lab[a])
    }))
    total <- summ_diff(rowSums(dr_all[, cf_v, drop = FALSE]),
                       rowSums(dr_all[, obs_v, drop = FALSE])) |>
      mutate(age = "Total")
    
    bind_rows(by_age, total) |> mutate(outcome = outcome)
  })) |> mutate(scenario = colnames(reduction)[c])
})) |>
  mutate(age      = factor(age, levels = c(age_lab, "Total")),
         scenario = factor(scenario, levels = colnames(reduction)),
         outcome  = factor(outcome, levels = c("cases", "deaths"))) |>
  select(scenario, outcome, age, everything()) |>
  arrange(scenario, outcome, age)

diff_tab_case_death
write.csv(diff_tab_case_death, "difference_vs_observed_cases_deaths.csv", row.names = FALSE)

# ---- R_g -------------------------------------------
rk_obs <- tidy_summary("R", "gen") |>
  mutate(scenario = "observed")

rk_cf <- tidy_summary("R_cf", c("gen", "scen")) |>
  mutate(scenario = colnames(reduction)[scen]) |>
  select(-scen)

rk_all <- bind_rows(rk_obs, rk_cf) |>
  rename(lwr = `2.5%`, upr = `97.5%`) |>
  add_gen_info() |>                      # week, generation, date を付ける
  mutate(scenario = factor(scenario, levels = scen_lab)) |>
  select(scenario, gen, week, generation, date, mean, median, lwr, upr) |>
  arrange(scenario, gen)
write.csv(rk_all, "Rk_observed_and_CF.csv", row.names = FALSE)

rk_wide <- rk_all |>
  select(week, date, scenario, median) |>
  pivot_wider(names_from = scenario, values_from = median, names_prefix = "Rk_")
write.csv(rk_wide, "Rk_observed_and_CF_wide.csv", row.names = FALSE)

# ---- S_g  -------------------
s_obs_hat <- tidy_summary("s_hat", c("gen", "age")) |>
  mutate(scenario = "observed") |>
  select(-variable)
s_cf_hat <- tidy_summary("s_hat_cf", c("scen", "gen", "age")) |>
  mutate(scenario = colnames(reduction)[scen]) |>
  select(-variable, -scen)

s_all <- bind_rows(s_obs_hat, s_cf_hat) |>
  rename(lwr = `2.5%`, upr = `97.5%`) |>
  add_gen_info() |>
  mutate(age = factor(age_lab[age], levels = age_lab),
         scenario = factor(scenario, levels = scen_lab)) |>
  select(scenario, age, gen, week, generation, date, mean, median, lwr, upr) |>
  arrange(scenario, age, gen)
write.csv(s_all, "susceptible_fraction_observed_and_CF.csv", row.names = FALSE)

# ---- inside S_g：J_gen（infection during period）, immune（prior immunity）, s_raw --------------
get_gen_var <- function(var, scen_name = "observed") {
  tidy_summary(var, c("gen", "age")) |>
    mutate(scenario = scen_name) |>
    select(-variable)
}
get_gen_var_cf <- function(var) {
  tidy_summary(var, c("scen", "gen", "age")) |>
    mutate(scenario = colnames(reduction)[scen]) |>
    select(-variable, -scen)
}

decomp <- bind_rows(
  bind_rows(get_gen_var("J_hat"),  get_gen_var_cf("J_hat_cf"))  |> mutate(component = "J"),
  bind_rows(get_gen_var("s_raw"),  get_gen_var_cf("s_raw_cf"))  |> mutate(component = "s_raw"),
  bind_rows(get_gen_var("s_hat"),  get_gen_var_cf("s_hat_cf"))  |> mutate(component = "s")
) |>
  rename(lwr = `2.5%`, upr = `97.5%`) |>
  add_gen_info()

# immune
imm_gen <- expand.grid(gen = 1:(2 * T), age = 1:4) |>
  mutate(week = (gen + 1) %/% 2,
         median = immune[cbind(week, age)], median = median, lwr = median, upr = median,
         mean = immune[cbind(week, age)], median = mean, lwr = mean, upr = mean,
         component = "immune") |>
  tidyr::crossing(scenario = scen_lab) |>
  add_gen_info()

decomp_all <- bind_rows(decomp, imm_gen) |>
  mutate(age = factor(age_lab[age], levels = age_lab),
         scenario = factor(scenario, levels = scen_lab)) |>
  select(scenario, component, age, gen, week, generation, date, mean, median, lwr, upr) |>
  arrange(scenario, component, age, gen)
write.csv(decomp_all, "susceptible_decomposition.csv", row.names = FALSE)

#  any s_raw < 0 
decomp_all |>
  filter(component == "s_raw", lwr < 0) |>
  select(scenario, age, gen, date, median, lwr)

# population (e-stat)
n_tokyo <- c(2055000, 3796000, 4251000, 3985000 ) 
n_japan <- c(19669000,26144000, 34809000, 43732000 )                                  
ratio   <- n_japan / n_tokyo                        

dr_nat <- fit$draws(c("death_obs_age", "death_cf_age"), format = "draws_matrix")

nat_diff <- bind_rows(lapply(seq_along(colnames(reduction)), function(c) {
  obs_v <- paste0("death_obs_age[", 1:4, "]")
  cf_v  <- paste0("death_cf_age[", c, ",", 1:4, "]")
  obs_nat <- as.numeric(dr_nat[, obs_v] %*% ratio)  
  cf_nat  <- as.numeric(dr_nat[, cf_v]  %*% ratio)
  d <- cf_nat - obs_nat
  tibble(scenario   = colnames(reduction)[c],
         obs_median = median(obs_nat),
         cf_median  = median(cf_nat),
         diff_median = median(d),
         diff_lwr    = unname(quantile(d, 0.025)),
         diff_upr    = unname(quantile(d, 0.975)))
}))
nat_diff
write.csv(nat_diff, "diff_nation.csv", row.names = FALSE)

# ============================================================
# Fig. 2 / Fig. 3 
# ============================================================
# ---- setting ----------------------------------------------------
week_dates <- as.Date(data$date)   # "2023-04-24"
plot_start <- sum_start            # 2023-04-24"
show_cf_ribbon <- TRUE            # Fig.3  with CrI

col_pred <- "#ED7D31"                       # Fig.2 predicted 
col_band <- "grey75"                        # Fig.2 95% CrI
pal_cf <- c(m25  = "#FFC000",               # 25% of observed
            m50  = "#A5A5A5",               # 50% of observed
            m75  = "#ED7D31",               # 75% of observed
            keep = "#5B9BD5")               # maintained 
lab_cf <- c(m25  = "25% of observed",
            m50  = "50% of observed",
            m75  = "75% of observed",
            keep = "maintained(97%)")

age_title <- setNames(c("0-19 years old", "20-39 years old",
                        "40-59 years old", "60 years old or older"), age_lab)

# ---- data modify----------------------------------------------
obs_df <- tibble(week = rep(seq_len(T), times = 4),
                 age  = factor(rep(age_lab, each = T), levels = age_lab),
                 obs  = c(Y)) |>
  filter(week >= plot_start) |>
  mutate(date = week_dates[week])

est_df <- est_all |>
  filter(week >= plot_start, age %in% age_lab) |>          
  mutate(date = week_dates[week],
         scenario = as.character(scenario),
         age = factor(as.character(age), levels = age_lab))

# ---- common setting --------------------------------------------
md_label <- function(d) paste0(as.integer(format(d, "%m")), "/",
                               as.integer(format(d, "%d")))
x_breaks <- week_dates[seq(plot_start, T, by = 4)]

theme_paper <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(hjust = 0.5, size = 11),
        axis.line  = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.text  = element_text(colour = "black"),
        panel.border = element_rect(colour = "black", fill = NA,
                                    linewidth = 0.4), 
        legend.position = "inside",
        legend.position.inside = c(0.02, 0.98),
        legend.justification   = c(0, 1),
        legend.background = element_rect(colour = "black", linewidth = 0.3),
        legend.key.height = unit(0.35, "cm"),
        legend.key.width  = unit(0.6, "cm"),
        legend.text  = element_text(size = 8),
        legend.title = element_text(size = 8),
        plot.tag = element_text(face = "plain"))                 

y_scale <- function(ymax) {
  scale_y_continuous(limits = c(0, ymax),
                     breaks = scales::breaks_extended(n = 6),
                     labels = scales::label_number(big.mark = ","),
                     expand = c(0, 0))
}

round_up <- function(x) {
  unit <- 10^floor(log10(x)) / 2
  ceiling(x / unit) * unit
}
x_scale <- scale_x_date(breaks = x_breaks, labels = md_label,
                        expand = expansion(mult = c(0, 0.01)))
axis_labs <- labs(x = "first date of week", y = "Weekly number of COVID-19 cases")

# ============================================================
# Fig. 2
# ============================================================
fit_df <- filter(est_df, scenario == "observed")
ymax2 <- round_up(max(c(fit_df$mu_upr, obs_df$obs)))

panel_fig2 <- function(a) {
  ggplot(filter(fit_df, age == a), aes(date)) +
    geom_ribbon(aes(ymin = mu_lwr, ymax = mu_upr) , fill = col_band) +  # PI: aes(ymin = pi_lwr, ymax = pi_upr) 
    geom_line(aes(y = mu_median, colour = "predicted"), linewidth = 0.4) +
    geom_point(data = filter(obs_df, age == a),
               aes(y = obs, colour = "original"), size = 0.9) +
    scale_colour_manual(NULL,
                        values = c(predicted = col_pred, original = "black"),
                        breaks = c("predicted", "original")) +
    guides(colour = guide_legend(override.aes = list(linetype = c(1, 0),
                                                     shape    = c(NA, 16)))) +
    x_scale + y_scale(ymax2) + axis_labs +
    ggtitle(age_title[[a]]) + theme_paper 
}

fig2 <- wrap_plots(lapply(age_lab, panel_fig2), ncol = 2) +
  plot_annotation(tag_levels = "A")
fig2

ggsave("Fig2_observed_vs_fit_CI.tiff", fig2, 
       width = 180, height = 220, 
       units = "mm", dpi = 300, bg = "white")

# ============================================================
# Fig. 3
# ============================================================
cf_df <- est_df |>
  filter(scenario %in% names(pal_cf)) |>
  mutate(scenario = factor(scenario, levels = names(pal_cf)))   #
ymax3 <- round_up(max(c(if (show_cf_ribbon) cf_df$mu_upr else cf_df$mu_median,
                        obs_df$obs)))

panel_fig3 <- function(a) {
  ggplot(filter(cf_df, age == a), aes(date, colour = scenario)) +
    geom_ribbon(aes(ymin = mu_lwr, ymax = mu_upr , fill = scenario),
                colour = NA, alpha = 0.3, show.legend = FALSE) +   
    geom_line(aes(y = mu_median), linewidth = 0.4) +
    geom_point(data = filter(obs_df, age == a), aes(date, obs),
               inherit.aes = FALSE, colour = "black", size = 0.5) +
    scale_fill_manual(values = pal_cf, guide = "none") +          
    scale_colour_manual("Scenario", values = pal_cf, labels = lab_cf) +
    x_scale + y_scale(ymax3) + axis_labs +
    ggtitle(age_title[[a]]) + theme_paper +
    theme(legend.background = element_blank(),
          legend.position.inside = c(0.5, 0.98),     
          legend.justification   = c(1, 1))
}

fig3 <- wrap_plots(lapply(age_lab, panel_fig3), ncol = 2) +
  plot_annotation(tag_levels = "A")
fig3

ggsave("Fig3_counterfactual_CI.tiff", fig3, 
       width = 180, height = 220, 
       units = "mm", dpi = 300, bg = "white")

# ============================================================
# Fig. 4 
# ============================================================
# ---- setting----------------------------------------------------
fig4_scen <- c(m25      = "25% of observed",
               m50      = "50% of observed",
               m75      = "75% of observed",
               observed = "actual",
               keep     = "maintained")

mask_scale <- 100
mask_end <- c(m25      = data$mask_25[T],
              m50      = data$mask_50[T],
              m75      = data$mask_75[T],
              observed = data$mask_obs[T],
              keep     = data$mask_keep[T]) * mask_scale

pal_age <- c("60+"   = "#A9D18E",   
             "40-59" = "#ED7D31",  
             "20-39" = "#2E75B6")   
lab_age <- c("60+"   = "60 years old",
             "40-59" = "40-59 years old",
             "20-39" = "20-39 years old")

show_total_ci <- FALSE   # TRUE : error bar
bar_w <- 0.4

# ---- data modify ----------------------------------------------
d4 <- cum_death_tab |>
  filter(scenario %in% names(fig4_scen), age %in% names(pal_age)) |>
  mutate(x   = match(scenario, names(fig4_scen)),
         age = factor(age, levels = names(pal_age)))   # 60+ is obove other age groups

w <- d4 |>
  select(x, age, deaths_est) |>
  pivot_wider(names_from = age, values_from = deaths_est)

ymax <- {
  top <- max(w$`20-39` + w$`40-59` + w$`60+`)
  if (show_total_ci) {
    top <- max(top, cum_death_tab$deaths_upr[cum_death_tab$age == "Total" &
                                               cum_death_tab$scenario %in% names(fig4_scen)])
  }
  unit <- 10^floor(log10(top)) / 2
  ceiling(top * 1.05 / unit) * unit
}

lab_60 <- w |> transmute(x, y = `20-39` + `40-59` + `60+` / 2,
                         label = round(`60+`))
lab_side <- bind_rows(
  w |> transmute(x, y0 = `20-39` + `40-59` / 2, y1 = ymax * 0.16,
                 label = round(`40-59`)),
  w |> transmute(x, y0 = `20-39` / 2,           y1 = ymax * 0.025,
                 label = round(`20-39`))
) |>
  mutate(x0 = x + bar_w / 2, x1 = x + bar_w / 2 + 0.1, xt = x1 + 0.02)

tot_ci <- cum_death_tab |>
  filter(scenario %in% names(fig4_scen), age == "Total") |>
  mutate(x = match(scenario, names(fig4_scen)))

x_lab <- paste0(sprintf("%.1f", mask_end[names(fig4_scen)]), "\n", fig4_scen)

# ---- plot ----------------------------------------------------
fig4 <- ggplot(d4, aes(x, deaths_est, fill = age)) +
  geom_col(width = bar_w) +
  geom_text(data = lab_60, aes(x, y, label = label),
            inherit.aes = FALSE, size = 2) +
  geom_segment(data = lab_side, aes(x = x0, y = y0, xend = x1, yend = y1),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = lab_side, aes(xt, y1, label = label),
            inherit.aes = FALSE, hjust = 0, size = 1.8) +
  { if (show_total_ci)
    geom_errorbar(data = tot_ci, aes(x, ymin = deaths_lwr, ymax = deaths_upr),
                  inherit.aes = FALSE, width = 0.12, linewidth = 0.4) } +
  scale_fill_manual("Age group", values = pal_age, labels = lab_age) +
  scale_x_continuous(breaks = seq_along(fig4_scen), labels = x_lab,
                     limits = c(0.5, length(fig4_scen) + 0.6), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, ymax), expand = c(0, 0),
                     breaks = scales::breaks_extended(n = 7)) +
  labs(x = "mask wearing coverage at the end of observation period(%)",
       y = "Cumulative deaths") +
  theme_classic(base_size = 6) +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
        axis.text  = element_text(colour = "black"),
        axis.ticks.x = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.98, 0.98),
        legend.justification   = c(1, 1),
        legend.key.size = unit(0.2, "cm"),
        legend.text  = element_text(size = 5),
        legend.title = element_text(size = 5))

fig4

ggsave("Fig4_deaths.tiff", fig4,
       width = 90, height = 60, 
       units = "mm", dpi = 300, bg = "white")


# ============================================================
# Supplementary Figure S1 
# ============================================================

# ---- 設定 ----------------------------------------------------
plot_start_rk <- 3        # 2023-04-17
show_ci  <- TRUE                  # ribbon
ci_alpha <- 0.35                 

# 凡例の並び・色（Fig. S1 と同じ）
pal_rk <- c(observed = "#404040",   
            m25      = "#FFC000",   
            m50      = "#A5A5A5",   
            m75      = "#ED7D31",   
            keep     = "#4472C4")   
lab_rk <- c(observed = "Actual",
            m25      = "25% of observed",
            m50      = "50% of observed",
            m75      = "75% of observed",
            keep     = "maintained(97%)")

# ---- data modify ---------------------------------------------------
rk_df <- rk_all |>
  mutate(scenario = as.character(scenario)) |>
  filter(scenario %in% names(pal_rk), week >= plot_start_rk) |>
  mutate(scenario = factor(scenario, levels = names(pal_rk)),
         date = as.Date(date))

md_label <- function(d) paste0(as.integer(format(d, "%m")), "/",
                               as.integer(format(d, "%d")))
d0 <- min(rk_df$date); d1 <- max(rk_df$date)
x_breaks <- seq(d0, d1, by = "1 month")          # 4/17, 5/17, 6/17, ...

# ---- plot ----------------------------------------------------
figS1 <- ggplot(rk_df, aes(date, median, colour = scenario)) +
  { if (show_ci)
    geom_ribbon(aes(ymin = lwr, ymax = upr, fill = scenario),
                colour = NA, alpha = ci_alpha, show.legend = FALSE) } +
  geom_hline(yintercept = 1, colour = "red", linetype = "dashed", linewidth = 0.5) +
  geom_line(linewidth = 0.25) +
  scale_colour_manual(NULL, values = pal_rk, labels = lab_rk) +
  scale_fill_manual(values = pal_rk, guide = "none") +
  scale_x_date(breaks = x_breaks, labels = md_label,
               limits = c(d0, d1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, NA), breaks = seq(0, 10, 0.5),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Date", y = "Generation-specific effective reproduction number") +
  theme_classic(base_size = 8) +
  theme(axis.text  = element_text(colour = "black", size = 5),
        axis.title = element_text(colour = "black", size = 6.5),
        axis.line  = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA,
                                    linewidth = 0.4),    
        legend.position = "inside",
        legend.position.inside = c(0.3, 0.3),
        legend.justification   = c(1, 1),
        legend.key.width  = unit(0.3, "cm"),
        legend.key.height = unit(0.2, "cm"),          
        legend.key.spacing.y = unit(0, "cm"),         
        
        legend.text  = element_text(size = 5),
        legend.background = element_rect(colour = "black", fill = "white",
                                         linewidth = 0.3),   
        legend.margin = margin(3, 5, 3, 5),   
        plot.margin = margin(5, 8, 5, 5))

figS1

ggsave("FigS1_Rk.tiff", figS1,
       width = 90, height = 60, 
       units = "mm", dpi = 300, bg = "white")


