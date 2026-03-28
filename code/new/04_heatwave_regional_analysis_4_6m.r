library(data.table)
library(lubridate)
library(dplyr)
library(dlnm)
library(forestploter)
library(splines)
library(mvmeta)
library(ggplot2)
library(tidyr)

root <- "/Users/jiangdong/Documents/research/jade_bangladesh_temp"
input_dir <- file.path(root, "data/derived")
output_dir <- file.path(root, "mortality_results/hw")
profile_path <- file.path(root, "data/raw/death_data/district_profile.csv")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

district_profile <- read.csv(profile_path) %>%
  select(-any_of("X"))

xlag <- 0:6
lagday <- 6
arglag <- list(fun = "ns", knots = logknots(0:6, df = 3))
argvar <- list(fun = "lin")
model_months <- 4:6

fqaic <- function(model, y_obs) {
  y_obs <- round(y_obs)
  mu_hat <- pmax(model$fitted.values, .Machine$double.eps)
  loglik <- sum(dpois(y_obs, mu_hat, log = TRUE))
  phi <- summary(model)$dispersion
  -2 * loglik + 2 * summary(model)$df[3] * phi
}

zone_map <- c(
  "Bogura District" = "Northwest Zone",
  "Chapai Nababganj District" = "Northwest Zone",
  "Joypurhat District" = "Northwest Zone",
  "Naogaon District" = "Northwest Zone",
  "Natore District" = "Northwest Zone",
  "Pabna District" = "Northwest Zone",
  "Rajshahi District" = "Northwest Zone",
  "Sirajganj District" = "Northwest Zone",
  "Dinajpur District" = "Northwest Zone",
  "Gaibandha District" = "Northwest Zone",
  "Kurigram District" = "Northwest Zone",
  "Lalmonirhat District" = "Northwest Zone",
  "Nilphamari District" = "Northwest Zone",
  "Panchagarh District" = "Northwest Zone",
  "Rangpur District" = "Northwest Zone",
  "Thakurgaon District" = "Northwest Zone",
  "Bagerhat District" = "Southwest/South Zone",
  "Chuadanga District" = "Southwest/South Zone",
  "Jashore District" = "Southwest/South Zone",
  "Jhenaidaha District" = "Southwest/South Zone",
  "Khulna District" = "Southwest/South Zone",
  "Kustia District" = "Southwest/South Zone",
  "Magura District" = "Southwest/South Zone",
  "Meherpur District" = "Southwest/South Zone",
  "Narail District" = "Southwest/South Zone",
  "Satkhira District" = "Southwest/South Zone",
  "Barguna District" = "Southwest/South Zone",
  "Barishal District" = "Southwest/South Zone",
  "Bhola District" = "Southwest/South Zone",
  "Jhalokati District" = "Southwest/South Zone",
  "Patuakhali District" = "Southwest/South Zone",
  "Pirojpur District" = "Southwest/South Zone",
  "Dhaka District" = "Central Zone",
  "Faridpur District" = "Central Zone",
  "Gazipur District" = "Central Zone",
  "Gopalganj District" = "Central Zone",
  "Kishoreganj District" = "Central Zone",
  "Madaripur District" = "Central Zone",
  "Manikganj District" = "Central Zone",
  "Munshiganj District" = "Central Zone",
  "Narayanganj District" = "Central Zone",
  "Narshingdi District" = "Central Zone",
  "Rajbari District" = "Central Zone",
  "Shariatpur District" = "Central Zone",
  "Tangail District" = "Central Zone",
  "Jamalpur District" = "Central Zone",
  "Mymensingh District" = "Central Zone",
  "Netrokona District" = "Central Zone",
  "Sherpur District" = "Central Zone",
  "Bandarban District" = "East Zone",
  "Brahmanbaria District" = "East Zone",
  "Chandpur District" = "East Zone",
  "Chattogram District" = "East Zone",
  "Cumilla District" = "East Zone",
  "Coxs Bazar District" = "East Zone",
  "Feni District" = "East Zone",
  "Khagrachhari District" = "East Zone",
  "Laksmipur District" = "East Zone",
  "Noakhali District" = "East Zone",
  "Rangamati District" = "East Zone",
  "Habiganj District" = "East Zone",
  "Maulavi Bazar District" = "East Zone",
  "Sunamganj District" = "East Zone",
  "Sylhet District" = "East Zone"
)

candidate_defs <- tidyr::crossing(
  temp_source = c("tmean", "tmax"),
  duration = c(2, 3),
  threshold = c("90", "92.5", "95", "97.5")
) %>%
  mutate(
    hw_var = paste0("HWD", duration, "_T", threshold),
    candidate_id = paste0(temp_source, "_", hw_var)
  )

prepare_input <- function(temp_source) {
  readRDS(file.path(input_dir, paste0("timeseirse_death_bydistrict_hw_", temp_source, ".rds"))) %>%
    mutate(
      year = year(date),
      month = month(date),
      zone = unname(zone_map[district])
    )
}

fit_district_model <- function(sub, hw_var, df_total) {
  sub_model <- sub %>%
    filter(month %in% model_months)

  if (length(unique(sub_model[[hw_var]])) < 2) {
    return(NULL)
  }

  temp_basis <- crossbasis(
    sub[[hw_var]],
    lag = c(0, lagday),
    argvar = argvar,
    arglag = arglag
  )

  fit <- tryCatch(
    {
      model <- glm(
        deaths ~ temp_basis + ns(time, df = df_total) + as.factor(dow),
        family = quasipoisson(),
        data = sub,
        subset = month %in% model_months,
        na.action = na.exclude
      )

      lag_fit <- crossreduce(
        temp_basis,
        model,
        type = "var",
        value = 1,
        cen = 0
      )

      overall_fit_lag2 <- crossreduce(
        temp_basis,
        model,
        type = "overall",
        value = 1,
        cen = 0,
        lag = c(0, 2)
      )

      overall_fit_lag6 <- crossreduce(
        temp_basis,
        model,
        type = "overall",
        value = 1,
        cen = 0,
        lag = c(0, 6)
      )

      list(
        model = model,
        lag_coef = coef(lag_fit),
        lag_vcov = vcov(lag_fit),
        overall_coef_lag2 = coef(overall_fit_lag2),
        overall_vcov_lag2 = vcov(overall_fit_lag2),
        overall_coef_lag6 = coef(overall_fit_lag6),
        overall_vcov_lag6 = vcov(overall_fit_lag6),
        basis_arglag = attr(temp_basis, "arglag"),
        qaic = fqaic(model, sub_model$deaths)
      )
    },
    error = function(e) NULL
  )

  fit
}

score_candidates <- function() {
  qaic_rows <- vector("list", nrow(candidate_defs))

  for (i in seq_len(nrow(candidate_defs))) {
    candidate <- candidate_defs[i, ]
    dat <- prepare_input(candidate$temp_source)
    district_list <- split(dat, dat$district)
    model_dates <- dat$date[dat$month %in% model_months]
    df_total <- round(8 * as.numeric(max(model_dates) - min(model_dates) + 1) / 365.25)

    district_scores <- lapply(district_list, fit_district_model, hw_var = candidate$hw_var, df_total = df_total)
    qaic_vals <- vapply(district_scores, function(x) if (is.null(x)) NA_real_ else x$qaic, numeric(1))

    qaic_rows[[i]] <- data.frame(
      candidate_id = candidate$candidate_id,
      temp_source = candidate$temp_source,
      heatwave_name = candidate$hw_var,
      total_qaic = sum(qaic_vals, na.rm = TRUE),
      mean_qaic = mean(qaic_vals, na.rm = TRUE),
      n_district = sum(!is.na(qaic_vals))
    )
  }

  bind_rows(qaic_rows) %>%
    arrange(total_qaic)
}

run_zone_meta <- function(dat, hw_var, zone_name) {
  dat_zone <- dat %>%
    filter(zone == zone_name)

  district_list <- split(dat_zone, dat_zone$district)
  model_dates <- dat_zone$date[dat_zone$month %in% model_months]
  df_total <- round(8 * as.numeric(max(model_dates) - min(model_dates) + 1) / 365.25)

  fit_list <- lapply(district_list, fit_district_model, hw_var = hw_var, df_total = df_total)
  district_id <- names(district_list)

  lag_keep <- vapply(fit_list, function(x) !is.null(x), logical(1))
  lag_meta <- district_profile %>%
    filter(district %in% district_id[lag_keep]) %>%
    arrange(match(district, district_id[lag_keep]))

  if (sum(lag_keep) < 2) {
    lag_plot <- data.frame(
      lag = xlag,
      rr = NA_real_,
      low = NA_real_,
      high = NA_real_,
      zone = zone_name
    )
  } else {
    coef_mat <- do.call(rbind, lapply(fit_list[lag_keep], function(x) x$lag_coef))
    vcov_list <- lapply(fit_list[lag_keep], function(x) x$lag_vcov)
    basis_arglag <- fit_list[[which(lag_keep)[1]]]$basis_arglag

    mv_fit <- mvmeta(
      coef_mat ~ mean_tmean + range_tmean + Total.Population,
      vcov_list,
      data = lag_meta,
      method = "reml"
    )

    info_pred <- data.frame(
      mean_tmean = mean(lag_meta$mean_tmean),
      range_tmean = mean(lag_meta$range_tmean),
      Total.Population = mean(lag_meta$Total.Population)
    )

    mv_pred <- predict(mv_fit, info_pred, vcov = TRUE, format = "list")
    blag <- do.call("onebasis", c(list(x = xlag), basis_arglag))
    lag_pred <- crosspred(
      blag,
      coef = mv_pred$fit,
      vcov = mv_pred$vcov,
      model.link = "log",
      at = xlag
    )

    lag_plot <- data.frame(
      lag = xlag,
      rr = as.numeric(lag_pred$matRRfit[, 1]),
      low = as.numeric(lag_pred$matRRlow[, 1]),
      high = as.numeric(lag_pred$matRRhigh[, 1]),
      zone = zone_name
    )
  }

  extract_overall <- function(coef_name, vcov_name, lag_label) {
    overall_keep <- vapply(
      fit_list,
      function(x) !is.null(x) && !is.null(x[[vcov_name]]),
      logical(1)
    )

    overall_meta <- district_profile %>%
      filter(district %in% district_id[overall_keep]) %>%
      arrange(match(district, district_id[overall_keep]))

    if (sum(overall_keep) < 2) {
      return(data.frame(
        zone = zone_name,
        lag_window = lag_label,
        rr = NA_real_,
        low = NA_real_,
        high = NA_real_,
        n_district = sum(overall_keep)
      ))
    }

    coef_overall <- do.call(rbind, lapply(fit_list[overall_keep], function(x) x[[coef_name]]))
    vcov_overall <- lapply(fit_list[overall_keep], function(x) x[[vcov_name]])

    mv_overall <- mvmeta(
      coef_overall ~ mean_tmean + range_tmean + Total.Population,
      vcov_overall,
      data = overall_meta,
      method = "reml"
    )

    info_pred_overall <- data.frame(
      mean_tmean = mean(overall_meta$mean_tmean),
      range_tmean = mean(overall_meta$range_tmean),
      Total.Population = mean(overall_meta$Total.Population)
    )

    mv_pred_overall <- predict(mv_overall, info_pred_overall, vcov = TRUE, format = "list")
    fit_val <- as.numeric(mv_pred_overall$fit)
    se_val <- sqrt(diag(mv_pred_overall$vcov))

    data.frame(
      zone = zone_name,
      lag_window = lag_label,
      rr = exp(fit_val),
      low = exp(fit_val - 1.96 * se_val),
      high = exp(fit_val + 1.96 * se_val),
      n_district = sum(overall_keep)
    )
  }

  cumulative_dat <- bind_rows(
    extract_overall("overall_coef_lag2", "overall_vcov_lag2", "lag2"),
    extract_overall("overall_coef_lag6", "overall_vcov_lag6", "lag6")
  )

  list(
    lag_plot = lag_plot,
    cumulative = cumulative_dat
  )
}

format_rr_ci <- function(rr, low, high) {
  if (any(is.na(c(rr, low, high)))) {
    return("NA")
  }
  paste0(
    formatC(rr, digits = 3, format = "f"),
    " (",
    formatC(low, digits = 3, format = "f"),
    ", ",
    formatC(high, digits = 3, format = "f"),
    ")"
  )
}

make_cumulative_forest <- function(cumulative_dat, file_name) {
  zone_order <- c("Northwest Zone", "Southwest/South Zone", "Central Zone", "East Zone")

  forest_dat <- cumulative_dat %>%
    mutate(zone = factor(zone, levels = zone_order)) %>%
    arrange(zone, lag_window) %>%
    mutate(
      zone_lag = paste(zone, lag_window, sep = " - "),
      rr_label = vapply(seq_len(n()), function(i) format_rr_ci(rr[i], low[i], high[i]), character(1)),
      ci_space = strrep(" ", 20)
    )

  table_dat <- forest_dat %>%
    select(
      `Zone / Lag` = zone_lag,
      `RR (95% CI)` = rr_label,
      ci_space
    )

  x_range <- range(c(forest_dat$low, forest_dat$high), na.rm = TRUE)
  x_pad <- max(0.02, diff(x_range) * 0.15)
  x_lim <- c(x_range[1] - x_pad, x_range[2] + x_pad)
  x_ticks <- pretty(x_lim, n = 4)
  x_ticks <- x_ticks[x_ticks >= x_lim[1] & x_ticks <= x_lim[2]]

  tm <- forest_theme(
    base_size = 10,
    ci_pch = 15,
    ci_col = "black",
    ci_fill = "#AD002AE5",
    ci_lty = 1,
    ci_lwd = 1.6,
    ci_Theight = 0.2
  )

  p_forest <- forest(
    table_dat,
    est = forest_dat$rr,
    lower = forest_dat$low,
    upper = forest_dat$high,
    ci_column = 3,
    ref_line = 1,
    xlim = x_lim,
    ticks_at = x_ticks,
    xlab = "Cumulative relative risk",
    theme = tm
  )

  p_forest <- add_border(p_forest, part = "header")

  png(
    filename = file.path(output_dir, file_name),
    width = 3000,
    height = 2200,
    res = 300
  )
  grid::grid.newpage()
  grid::grid.draw(p_forest)
  dev.off()
}

qaic_summary <- score_candidates()
best_candidate <- qaic_summary[1, ]

write.csv(
  qaic_summary,
  file.path(output_dir, "qaic_heatwave_candidates_4_6m.csv"),
  row.names = FALSE
)

write.csv(
  best_candidate,
  file.path(output_dir, "best_heatwave_definition_4_6m.csv"),
  row.names = FALSE
)

best_data <- prepare_input(best_candidate$temp_source)
zone_order <- c("Northwest Zone", "Southwest/South Zone", "Central Zone", "East Zone")

zone_results <- lapply(zone_order, function(zone_name) {
  run_zone_meta(best_data, best_candidate$heatwave_name, zone_name)
})
names(zone_results) <- zone_order

lag_plot_dat <- bind_rows(lapply(zone_results, `[[`, "lag_plot")) %>%
  mutate(zone = factor(zone, levels = zone_order))

cumulative_dat <- bind_rows(lapply(zone_results, `[[`, "cumulative")) %>%
  mutate(zone = factor(zone, levels = zone_order))

p_lag <- ggplot(lag_plot_dat, aes(x = lag, y = rr)) +
  geom_hline(yintercept = 1, linetype = 2, color = "grey45") +
  geom_ribbon(aes(ymin = low, ymax = high), fill = "grey80", alpha = 0.8) +
  geom_line(color = "#AD002A", linewidth = 0.8) +
  facet_wrap(~ zone, ncol = 2) +
  scale_x_continuous(breaks = xlag) +
  labs(
    x = "Lag (day)",
    y = "Relative risk",
    title = paste0("Regional lag pattern: ", best_candidate$candidate_id)
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_rect(fill = "grey95"),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(output_dir, "regional_lag_pattern_best_heatwave_4_6m.png"),
  p_lag,
  width = 12,
  height = 9,
  dpi = 300
)

write.csv(
  cumulative_dat,
  file.path(output_dir, "regional_cumulative_effects_best_heatwave_4_6m.csv"),
  row.names = FALSE
)

make_cumulative_forest(
  cumulative_dat %>% filter(lag_window == "lag2"),
  "regional_cumulative_effects_lag2_best_heatwave_4_6m.png"
)

make_cumulative_forest(
  cumulative_dat %>% filter(lag_window == "lag6"),
  "regional_cumulative_effects_lag6_best_heatwave_4_6m.png"
)
