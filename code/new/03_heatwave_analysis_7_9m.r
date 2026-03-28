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

threshold_labels <- c("90", "92.5", "95", "97.5")
duration_labels <- c(2, 3)
xlag <- 0:6
lagday <- 6
arglag <- list(fun = "ns", knots = logknots(0:6, df = 3))
argvar <- list(fun = "lin")

run_hw_analysis <- function(input_file, temp_var, figure_name, model_months = 7:9,
                            cumulative_csv_name = NULL) {
  dat_merged <- readRDS(file.path(input_dir, input_file)) %>%
    mutate(
      year = year(date),
      month = month(date)
    )

  model_dates <- dat_merged$date[dat_merged$month %in% model_months]
  district_list <- split(dat_merged, dat_merged$district)
  nyears <- as.numeric(max(model_dates) - min(model_dates) + 1) / 365.25
  df_total <- round(8 * nyears)

  plot_list <- vector("list", length(threshold_labels) * length(duration_labels))
  cumulative_list <- vector("list", length(threshold_labels) * length(duration_labels))
  list_index <- 0

  for (threshold_label in threshold_labels) {
    for (duration_rule in duration_labels) {
      hw_var <- paste0("HWD", duration_rule, "_T", threshold_label)

      coef_mat <- matrix(NA_real_, nrow = length(district_list), ncol = 3)
      vcov_list <- vector("list", length(district_list))
      coef_overall <- matrix(NA_real_, nrow = length(district_list), ncol = 1)
      vcov_overall <- vector("list", length(district_list))
      district_id <- names(district_list)
      basis_arglag <- NULL

      for (i in seq_along(district_list)) {
        sub <- district_list[[i]]
        sub_model <- sub %>%
          filter(month %in% model_months)

        if (length(unique(sub_model[[hw_var]])) < 2) {
          next
        }

        temp_basis <- crossbasis(
          sub[[hw_var]],
          lag = c(0, lagday),
          argvar = argvar,
          arglag = arglag
        )

        fit_ok <- tryCatch(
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
            overall_fit <- crossreduce(
              temp_basis,
              model,
              type = "overall",
              value = 1,
              cen = 0,
              lag = c(0, 2)
            )

            coef_mat[i, ] <- coef(lag_fit)
            vcov_list[[i]] <- vcov(lag_fit)
            coef_overall[i, ] <- coef(overall_fit)
            vcov_overall[[i]] <- vcov(overall_fit)
            basis_arglag <- attr(temp_basis, "arglag")
            TRUE
          },
          error = function(e) FALSE
        )

        if (!fit_ok) {
          next
        }
      }

      keep <- complete.cases(coef_mat) & vapply(vcov_list, function(x) !is.null(x), logical(1))
      keep_overall <- complete.cases(coef_overall) & vapply(vcov_overall, function(x) !is.null(x), logical(1))
      coef_mat <- coef_mat[keep, , drop = FALSE]
      vcov_list <- vcov_list[keep]
      coef_overall <- coef_overall[keep_overall, , drop = FALSE]
      vcov_overall <- vcov_overall[keep_overall]
      district_meta <- district_profile %>%
        filter(district %in% district_id[keep]) %>%
        arrange(match(district, district_id[keep]))
      district_meta_overall <- district_profile %>%
        filter(district %in% district_id[keep_overall]) %>%
        arrange(match(district, district_id[keep_overall]))

      if (nrow(coef_overall) < 2) {
        cumulative_list[[list_index + 1]] <- data.frame(
          heatwave_name = hw_var,
          threshold = paste0("T", threshold_label),
          duration = paste0("D", duration_rule),
          cum_rr_lag2 = NA_real_,
          cum_low_lag2 = NA_real_,
          cum_high_lag2 = NA_real_,
          n_district = nrow(district_meta_overall)
        )
      } else {
        mv_overall <- mvmeta(
          coef_overall ~ mean_tmean + range_tmean + Total.Population,
          vcov_overall,
          data = district_meta_overall,
          method = "reml"
        )
        info_pred_overall <- data.frame(
          mean_tmean = mean(district_meta_overall$mean_tmean),
          range_tmean = mean(district_meta_overall$range_tmean),
          Total.Population = mean(district_meta_overall$Total.Population)
        )
        mv_pred_overall <- predict(mv_overall, info_pred_overall, vcov = TRUE, format = "list")
        cumulative_list[[list_index + 1]] <- data.frame(
          heatwave_name = hw_var,
          threshold = paste0("T", threshold_label),
          duration = paste0("D", duration_rule),
          cum_rr_lag2 = exp(as.numeric(mv_pred_overall$fit)),
          cum_low_lag2 = exp(as.numeric(mv_pred_overall$fit - 1.96 * sqrt(diag(mv_pred_overall$vcov)))),
          cum_high_lag2 = exp(as.numeric(mv_pred_overall$fit + 1.96 * sqrt(diag(mv_pred_overall$vcov)))),
          n_district = nrow(district_meta_overall)
        )
      }

      if (nrow(coef_mat) < 2 || is.null(basis_arglag)) {
        list_index <- list_index + 1
        plot_list[[list_index]] <- data.frame(
          lag = xlag,
          rr = NA_real_,
          low = NA_real_,
          high = NA_real_,
          threshold = paste0("T", threshold_label),
          duration = paste0("D", duration_rule)
        )
        next
      }

      mv_fit <- mvmeta(
        coef_mat ~ mean_tmean + range_tmean + Total.Population,
        vcov_list,
        data = district_meta,
        method = "reml"
      )

      info_pred <- data.frame(
        mean_tmean = mean(district_meta$mean_tmean),
        range_tmean = mean(district_meta$range_tmean),
        Total.Population = mean(district_meta$Total.Population)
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

      list_index <- list_index + 1
      plot_list[[list_index]] <- data.frame(
        lag = xlag,
        rr = as.numeric(lag_pred$matRRfit[, 1]),
        low = as.numeric(lag_pred$matRRlow[, 1]),
        high = as.numeric(lag_pred$matRRhigh[, 1]),
        threshold = paste0("T", threshold_label),
        duration = paste0("D", duration_rule)
      )
    }
  }

  plot_dat <- bind_rows(plot_list) %>%
    mutate(
      threshold = factor(threshold, levels = paste0("T", threshold_labels)),
      duration = factor(duration, levels = paste0("D", duration_labels))
    )

  cumulative_dat <- bind_rows(cumulative_list) %>%
    mutate(
      threshold = factor(threshold, levels = paste0("T", threshold_labels)),
      duration = factor(duration, levels = paste0("D", duration_labels))
    ) %>%
    arrange(threshold, duration)

  p <- ggplot(plot_dat, aes(x = lag, y = rr)) +
    geom_hline(yintercept = 1, linetype = 2, color = "grey45") +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "grey80", alpha = 0.8) +
    geom_line(color = "#AD002A", linewidth = 0.8) +
    facet_grid(threshold ~ duration) +
    scale_x_continuous(breaks = xlag) +
    labs(
      x = "Lag (day)",
      y = "Relative risk",
      title = paste0("Heatwave-mortality lag pattern: ", temp_var, " (7-9 months)")
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.background = element_rect(fill = "grey95"),
      panel.grid.minor = element_blank()
    )

  ggsave(
    filename = file.path(output_dir, figure_name),
    plot = p,
    width = 10,
    height = 14,
    dpi = 300
  )

  write.csv(
    cumulative_dat,
    file.path(
      output_dir,
      ifelse(is.null(cumulative_csv_name),
             paste0("cumulative_effects_", temp_var, "(7_9m).csv"),
             cumulative_csv_name)
    ),
    row.names = FALSE
  )

  cumulative_dat
}

format_rr_ci <- function(rr, low, high) {
  paste0(
    formatC(rr, digits = 3, format = "f"),
    " (",
    formatC(low, digits = 3, format = "f"),
    ", ",
    formatC(high, digits = 3, format = "f"),
    ")"
  )
}

make_cumulative_forest <- function(tmean_dat, tmax_dat, file_name) {
  heatwave_order <- c(
    "HWD2_T90", "HWD2_T92.5", "HWD2_T95", "HWD2_T97.5",
    "HWD3_T90", "HWD3_T92.5", "HWD3_T95", "HWD3_T97.5"
  )

  forest_dat <- tmean_dat %>%
    select(
      heatwave_name,
      tmean_rr = cum_rr_lag2,
      tmean_low = cum_low_lag2,
      tmean_high = cum_high_lag2
    ) %>%
    full_join(
      tmax_dat %>%
        select(
          heatwave_name,
          tmax_rr = cum_rr_lag2,
          tmax_low = cum_low_lag2,
          tmax_high = cum_high_lag2
        ),
      by = "heatwave_name"
    ) %>%
    mutate(heatwave_name = factor(heatwave_name, levels = heatwave_order)) %>%
    arrange(heatwave_name) %>%
    mutate(
      heatwave_name = as.character(heatwave_name),
      tmean_label = format_rr_ci(tmean_rr, tmean_low, tmean_high),
      tmax_label = format_rr_ci(tmax_rr, tmax_low, tmax_high),
      tmean_ci = strrep(" ", 20),
      tmax_ci = strrep(" ", 20)
    )

  table_dat <- forest_dat %>%
    select(
      Heatwave = heatwave_name,
      `Tmean RR (95% CI)` = tmean_label,
      tmean_ci,
      `Tmax RR (95% CI)` = tmax_label,
      tmax_ci
    )

  all_low <- c(forest_dat$tmean_low, forest_dat$tmax_low)
  all_high <- c(forest_dat$tmean_high, forest_dat$tmax_high)
  x_range <- range(c(all_low, all_high), na.rm = TRUE)
  x_pad <- max(0.01, diff(x_range) * 0.15)
  x_lim <- c(x_range[1] - x_pad, x_range[2] + x_pad)
  x_ticks <- pretty(x_lim, n = 4)
  x_ticks <- x_ticks[x_ticks >= x_lim[1] & x_ticks <= x_lim[2]]

  tm <- forest_theme(
    base_size = 10,
    ci_pch = c(15, 15),
    ci_col = c("black", "black"),
    ci_fill = c("#56B4E9", "#AD002AE5"),
    ci_lty = 1,
    ci_lwd = 1.6,
    ci_Theight = 0.2,
    refline_lwd = c(1, 1),
    refline_lty = c("dashed", "dashed"),
    refline_col = c("#1B1919E5", "#1B1919E5"),
    legend_value = c("tmean", "tmax")
  )

  p_forest <- forest(
    table_dat,
    est = list(forest_dat$tmean_rr, forest_dat$tmax_rr),
    lower = list(forest_dat$tmean_low, forest_dat$tmax_low),
    upper = list(forest_dat$tmean_high, forest_dat$tmax_high),
    ci_column = c(3, 5),
    ref_line = c(1, 1),
    xlim = list(x_lim, x_lim),
    ticks_at = list(x_ticks, x_ticks),
    xlab = list("Cumulative RR to lag 2 (tmean)", "Cumulative RR to lag 2 (tmax)"),
    theme = tm
  )

  p_forest <- add_border(p_forest, part = "header")

  png(
    filename = file.path(output_dir, file_name),
    width = 3600,
    height = 2200,
    res = 300
  )
  grid::grid.newpage()
  grid::grid.draw(p_forest)
  dev.off()
}

tmax_cumulative <- run_hw_analysis(
  input_file = "timeseirse_death_bydistrict_hw_tmax.rds",
  temp_var = "tmax",
  figure_name = "lag_pattern_hw_tmax(7_9m).png",
  model_months = 7:9,
  cumulative_csv_name = "cumulative_effects_tmax(7_9m).csv"
)

tmean_cumulative <- run_hw_analysis(
  input_file = "timeseirse_death_bydistrict_hw_tmean.rds",
  temp_var = "tmean",
  figure_name = "lag_pattern_hw_tmean(7_9m).png",
  model_months = 7:9,
  cumulative_csv_name = "cumulative_effects_tmean(7_9m).csv"
)

make_cumulative_forest(
  tmean_dat = tmean_cumulative,
  tmax_dat = tmax_cumulative,
  file_name = "cumulative_effects_forest(7_9m).png"
)
