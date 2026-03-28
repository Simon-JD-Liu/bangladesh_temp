library(dplyr)
library(lubridate)

root <- "/Users/jiangdong/Documents/research/jade_bangladesh_temp"
input_path <- file.path(root, "data/raw/death_data/timeseirse_death_bydistrict.rds")
output_dir <- file.path(root, "data/derived")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dat_merged <- readRDS(input_path) %>%
  arrange(district, date)

thresholds <- c(0.90, 0.925, 0.95, 0.975)
durations <- c(2, 3)

identify_heatwave <- function(temp, date, threshold_prob, min_duration) {
  in_warm_season <- month(date) %in% 4:9
  threshold_value <- quantile(temp[in_warm_season], probs = threshold_prob, na.rm = TRUE)

  hot_day <- as.integer(in_warm_season & !is.na(temp) & temp >= threshold_value)
  hot_run <- rle(hot_day)
  run_value <- ifelse(hot_run$values == 1 & hot_run$lengths >= min_duration, 1L, 0L)
  heatwave <- inverse.rle(list(lengths = hot_run$lengths, values = run_value))
  heatwave[!in_warm_season] <- 0L
  heatwave
}

add_heatwave_columns <- function(data, temp_var) {
  out <- data

  for (duration_rule in durations) {
    for (threshold_prob in thresholds) {
      threshold_label <- sub("\\.0$", "", format(threshold_prob * 100, nsmall = 1, trim = TRUE))
      hw_name <- paste0("HWD", duration_rule, "_T", threshold_label)

      out <- out %>%
        group_by(district) %>%
        mutate(
          !!hw_name := identify_heatwave(
            temp = .data[[temp_var]],
            date = date,
            threshold_prob = threshold_prob,
            min_duration = duration_rule
          )
        ) %>%
        ungroup()
    }
  }

  out
}

tmax_hw <- add_heatwave_columns(dat_merged, "tmax")
tmean_hw <- add_heatwave_columns(dat_merged, "tmean")

saveRDS(
  tmax_hw,
  file.path(output_dir, "timeseirse_death_bydistrict_hw_tmax.rds")
)

saveRDS(
  tmean_hw,
  file.path(output_dir, "timeseirse_death_bydistrict_hw_tmean.rds")
)
