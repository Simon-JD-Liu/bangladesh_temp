library(arrow)
library(dplyr)
library(data.table)
library(lubridate)
library(ggplot2)
data <- read_parquet("/Users/jiangdong/Library/CloudStorage/Dropbox/Jade Benjamin-Chung/r1/output/output_merged.pq")
str(data)
length(unique(data$ADM3_EN))


dt <- as.data.table(data)
# change date formate：factor -> Date
if (is.factor(dt$date)) dt[, date := as.Date(as.character(date))]
range(dt$date) #2015-01-01 to 2025-08-31

# how many sub-district
length(unique(dt$ADM3_PCODE))  # sub-district 544

head(dt[, .(ADM3_EN, ADM3_PCODE, date, tmin, tmean, tmax)])

# 2019-now
dt_2019 <- dt[date >= as.Date("2019-01-01")]

# 3) monthly-trend in whole country
nat_long <- melt(nat_month_ts[, .(ym, tmin, tmean, tmax)],
                 id.vars = "ym", variable.name = "var", value.name = "temp")
p1<-ggplot(nat_long, aes(ym, temp, color = var)) +
  geom_line() +
  labs(x = "Month", y = "Temperature (°C)",
       title = "Bangladesh monthly temperature (2019–present)") +
  scale_x_date(date_breaks = "3 months", date_labels = "%m")+
  theme_bw()

tiff("/Users/jiangdong/Documents/jade_bangladesh_temp/temp_trend/overall_temp.tiff", width = 1800, height = 600, units = "px", res = 300)
p1
dev.off()


# 5) match with mortality-----------------------------------
# if mortality have ADM3_PCODE + date, use join directly
merge_ready <- dt_2019[, .(ADM3_PCODE, ADM3_EN, ADM2_EN, ADM1_EN, date, tmin, tmean, tmax)]
saveRDS(merge_ready,"/Users/jiangdong/Documents/jade_bangladesh_temp/temp.rds")

####
library(sf)

# 
shp_path <- "/Users/jiangdong/Library/CloudStorage/Dropbox/Jade Benjamin-Chung/r1/data/bgd_admbnda_adm3_bbs_20201113.shp"
adm3 <- st_read(shp_path)
names(adm3)

# to summer season
dt_summer <- dt_2019[date >= as.Date("2019-01-01") & month(date) %in% 5:9]
summer_by_adm3 <- dt_summer[, .(
  tmin  = mean(tmin,  na.rm = TRUE),
  tmean = mean(tmean, na.rm = TRUE),
  tmax  = mean(tmax,  na.rm = TRUE)
), by = .(ADM3_PCODE, ADM3_EN, ADM2_EN, ADM1_EN)]

#
adm3 <- st_read(shp_path, quiet = TRUE)
# 
map_df <- left_join(adm3, summer_by_adm3, by = "ADM3_PCODE")

#
title_sub <- "May–Sep average, 2019–present"

p_min <- ggplot(map_df) +
  geom_sf(aes(fill = tmin), color = NA) +
  scale_fill_viridis_c(name = "Min °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Summer Min Temperature", subtitle = title_sub) +
  theme_void()

p_mean <- ggplot(map_df) +
  geom_sf(aes(fill = tmean), color = NA) +
  scale_fill_viridis_c(name = "Mean °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Summer Mean Temperature", subtitle = title_sub) +
  theme_void()

p_max <- ggplot(map_df) +
  geom_sf(aes(fill = tmax), color = NA) +
  scale_fill_viridis_c(name = "Max °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Summer Max Temperature", subtitle = title_sub) +
  theme_void()

ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/summer_tmin.png",  p_min,  width = 8, height = 8, dpi = 300)
ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/summer_tmean.png", p_mean, width = 8, height = 8, dpi = 300)
ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/summer_tmax.png",  p_max,  width = 8, height = 8, dpi = 300)

# to winter season
dt_summer <- dt_2019[ month(date) %in% c(1,2,12)]
summer_by_adm3 <- dt_summer[, .(
  tmin  = mean(tmin,  na.rm = TRUE),
  tmean = mean(tmean, na.rm = TRUE),
  tmax  = mean(tmax,  na.rm = TRUE)
), by = .(ADM3_PCODE, ADM3_EN, ADM2_EN, ADM1_EN)]

#adm3 <- st_read(shp_path, quiet = TRUE)
# 
map_df <- left_join(adm3, summer_by_adm3, by = "ADM3_PCODE")

#
title_sub <- "Dec–Feb average, 2019–present"

p_min <- ggplot(map_df) +
  geom_sf(aes(fill = tmin), color = NA) +
  scale_fill_viridis_c(name = "Min °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Winter Min Temperature", subtitle = title_sub) +
  theme_void()

p_mean <- ggplot(map_df) +
  geom_sf(aes(fill = tmean), color = NA) +
  scale_fill_viridis_c(name = "Mean °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Winter Mean Temperature", subtitle = title_sub) +
  theme_void()

p_max <- ggplot(map_df) +
  geom_sf(aes(fill = tmax), color = NA) +
  scale_fill_viridis_c(name = "Max °C", na.value = "grey90") +
  labs(title = "Bangladesh ADM3 – Winter Max Temperature", subtitle = title_sub) +
  theme_void()

ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/winter_tmin.png",  p_min,  width = 8, height = 8, dpi = 300)
ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/winter_tmean.png", p_mean, width = 8, height = 8, dpi = 300)
ggsave("/Users/jiangdong/Documents/jade_bangladesh_temp/winter_tmax.png",  p_max,  width = 8, height = 8, dpi = 300)