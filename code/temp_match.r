temp<-readRDS("/Users/jiangdong/Documents/research/jade_bangladesh_temp/temp.rds")
length(unique(temp$ADM2_EN))
range(temp$date)
temp2 <- temp %>%
  mutate(
    district = recode(
      ADM2_EN,
      "Barisal"       = "Barishal District",
      "Chittagong"    = "Chattogram District",
      "Comilla"       = "Cumilla District",
      "Bogra"         = "Bogura District",
      "Jessore"       = "Jashore District",
      "Nawabganj"     = "Chapai Nababganj District",
      "Maulvibazar"   = "Maulavi Bazar District",
      "Jhenaidah"     = "Jhenaidaha District",
      "Kushtia"       = "Kustia District",
      "Netrakona"     = "Netrokona District",
      "Cox's Bazar"   = "Coxs Bazar District",
      "Lakshmipur"   = "Laksmipur District",
      "Brahamanbaria" = "Brahmanbaria District",
      "Narsingdi"     = "Narshingdi District"
    ),
    district = if_else(
      !str_ends(district, "District"),
      paste0(district, " District"),
      district
    )
  )
str(temp2)

temp_adm2_daily <- temp2 %>%
  group_by(district, date) %>%
  summarise(
    tmin  = mean(tmin,  na.rm = TRUE),
    tmean = mean(tmean, na.rm = TRUE),
    tmax  = mean(tmax,  na.rm = TRUE),
    n_adm3 = n(),  # 可选：这个用于检查每个district每天汇入了多少ADM3
    .groups = "drop"
  ) %>%
  arrange(district, date)

mort<-readRDS("/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/timeseirse_death_bydistrict.rds")
range(mort$date)

dat_merged <- mort %>%
  left_join(temp_adm2_daily %>% select(district, date, tmin, tmean, tmax),
            by = c("district", "date"))

mean(is.na(dat_merged$tmean))
dat_merged$time <- as.integer(dat_merged$date - min(dat_merged$date)) + 1
dat_merged$dow  <- factor(format(dat_merged$date, "%u"), levels = 1:7)
saveRDS(dat_merged,"/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/timeseirse_death_bydistrict.rds")

