library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(lubridate)
library(data.table)
library(ggplot2)
library(scales)
path <- "/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/Indoor death facility wise aggregated data 2020-2024.xlsx"

sheets <- excel_sheets(path)

clean_one_sheet <- function(sh){
  x <- read_excel(path, sheet = sh)
  
  # 识别所有死亡列（列名形如 "Indoor Death 2020-01-01"）
  death_cols <- names(x)[str_detect(names(x), "^Indoor Death\\s\\d{4}-\\d{2}-\\d{2}$")]
  
  x_long <- x %>%
    pivot_longer(cols = all_of(death_cols),
                 names_to = "date",
                 values_to = "deaths") %>%
    mutate(
      date = as.Date(str_remove(date, "^Indoor Death\\s+")),
      deaths = as.numeric(deaths),
      deaths = if_else(is.na(deaths), 0, deaths)  # ⚠️先当作0；如果你怀疑NA=缺报，可改为NA
    ) %>%
    group_by(District, date) %>%
    summarise(deaths = sum(deaths, na.rm = TRUE), .groups = "drop") %>%
    rename(district = District)
  
  x_long
}

mort_list <- lapply(sheets, clean_one_sheet)
mort_daily_district <- bind_rows(mort_list) %>%
  arrange(district, date)

#check
xx<-mort_list[[1]]
unique(xx$district)

xx1 <- xx %>%
  filter(str_ends(district, "District"))
uniqueN(xx1$district)
##########

#合并医院
units <- mort_daily_district %>%
  distinct(unit = district) %>%
  arrange(unit)

mapping <- units %>%
  mutate(
    # 1) 先判定 national
    unit_type = case_when(
      str_detect(unit, "^National Institute") ~ "national",
      str_ends(unit, " District") ~ "district",
      str_detect(unit,
                 "Medical College Hospital|Infectious Disease Hospital|Divisional Police Hospital|Shishu Hospital"
      ) ~ "hospital",
      TRUE ~ "needs_review"
    ),
    
    # 2) 提取 district（仅对 hospital）
    district_target = case_when(
      unit_type == "district" ~ unit,
      
      unit_type == "hospital" ~ {
        # 从名字中抓取 district（假设 district 在前）
        tmp <- str_remove(unit,
                          "( Medical College Hospital.*|
            Infectious Disease Hospital.*|
            Divisional Police Hospital.*|
            Shishu Hospital.*)$"
        )
        ifelse(tmp != unit, paste0(tmp, " District"), NA_character_)
      },
      
      TRUE ~ NA_character_
    ),
    
    # 3) 如果 hospital 但没成功提取 → needs_review
    unit_type = if_else(
      unit_type == "hospital" & is.na(district_target),
      "needs_review",
      unit_type
    )
  )


needs_review <- mapping  %>%
  filter(unit_type == "needs_review")

needs_review$unit
write.csv(mapping,"/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/district.csv")
mapping<-read.csv("/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/district.csv")
mapping<-mapping[,-4]

# 原始 long mortality 表（facility × date × deaths）
mort_long <- mort_daily_district  # 这是你前面整理出来的 daily pivot 表

# 1. 合并 facility → district_clean
mort2 <- mort_long %>%
  left_join(mapping, by = c("district" = "unit"))

# 2. 检查有没有 NA（映射失败的）
missing_map <- mort2 %>% filter(is.na(district_target)) %>% distinct(district)
if(nrow(missing_map)) {
  print("下列 facility 尚未完全映射，请检查：")
  print(missing_map)
  stop("需要先补齐 mapping")
}

# 3. 过滤掉 national 类型
mort2<- mort2 %>%
  rename(ori_region = district) %>%
  mutate(district = district_target) %>%
  filter(unit_type != "national") %>%
  select(-district_target)
mort2<-mort2[,-c(4)]

# 4. 按 district × date 汇总
mort_district_daily <- mort2 %>%
  group_by(district, date) %>%
  summarise(deaths = sum(deaths, na.rm = TRUE), .groups = "drop") %>%
  arrange(district, date)

#
length(unique(mort_district_daily$district))#Mugda是Dhaka District的一个下级，把mugda并回Dhaka District

mort2 <- mort2 %>%
  mutate(
    district = if_else(
      district == "Mugda District",
      "Dhaka District",
      district
    )
  )

mort_district_daily <- mort2 %>%
  group_by(district, date) %>%
  summarise(deaths = sum(deaths, na.rm = TRUE), .groups = "drop")%>%
  arrange(district, date)

n_distinct(mort_district_daily$district)
saveRDS(mort_district_daily,"/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/timeseirse_death_bydistrict.rds")

# plotting overall trend
nat_daily <- mort_district_daily %>%
  group_by(date) %>%
  summarise(deaths = sum(deaths), .groups = "drop")

p1<-ggplot(nat_daily, aes(date, deaths)) +
  geom_line(color = "firebrick", linewidth = 0.6) +
  scale_x_date(
    date_breaks = "3 months",   # 每 3 个月一个刻度
    date_labels = "%Y-%m"       # 显示为 年-月
  ) +
  labs(
    x = "Date",
    y = "Daily deaths",
    title = "Daily all-cause deaths in Bangladesh"
  ) +
  theme_minimal()
ggsave("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/overall_death.png",  p1,  width = 12, height = 8, dpi = 300)

library(geodata)
bgd_adm2 <- gadm(country = "BGD", level = 2, path = tempdir())
mort_mean <- mort_district_daily %>%
  group_by(district) %>%
  summarise(
    mean_daily_deaths = mean(deaths, na.rm = TRUE),
    .groups = "drop"
  )
library(sf)

bgd_adm2_sf <- st_as_sf(bgd_adm2)
names(bgd_adm2_sf)
unique(bgd_adm2_sf$NAME_2)
unique(mort_mean$district)
bgd_adm2_sf2 <- bgd_adm2_sf %>%
  mutate(
    district_raw = NAME_2,
    district = str_to_title(district_raw),
    district = str_replace_all(district, "Cox'S", "Coxs"),
    district = str_replace_all(district, "[^A-Za-z ]", " "),  # 去掉标点
    district = str_squish(district)
  )
name_dict <- c(
  "Barisal"       = "Barishal District",
  "Chittagong"    = "Chattogram District",
  "Comilla"       = "Cumilla District",
  "Bogra"         = "Bogura District",
  "Brahamanbaria" = "Brahmanbaria District",
  "Jessore"       = "Jashore District",
  "Nawabganj"     = "Chapai Nababganj District",
  "Maulvibazar"   = "Maulavi Bazar District",
  "Narsingdi"     = "Narshingdi District",
  "Lakshmipur"    = "Laksmipur District",
  "Coxs Bazar"    = "Coxs Bazar District"  # 统一加后缀
)
bgd_adm2_sf2 <- bgd_adm2_sf2 %>%
  mutate(
    district = if_else(district %in% names(name_dict),
                       name_dict[district],
                       paste0(district, " District"))
  )
map_names  <- sort(unique(bgd_adm2_sf2$district))
mort_names <- sort(unique(mort_mean$district))

setdiff(mort_names, map_names)  # mortality 有但 map 没有
setdiff(map_names, mort_names)  # map 有但 mortality 没有
bgd_adm2_sf2 <- bgd_adm2_sf2 %>%
  mutate(
    district = recode(
      district,
      "Cox s Bazar District" = "Coxs Bazar District",
      "Jhenaidah District"   = "Jhenaidaha District",
      "Kushtia District"     = "Kustia District",
      "Netrakona District"   = "Netrokona District"
    )
  )
bgd_map <- bgd_adm2_sf2 %>%
  left_join(mort_mean, by = "district")

p2<-ggplot(bgd_map) +
  geom_sf(aes(fill = mean_daily_deaths), color = NA) +
  scale_fill_distiller(
    palette = "YlGnBu",
    direction = 1,
    trans = "log1p",
    name = "Mean daily deaths"
  ) +
  labs(
    title = "Average daily all-cause mortality by district",
    subtitle = "Bangladesh"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )
#ggsave("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/district_daily_death.png",  p2,  width = 10, height = 8, dpi = 300)

######mortality rate
census<-read.csv("/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/cencus_in_2022.csv")
colnames(census)[1]<-"district"
census2 <- census %>%
  mutate(
    district = recode(
      district,
      "Jhalokathi"      = "Jhalokati District",
      "Cox's Bazar"     = "Coxs Bazar District",
      "Khagrachari"     = "Khagrachhari District",
      "Narsingdi"       = "Narshingdi District",
      "Chapainawabganj" = "Chapai Nababganj District",
      "Moulvibazar"     = "Maulavi Bazar District",
      "Lakshmipur"     = "Laksmipur District",
      "Kushtia"         = "Kustia District",
      "Jhenaidah"       = "Jhenaidaha District"
    ),
    district = if_else(
      !str_ends(district, "District"),
      paste0(district, " District"),
      district
    )
  )

mort_rate <- mort_district_daily %>%
  group_by(district) %>%
  summarise(
    mean_daily_deaths = mean(deaths, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(census2 %>% select(district, Total.Population), by = "district") %>%
  mutate(
    annual_deaths = mean_daily_deaths * 365.25,
    mort_rate_per100k = annual_deaths / Total.Population * 1e5
  )

bgd_rate_map <- bgd_adm2_sf2 %>%
  left_join(mort_rate, by = "district")

p3<-ggplot(bgd_rate_map) +
  geom_sf(aes(fill = mort_rate_per100k), color = NA) +
  scale_fill_distiller(
    palette = "YlGnBu",
    direction = 1,
    trans = "log10",
    name = "Annual deaths\nper 100,000"
  ) +
  
  labs(
    title = "Average annual mortality rate by district",
    subtitle = "Using 2022 census population as baseline"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )

#total death
mort_total <- mort_district_daily %>%
  group_by(district) %>%
  summarise(
    total_deaths = sum(deaths, na.rm = TRUE),
    .groups = "drop"
  )
bgd_total_map <- bgd_adm2_sf2 %>%
  left_join(mort_total, by = "district")

p4<-ggplot(bgd_total_map) +
  geom_sf(aes(fill = total_deaths), color = NA) +
  scale_fill_distiller(
    palette = "YlGnBu",
    direction = 1,
    trans = "log10",
    labels = comma
  ) +
  labs(
    title = "Total all-cause deaths by district",
    subtitle = "Cumulative over the study period"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )
write.csv(mort_rate,"/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/annual_death_rate.csv")


library(patchwork)
p_all <-  p2 / p3/p4
ggsave(
  "/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/district_daily_death.png",
  p_all,
  width = 10,
  height = 15,   # 3 个图，建议高度加大
  dpi = 300
)



# 1) 先算全国日死亡 + 全国日温度
nat_ts <- dat_merged %>%
  group_by(date) %>%
  summarise(
    deaths = sum(deaths, na.rm = TRUE),
    tmean  = mean(tmean,  na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    deaths_z = scale(deaths)[,1],
    tmean_z  = scale(tmean)[,1]
  )

# 2) 画叠加图
p1<-ggplot(nat_ts, aes(x = date)) +
  geom_line(aes(y = deaths_z, color = "Deaths"), linewidth = 0.6) +
  geom_line(aes(y = tmean_z,  color = "Temperature"), linewidth = 0.6) +
  scale_color_manual(
    values = c("Deaths" = "firebrick", "Temperature" = "steelblue")
  ) +
  labs(
    x = "Date",
    y = "Standardized value (z-score)",
    color = NULL,
    title = "Daily temperature and mortality trends in Bangladesh"
  ) +
  theme_minimal()

ggsave("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/daily_death_temp.png",  p1,  width = 10, height = 8, dpi = 300)

