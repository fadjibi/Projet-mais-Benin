library(readr)
library(dplyr)

yields <- read_csv("data/processed/yields.csv")
rain   <- read_csv("data/processed/rain_daily.csv")

glimpse(yields)
glimpse(rain)

n_distinct(yields$cell_id)   # 54
n_distinct(rain$cell_id)     # 54
count(rain, cell_id) %>% distinct(n)   # 13149 pour tous

install.packages("lubridate")
library(lubridate)

indices <- rain %>%
  mutate(year = year(date), month = month(date)) %>%
  filter(month >= 5, month <= 10) %>%          # saison : mai à octobre
  group_by(cell_id, year) %>%
  summarise(
    rain_total     = sum(rain_mm),
    rain_flowering = sum(rain_mm[month %in% 7:8]),
    dry_spell_max  = {
      r <- rle(rain_mm < 1)
      max(c(0, r$lengths[r$values]))
    },
    .groups = "drop"
  )

summary(indices)

pertes <- yields %>%
  group_by(cell_id) %>%
  mutate(
    tendance = fitted(lm(yield ~ year)),   # droite de tendance par carré
    ecart    = (yield - tendance) / tendance,
    perte    = as.integer(ecart < -0.20)   # 1 = année de perte
  ) %>%
  ungroup()

donnees <- pertes %>%
  left_join(indices, by = c("cell_id", "year"))

table(donnees$perte)
summary(donnees)

modele <- glm(perte ~ rain_total + rain_flowering + dry_spell_max,
              data = donnees, family = binomial)

summary(modele)
exp(coef(modele))   # odds ratios


install.packages("lme4")

library(lme4)

# Variables centrées-réduites pour aider l'algorithme à converger
donnees <- donnees %>%
  mutate(
    total_s     = as.numeric(scale(rain_total)),
    flowering_s = as.numeric(scale(rain_flowering)),
    dry_s       = as.numeric(scale(dry_spell_max))
  )

modele_mixte <- glmer(perte ~ total_s + flowering_s + dry_s + (1 | year),
                      data = donnees, family = binomial)

summary(modele_mixte)
exp(fixef(modele_mixte))   # odds ratios
