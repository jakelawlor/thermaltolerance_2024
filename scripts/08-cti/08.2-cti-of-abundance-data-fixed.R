# CTI Overall

# Note: this is a new version because the last version calculated CTI per plot,
# then avergaged those, which messed up weighting to some extent. Here, I'll 
# find average abundance of species overall(?), then calculate the total CTI



# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(lme4)
library(tidyr)
library(performance)
library(patchwork)
theme_set(ggthemes::theme_few())


# upload data --------------------------------------------------------------
# get raw cover data
cover <- readr::read_csv("data-processed/appledore-survey-data/cover_abundance_filtered.csv")
cover %>% glimpse()
cover <- cover %>% 
  select(organism, year, transect, level, replicate, percent_cover,pc_num) %>%
  filter(!is.na(pc_num))

# get STIs
therm <- readr::read_csv("data-processed/species-thermal-affinities/spp_thermal_affinities.csv")
therm %>% glimpse()

# get highly sampled quadrats
hs <- readr::read_csv("data-processed/cti-data/cti-data-highly-sampled.csv")
hs <- hs %>% distinct(year, transect, level)

# temp trends
temptrend <- readr::read_csv("data-processed/cti-data/temp-change-augment.csv")
tempmod <- readRDS("data-processed/cti-data/temp-change-model.rds")
tempmod %>% summary()

# count data
counts <- readr::read_csv("data-processed/appledore-survey-data/counts_abundance_filtered.csv")
counts %>% glimpse()
counts <- counts %>% 
  select(organism, year, transect, level, replicate, count, countnum) %>%
  filter(!is.na(countnum))


# process data ------------------------------------------------------------

# retain eligible sampling events and species
df_cover <- cover %>%
  
  # filter out zeros becuase they're likely incomplete and we'll fill them later
  filter(pc_num != 0) %>%

  # subset to HS quadrats
  inner_join(hs) %>%
  select(organism, year, transect, level, replicate, pc_num) %>%
  
  # fill in missing zeros
  complete(
    organism,
    nesting(year, transect, level, replicate),
    fill = list(pc_num = 0),
    explicit = FALSE
  ) %>%
  
  # remove species with no thermal traits
  left_join(
    therm %>%
      select(organism,
             mean_monthly_mean),
    by = "organism"
  ) %>%
  drop_na(mean_monthly_mean)
rm(cover)

# Average cover across replicates within transects
cover_transect <- df_cover %>%
  group_by(organism, year, transect, level) %>%
  summarise(
    abundance = mean(pc_num, na.rm = TRUE),
    .groups = "drop"
  )
rm(df_cover)

# Average cover across transects within tidal elevations
cover_height <- cover_transect %>%
  group_by(organism, year, level) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  )
rm(cover_transect)

# Average cover across tidal elevations within years
cover_island <- cover_height %>%
  group_by(organism, year) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    therm %>%
      select(organism,
             perc_monthly_min_05,
             mean_monthly_mean,
             perc_monthly_max_95),
    by = "organism"
  )
rm(cover_height)

# Calculate island-wide CTI
cover_sum <- cover_island %>%
  group_by(year) %>%
  summarise(
    cti = weighted.mean(mean_monthly_mean,
                        abundance, na.rm = TRUE),
    cti.max = weighted.mean(perc_monthly_max_95,
                            abundance, na.rm = TRUE),
    cti.min = weighted.mean(perc_monthly_min_05,
                            abundance, na.rm = TRUE),
    .groups = "drop"
  )




# repeat for count --------------------------------------------------------

# retain eligible sampling events and species
df_counts <- counts %>%
  filter(countnum != 0) %>%
  
  # subset to HS quadrats
  inner_join(hs) %>%
  select(organism, year, transect, level, replicate, countnum) %>%
  
  # fill in missing zeros
  complete(
    organism,
    nesting(year, transect, level, replicate),
    fill = list(countnum = 0),
    explicit = FALSE
  ) %>%
  
  # remove species with no thermal traits
  left_join(
    therm %>%
      select(organism,
             mean_monthly_mean),
    by = "organism"
  ) %>%
  drop_na(mean_monthly_mean)
rm(counts)

# Average cover across replicates within transects
counts_transect <- df_counts %>%
  group_by(organism, year, transect, level) %>%
  summarise(
    abundance = mean(countnum, na.rm = TRUE),
    .groups = "drop"
  )
rm(df_counts)

# Average cover across transects within tidal elevations
counts_height <- counts_transect %>%
  group_by(organism, year, level) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  )
rm(counts_transect)

# Average cover across tidal elevations within years
counts_island <- counts_height %>%
  group_by(organism, year) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    therm %>%
      select(organism,
             perc_monthly_min_05,
             mean_monthly_mean,
             perc_monthly_max_95),
    by = "organism"
  )
rm(counts_height)

# Calculate island-wide CTI
counts_sum <- counts_island %>%
  group_by(year) %>%
  summarise(
    cti = weighted.mean(mean_monthly_mean,
                        abundance, na.rm = TRUE),
    cti.max = weighted.mean(perc_monthly_max_95,
                            abundance, na.rm = TRUE),
    cti.min = weighted.mean(perc_monthly_min_05,
                            abundance, na.rm = TRUE),
    .groups = "drop"
  )
rm(counts_island)


# merge datasets ----------------------------------------------------------
merge <- counts_sum %>%
  mutate(data = "count") %>%
  rbind(cover_sum %>% mutate(data = "cover"))

merge %>%
  ggplot(aes(x = year, 
             y = cti,
             color = data)) +
  geom_smooth(method = "lm") +
  geom_point()



# model -------------------------------------------------------------------
df_merge_mod1 <- lm(data = merge,
                    cti ~ year)
#plot(df_merge_mod1)
summary(df_merge_mod1)
df_merge_mod2 <- lm(data = merge,
                    cti ~ year + data)
#plot(df_merge_mod1)
summary(df_merge_mod2)
df_merge_mod3 <- lm(data = merge,
                    cti ~ year * data)
#plot(df_merge_mod1)
summary(df_merge_mod3)

performance::compare_performance(df_merge_mod1,
                                 df_merge_mod2, 
                                 df_merge_mod3, rank = T)
summary(df_merge_mod2)


perf <- plot(check_model(df_merge_mod2))
perf[[5]] <- perf[[5]] + coord_cartesian(xlim = c(.5, 2.5), expand = F)
perf <- perf & labs(subtitle = NULL)
perf + ggview::canvas(12,8.5)
ggsave(perf, 
       filename = "outputs/cti/total_cti_assumptions.png",
       width = 12,
       height = 8.5)

merge %>% filter(is.na(df))

au <- broom::augment(df_merge_mod2,
                     merge,
                     interval = "confidence")

cti_abund <- au %>%
  ggplot(aes(x = year,
             y = cti,
             ymin = .lower,
             ymax = .upper,
             group = data,
             color = data, 
             fill = data
  )) +
  
  # first, add real temperature trend
  geom_ribbon(data = temptrend, inherit.aes =F,
              aes(x = year,  ymin = .lower, ymax = .upper),
              fill = "grey80", alpha = .3) +
  geom_line(data = temptrend,  inherit.aes = F,
            aes(x = year, y = .fitted),
            linetype = "dashed",
            alpha = .5) +
  
  # add CTI ribbons
  geom_ribbon(alpha = .5, 
              color = "transparent",
              show.legend = F) +
  geom_line(aes(y = .fitted),
            show.legend = F) +
  geom_point(aes(color = data)) +
  
  # scales
  scale_color_manual(values = c("cyan3","magenta3"),
                     breaks = c("cover","count"),
                     labels = c("Percent Cover Species","Density Species")) +
  scale_fill_manual(values = c("cyan","magenta3"),
                    breaks = c("cover","count"),
                    labels = c("Percent Cover Species","Density Species")) +
  scale_y_continuous(labels = ~paste0(.,"°")) +
  
  # fix legend
  theme(legend.position = "inside",
        legend.position.inside = c(.02,.98),
        legend.justification = c(0,1),
        legend.title = element_blank()) +
  
  # add model outputs
  annotate(geom = "text",
           x = 2023,
           y = 10.3,
           hjust = 1, 
           vjust = 0,
           label = paste0("Coefficient: ",
                          round(summary(df_merge_mod2)$coefficients["year","Estimate"]*10,2),
                          "°C/Decade\n",
                          "p ",
                          ifelse(summary(df_merge_mod2)$coefficients["year","Pr(>|t|)"] < 0.05,"< 0.05",summary(df_merge_mod2)$coefficients["year","Pr(>|t|)"]))) +
  coord_cartesian(xlim = c(1981, 2024),
                  ylim = c(10.25, 12.25),
                  expand = F) +
  labs(x = NULL,
       y = 'Community Thermal Index (°C)')


cti_abund + ggview::canvas(4.5,4)
saveRDS(cti_abund,
        file = "outputs/cti/cti_by_abundance_plot.rds")
ggsave(cti_abund,
       filename = "outputs/cti/cti_by_abundance_plot.png",
       width = 4.5, height = 4, unit = "in")


au %>% 
  filter(year %in% c(min(year),max(year))) 
