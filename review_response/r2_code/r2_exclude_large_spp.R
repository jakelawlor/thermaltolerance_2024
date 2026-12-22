# script to model abundance change as a function of thermal affinity

# HIGHLY SAMPLED ONLY

# libraries ---------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(patchwork)
library(ggview)
library(grid)
theme_set(theme_bw())
#theme_update(panel.grid = element_blank())

# data --------------------------------------------------------------------
# upload full df for count species slopes
counts <- readRDS(
  here::here(
    "data-processed",
    "abundance-data",
    "abundance_change_slopes_counts_cattidalheight_HS.rds"
  )
) %>%
  select(-data, -pred)
range(counts$mean_monthly_mean)
range(counts$slope)
# upload the counts coefficients from tweedie models
counts_tweedie <- readRDS(
  here::here(
    "data-processed",
    "abundance-data",
    "abundance_change_slopes_counts_tweedie_cattidalheight_HS.rds"
  )
) %>%
  left_join(counts %>% select(organism, mean_monthly_mean)) %>%
  select(-data)

# find how many of counts and counts_tweedie have the same signs
counts %>% select(organism, slope) %>%
  left_join(counts_tweedie %>% select(organism, slope_tweedie)) %>%
  count(sign(slope) == sign(slope_tweedie))


# upload raw temperature values in the study area
temp <- read.csv(here::here(
  "data-processed",
  "appledore-island-env-data",
  "appledore_temps_1982_2023.csv"
))

gc()
gc()

(unique(counts$organism))

# remove "large" species from count
large_spp <- c(
  "Asterias rubens",	  #Common sea star	
  "Asterias forbesi",	  #Forbes sea star
  "Cancer borealis",	  #Jonah crab
  "Cancer irroratus",   # Atlantic rock crab 
  "Henricia sanguinolenta", # blood star
  "Carcinus maenas",	  #European green crab	
  "Strongylocentrotus droebachiensis",  #	Green sea urchin
  "Hemigrapsus sanguineus",  #	Asian shore crab	
  "Pagurus acadianus" # atlantic hermit crab
)

counts <- counts %>%
  mutate(large = ifelse(organism %in% large_spp, "large","not large"))


# make models of temp to get the model-predicted min and max
tempmax_mod_minmax <- broom::augment(lm(data=temp, max ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)
tempmean_mod_minmax <- broom::augment(lm(data=temp, mean ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)
tempmin_mod_minmax <- broom::augment(lm(data=temp, min ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)


# make annotation coords --------------------------------------------------
ann_y <- .28




# plot counts -------------------------------------------------------------
counts_mod <- lm(data = counts %>% 
                    filter(large == "not large") %>%
                   select(slope, mean_monthly_mean),
                 "slope ~ mean_monthly_mean")
summary(counts_mod)
counts_mod_perf <- performance::check_model(counts_mod)
#plot(counts_mod)

counts_mod_au <- broom::augment(counts_mod,
                                counts %>% filter(large == "not large"),
                                interval = "prediction")

counts_mod_au %>% glimpse()

# find coordinate limits
xlim <- c(min(c(counts$mean_monthly_mean),na.rm=T)-.85,
          max(c(counts$mean_monthly_mean), na.rm=T) + .4)
ylim <- c(-max(c(counts_mod_au$.upper),na.rm=T) - .02,
          max(c(counts_mod_au$.upper), na.rm=T)+.02)


counts_p_base <- counts_mod_au %>%
  distinct(organism, slope, slope_se, mean_monthly_mean, .upper, .lower, .fitted) %>%
  ggplot(aes(x = mean_monthly_mean,
             y = slope)) +
  annotate(geom = "rect",
           xmin = tempmean_mod_minmax[1],
           xmax  = tempmean_mod_minmax[2],
           # xmin = min(temp$mean),
           # xmax = max(temp$mean),
           ymin = -Inf,
           ymax = Inf,
           fill = "grey85",
           alpha = .5) +
  geom_vline(xintercept = tempmean_mod_minmax[1],
             linetype = "twodash",
             linewidth = .3,
             alpha = .7)+
  geom_vline(xintercept = tempmean_mod_minmax[2],
             linetype = "twodash",
             linewidth = .3,
             alpha = .7)+
  # annotate(geom = "rect",
  #          xmin = quantile(temp$mean,.25),
  #          xmax = quantile(temp$mean,.75),
  #          ymin = -Inf,
  #          ymax = Inf,
  #          fill = "grey80",
  #          alpha = .5) +
  geom_hline(yintercept = 0,
             linetype = "longdash") +
  geom_ribbon(aes(ymin = .lower,
                  ymax = .upper),
              fill = "cyan3",
              alpha = .4) +
  geom_line(aes(y = .fitted)) +
  # geom_segment(aes(y = slope + slope_se,
  #                  yend = slope - slope_se)) + 
  geom_point(shape = 21, 
             size = 3,
             fill = "cyan3") +
  # geom_point(data = . %>% filter(organism %in% shared_spp),
  #            aes(fill = organism),
  #            shape = 21,
  #            size = 3) +
  coord_cartesian(xlim = xlim + c(.2,-.2),
                  ylim = ylim + c(.02, -.02)) +
  scale_x_continuous(   
    breaks = scales::pretty_breaks(),
    labels = ~paste0(.,"°"))  +
  labs(x = "Thermal Affinity",
       y = "Coefficient of Abundance Change",
       title = "a) Density Species") +
  annotate(geom = "text",
           x = xlim[1],
           y = ann_y,
           label = paste(sprintf('\u2191'),"Increasing\n   Abundance") ,
           hjust = 0,
           vjust = 1,
           lineheight = .8) +
  annotate(geom = "text",
           x = xlim[1],
           y = -ann_y,
           label = paste(sprintf('\u2193'),"Decreasing\n   Abundance") ,
           hjust = 0,
           vjust = 0,
           lineheight = .8) +
  geom_rug(data = temp,
           inherit.aes = F,
           aes(x = mean))

counts_p <- 
  counts_p_base  +
  annotate(geom = "text",
           x = xlim[2]-.1,
           y = ann_y,
           hjust = 1,
           vjust = 1,
           label = paste("n = ",nrow(counts %>%
                                       filter(large == "not large") %>%
                                       filter(!is.na(slope),
                                              !is.na(mean_monthly_mean)) %>%
                                       distinct(organism)))
  ) +
  annotate(geom = "text",
           x = xlim[2]-.1,
           y = -ann_y,
           hjust = 1,
           vjust = 0,
           lineheight = .8,
           label = paste0("coefficient: ",
                          round(counts_mod$coefficients["mean_monthly_mean"],3),
                          "\np < 0.01")  ) +
  annotate(geom = "text",
           x = 10.88,
           y = -.205,
           hjust = .5,
           label = "Temperature\nChange",
           size = 2.3,
           lineheight = .8,
           vjust = 0) +
  annotate(geom = "segment",
           x = tempmean_mod_minmax[1] + .05,
           xend = tempmean_mod_minmax[2] - .05,
           y = -.215,
           yend = -.215,
           linewidth = .3,
           arrow = arrow(length = unit(4,"pt"))) +
  theme(panel.grid = element_blank(),
        plot.title.position = "plot")


counts_p <- counts_p +
  geom_point(data = counts %>% filter(large == "large"),
             shape = 4, size = 3, color = "darkred", stroke = 1)

counts_p + ggview::canvas(4.5,4)

rm(list = ls()[!ls() %in% c("counts_p","large_spp")] )



# richness ----------------------------------------------------------------

# find island-wide richness change  over time
# to get the overall trend of richness increase on Appledore Island


# load presence only data -------------------------------------------------
# first, upload presence only data
p_only <- readr::read_csv(
  here::here("data-processed",
             "appledore-survey-data",
             "pa-with-therm",
             "pa-with-therm-highly-sampled.csv")
) %>%
  mutate(tidalheight = (13.5-level)*.3048)  %>%
  arrange(tidalheight) %>%
  mutate(transect_label = paste0("Transect ",transect)) %>%
  arrange(transect) %>%
  mutate(transect_label = forcats::fct_inorder(transect_label))


unique(p_only$organism)
# remove large spp 
p_only <- p_only %>%
  filter(!organism %in% large_spp)

# find richness in replicates
p_only_rich <- p_only %>%
  group_by(year, transect, transect_label, replicate) %>%
  # find richness in each entire transect/replicate/year
  summarize(richness = n_distinct(organism),
            n_tidal_level = n_distinct(tidalheight, level),
            .groups = "drop")  %>%
  # filter out replicates with 5 or fewer tidal heights sampled
  # note that all transects should have enough tidal heights (HS data),
  # but not all tidal heights are recorded in every replicate
  filter(n_tidal_level >= 6) %>%
  select(-n_tidal_level)
p_only_rich %>% glimpse()

# plot
p_only_rich %>%
  ggplot(aes(x = year, 
             y = richness)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~transect_label)

# rarify replicates -------------------------------------------------------
p_only_rich_rare <- p_only_rich %>%
  group_by(year, transect, transect_label) %>%
  summarise(rich_rarefied = mean(richness),
            rich_min = min(richness),
            rich_max = max(richness),
            n_reps = n_distinct(replicate))

p_only_rich_rare %>%
  ggplot(aes(x = year, 
             y = rich_rarefied)) +
  geom_segment(aes(y = rich_min, 
                   yend = rich_max,
                   xend = year)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~transect_label)


# model -------------------------------------------------------------------
richmod <- lm(data = p_only_rich_rare,
              "rich_rarefied ~ year + transect_label")
summary(richmod)



au <- broom::augment(richmod,
                     p_only_rich_rare,
                     interval = "prediction")


# plot marginal effect ----------------------------------------------------
library(effects)

# Get the effect of year
year_effect <- effect("year", richmod, 
                      xlevels = max(p_only_rich_rare$year)-min(p_only_rich_rare$year)+1)

# Convert to data frame for ggplot
year_effect_df <- as.data.frame(year_effect)

# Plot
total_rich_eff <- 
  ggplot(year_effect_df, aes(x = year, y = fit)) +
  
  geom_ribbon(aes(ymin = lower, ymax = upper), 
              alpha = 0.4, 
              fill = "cyan3") +
  geom_line(color = "black") +
  ggthemes::theme_few() +
  labs(
    title = "a) Overall Richness Change",
    x = "Year",
    y = "Species Richness per Transect"
  ) 

total_rich_eff + ggview::canvas(4,4)

# calculate percentiles 
percentiles <- p_only_rich_rare %>%
  group_by(year) %>%
  summarize(meanrich = mean(rich_rarefied),
            rich_25 = quantile(rich_rarefied,.25),
            rich_75 = quantile(rich_rarefied,.75))

total_rich_eff_with_segments <- total_rich_eff +
  geom_segment(data = percentiles,
               aes(x = year, 
                   xend = year,
                   y = rich_25,
                   yend = rich_75),
               linewidth = .2) +
  geom_point(data = percentiles,
             aes(x = year, 
                 y = meanrich),
             size = .7) +
  coord_cartesian(xlim = c(1980, 2024),
                  ylim = c(7, 25.5),
                  expand = F)


total_rich_eff_with_segments + ggview::canvas(4,4)


total_rich_eff_with_segments_annotate <- total_rich_eff_with_segments +
  annotate(geom = "text",
           x = 1981.25,
           y = 24.75, 
           label = "Year effect: 0.05\np < 0.01",
           hjust = 0,
           vjust = 1,
           lineheight = .85)

total_rich_eff_with_segments_annotate + ggview::canvas(4,4)


rm(list = ls()[!ls() %in% c("counts_p",
                            "large_spp",
                            "total_rich_eff_with_segments_annotate")] )





# richness change across intertidal elevation -------------------------------


# data --------------------------------------------------------------------
# first, upload presence only data
p_only <- readr::read_csv(
  here::here("data-processed",
             "appledore-survey-data",
             "pa-with-therm",
             "pa-with-therm-all.csv")
) %>%
  mutate(tidalheight = (13.5-level)*.3048)  %>%
  arrange(tidalheight) 


# filter out large species
p_only <- p_only %>%
  filter(!organism %in% large_spp)


# find richness with presence only ----------------------------------------
# here, we omit quadrats that say they were sampled,
# but have a richness of zero. Instead, we'll use just quadrats that have
# some richness value. (below we'll include the zeros too)
richness_no_zeros <- p_only %>%
  group_by(year, transect, level, tidalheight, replicate) %>%
  # find richness
  summarize(richness = sum(pres),
            .groups = "drop") 

# rarify quadrats by replicate
# becuase some quadrats have up to 4 replicates, but many just have 1,
# we need to rarefy quadrats that have replicates to the average richness
# value in one replicate so we can fairly compare by quadrats with and without replicates
richness_no_zeros_rarified <- 
  richness_no_zeros %>%
  # some transect/tidalheights have multiple replicates
  # here, average those into one, because not all have replicates
  group_by(year, transect, tidalheight, level) %>%
  summarize(replicates = n(),
            rarified_richness = mean(richness),
            .groups = "drop")
rm(p_only)


# summarize by year and level ---------------------------------------------
# because both the number and selection of transects is so irregular,
# we're going to summarize to get a mean value of richness per tidal level
# around the island each year. these mean level richnesses will be 
# calculated from very different numbers of samples, but this will make it 
# more consistent. 
richness_no_zeros_by_level <- 
  richness_no_zeros_rarified %>%
  group_by(year,level,tidalheight) %>%
  summarize(mean_richness = mean(rarified_richness),
            n_transects_sampled = n(),
            .groups = "drop") %>%
  # exclude tidal heights that were only sampled once
  filter(level >= 0,
         level <= 15)

# quick plot to view 
richness_no_zeros_by_level %>%# filter(n_samples >= 3) %>%
  mutate(tidalheight_f = forcats::fct_reorder(as.character(tidalheight), -tidalheight)) %>%
  ggplot(aes(x = year,
             y = mean_richness)) +
  geom_point() +
  facet_wrap(~tidalheight_f) +
  geom_smooth(method = "lm")
rm(richness_no_zeros_rarified)



# build models ------------------------------------------------------------
# | Mod 1. by year ---------------------------------------------------
# here, we're going to use a Gamma distribution
# even though out richness variable isn't an integer, 
# it shouldn't matter here, because both predictors are continuous
mod1 <- glm(
  data = richness_no_zeros_by_level,
  formula = "mean_richness ~ year",
  family = Gamma(link = "log"))
summary(mod1)
AIC(mod1)

# | Mod 2. by year + height ---------------------------------------------------
mod2 <- glm(
  data = richness_no_zeros_by_level,
  formula = "mean_richness ~ year + tidalheight",
  family = Gamma(link = "log"))
summary(mod2)
AIC(mod2)

# | Mod 3. by year * height ---------------------------------------------------
mod3 <- glm(
  data = richness_no_zeros_by_level,
  formula = "mean_richness ~ year * tidalheight",
  family = Gamma(link = "log"))
summary(mod3)
AIC(mod3)

# | Mod 4. by year * height^2 ---------------------------------------------------
mod4 <- glm(
  data = richness_no_zeros_by_level ,
  formula = "mean_richness ~ year + I(tidalheight^2)",
  family = Gamma(link = 'log'))
summary(mod4)
AIC(mod4)

# | Mod 5. by year + height^2 ---------------------------------------------------
mod5 <- glm(
  data = richness_no_zeros_by_level ,
  formula = "mean_richness ~ year * I(tidalheight^2)",
  family = Gamma(link = "log"))
summary(mod5)
AIC(mod5)




# | compare models ----------------------------------------------------------
AIC(mod1, mod2, mod3, mod4, mod5) %>% arrange(AIC)
MuMIn::AICc(mod1, mod2, mod3, mod4, mod5) %>% arrange(AICc)
performance::compare_performance(
  mod1, mod2, mod3, mod4, mod5,
  metrics = "all",
  rank =T)
# model 5 wins in all metrics 
#plot(mod5)
#check_model(mod4) # use this later

summary(mod5)

# predict and plot --------------------------------------------------------
predict_df <- data.frame(
  tidalheight = rep(unique(richness_no_zeros_by_level$tidalheight),
                    times = length(unique(richness_no_zeros_by_level$year))) #-peak_tidal_height
  ,
  year = rep(unique(richness_no_zeros_by_level$year),
             each = length(unique(richness_no_zeros_by_level$tidalheight)))
)


no_zero_augment <- broom::augment(mod5,
                                  newdata = predict_df,
                                  type.predict = "response",
                                  se_fit = T,
                                  simulate_pi  = T) %>%
  # mutate(tidalheight = tidalheight_centered + peak_tidal_height) %>%
  mutate(tidalheight_f = forcats::fct_reorder(as.character(tidalheight), -tidalheight)) 


p2 <- no_zero_augment %>% 
  left_join(richness_no_zeros_by_level)  %>%
  arrange(tidalheight, year) %>%
  ggplot(aes(x = .fitted,
             y = tidalheight,
             group = tidalheight_f,
             color = year)) +
  geom_point(aes(x = mean_richness),
             size = 3,
             stroke = 2.5,
             shape = "|",
             alpha = .9) +
  geom_path(data = . %>%  ungroup() %>% 
              filter(year == min(year))%>%
              arrange(tidalheight_f),
            aes(group = NULL),
            color = "black") +
  scale_color_gradient(low = "grey40",
                       high = "cyan3") +
  geom_path(arrow = arrow(length = unit(6,"pt"),
                          type = "open"),
            # position = position_nudge(y = .07),
            color = "black",
            linewidth = 1,
            linejoin = "mitre") +
  theme(legend.position = c(.97,.98),
        legend.justification = c(1,1),
        legend.direction = "horizontal",
        legend.background = element_blank(),
        legend.key.height = unit(5,"pt"),
        legend.key.width = unit(30,"pt")) +
  labs(x = "Effort-Corrected Species Richness",
       y = "Intertidal Height (m)",
       color = "Sample Year",
       title = "Richness Across Shore Levels") +
  guides(color = guide_colorbar(
    theme = theme(legend.title.position = "top"))
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  coord_cartesian(xlim = c(-.1,10.5),
                  ylim = c(-.75,4.5),
                  expand = F,
                  clip = "off") +
  theme(panel.grid = element_blank())

p2 + ggview::canvas(4,4)

p_rich_alldata <- p2



rm(list = ls()[!ls() %in% c("counts_p",
                            "large_spp",
                            "total_rich_eff_with_segments_annotate",
                            "p_rich_alldata")] )


# repeat all with highly sampled data only --------------------------------
# data --------------------------------------------------------------------
# first, upload presence only data
p_only_hs <- readr::read_csv(
  here::here("data-processed",
             "appledore-survey-data",
             "pa-with-therm",
             "pa-with-therm-highly-sampled.csv")
) %>%
  mutate(tidalheight = (13.5-level)*.3048)  %>%
  arrange(tidalheight) 


# remove large spp
p_only_hs <- p_only_hs %>%
  filter(!organism %in% large_spp)

# find richness with presence only ----------------------------------------
# here, we omit quadrats that say they were sampled,
# but have a richness of zero. Instead, we'll use just quadrats that have
# some richness value. (below we'll include the zeros too)
richness_no_zeros_hs <- p_only_hs %>%
  group_by(year, transect, level, tidalheight, replicate) %>%
  # find richness
  summarize(richness = sum(pres),
            .groups = "drop") 

# rarify quadrats by replicate
# becuase some quadrats have up to 4 replicates, but many just have 1,
# we need to rarefy quadrats that have replicates to the average richness
# value in one replicate so we can fairly compare by quadrats with and without replicates
richness_no_zeros_rarified_hs <- 
  richness_no_zeros_hs %>%
  # some transect/tidalheights have multiple replicates
  # here, average those into one, because not all have replicates
  group_by(year, transect, tidalheight, level) %>%
  summarize(replicates = n(),
            rarified_richness = mean(richness),
            .groups = "drop")
rm(p_only_hs)


# summarize by year and level ---------------------------------------------
# because both the number and selection of transects is so irregular,
# we're going to summarize to get a mean value of richness per tidal level
# around the island each year. these mean level richnesses will be 
# calculated from very different numbers of samples, but this will make it 
# more consistent. 
richness_no_zeros_by_level_hs <- 
  richness_no_zeros_rarified_hs %>%
  group_by(year,level,tidalheight) %>%
  summarize(mean_richness = mean(rarified_richness),
            n_transects_sampled = n(),
            .groups = "drop") %>%
  filter(level >= 0,
         level <= 15)

# quick plot to view 
richness_no_zeros_by_level_hs %>%# filter(n_samples >= 3) %>%
  mutate(tidalheight_f = forcats::fct_reorder(as.character(tidalheight), -tidalheight)) %>%
  ggplot(aes(x = year,
             y = mean_richness)) +
  geom_point() +
  facet_wrap(~tidalheight_f) +
  geom_smooth(method = "lm")
rm(richness_no_zeros_rarified_hs)



# | Mod 1. by year ---------------------------------------------------
# here, we're going to use a Gamma distribution
# even though out richness variable isn't an integer, 
# it shouldn't matter here, because both predictors are continuous
mod1_hs <- glm(
  data = richness_no_zeros_by_level_hs,
  formula = "mean_richness ~ year",
  family = Gamma(link = "log"))
summary(mod1_hs)
AIC(mod1_hs)

# | Mod 2. by year + height ---------------------------------------------------
mod2_hs <- glm(
  data = richness_no_zeros_by_level_hs,
  formula = "mean_richness ~ year + tidalheight",
  family = Gamma(link = "log"))
summary(mod2_hs)
AIC(mod2_hs)

# | Mod 3. by year * height ---------------------------------------------------
mod3_hs <- glm(
  data = richness_no_zeros_by_level_hs,
  formula = "mean_richness ~ year * tidalheight",
  family = Gamma(link = "log"))
summary(mod3_hs)
AIC(mod3_hs)

# | Mod 4. by year * height^2 ---------------------------------------------------
mod4_hs <- glm(
  data = richness_no_zeros_by_level_hs ,
  formula = "mean_richness ~ year + I(tidalheight^2)",
  family = Gamma(link = 'log'))
summary(mod4_hs)
AIC(mod4_hs)

# | Mod 5. by year + height^2 ---------------------------------------------------
mod5_hs <- glm(
  data = richness_no_zeros_by_level_hs ,
  formula = "mean_richness ~ year * I(tidalheight^2)",
  family = Gamma(link = "log"))
summary(mod5_hs)
AIC(mod5_hs)


# | compare models ----------------------------------------------------------
AIC(mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs) %>% arrange(AIC)
MuMIn::AICc(mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs) #%>% arrange(AICc)
performance::compare_performance(
  mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs,
  metrics = "R2",
  rank = T)
# model 5 wins in all metrics 

DHARMa::simulateResiduals(mod5_hs) |> 
  DHARMa::plotQQunif() 



# predict and plot --------------------------------------------------------
predict_df_hs <- data.frame(
  tidalheight = rep(unique(richness_no_zeros_by_level_hs$tidalheight),
                    times = length(unique(richness_no_zeros_by_level_hs$year))) #-peak_tidal_height
  ,
  year = rep(unique(richness_no_zeros_by_level_hs$year),
             each = length(unique(richness_no_zeros_by_level_hs$tidalheight)))
)


no_zero_augment_hs <- broom::augment(mod5_hs,
                                     newdata = predict_df_hs,
                                     type.predict = "response",
                                     se_fit = T,
                                     simulate_pi  = T) %>%
  # mutate(tidalheight = tidalheight_centered + peak_tidal_height) %>%
  mutate(tidalheight_f = forcats::fct_reorder(as.character(tidalheight), -tidalheight)) 



# plot
p2_hs <- no_zero_augment_hs %>% 
  left_join(richness_no_zeros_by_level_hs)  %>%
  arrange(tidalheight, year) %>%
  ggplot(aes(x = .fitted,
             y = tidalheight,
             group = tidalheight_f,
             color = year)) +
  geom_point(aes(x = mean_richness),
             size = 3,
             stroke = 2.5,
             shape = "|",
             alpha = .9) +
  geom_path(data = . %>%  ungroup() %>% 
              filter(year == min(year))%>%
              arrange(tidalheight_f),
            aes(group = NULL),
            color = "black") +
  scale_color_gradient(low = "grey40",
                       high = "cyan3") +
  geom_path(arrow = arrow(length = unit(6,"pt"),
                          type = "open"),
            # position = position_nudge(y = .07),
            color = "black",
            linewidth = 1,
            linejoin = "mitre") +
  theme(legend.position = c(.97,.98),
        legend.justification = c(1,1),
        legend.direction = "horizontal",
        legend.background = element_blank(),
        legend.key.height = unit(5,"pt"),
        legend.key.width = unit(30,"pt")) +
  labs(x = "Effort-Corrected Species Richness",
       y = "Intertidal Height (m)",
       color = "Sample Year",
       title = "Richness Across Shore Levels") +
  guides(color = guide_colorbar(
    theme = theme(legend.title.position = "top"))
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks()) +
  coord_cartesian(xlim = c(-.1,10.5),
                  ylim = c(-.75,4.5),
                  expand = F,
                  clip = "off") +
  theme(panel.grid = element_blank())

p2_hs + ggview::canvas(4,4)
p_rich_hs <- p2_hs



rm(list = ls()[!ls() %in% c("counts_p",
                            "large_spp",
                            "total_rich_eff_with_segments_annotate",
                            "p_rich_alldata",
                            "p_rich_hs")] )



# add HS line to full plot ------------------------------------------------

p_rich_hs <- p_rich_hs +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = .4) + 
  annotate(geom = "text",
           x = 0,
           y = 0,
           label = "MLLW",
           hjust = 0,
           vjust = -.2,
           size = 3) +
  annotate(geom = "segment",
           x = .2,
           xend = .2,
           y = .3,
           yend = 3.8,
           arrow = arrow(length = unit(2,"mm")),
           linewidth = .3) +
  annotate(geom = "text",
           x = .3,
           y = 2,
           vjust = 0,
           label = "Higher elevation",
           angle = -90,
           size = 3)

p_rich_alldata <- p_rich_alldata + 
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = .4) + 
  annotate(geom = "text",
           x = 0,
           y = 0,
           label = "MLLW",
           hjust = 0,
           vjust = -.2,
           size = 3) +
  annotate(geom = "segment",
           x = .2,
           xend = .2,
           y = .3,
           yend = 3.8,
           arrow = arrow(length = unit(2,"mm")),
           linewidth = .3) +
  annotate(geom = "text",
           x = .3,
           y = 2,
           vjust = 0,
           label = "Higher elevation",
           angle = -90,
           size = 3)



# arrange -----------------------------------------------------------------

# NOTE: There is no reason that large species should be thermally biased
# therefore, I'm outputting the richness plots only

arranged <- cowplot::plot_grid(
  # top row
  counts_p + labs(title = "a) Thermal affinity and abundance (density spp)"),
  total_rich_eff_with_segments_annotate + labs(title = "b) Overall Richness"),

  # bottom row
  p_rich_alldata + labs(title = "c) Richness across elevation (all data)"),
  p_rich_hs + labs(title = "d) Richness across elevation (HS data)"),
  nrow = 2,
  ncol = 2,
  scale = .95
) 
  

arranged  + ggview::canvas(8,8)


ggsave(arranged,
       filename = "outputs/r2_response/all_plots_no_large_spp.png",
       width = 8,
       height = 8
       )


