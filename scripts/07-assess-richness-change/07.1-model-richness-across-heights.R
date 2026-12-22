# track changes in species richness across tidal heights


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(broom)
theme_set(theme_bw())
library(performance)
library(patchwork)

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
DHARMa::simulateResiduals(mod5) |> 
  DHARMa::plotQQunif() # Jarrett says this is ok


# check assumptions
perf <- plot(check_model(mod5))
perf <- perf & labs(subtitle = NULL)
perf + ggview::canvas(12,8)

# save 
ggsave(perf, 
       filename = "outputs/richness_change/rich_per_level_assumptions.png",
       width = 12,
       height = 8)


# predict and plot --------------------------------------------------------
predict_df <- data.frame(
  tidalheight = rep(unique(richness_no_zeros_by_level$tidalheight),
                    times = length(unique(richness_no_zeros_by_level$year))) #-peak_tidal_height
  ,
  year = rep(unique(richness_no_zeros_by_level$year),
             each = length(unique(richness_no_zeros_by_level$tidalheight)))
)

# package for getting prediction intervals from Gamma distributions
# https://search.r-project.org/CRAN/refmans/EnvStats/html/predIntGamma.html
# or Jarrett's simulation-based workflow: in combo with ggdisc
# https://github.com/jebyrnes/sinterval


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

ggsave(p2, 
       filename = "outputs/richness_change/p2.2.2_no_zeros.png",
       width = 4,
       height = 4,
       unit = "in")

# save RDS version so I can merge with other richness plot
saveRDS(p2,
        "outputs/richness_change/p2.2.2_no_zeros.rds")


rm(list = ls()[!ls() %in% c("p2")])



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

perf2 <- plot(check_model(mod5_hs))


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

ggsave(p2_hs, 
       filename = "outputs/richness_change/p2.2.2_no_zeros_HS.png",
       width = 4,
       height = 4,
       unit = "in")

# save RDS version so I can merge with other richness plot
saveRDS(p2_hs,
        "outputs/richness_change/p2.2.2_no_zeros_HS.rds")



rm(list = ls()[!ls() %in% c("p2","p2_hs")])



# add HS line to full plot ------------------------------------------------

p2 <- p2 +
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

p2_hs <- p2_hs + 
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



all_rich_p <- (p2 + theme(legend.position = "none") +
   labs(title = "a) All Data")| p2_hs + labs(title = "b) Highly Sampled Data") )+
  plot_layout(#guides = "collect",
              axes = "collect")


all_rich_p + ggview::canvas(8,4)

ggsave(all_rich_p,
       file = "outputs/richness_change/rich_per_level_all_vs_hs.png",
       width = 8,
       height = 4,
       unit = "in")

rm(list = ls())


# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- ---
# 2.*** repeat excluding invasives -------------------------------------------
# --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- --- ---

# track changes in species richness across tidal heights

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


# upload traits
traits <- readr::read_csv(
  here::here("data-raw",
             "spp_traits",
             "functional_traits_completed_2.csv")
) %>%
  select(gen_spp, invasive_gom)

# fill in some missing ones
traits %>% count(invasive_gom)

(unique(p_only$organism) %in% unique(traits$gen_spp)) %>% table()
unique(p_only$organism)[!(unique(p_only$organism) %in% unique(traits$gen_spp))]


traits <- traits %>%
  rbind(tribble(
    ~"gen_spp", ~"invasive_gom",
    "Clathromorphum circumscriptum", "no",
    "Nemalion elmnithoides", "no",
    "Protectocarpus speciosus", "no",
    "Micrura affinis", "no",
    "Ptilota serrata", "no"
    
  ))


p_only %>%
  distinct(organism) %>%
  rename(gen_spp = organism) %>%
  left_join(traits %>% select(gen_spp, invasive_gom)) %>%
  count(invasive_gom)

non_invasive <- traits %>%
  filter(invasive_gom == "no") %>%
  pull(gen_spp)

p_only <- p_only %>%
  filter(organism %in% non_invasive)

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

# | Mod 6. by height ---------------------------------------------------
mod6 <- glm(
  data = richness_no_zeros_by_level ,
  formula = "mean_richness ~ tidalheight",
  family = Gamma(link = "log"))
summary(mod6)
AIC(mod6)

# | Mod 7. by height^2 ---------------------------------------------------
mod7 <- glm(
  data = richness_no_zeros_by_level ,
  formula = "mean_richness ~  I(tidalheight^2)",
  family = Gamma(link = "log"))
summary(mod7)
AIC(mod7)



#  | mod 8. null ----------------------------------------------------------
mod8 <- glm(
  data = richness_no_zeros_by_level,
  formula = "mean_richness ~ 1",
  family = Gamma(link = "log")
  )


# | compare models ----------------------------------------------------------
AIC(mod1, mod2, mod3, mod4, mod5, mod6, mod7, mod8) %>% arrange(AIC)
MuMIn::AICc(mod1, mod2, mod3, mod4, mod5, mod6, mod7) %>% arrange(AICc)
performance::compare_performance(
  mod1, mod2, mod3, mod4, mod5, mod6, mod7,
  metrics = "all",
  rank =T)
# model 5 wins in all metrics 
#plot(mod5)
#check_model(mod4) # use this later
DHARMa::simulateResiduals(mod5) |> 
  DHARMa::plotQQunif() # Jarrett says this is ok

summary(mod5)

# check # check # check assumptions
perf <- plot(check_model(mod5))
perf <- perf & labs(subtitle = NULL)
perf + ggview::canvas(12,8)

## save 
#ggsave(perf, 
#       filename = "outputs/richness_change/rich_per_level_assumptions_noninvasive.png",
#       width = 12,
#       height = 8)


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
            color = "black",
            linetype = "dashed") +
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

ggsave(p2, 
       filename = "outputs/richness_change/p2.2.2_no_zeros_noninvasive.png",
       width = 4,
       height = 4,
       unit = "in")

## save RDS version so I can merge with other richness plot
saveRDS(p2,
        "outputs/richness_change/p2.2.2_no_zeros_noninvasive.rds")


# repeat all with highly sampled data only --------------------------------
rm(list = ls()[!ls() %in% c("p2","non_invasive")])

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


p_only_hs <- p_only_hs %>%
  filter(organism %in% non_invasive)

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




# build models ------------------------------------------------------------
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

# | Mod 6. by height ---------------------------------------------------
mod6_hs <- glm(
  data = richness_no_zeros_by_level_hs ,
  formula = "mean_richness ~ tidalheight",
  family = Gamma(link = "log"))
summary(mod6_hs)
AIC(mod6_hs)

# | Mod 7. by height ---------------------------------------------------
mod7_hs <- glm(
  data = richness_no_zeros_by_level_hs ,
  formula = "mean_richness ~ I(tidalheight^2)",
  family = Gamma(link = "log"))
summary(mod7_hs)
AIC(mod7_hs)


# | compare models ----------------------------------------------------------
AIC(mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs, mod6_hs, mod7_hs) %>% arrange(AIC)
MuMIn::AICc(mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs, mod6_hs, mod7_hs) #%>% arrange(AICc)
performance::compare_performance(
  mod1_hs, mod2_hs, mod3_hs, mod4_hs, mod5_hs, mod6_hs, mod7_hs,
  metrics = "all",
  rank = T)
# model 5 wins in all metrics 

DHARMa::simulateResiduals(mod5_hs) |> 
  DHARMa::plotQQunif() 

summary(mod5_hs)
perf2 <- plot(check_model(mod5_hs))


# predict and plot --------------------------------------------------------
predict_df_hs <- data.frame(
  tidalheight = rep(unique(richness_no_zeros_by_level_hs$tidalheight),
                    times = length(unique(richness_no_zeros_by_level_hs$year))) #-peak_tidal_height
  ,
  year = rep(unique(richness_no_zeros_by_level_hs$year),
             each = length(unique(richness_no_zeros_by_level_hs$tidalheight)))
)

# package for getting prediction intervals from Gamma distributions
# https://search.r-project.org/CRAN/refmans/EnvStats/html/predIntGamma.html
# or Jarrett's simulation-based workflow: in combo with ggdisc
# https://github.com/jebyrnes/sinterval


no_zero_augment_hs <- broom::augment(mod5_hs,
                                     newdata = predict_df_hs,
                                     type.predict = "response",
                                     se_fit = T,
                                     simulate_pi  = T) %>%
  # mutate(tidalheight = tidalheight_centered + peak_tidal_height) %>%
  mutate(tidalheight_f = forcats::fct_reorder(as.character(tidalheight), -tidalheight)) 
# how / if to get the lower/upper bound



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

#ggsave(p2_hs, 
#       filename = "outputs/richness_change/p2.2.2_no_zeros_HS_noninvasive.png",
#       width = 4,
#       height = 4,
#       unit = "in")



# add HS line to full plot ------------------------------------------------

all_rich_p <- (p2 + theme(legend.position = "none") +
                 labs(title = "a) All Data")| 
                 p2_hs + labs(title = "b) Highly Sampled Data") )+
  plot_layout(#guides = "collect",
    axes = "collect")


all_rich_p + ggview::canvas(8,4)

ggsave(all_rich_p,
       file = "outputs/richness_change/rich_per_level_all_vs_hs_noninvasive.png",
       width = 8,
       height = 4,
       unit = "in")

## save RDS version so I can merge with other richness plot
saveRDS(all_rich_p,
        "outputs/richness_change/p2.2.2_no_zeros_noninvasive_boht.rds")



rm(list = ls())




