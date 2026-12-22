# Find abundance change based for counts data -- 
# HIGHLY SAMPLED ONLY // TRUNCATED AT 99%


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(brms)
library(purrr)
library(marginaleffects)
library(tidyr)
theme_set(ggthemes::theme_few())


# VERSION CAPPING ABUNDANCES AT 99%
# (in response to peer review 2)



# -------------------------------------------------------------------------
# PT I. FILTER ---------------------------------------------------------------------
# -------------------------------------------------------------------------



# data --------------------------------------------------------------------
counts <- readr::read_csv(here::here(
  "data-processed",
  "appledore-survey-data",
  "counts_abundance_filtered.csv"
))
counts %>% distinct(organism)
# 36 species to start


# filter to highly sampled transects and quadrats -------------------------
hs <- readr::read_csv("data-processed/appledore-survey-data/pa-with-therm/pa-with-therm-highly-sampled.csv")
hs <- hs %>% distinct(transect, level, year)

hs %>%
  ggplot(aes(x = year, 
             y = level)) +
  geom_point() +
  facet_wrap(~transect)

counts <- counts %>% inner_join(hs)
rm(hs)

# note that sometimes counts were listed as "p", or other,
# which are included in the presence/absence dataset, but 
# are changed to NA here.
counts %>%
  filter(is.na(countnum)) %>%
  distinct(count)


## ADD species cap
counts %>% 
  group_by(organism) %>%
  summarize(max = max(countnum, na.rm=T)) %>%
  arrange(desc(max))

counts1.5 <- counts %>%
  group_by(organism) %>%
  mutate(quant99 = quantile(countnum[countnum != 0], probs = c(.99), na.rm=T)) %>% 
  mutate(
    above = ifelse(countnum > quant99,T,F),
    countnum2 = pmin(countnum, quant99)) 


# view  difference
p <- counts1.5 %>%
  mutate(organism = stringr::str_replace(organism, "^([[:alpha:]])[^ ]*", "\\1.")) %>%
  filter(countnum != 0) %>%
  ungroup() %>%
  mutate(organism = forcats::fct_reorder(organism, countnum)) %>%
  ggplot(aes(x = countnum,
             y = organism,
             color = above)) +
  geom_point(#color = "red",
    size = .2,
    shape = 16,
    position = position_jitter(height = .3)) +
  scale_x_continuous(trans = "sqrt",
                     labels = scales::label_number(scale_cut = scales::cut_short_scale()))+
  
  scale_color_manual(values = c("grey",'red')) +
  labs(x = "Count",
       y = NULL) + 
  theme(legend.position = "none") +
  theme(axis.text.y = element_text(size = 7, face = "italic"),
        axis.text.x = element_text(size = 8)) +
  geom_text(data = . %>% group_by(organism) %>% distinct(quant99),
            aes(x = quant99),
            color = "black",
            label = "|")
p + ggview::canvas(2,4)  

saveRDS(p, file = "outputs/r2_response/truncate_points.rds")

# view the highest counts
counts1.5 %>%
  group_by(organism) %>%
  arrange(desc(countnum)) %>% slice(1:3) %>%
  ungroup() %>%
  mutate(organism = forcats::fct_reorder(organism, -countnum)) %>%
  select(organism, countnum, quant99) %>%
  arrange(organism) %>%
  print(n = 50)

# replace column so the rest of the code works
counts1.5 <- counts1.5 %>%
  mutate(countnum = countnum2) %>%
  select(-countnum2)

# find mean between replicates --------------------------------------------
# because not all quadrats had replicates, we'll calculate a mean count per
# quadrats (e.g., averaging the 1 to 4 replicates of one transect x tidalheight)
counts2 <- counts1.5 %>%
  group_by(year, transect, level, organism) %>% 
  summarize(n_rep = n(),
            countnum = mean(countnum,na.rm=T),
            pres = any(pres),
            in_sample = unique(in_sample),
            .groups = "drop") %>% 
  ungroup() 
counts2 %>% filter(is.na(countnum))
rm(counts)
range(counts2$n_rep)
mean(counts2$n_rep)



# find mean per level -----------------------------------------------------
# because transects and tidalheights were sampled inconsistently over time,
# we are going to summarize data as the mean count per tidal level in each year,
# regardless of how many transects were sampled in that year.
counts3 <- counts2 %>%
  group_by(organism, year, level) %>%
  summarize(countnum = mean(countnum, na.rm = T),
            n_transects = n()) %>%
  ungroup() %>%
  
  # add recentered year to make plotting easier
  mutate(year_zero = year - ( min(year)-1)) %>%
  
  # translate level into tidal height
  mutate(tidalheight = (13.5-level)*0.3048)  

counts3 %>% glimpse()
counts3 %>% filter(is.na(countnum))
range(counts3$n_transects)
mean(counts3$n_transects)
rm(counts2)


# filter to only species present in 3+ years of the data ------------------
# make a dataset of species and how many years they had a >0 count
multiyear_spp <- counts3 %>% 
  filter(countnum > 0) %>%
  group_by(organism) %>%
  distinct(year) %>%
  count(name = "years_pres")
counts3 %>% distinct(organism) %>% pull()
multiyear_spp %>% pull(organism)

counts4 <- counts3 %>%
  left_join(multiyear_spp) %>%
  filter(years_pres > 3)
counts4 %>% distinct(organism)
# NOTE: by subsetting the data to only organisms in 3+ years of sampling, 
# we cut down to 22 species
rm(counts3)
# view the species that were removed
multiyear_spp %>%
  filter(years_pres <= 3)
rm(multiyear_spp)




# remove tidal height singletons ------------------------------------------
# because we have level as a random factor in models, remove instances
# in which organisms are only >0 count in a given level once. 
counts5 <- counts4 %>%
  group_by(organism, level) %>% 
  add_count(name = "nrow_in_level") %>%
  filter(nrow_in_level > 1) %>%
  select(-nrow_in_level) %>%
  ungroup()
rm(counts4)
counts5 %>% distinct(organism)
# still 22 species



# remove tidalheights that end sampling -----------------------------------
# some tidal levels end sampling, or are just not sampled as much as the other
# levels. (particularly level -1 and 15). Remove the tidal levels that are 
# sampled in fewer than 20 years of the 40 year dataset. 

# NOTE: now that we're using the highly sampled dataset, this step doesn't do anything

# make dataframe of how many years each tidal level has data
levels_sampled <- 
  counts5 %>%
  group_by(level) %>%
  distinct(year) %>% 
  count(name = "n_years_level_sampled")

# filter counts to tidal levels sampled in 20+ years
counts6 <- counts5 %>%
  left_join(levels_sampled) %>%
  filter(n_years_level_sampled > 20) %>%
  select(-n_years_level_sampled)
rm(counts5, levels_sampled)
counts6 %>% distinct(level,tidalheight) %>% arrange(level)
# we end with levels 5-13 



# translate count to density per m sq ----------------------------------------
# counts were measured with 20cm x 20cm (400cm2) quadrats.
# to scale this up to density per m2, we will divide by 
counts7 <- counts6 %>%
  mutate(density = countnum / 400 * 10000) %>%
  select(-countnum) %>%
  mutate(density_nonzero = ifelse(density == 0, 0.01, density)) %>%
  filter(!is.na(density_nonzero))
rm(counts6)

readr::write_csv(counts7,
                 here::here("outputs",
                            "r2_response",
                            "count-data-prepped-for-model_HS_TRUNCATED.csv"))

rm(list = ls())



# -------------------------------------------------------------------------
# PT II. MODEL -------------------------------------------------------------------
# -------------------------------------------------------------------------



# upload prepped data -------------------------------------------------------------
# this dataset is from 06.1-prep-count-data-for-model.R
# which summarizes count species between tidal heights in each year
data <- readr::read_csv(
  here::here("outputs",
             "r2_response",
             "count-data-prepped-for-model_HS_TRUNCATED.csv")
) %>% mutate(tidalheight = as.character(tidalheight))
data %>% glimpse()






# source modeling functions -----------------------------------------------
source(here::here(
  "scripts",
  "06-abundance-modeling",
  "06.2-create-model-functions.R"
))


# test worlflow on one species:
testdf <- data %>%
  filter(organism == unique(data$organism)[1])

mod <- find_regression_slopes(testdf)
summary(mod)
extract_slope(mod)
extract_slope_se(mod)
extract_slope_q2.5(mod)
extract_slope_q97.5(mod)
extract_p(mod)
extract_marginal_effects(mod)
extract_marg



# model multi-tidal-height species ----------------------------------------
int_counts_models_fixed <- data %>%
  
  group_by(organism) %>%
  nest() %>%
  
  #  ungroup() %>%
  #  slice(1:3) %>%
  
  
  mutate(
    # mutate a column with full model details
    model = map(.x = data,
                .f = find_regression_slopes)
  )
# NOTE: one warning occurred for Pagurus acadianus


int_counts_models_fixed %>% distinct(organism) %>% pull
# models for 22 species

int_counts_coefs <- int_counts_models_fixed %>%
  
  mutate(
    
    # extract coef and intercept
    slope = map_dbl(model,extract_slope),
    slope_se = map_dbl(model,extract_slope_se),
    slope_q2.5 = map_dbl(model,extract_slope_q2.5),
    slope_q97.5 = map_dbl(model,extract_slope_q97.5),
    #intercept = map_dbl(model,extract_intercept),
    margeffs = map(model, extract_marginal_effects),
    pred = map(model, predict_model)
    
  ) %>%
  unnest(margeffs) %>%
  arrange(slope)  %>%
  ungroup() %>%
  mutate(organism = forcats::fct_reorder(organism, slope))




# plot slopes and color those that the conf.int doesn't pass zero
int_counts_coefs %>% glimpse()


int_counts_coefs %>%
  select(organism, slope, slope_se, estimate, slope_q2.5, slope_q97.5) %>%
  # mutate(organism = forcats::fct_reorder(name, slope)) %>%
  ggplot(aes(x=organism, y = slope)) +
  geom_hline(yintercept = 0) +
  # geom_segment(aes(xend = name, 
  #                   y = slope_q2.5, yend = slope_q97.5)) +
  geom_segment(aes(xend = organism, 
                   y = slope - slope_se,
                   yend = slope + slope_se,
                   color = abs(slope) > abs(slope_se))) +
  geom_point(aes(color = abs(slope) > abs(slope_se))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 



# 8. merge datasets -------------------------------------------------------
int_counts_coefs_full <- 
  int_counts_coefs
rm(int_counts_coefs, int_counts_coefs_few)

int_counts_coefs_full[1,]$data[[1]] %>% distinct(tidalheight)
int_counts_coefs_full[1,]$model[[1]] %>% summary()


# merge with stis ---------------------------------------------------------
therm <- readr::read_csv(
  here::here(
    "data-processed",
    "species-thermal-affinities",
    "spp_thermal_affinities.csv"
  )
)


moddf <- int_counts_coefs_full %>% 
  left_join(therm)
moddf %>% distinct(organism)

# remove model from dataframe because they are very heavy
moddf <- moddf %>% select(-model)

# save --------------------------------------------------------------------
saveRDS(moddf,
        here::here("outputs",
                   "r2_response",
                   "abundance_change_slopes_counts_cattidalheight_HS_TRUNCATED.rds"))

rm(list = ls())




# -------------------------------------------------------------------------
# PT III: plot together-------------------------------------------------------------------
# -------------------------------------------------------------------------

theme_set(ggthemes::theme_few())

# data --------------------------------------------------------------------
# upload full df for count species slopes
new <- readRDS(here::here("outputs",
                            "r2_response",
                            "abundance_change_slopes_counts_cattidalheight_HS_TRUNCATED.rds")) %>%
  select(-data, -pred)
range(new$mean_monthly_mean)
range(new$slope)

old <- readRDS(
  here::here(
    "data-processed",
    "abundance-data",
    "abundance_change_slopes_counts_cattidalheight_HS.rds"
  )
) %>%
  select(-data, -pred)
range(old$mean_monthly_mean)
range(old$slope)



# upload raw temperature values in the study area
temp <- read.csv(here::here(
  "data-processed",
  "appledore-island-env-data",
  "appledore_temps_1982_2023.csv"
))



# make models of temp to get the model-predicted min and max
tempmax_mod_minmax <- broom::augment(lm(data=temp, max ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)
tempmean_mod_minmax <- broom::augment(lm(data=temp, mean ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)
tempmin_mod_minmax <- broom::augment(lm(data=temp, min ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)



# make annotation coords --------------------------------------------------
ann_y <- .25

# find coordinate limits
xlim <- c(8,15)
ylim <- c(-.27, .27)


# plot counts -------------------------------------------------------------
counts_mod_new <- lm(data = new %>% select(slope, mean_monthly_mean),
                 "slope ~ mean_monthly_mean")
summary(counts_mod_new)
counts_mod_new_au <- broom::augment(counts_mod_new,
                                new,
                                interval = "prediction")
counts_mod_new_au %>% glimpse()


counts_mod_old <- lm(data = old %>% select(slope, mean_monthly_mean),
                     "slope ~ mean_monthly_mean")
summary(counts_mod_old)
counts_mod_old_au <- broom::augment(counts_mod_old,
                                    old,
                                    interval = "prediction")
counts_mod_old_au %>% glimpse()



df_new <- counts_mod_new_au %>%
  distinct(organism, slope, slope_se, mean_monthly_mean, .upper, .lower, .fitted)  %>%
  mutate(df = "Winsorized to 99%")
df_old <- counts_mod_old_au %>%
  distinct(organism, slope, slope_se, mean_monthly_mean, .upper, .lower, .fitted)  %>%
  mutate(df = "Raw")

plot_df <- df_new %>%
  rbind(df_old)

compare_p <- ggplot(data = plot_df, 
       aes(x = mean_monthly_mean,
           y = slope, 
           group = df)) +
  
  # add background temperatures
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
             alpha = .7) +
  
  geom_hline(yintercept = 0,
             linetype = "longdash") +
  geom_ribbon(aes(ymin = .lower,
                  ymax = .upper),
              alpha = .4,
              color = "transparent",
              fill = "cyan3") +
  geom_line(aes(y = .fitted))  +
  geom_point(shape = 21, 
             size = 3,
             color = "black",
             fill = "cyan3") +
  facet_wrap(~df) +
  
  coord_cartesian(xlim = xlim,
                  ylim = ylim,
                  expand = F) +
  scale_x_continuous(   
    breaks = scales::pretty_breaks(n = 4),
    labels = ~paste0(.,"°"))  +
  labs(x = "Thermal Affinity\n(mean monthly average temperature of global occurrences)",
       y = "Coefficient of Abundance Change") +
  annotate(geom = "text",
           x = xlim[1] + .2,
           y = ann_y,
           label = paste(sprintf('\u2191'),"Increasing\n   Abundance") ,
           hjust = 0,
           vjust = 1,
           size = 3,
           lineheight = .8) +
  annotate(geom = "text",
           x = xlim[1] + .2,
           y = -ann_y,
           label = paste(sprintf('\u2193'),"Decreasing\n   Abundance") ,
           hjust = 0,
           vjust = 0,
           size = 3,
           lineheight = .8) +
  geom_rug(data = temp,
           inherit.aes = F,
           aes(x = mean)) +
  theme(legend.position = "none",
        strip.text = element_text(hjust = 0,
                                  size = 12)) +
  geom_text(
    inherit.aes=F,
    data = data.frame(
      df = c("Raw","Winsorized to 99%"),
      ann = c(
        round(summary(counts_mod_old)$coefficients["mean_monthly_mean","Estimate"], 3),
        round(summary(counts_mod_new)$coefficients["mean_monthly_mean","Estimate"], 3)
      ) 
    ) %>% mutate(ann = paste0("Slope = ",ann,"\np < 0.01")),
    aes(x = xlim[2] - .2,
        y = -ann_y,
        label = ann),
    hjust = 1,
    vjust = 0,
    size = 3,
    lineheight = .8
  ) 
  
compare_p  + ggview::canvas(8,4)

points <- readRDS("outputs/r2_response/truncate_points.rds")

library(patchwork)
p_full <- ((points + 
    theme(plot.margin = margin(l=0,r = 20)) 
  | compare_p) + 
  plot_layout(widths = c(1.5,8)) + 
  plot_annotation(tag_levels = "a") &
  theme(   plot.tag.position = c(0.02, 0.98))) 
  
p_full + ggview::canvas(9.5,4)

ggsave(p_full,
       filename = "outputs/r2_response/truncated_abundace_trend.png",
       width = 9.5,
       height = 4)
