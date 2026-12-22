# Script to prep count species for modeling

# response 2 to reviewers:
# use random effects on some species as examples. COVER data


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(purrr)
library(brms)
library(tidyr)
library(marginaleffects)


# prep percent cover species for abundance modeling

# HIGHLY SAMPLED ONLY





# data --------------------------------------------------------------------
cover <- readr::read_csv(here::here(
  "data-processed",
  "appledore-survey-data",
  "cover_abundance_filtered.csv"
))

cover %>% glimpse()
cover %>% filter(is.na(pc_num)) %>% distinct(percent_cover)
cover %>% distinct(organism)
# note that we start with 65 organisms total

# filter to highly sampled transects and quadrats -------------------------
hs <- readr::read_csv("data-processed/appledore-survey-data/pa-with-therm/pa-with-therm-highly-sampled.csv")
hs <- hs %>% distinct(transect, level, year)

cover <- cover %>% inner_join(hs)
rm(hs)

# model abundance change --------------------------------------------------

# first, find mean by replicate 
# because most do not have replicates, but some have up to 4
# find the mean between replicates for each sample
cover2 <- cover %>%
  group_by(year, transect, level, organism) %>% 
  summarize(
    # cout how many replicates in each group
    n_rep = n(),
    # average percent cover between replicates 
    # removing NAs here, which are correct and should not be zero
    pc_num = mean(pc_num,na.rm=T),
    # find if the organism is present in any replicate
    pres = any(pres)) %>% 
  ungroup() 
range(cover2$n_rep)
mean(cover2$n_rep)
range(cover2$pc_num, na.rm=T)
sort(cover2$pc_num, decreasing = T)[1:10]
cover2 %>% glimpse()
rm(cover)


# find top spp
top_spp <- cover2 %>%
  group_by(organism) %>%
  summarize(sum = sum(pc_num, na.rm=T)) %>%
  arrange(desc(sum)) %>%
  slice(1:10) %>%
  pull(organism)



cover3 <- cover2 %>%
  # add recentered year to make plotting easier
  mutate(year_zero = year - ( min(year)-1)) %>%
  
  # translate level into tidal height
  mutate(tidalheight = (13.5-level)*0.3048)   %>%

  # change to factor
  mutate(tidalheight = as.character(tidalheight))




# filter to only species present in 3+ years of the data ------------------
multiyear_spp <- cover3 %>% 
  filter(pc_num > 0) %>%
  group_by(organism) %>%
  distinct(year) %>%
  count(name = "years_pres")
cover3 %>% distinct(organism) # 59 organisms to start

cover4 <- cover3 %>%
  left_join(multiyear_spp) %>%
  filter(years_pres > 3)
cover4 %>% distinct(organism)
# by subsetting the data to only organisms in 3+ years of sampling, 
# we cut down to 43 species
rm(cover3)
multiyear_spp %>%
  filter(years_pres <= 3)
rm(multiyear_spp)


# remove instances where an organism only has data (including zeros)
# once in a given level
cover5 <- cover4 %>%
  group_by(organism, level) %>% 
  add_count(name = "nrow_in_level") %>%
  filter(nrow_in_level > 1) %>%
  select(-nrow_in_level) %>%
  ungroup()
rm(cover4)

# some tidal levels are never sampled again past 2004 - remove those
# technically, we'll remove levels that are sampled for < 20 years

# NOTE: now that we're using highly sampled dataset, this step doesn't do anyhting
levels_sampled <- 
  cover5 %>%
  group_by(level) %>%
  distinct(year) %>% 
  count(name = "n_years_level_sampled")

cover6 <- cover5 %>%
  left_join(levels_sampled) %>%
  filter(n_years_level_sampled > 20) %>%
  select(-n_years_level_sampled)
rm(cover5, levels_sampled)


# first, make dataset with percent cover ranging 0-1
cover7 <- cover6 %>%
  mutate(percent_cover_beta = pc_num/100) %>%
  filter(!is.na(pc_num)) 
rm(cover6)
range(cover7$percent_cover_beta)

# change values over 100
cover7$percent_cover_beta[cover7$percent_cover_beta > 1] <- 1

cover7 %>% glimpse()

# 3. Subset to test -------------------------------------------------------
# subset data to only one species to test modeling function
testdf <- cover7 %>%
  filter(organism == top_spp[1]) 
hist(testdf$percent_cover_beta)

testdf %>%
  ggplot(aes(x=year_zero, y=percent_cover_beta)) +
  geom_point() +
  geom_smooth(method="lm")

testdf %>%
  ggplot(aes(x=year_zero, y=percent_cover_beta)) +
  geom_point() +
  geom_smooth(method="lm") +
  facet_wrap(~tidalheight, scales = "free_y") +
  scale_y_continuous(labels = scales::percent_format())
# in this case, trends show clear declines in percent cover 
# at basically every tidal height over time



# make functions:
# Create Functions to Map on data -------------------------------------------------

make_prior <- function(df){
  mean_transformed <- c(brms::logit_scaled(mean(df$percent_cover_beta)))
  intercept_prior <- tapply(mean_transformed,1,
                            FUN = function(x) paste0("prior(normal(",x,", 1), coef= 'Intercept')"))
  prior2 <- eval(parse(text = intercept_prior))
  return(prior2)
}

find_regression_slopes <- function(df,prior){
  ordbetareg(percent_cover_beta ~ year_zero + tidalheight + (1|transect),
             data=df, 
             true_bounds = c(0,1),
             chains=4,iter=2000,refresh=100,
             cores = 4,
             control = list(adapt_delta = 0.95),
             backend = "cmdstanr"
  )
}



extract_slope <- function(model){
  fixef(model)["year_zero","Estimate"]
}

extract_slope_se <- function(model){
  fixef(model)["year_zero","Est.Error"]
}

extract_slope_q2.5 <- function(model){
  fixef(model)["year_zero","Q2.5"]
}

extract_slope_q97.5 <- function(model){
  fixef(model)["year_zero","Q97.5"]
}


extract_marginal_effects <- function(model){
  marg_effs <- avg_slopes(model,
                          newdata = model$data,
                          variables = c("year_zero"),
                          # allow_new_levels = T,
                          type = "response"
  )
  marg_effs %>%
    as.data.frame() %>%
    select(term,
           estimate,
           conf.low,
           conf.high) %>%
    return()
}


predict_model <- function(model){
  conditional_effects(model, 
                      effects = c("year_zero:tidalheight"),
                      resolution = length(unique(model$data$year_zero))
  )[[1]][,c("tidalheight","estimate__","lower__","upper__","year_zero")]
}




# test functions ----------------------------------------------------------
tester <- cover7 %>% filter(organism == top_spp[[1]])
tester %>% glimpse()
tester_mod <- find_regression_slopes(tester)
summary(tester_mod)
extract_slope(tester_mod)
extract_slope_se(tester_mod)
extract_slope_q2.5(tester_mod)
extract_slope_q97.5(tester_mod)
extract_marginal_effects(tester_mod)



# 6. Apply functions to full dataset -------------------------------------

# add priors and models in a for loop instead
data_nested <- cover7 %>%
  group_by(organism) %>%
  nest() %>%
  filter(organism %in% top_spp)

data_nested$model <- NA

data_nested$model <- purrr::map(.x = data_nested$data,
                                .f = ~find_regression_slopes(df = .x),
                                 .progress = T)



# extract coefficients
int_cover_coeffs <- data_nested %>%
  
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
int_cover_coeffs %>% glimpse()


int_cover_coeffs %>%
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



# save
orig <- readRDS(
        here::here("data-processed",
                   "abundance-data",
                   "abundance_change_slopes_cover_cattidalheight_HS.rds"))

p_cover <- orig %>%
  filter(organism %in% top_spp) %>%
  select(any_of(colnames(int_cover_coeffs))) %>%
  mutate(type = "summarized") %>%
  rbind(int_cover_coeffs %>% select(-model) %>% mutate(type = "transect effect")) %>%
  mutate(organism = forcats::fct_reorder(organism, slope)) %>%
  ggplot(aes(x = organism,
             y = slope, color = type, shape = type)) +
  geom_pointrange(aes(ymin = slope - slope_se,
                      ymax = slope + slope_se),
                  position = position_dodge(width = .5)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_manual(values = c("black","grey")) +
  theme(legend.position = "inside",
        legend.position.inside = c(.98,0.02),
        legend.justification = c(1,0)) +
  labs(x = NULL,
       y = 'Model slope ± SE',
       color = "Model",
       shape = "Model") +
  scale_x_discrete(labels = ~stringr::str_wrap(.,8)) 

p_cover + ggview::canvas(3.5,3.5)



p_count <- readRDS(file = "outputs/r2_response/abundance_count_randomeff_p.rds")


theme_set(ggthemes::theme_few() +
            theme(axis.text.x = element_text(face = "italic",
                                             lineheight = .65),
                  legend.key.size = rel(.8),
                  legend.title = element_text(size = rel(.8), margin = margin(b= 2)),
                  legend.text = element_text(size = rel(.8))))

ylims <- c(-.25,.25)

p <- cowplot::plot_grid(p_count + coord_cartesian(ylim = ylims) +
                          labs(title = "Density Species") +
                          theme( legend.position = "inside",
                                 legend.position.inside = c(0.02,.98),
                                 legend.justification = c(0,1)),
                   p_cover + coord_cartesian(ylim = ylims) + 
                     labs(title = "Percent Cover Species",
                          y = NULL) +
                     theme( legend.position = "inside",
                            legend.position.inside = c(0.02,.98),
                            legend.justification = c(0,1)),
                   rel_widths = c(3,5),
                   labels = c("a","b"))

p + ggview::canvas(8,3)


ggsave(p,
       filename = "outputs/r2_response/sensitivity_transect_effect.png",
       width = 8,
       height = 3)
