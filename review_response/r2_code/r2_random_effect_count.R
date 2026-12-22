# Script to prep count species for modeling

# response 2 to reviewers:
# use random effects on some species as examples.


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(purrr)
library(brms)
library(tidyr)
library(marginaleffects)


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


# find mean between replicates --------------------------------------------
# because not all quadrats had replicates, we'll calculate a mean count per
# quadrats (e.g., averaging the 1 to 4 replicates of one transect x tidalheight)
counts2 <- counts %>%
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

counts2 %>% glimpse()

# find top spp
top_spp <- counts2 %>%
  group_by(organism) %>%
  summarize(sum = sum(countnum, na.rm=T)) %>%
  arrange(desc(sum)) %>%
  slice(1:5) %>%
  pull(organism)


counts3 <- counts2 %>%
  # add recentered year to make plotting easier
  mutate(year_zero = year - ( min(year)-1)) %>%
  # translate level into tidal height
  mutate(tidalheight = (13.5-level)*0.3048)   %>%
  # change to factor
  mutate(tidalheight = as.character(tidalheight))

counts3 %>% glimpse()
counts3 %>% filter(is.na(countnum))
rm(counts2)

# counts4:
counts4 <- counts3 %>% 
  mutate(density = countnum / 400 * 10000) %>%
  select(-countnum) %>%
  mutate(density_nonzero = ifelse(density == 0, 0.01, density)) %>%
  filter(!is.na(density_nonzero))

# model with random effects:
find_regression_slopes <- function(df){
  brm(density_nonzero ~ year_zero + tidalheight + (1|transect),
      data=df, family=Gamma(link="log"),
      #prior=c(prior(normal(0,2),class="Intercept"),
      #        prior(normal(0,2),class="b"),
      #        prior(gamma(0.01,0.01),class="shape")),
      chains=4,iter=4000, cores=4, init = "0", inits=NULL,
      control = list(adapt_delta = 0.99)#,
      #backend = "cmdstanr"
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
                          variables = c("year_zero"))
  marg_effs %>%
    as.data.frame() %>%
    select(estimate,
           conf.low,
           conf.high) %>%
    return()
}


predict_model <- function(model){
  conditional_effects(model, 
                      effects = c("year_zero:tidalheight"),
                      resolution = length(unique(model$data$year_zero))#,
                      # here is where i would add tidal level if i want to! 
                      # as conditions_init
                      #int_conditions = list(tidalheight = c("4.524","2.436","0"))
  )[[1]][,c("tidalheight","estimate__","lower__","upper__","year_zero")]
}



# test functions ----------------------------------------------------------
tester <- counts4 %>% filter(organism == top_spp[[1]])
tester_mod <- find_regression_slopes(tester)
summary(tester_mod)
extract_slope(tester_mod)
extract_slope_se(tester_mod)
extract_slope_q2.5(tester_mod)
extract_slope_q97.5(tester_mod)
extract_marginal_effects(tester_mod)


# apply funcitons ---------------------------------------------------------

int_randEff_mods <- counts4 %>%
  
  # filter to top spp
  filter(organism %in% top_spp) %>%
  
  group_by(organism) %>%
  nest() %>%
  
  #  ungroup() %>%
  #  slice(1:3) %>%
  
  
  mutate(
    # mutate a column with full model details
    model = map(.x = data,
                .f = find_regression_slopes)
  )



int_counts_coefs <- int_randEff_mods %>%
  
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


# get original slopes
orig <- readRDS(
        here::here("data-processed",
                   "abundance-data",
                   "abundance_change_slopes_counts_cattidalheight_HS.rds"))


p <- orig %>%
  filter(organism %in% top_spp) %>%
  select(any_of(colnames(int_counts_coefs))) %>%
  mutate(type = "summarized") %>%
  rbind(int_counts_coefs %>% select(-model) %>% mutate(type = "transect effect")) %>%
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
  
p + ggview::canvas(3.5,3.5)


saveRDS(p,
        file = "outputs/r2_response/abundance_count_randomeff_p.rds")




# -------------------------------------------------------------------------
# -------------------------------------------------------------------------
# -------------------------------------------------------------------------

# 
# 
# # 8. merge datasets -------------------------------------------------------
# int_counts_coefs_full <- 
#   int_counts_coefs
# rm(int_counts_coefs, int_counts_coefs_few)
# 
# int_counts_coefs_full[1,]$data[[1]] %>% distinct(tidalheight)
# int_counts_coefs_full[1,]$model[[1]] %>% summary()
# 
# 
# # merge with stis ---------------------------------------------------------
# therm <- readr::read_csv(
#   here::here(
#     "data-processed",
#     "species-thermal-affinities",
#     "spp_thermal_affinities.csv"
#   )
# )
# 
# 
# moddf <- int_counts_coefs_full %>% 
#   left_join(therm)
# moddf %>% distinct(organism)
# 
# # remove model from dataframe because they are very heavy
# moddf <- moddf %>% select(-model)
# 
# # save --------------------------------------------------------------------
# saveRDS(moddf,
#         here::here("data-processed",
#                    "abundance-data",
#                    "abundance_change_slopes_counts_cattidalheight_HS_random_effect.rds"))
# 
# saveRDS(warnings,
#         here::here("data-processed",
#                    "abundance-data",
#                    "abundance_change_slopes_counts_cattidalheight_HS_random_effect_model_warnings.rds"))
# 
# rm(list = ls())
# 
# moddf <- readRDS( here::here("data-processed",
#                              "abundance-data",
#                              "abundance_change_slopes_counts_cattidalheight_HS_random_effect.rds"))
# 
# warnings <- readRDS(     here::here("data-processed",
#                                     "abundance-data",
#                                     "abundance_change_slopes_counts_cattidalheight_HS_random_effect_model_warnings.rds"))
# warnings <- dplyr::last_dplyr_warnings(n = Inf)
# 
# # find organisms that produced warnings:
# warn_spp <- list()
# for(i in 1:length(warnings)){
#   
#   message <- warnings[[i]]$message[[2]]
#   
#   spp <- stringr::str_match(message, 'organism = \\"([^\\"]+)\\"')[, 2]
#   warn <- warnings[[i]]$parent
# 
#   warn_df <- data.frame(
#     "organism" = spp,
#     "warning" = warn$message
#   )
#   
#   warn_spp[[i]]<- warn_df
#   
#   print(i)
# }
# 
# exclude <- warn_spp %>%
#   bind_rows() %>%
#   distinct(organism) %>% pull()
# 
# moddf %>% glimpse()
# moddf %>% filter(!is.na(mean_monthly_mean)) %>% distinct(organism)
# 
# 
# moddf %>% 
#   select(organism, mean_monthly_mean, perc_monthly_min_05, perc_monthly_max_95, slope) %>%
#   filter(!organism %in% exclude) %>%
#   ggplot(aes(y = slope,
#              x = mean_monthly_mean)) +
#   geom_point() +
#   geom_smooth(method = "lm")
# 
# 
# moddf$data[[1]] %>%
#   summarize(sum = sum(density_nonzero))
# moddf %>% 
#   group_by(organism) %>%
#   mutate(totaldens = purrr::map_dbl(
#     .x = data,
#     .f = ~sum(.x$density_nonzero)
#   )) %>% 
#   ggplot(aes(x = totaldens)) +
#   scale_x_log10() +
#   geom_histogram() + 
#   geom_vline(xintercept = 200)
# 
# moddf %>% 
#   group_by(organism) %>%
#   mutate(totaldens = purrr::map_dbl(
#     .x = data,
#     .f = ~sum(.x$density_nonzero)
#   )) %>%
#   select(organism, mean_monthly_mean, perc_monthly_min_05, perc_monthly_max_95, slope) %>%
# 
#   ggplot(aes(y = slope,
#              x = mean_monthly_mean)) +
#   geom_point() +
#   geom_smooth(method = "lm")
# 
# # plot all for species ---------------------------------------------------------
# moddf %>% glimpse()
# 
# 
# int_count_coefs_full_plotdf <- moddf %>% 
#   # put organisms in order by slope
#   mutate(organism = forcats::fct_reorder(organism, slope)) %>%
#   select(organism, slope, pred) %>%
#   # unnest the predictions value
#   unnest(pred) 
# 
# counts_points <- moddf %>% 
#   select(organism, data) %>%
#   unnest(data) %>%
#   mutate(organism = factor(organism, 
#                            levels = levels(int_count_coefs_full_plotdf$organism)))
# 
# # add in coordinate for the max point of each species
# int_count_coefs_full_plotdf2 <- int_count_coefs_full_plotdf %>% 
#   left_join(counts_points %>% 
#               group_by(organism)%>% 
#               summarize(max_y = max(density_nonzero)) %>%
#               ungroup()) %>%
#   group_by(organism) %>%
#   mutate(max_y = pmax(max_y, max(upper__))) %>% ungroup() %>%
#   mutate(organism = factor(organism, 
#                            levels = levels(int_count_coefs_full_plotdf$organism)))
# 
# # make the max y coordinate whichever is bigger of the
# # max point, or the max upper bound
# 
# count_trends <- int_count_coefs_full_plotdf2 %>%
#   ggplot(aes(y = estimate__, x = year_zero+1981,
#              group = tidalheight)) +
#   geom_ribbon(aes(ymin=lower__,
#                   ymax=upper__,
#                   #fill = height_char
#   ),
#   fill = "cyan3",
#   alpha=0.4) +
#   geom_hline(yintercept = 0)+
#   geom_text(data = . %>% 
#               group_by(organism) %>% arrange(desc(upper__)) %>% slice(1) %>%
#               mutate(annotate = round(slope, 3)),
#             aes(
#               label = annotate, 
#               x = 1+1981, y = max_y,
#               hjust = -0.15, vjust = 1),
#             size = 4,
#             stat="unique") +
#   geom_point(data = counts_points %>%
#                mutate(organism = factor(organism, levels = levels(int_count_coefs_full_plotdf2$organism))),
#              aes(y = density_nonzero),
#              size = .3, alpha = .3) +
#   geom_line(linewidth = .2) +
#   facet_wrap(~organism, 
#              scales = "free_y",
#              labeller = label_wrap_gen(width=20),
#              nrow = 6)  +
#   ggthemes::theme_few(base_size = 14) +
#   theme(strip.text.x = element_text(size=13,
#                                     face = "italic",
#                                     margin = margin(b=0,t=1),
#                                     lineheight=.85),
#         panel.border = element_rect(color = "transparent",fill = "transparent"),
#         panel.spacing.y = unit(10,"pt"),
#         panel.spacing.x = unit(20,"pt"),
#         plot.title = element_text(size=24),
#         legend.position = "bottom",
#         legend.direction = "horizontal",
#         legend.justification = c(.5,1),
#         legend.title = element_text(size=16),
#         legend.text = element_text(size=13),
#         legend.background  = element_rect(color = "black", size=.5),
#         strip.clip = "off"
#   ) +
#   guides(fill=guide_legend(title.position="top", 
#                            title.hjust =0)) +
#   labs(y=NULL,
#        x=NULL,
#        fill = "Tidal Height",
#        title = expression(paste("Density trends over time"))) +
#   theme(axis.text.x = element_text(angle= 45, 
#                                    hjust = 1, 
#                                    vjust = 1),
#         panel.spacing.x = unit(0.2,"lines"),
#         panel.spacing.y = unit(.2, "lines"))
# 
# count_trends + ggview::canvas(10, 10)
# 
# # save
# ggsave(count_trends,
#        filename = "outputs/abundance-change/all_trends_counts_HS_random_effect.png",
#        width = 10,
#        height = 10,
#        dpi = 300)
# 
# 
# 
# 
# 
# # model slopes with therm -------------------------------------------------
# slopemod <- lm(data = moddf[1:21,],
#                formula = "slope ~ mean_monthly_mean")
# summary(slopemod)
# plot(slopemod)
# slopemod_au <- broom::augment(slopemod,
#                               moddf[1:21,],
#                               interval = "prediction")
# 
# slopemod_au %>%
#   ggplot(aes(x = mean_monthly_mean,
#              y = slope)) +
#   geom_ribbon(aes(ymin = .lower,
#                   ymax = .upper),
#               fill = "cyan4",
#               alpha = .2) +
#   geom_line(aes(y = .fitted)) +
#   geom_point() +
#   # ggrepel::geom_text_repel(aes(label = organism)) +
#   geom_hline(yintercept = 0)
# 
# 
# rm(list = ls())
# gc()
