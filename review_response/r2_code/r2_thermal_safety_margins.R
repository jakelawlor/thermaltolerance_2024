# find thermal safety margins of species' groups across time


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(multcompView)
library(ggtext)

# data --------------------------------------------------------------------
# upload full sampling to get year groups
pa <- readr::read_csv(
  here::here(
    "data-processed",
    "appledore-survey-data",
    "pa-with-therm",
    "pa-with-therm-all.csv"
  )
) %>%  filter(!is.na(mean_monthly_mean))


# use the highly-sampled quadrats only to standardize sampling
pa_therm_filtered <- readr::read_csv(
  here::here(
    "data-processed",
    "appledore-survey-data",
    "pa-with-therm",
    "pa-with-therm-highly-sampled.csv"
  )
) %>% filter(!is.na(mean_monthly_mean))


# upload traits to see how many of each species are in each group ---------
traits <- readr::read_csv("data-raw/spp_traits/functional_traits_completed_2.csv") %>%
  mutate(trait_group = case_when(motility_adult == "sessile" & group == "Invertebrate" ~ "Sessile Invertebrate",
                                 motility_adult == "motile" & group == "Invertebrate" ~ "Motile Invertebrate",
                                 group == "Algae" ~ "Algae"
  )) %>%
  rename(organism = gen_spp)

pa <- pa %>% left_join(traits)
pa_therm_filtered <- pa_therm_filtered %>% left_join(traits)


# separate by year group
unique <- unique(pa$year) %>% sort()
y1 <- unique[1:10]#1982:1991
y2 <- unique[11:20]#1992:2001
y3 <- unique[21:30]#2002:2012
y4 <- unique[31:40]#2013:2023

pa_therm_filtered <- pa_therm_filtered %>% 
  mutate(tidalheight = (13-level)*.348)  %>%
  mutate(year_group = case_when(
    year %in% y1 ~ 1,
    year %in% y2 ~ 2,
    year %in% y3 ~ 3,
    year %in% y4 ~ 4
  ))
#rm(unique, y1,y2,y3,y4, pa)



# find entering species ---------------------------------------------------
pa_across_years <- pa_therm_filtered %>% 
  filter(replicate == 1) %>%
  group_by(organism, mean_monthly_mean, perc_monthly_min_05, mean_monthly_min, perc_monthly_max_95, mean_monthly_max, trait_group, invasive_gom) %>% 
  distinct(year_group) %>%
  mutate(present = TRUE) %>%
  ungroup() %>%
  mutate(organism = forcats::fct_reorder(organism, mean_monthly_mean)) 

pa_across_years %>%  
  ggplot(aes(x = year_group,
             y = organism)) +
  geom_tile() +
  coord_equal()

pa_pivot <- pa_across_years %>%
  tidyr::pivot_wider(names_from = year_group,
                     names_prefix = "yg_",
                     values_from = present)  %>%
  mutate(org_group = case_when(
    # first, if species is present in first 2 groups, but not last 2, consider disappearing
    (yg_1 == TRUE ) & (is.na(yg_4)) ~ "Disappearing",
    # second, if species is absent in first 2 groups, but present in last 2, added
    (is.na(yg_1)) & (yg_4 == TRUE) ~ "Arriving",
    yg_1 == T & yg_2 == T & yg_3 == T & yg_4 == T ~ "Persistent",
    TRUE ~ "Rare / Other"
    
  ))

pa_pivot2 <- pa_pivot %>%  
  tidyr::pivot_longer(cols = c("yg_1":"yg_4"),
                      names_to = "year_group",
                      values_to = "present") %>%
  tidyr::drop_na(present) %>%
  # add asterisk to organisms that are invasive
  mutate(organism_label = paste0("<i>",organism,"</i>")) %>%
  mutate(organism_label = case_when(invasive_gom == "yes" ~ paste0(organism_label,"<b> *</b>"),
                                    TRUE ~ organism_label)) %>%
  mutate(organism_label = forcats::fct_reorder(organism_label, mean_monthly_mean)) %>%
  mutate(org_group = factor(org_group,
                            levels = c("Disappearing","Persistent","Rare / Other","Arriving")))


# make fill scale that will apply to all plots
fill_scale <- {
  scale_fill_manual(values = c(Arriving = "magenta3",
                               Disappearing = "darkturquoise",
                               Persistent = "grey70",
                               `Rare / Other` = "grey85")) 
}

p_time <- pa_pivot2 %>%
  ggplot(aes(x = year_group,
             y = organism_label, 
             fill = org_group)) +
  geom_tile() +
  geom_segment(aes(x = "yg_4",
                   xend = "yg_4",
                   y = 1,
                   yend = length(unique(organism))),
               position = position_nudge(x=  1.5),
               arrow = arrow(ends = "both")) +
  annotate(geom = "text",
           x = 5.8,
           y = 15,
           angle = -90,
           label = "Cooler Affinity",
           vjust = 0,
           hjust = .5,
           size = 5) +
  annotate(geom = "text",
           x = 5.8,
           y = 65,
           angle = -90,
           label = "Warmer Affinity",
           vjust = 0,
           hjust = .5,
           size = 5) +
  fill_scale +
  scale_x_discrete(breaks = c("yg_1","yg_2","yg_3","yg_4"),
                   labels = c("1982-91","1992-01","2002-12","2013-23")
  ) +
  ggthemes::theme_few() +
  annotate(geom = "rect", 
           xmin = .5, 
           xmax = 4.5,
           ymin = .5,
           ymax = length(unique(pa_pivot2$organism))+.5,
           color = "black",
           fill = "transparent") +
  coord_cartesian(xlim = c(0.5,7),
                  expand = F) +
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1,
                                   vjust = 1),
        legend.position = "none",
        panel.border = element_blank(),
        axis.text.y = element_markdown())  +
  labs(x = NULL,
       y = NULL)

p_time + ggview::canvas(width = 4, height = 12, unit = "in") 


pa_pivot2_summary <- pa_pivot2 %>% 
  distinct(organism, across(contains("monthly_")), org_group, trait_group, invasive_gom)


response_spp_list <- pa_pivot2 %>% 
  distinct(organism, org_group)
saveRDS(response_spp_list, file = "outputs/r2_response/sp_response_groups.rds")


# thermal safety margins by individual species ----------------------------
# get appledore temp

temp <- read.csv(here::here(
  "data-processed",
  "appledore-island-env-data",
  "appledore_temps_1982_2023.csv"
))

# add in grouped years
temp <- temp %>%
  mutate(year_group = case_when(
    sample_year %in% min(y1):max(y1) ~ 1,
    sample_year %in% min(y2):max(y2) ~ 2,
    sample_year %in% min(y3):max(y3) ~ 3,
    sample_year %in% min(y4):max(y4) ~ 4
  ))



# make models of temp to get the model-predicted min and max
temp$fittedmax <- broom::augment(lm(data=temp, max ~ sample_year)) %>%  pull(.fitted)
temp$fittedmean  <- broom::augment(lm(data=temp, mean ~ sample_year)) %>% pull(.fitted)
temp$fittedmin  <- broom::augment(lm(data=temp, min ~ sample_year)) %>% pull(.fitted)

temp_summary <- temp %>%
  group_by(year_group) %>%
  summarize(mean = mean(fittedmean),
            min = mean(fittedmin),
            max = mean(fittedmax)) %>%
  mutate(year_group = paste0("yg_",year_group))


pa_pivot2 %>% 
  select(organism, mean_monthly_mean, perc_monthly_min_05, perc_monthly_max_95,
         year_group, org_group) %>%
  tidyr::pivot_longer(cols = c("mean_monthly_mean",
                               "perc_monthly_min_05",
                               "perc_monthly_max_95"),
                      names_to = "var",
                      values_to = "sti") %>%
  left_join()

 pa_pivot2 |>
  mutate(
    TSM = trait_mean - ambient_temp,
    t_crit = qt(0.975, df = n_species - 1),
    conf.low = TSM - t_crit * SE,
    conf.high = TSM + t_crit * SE,
    p.value = 2 * pt(-abs(TSM / SE), df = n_species - 1),
    significance = case_when(
      conf.low > 0 ~ "Positive",
      conf.high < 0 ~ "Negative",
      TRUE ~ "Not significant"
    )
  )


margins <- pa_pivot2 %>%
  group_by(org_group) %>% 
  select(-year_group, -present) %>%
  distinct() %>%
  group_by(org_group) %>%
  summarize(n_spp = n_distinct(organism),
            mean_sti = mean(mean_monthly_mean),
            mean_sti_se = plotrix::std.error(mean_monthly_mean),
            max_sti = mean(perc_monthly_max_95),
            max_sti_se = plotrix::std.error(perc_monthly_max_95),
            min_sti = mean(perc_monthly_min_05),
            min_sti_se = plotrix::std.error(perc_monthly_min_05)) %>%
  tidyr::nest() %>%
  slice(rep(1, each = 4)) %>%
  mutate(year_group = paste0("yg_",c(1:4))) %>%
  tidyr::unnest(data) %>%
  left_join(temp_summary) %>%
  mutate(
    mean_margin = mean_sti - mean,
    max_margin = max_sti - max,
    min_margin = min_sti - min,
    
    # Critical t-value for 95% confidence intervals
    t_crit = qt(0.975, df = n_spp - 1),
    
    # Lower and upper confidence intervals
    mean_margin_lwr = mean_margin - t_crit * mean_sti_se,
    mean_margin_upr = mean_margin + t_crit * mean_sti_se,
    max_margin_lwr = max_margin - t_crit * max_sti_se,
    max_margin_upr = max_margin + t_crit * max_sti_se,
    min_margin_lwr = min_margin - t_crit * min_sti_se,
    min_margin_upr = min_margin + t_crit * min_sti_se,
    
    # Significantly different from zero (TRUE/FALSE)
    mean_margin_sig = mean_margin_lwr > 0 | mean_margin_upr < 0,
    max_margin_sig = max_margin_lwr > 0 | max_margin_upr < 0,
    min_margin_sig = min_margin_lwr > 0 | min_margin_upr < 0
  ) 
  
margins %>% glimpse()


margin_pivot <- margins %>% 
  select(org_group, year_group, contains("margin")) %>% 
  rename(
    mean_margin_value = mean_margin,
    max_margin_value = max_margin,
    min_margin_value = min_margin
  ) %>%
  tidyr::pivot_longer(
    cols = contains("margin"),
    names_to = c("margin", ".value"),
    names_pattern = "(.*_margin)_(.*)"
  ) %>%
  left_join(margins %>% 
              select(org_group, year_group, contains("_se")) %>%
              distinct() %>%
              tidyr::pivot_longer(
                cols = contains("_se"),
                names_to = "margin",
                values_to = "se"
              ) %>%
              mutate(margin = recode(margin,
                                     "mean_sti_se" = "mean_margin",
                                     "min_sti_se" = "min_margin",
                                     "max_sti_se" = "max_margin")),
            by = c("org_group", "year_group", "margin")) %>%
  filter(org_group != "Rare / Other") %>%
  mutate(
    margin = recode(margin,
                    "max_margin" = "Warm Margin",
                    "mean_margin" = "Mean Margin",
                    "min_margin" = "Cold Margin"),
    margin = factor(margin, levels = c("Cold Margin",
                                       "Mean Margin",
                                       "Warm Margin"))
  ) %>%
  rename(margin_value = value)
  

margin_p <- margin_pivot %>%
  
  # add an alpha value for when species were not actually there
  mutate(alpha = case_when(
    org_group == "Disappearing" & year_group == "yg_4" ~ "Not present",
    org_group == "Arriving" & year_group == "yg_1" ~ "Not present",
    TRUE ~ "Present"
  )) %>%
  
  mutate(year_group = as.numeric(stringr::str_remove(year_group, "yg_"))) %>%
  
  ggplot(aes(x = year_group,
             y = margin_value,
             color = org_group,
             alpha = alpha)) + 
  geom_hline(yintercept = 0, linewidth = .25, color = "grey20") +
  geom_line(position = position_dodge(width = .5)) +
  geom_linerange(aes(ymin = lwr,
                     ymax = upr),
                 position = position_dodge(width = .5)) +
  geom_point(aes(group = org_group),
             position = position_dodge(width = .5), 
             color = "white", shape= 19, alpha = 1) + 
  geom_point(aes(shape = alpha,  group = org_group),
             position = position_dodge(width = .5), fill = "white") + 
  facet_grid(~margin)+
  scale_color_manual(values = c(Arriving = "magenta3",
                                Disappearing = "darkturquoise",
                                Persistent = "grey70")) + 
  scale_alpha_manual(values = c(.4,1)) +
  scale_shape_manual(values = c(21, 19)) + 
  scale_x_continuous(breaks = c(1:4),
                     labels = c("1982-91","1992-01","2002-12","2013-23"))+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1, 
                                   vjust = 1)) +
  labs(color = "Response group",
       alpha = NULL,
       shape = NULL,
       x = "Temporal bin",
       y = "Thermal Safety Margin (°C)") +
  scale_y_continuous(labels = ~paste0(.,"°")) +
  geom_text(#data = . %>% filter(sig == T),
            aes(x = year_group,
                y = upr + .1,
                label = ifelse(sig == T,"*","")),
            position = position_dodge(width = .5),
            size = 6,
            show.legend = F) +
  coord_cartesian(ylim = c(-4,5.5))
  
margin_p + ggview::canvas(7.5,2.75)
ggsave(margin_p,
       filename= "outputs/r2_response/thermal_margins.png",
       width = 7.5,
       height = 2.75)



# plot with SE instead of student T CI ------------------------------------
margin_p <- margins %>% 
  select(org_group, 
         year_group,
         contains("margin")) %>% 
  tidyr::pivot_longer(cols = contains("margin"),
                      names_to = "margin",
                      values_to = "margin_value") %>%
  left_join(margins %>% 
              select(org_group, year_group, contains("_se")) %>%
              distinct() %>%
              tidyr::pivot_longer(cols = contains("_se"),
                                  names_to = "margin",
                                  values_to = "se") %>%
              mutate(margin = recode(margin,
                                           "mean_sti_se" = "mean_margin",
                                           "min_sti_se" = "min_margin",
                                           "max_sti_se" = "max_margin"))
              ) %>%
  
  filter(!org_group == "Rare / Other") %>%
  mutate(margin  = recode(margin,
                           "max_margin" ="Warm Margin"  ,
                           "mean_margin"="Mean Margin",
                           "min_margin" ="Cold Margin"  )) %>%
 # mutate(margin = factor(margin))
  
  # add an alpha value for when species were not actually there
  mutate(alpha = case_when(
    org_group == "Disappearing" & year_group == "yg_4" ~ "Not present",
    org_group == "Arriving" & year_group == "yg_1" ~ "Not present",
    TRUE ~ "Present"
  )) %>%
  
  mutate(year_group = as.numeric(stringr::str_remove(year_group, "yg_"))) %>%
  
  ggplot(aes(x = year_group,
             y = margin_value,
             color = org_group,
             alpha = alpha)) + 
  geom_hline(yintercept = 0, linewidth = .25, color = "grey20") +
  geom_point(aes(shape = alpha,  group = org_group),
             position = position_dodge(width = .5)) + 
  geom_linerange(aes(ymin = margin_value - se,
                     ymax = margin_value + se),
                 position = position_dodge(width = .5)) +
  facet_grid(~margin)+
  geom_line(position = position_dodge(width = .5)) +
  scale_color_manual(values = c(Arriving = "magenta3",
                                Disappearing = "darkturquoise",
                                Persistent = "grey70")) + 
  scale_alpha_manual(values = c(.4,1)) +
  scale_shape_manual(values = c(4, 19)) + 
  scale_x_continuous(breaks = c(1:4),
                     labels = c("1982-91","1992-01","2002-12","2013-23"))+
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1, 
                                   vjust = 1)) +
  labs(color = "Response group",
       alpha = NULL,
       shape = NULL,
       x = "Temporal bin",
       y = "Thermal Safety Margin (°C)") +
  scale_y_continuous(labels = ~paste0(.,"°"))

margin_p + ggview::canvas(7.5,2.75)
ggsave(margin_p,
       filename= "outputs/r2_response/thermal_margins.png",
       width = 7.5,
       height = 2.75)


rm(list = ls())
