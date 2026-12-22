# calculate CTI across intertidal heights
# (average abundances within replicates then acros transects)


# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(tidyr)
library(lme4)
theme_set(ggthemes::theme_few())





# data --------------------------------------------------------------------
# get raw cover data
temptrend <- readr::read_csv("data-processed/cti-data/temp-change-augment.csv")
tempmod <- readRDS("data-processed/cti-data/temp-change-model.rds")
first_temp <- predict(tempmod, list(year= 1982))
last_temp <- predict(tempmod, list(year= 2023))

# stis
therm <- readr::read_csv("data-processed/species-thermal-affinities/spp_thermal_affinities.csv")

# highly sampled sites
hs <- readr::read_csv("data-processed/cti-data/cti-data-highly-sampled.csv") %>% distinct(year, transect, level)

# percent cover
cover <- readr::read_csv("data-processed/appledore-survey-data/cover_abundance_filtered.csv")
cover %>% glimpse()
cover <- cover %>% 
  select(organism, year, transect, level, replicate, percent_cover,pc_num) %>%
  filter(!is.na(pc_num)) %>%
  mutate(tidalheight = (13.5-level)*.3048) 

# density species
counts <- readr::read_csv("data-processed/appledore-survey-data/counts_abundance_filtered.csv")
counts %>% glimpse()
counts <- counts %>% 
  select(organism, year, transect, level, replicate, count, countnum) %>%
  filter(!is.na(countnum)) %>%
  mutate(tidalheight = (13.5-level)*.3048) 




# first, process counts ---------------------------------------------------

# first filter out zeros bc they're probably not complete.
# we'll complete them below
df_count <- counts %>%
  # filter(replicate == 1) %>%
  inner_join(hs) %>%
  filter(countnum != 0)
rm(counts)

# average abundances within every transect/level/year (across replicates)
df_count %>% glimpse()
# first fill in zeros for absent species

# Fill in zeros for absent species within sampled replicates
count_complete <- df_count %>%
  select(organism, year, transect, level,
         tidalheight, replicate, countnum) %>%
  complete(
    organism,
    nesting(year, transect, level, tidalheight, replicate),
    fill = list(countnum = 0),
    explicit = FALSE
  ) %>%
  left_join(therm, by = "organism")
rm(df_count)

# average species abundance across replicates within transects
count_transect <- count_complete %>%
  group_by(organism, year, transect, level, tidalheight) %>%
  summarise(
    abundance = mean(countnum, na.rm = TRUE),
    .groups = "drop"
  )
rm(count_complete)

# Average species abundance across transects
count_height <- count_transect %>%
  group_by(organism, year, level, tidalheight) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(therm %>% select(organism, mean_monthly_mean), by = "organism") %>%
  tidyr::drop_na(mean_monthly_mean)
rm(count_transect)



# Calculate abundance-weighted CTI
count_cti <- count_height %>%
  group_by(year, level, tidalheight) %>%
  summarise(
    cti = weighted.mean(mean_monthly_mean,
                        w = abundance,
                        na.rm = TRUE),
    .groups = "drop"
  )
rm(count_height)

# view
count_cti %>%
  ggplot(aes(x = year,
             y = cti)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~tidalheight)



# now cover ---------------------------------------------------------------

# first filter out zeros bc they're probably not complete.
# we'll complete them below
df_cover <- cover %>%
  # filter(replicate == 1) %>%
  inner_join(hs) %>%
  filter(pc_num != 0)
rm(cover)

# average abundances within every transect/level/year (across replicates)
df_cover %>% glimpse()
# first fill in zeros for absent species

# Fill in zeros for absent species within sampled replicates
cover_complete <- df_cover %>%
  select(organism, year, transect, level,
         tidalheight, replicate, pc_num) %>%
  complete(
    organism,
    nesting(year, transect, level, tidalheight, replicate),
    fill = list(pc_num = 0),
    explicit = FALSE
  ) %>%
  left_join(therm, by = "organism")
rm(df_cover)


# average species abundance across replicates within transects
cover_transect <- cover_complete %>%
  group_by(organism, year, transect, level, tidalheight) %>%
  summarise(
    abundance = mean(pc_num, na.rm = TRUE),
    .groups = "drop"
  )
rm(cover_complete)

# Average species abundance across transects
cover_height <- cover_transect %>%
  group_by(organism, year, level, tidalheight) %>%
  summarise(
    abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(therm %>% select(organism, mean_monthly_mean), by = "organism") %>%
  tidyr::drop_na(mean_monthly_mean)
rm(cover_transect)

# Calculate abundance-weighted CTI
cover_cti <- cover_height %>%
  group_by(year, level, tidalheight) %>%
  summarise(
    cti = weighted.mean(mean_monthly_mean,
                        w = abundance,
                        na.rm = TRUE),
    .groups = "drop"
  )
rm(cover_height)

cover_cti %>%
  ggplot(aes(x = year,
             y = cti)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~tidalheight)


# merge datasets ----------------------------------------------------------

df_merge <- count_cti %>% mutate(df = "count") %>%
  rbind(cover_cti %>% mutate(df = "cover")) %>%
  group_by(year) 


df_merge %>% 
  ggplot(aes(x = year,
             y = cti)) +
  geom_point(aes(color = df)) +
  geom_smooth(method = "lm") +
  facet_wrap(~tidalheight) 




# make test formulas ------------------------------------------------------

formulas_list <- list(
  # first, test relationships with no accounting for dataset
  cti ~ year + tidalheight,
  cti ~ year * tidalheight,
  cti ~ year + I(tidalheight^2),
  cti ~ year * I(tidalheight^2),
  # then, with dataset added as a categorical factor
  cti ~ (year + tidalheight) + df,
  cti ~ (year * tidalheight) + df,
  cti ~ (year + I(tidalheight^2)) + df,
  cti ~ (year * I(tidalheight^2)) + df,
  # then, with dataset as an interacting categorical factor
  cti ~ (year + tidalheight) * df,
  cti ~ (year * tidalheight) * df,
  cti ~ (year + I(tidalheight^2)) * df,
  cti ~ (year * I(tidalheight^2)) * df,
  # with dataset interacting with only one additional factor
  cti ~ year + (tidalheight*df),
  cti ~ year + (I(tidalheight^2)*df),
  cti ~ (year*df) + tidalheight,
  cti ~ (year*df) + I(tidalheight^2)
  
) %>%
  purrr::set_names(paste0("mod",c(1:length(.))))


# model all
mods <- purrr::map(
  .x = formulas_list,
  .f = ~lm(data = df_merge, 
           formula = .x)
) 

# compare models
performance::compare_performance(mods, rank = T)

# get as table
mod_table <- performance::compare_performance(mods, rank = F) %>%
  as.data.frame() %>%
  select(AIC, AICc, BIC, R2) %>%
  mutate(AIC = round(AIC,1),
         AICc = round(AICc, 1),
         BIC = round(BIC, 1),
         R2 = round(R2, 3)) 
mod_table$formula <- paste(formulas_list)
mod_table <- mod_table %>% relocate(formula)

mod_table %>% 
  knitr::kable(format = "html") %>%
  kableExtra::kable_styling()

# copy to clipboard - paste to google sheets
clipr::write_clip(mod_table)


formulas_list$mod13
mergemod <- mods$mod13
summary(mergemod)
mergemod
# 
library(performance)
perf <- plot(check_model(mergemod))
library(patchwork)
perf <- perf & labs(subtitle = NULL)
perf + ggview::canvas(12,8.5)

ggsave(perf, 
       filename = "outputs/cti/cti_by_depth_assumptions.png",
       width = 12,
       height = 8.5)


pred_df <- data.frame(
  tidalheight = rep(unique(df_merge$tidalheight), times = length(unique(df_merge$year))),
  year = rep(unique(df_merge$year), each = length(unique(df_merge$tidalheight)))
) 
pred_df <- pred_df %>% mutate(df = "cover") %>%
  rbind(pred_df %>% mutate(df = "count")) %>%
  left_join(df_merge)

au_merge <- broom::augment(mergemod,
                           newdata = pred_df)

# make palette manually = gradient for two datasets individually 
# starting from different cyans
pal.df <- data.frame(year = c(1982:2023))
pal.df$pal1 <- colorRampPalette(c("grey10","magenta"))(length(1982:2023))
pal.df$pal2 <- colorRampPalette(c("grey10","cyan"))(length(1982:2023))
pal.df <- pal.df %>%
  tidyr::pivot_longer(cols = c("pal1","pal2"),
                      values_to = "pal") %>%
  mutate(df = case_when(name == "pal2" ~ "Percent Cover Species",
                        name == "pal1" ~ "Density Species"))


p <- 
  au_merge %>% 
  mutate(df = recode(df,
                     "cover" = "Percent Cover Species",
                     "count" = "Density Species")) %>%
  left_join(pal.df) %>%
  #left_join(df_merge) %>%
  arrange(year) %>%
  ggplot(aes(x = .fitted,
             y = tidalheight, 
             group = interaction(tidalheight,df))) +
  # add background rectangle
  annotate(geom = "rect",
           xmin = first_temp,
           xmax = last_temp,
           ymin = -Inf,
           ymax = Inf,
           fill = "grey95") +
  geom_vline(xintercept = c(first_temp, last_temp),
             linetype = "twodash",
             alpha = .7,
             linewidth = .3) +
  # add percent cover dots
  geom_point(data = . %>% filter(df == "Percent Cover Species"),
             aes(x = cti,
                 color = pal),
             shape= "\\",
             #shape = 2,
             size= 1,
             stroke = 2.5,
             #stroke = 1.5,
             # alpha= .7,
             position = position_nudge(y = .04)) +
  # add density cover dots
  geom_point(data = . %>% filter(df == "Density Species") ,
             aes(x = cti,
                 color = pal),
             shape= "/",
             size= 1,
             stroke = 2.5,
             #shape = 1,
             # stroke =1.5,
             # alpha = .7,
             position = position_nudge(y = -.04)) +
  scale_color_identity() +
  # add min path percent cover
  geom_path(data = . %>% filter(year == min(year),
                                df == "Percent Cover Species"),
            aes(group = df),
            color = colorspace::darken("cyan3",.2),
            linewidth = .7,
            # position = position_nudge(y = .05)
  ) +
  # add min path percent cover
  geom_path(data = . %>% filter(year == min(year),
                                df == "Density Species"),
            aes(group = df),
            color = "magenta3",
            linewidth = .7,
            # position = position_nudge(y = -.05)
  ) +
  
  # add percent cover arrows
  geom_path(data = . %>% filter(df == "Percent Cover Species"),
            arrow = arrow(length = unit(6,"pt"),
                          type = "open"),
            # position = position_nudge(y = .07),
            color = colorspace::darken("cyan3",.2),
            linewidth = .7,
            linejoin = "mitre",
            #position = position_nudge(y = .05)
  ) +
  # add percent cover arrows
  geom_path(data = . %>% filter(df == "Density Species"),
            arrow = arrow(length = unit(6,"pt"),
                          type = "open"),
            # position = position_nudge(y = .07),
            color = "magenta3",
            linewidth = .7,
            linejoin = "mitre",
            # position = position_nudge(y = -.05)
  ) +
  # theme(legend.position = c(.47,.01),
  #       legend.justification = c(1,0),
  #       legend.direction = "horizontal",
  #       legend.key.height = unit(5,"pt"),
  #       legend.key.width = unit(15,"pt"),
  #       legend.text = element_text(size = 7),
  #       legend.title = element_text(size = 10)) +
  labs(x = "Community Thermal Index (°C)",
       y = "Shore Level (m)",
       color = "Sample Year",
       title = "b) CTI across intertidal heights") +
  # guides(color = guide_colorbar(
  #   theme = theme(legend.title.position = "top"))
  # ) +
  # add real temp change
  #geom_vline(xintercept = first_temp) +
  #geom_vline(xintercept = last_temp,
  #           linetype = "longdash") +
  annotate(geom = "segment",
           x = first_temp + .05,
           xend = last_temp - .05,
           y = -.25, yend = -.25,
           linewidth = .3,
           arrow = arrow(#ends = "both",
             length = unit(5,"pt"))) +
  annotate(geom = "text",
           x = 10.85, 
           y = -.2,
           label = "True temperature change",
           hjust = .5,
           vjust =0,
           size =3) +
  scale_x_continuous(breaks = scales::pretty_breaks(),
                     labels = ~paste0(.,"°")) +
  theme(panel.grid = element_blank(),
        legend.background = element_blank()) +
  # add fake legend
  annotate(geom = "text",
           label = 
             "Percent Cover\nSpecies\n\nDensity Species",
           x = 12.5,
           y = 2.6,
           lineheight = .85,
           size = 2.5,
           hjust = 0,
           vjust = 1
  ) +
  annotate(geom = "point",
           x = 12.45,
           y = 2.52,
           shape = "\\",
           size = 2,
           stroke = 2.5,
  ) + 
  annotate(geom = "point",
           x = 12.45,
           y = 2.23,
           shape = "/",
           size = 2,
           stroke = 2.5,
  ) 

  
p +  

    ggview::canvas(4,4)



# add annotation at MLLW
p <- p + 
  coord_cartesian(xlim = c(9.7, 13.3),
                  ylim = c(-.5, 2.8),
                  expand = F) + 
  geom_hline(yintercept = 0,
             linetype = "dashed",
             linewidth = .4) + 
  annotate(geom = "text",
           x = 9.75,
           y = 0,
           label = "MLLW",
           hjust = 0,
           vjust = -.23,
           size = 3) +
  annotate(geom = "segment",
           x = 9.82,
           xend = 9.82,
           y = .2,
           yend = 2.4,
           arrow = arrow(length = unit(2,"mm")),
           linewidth = .3) +
  annotate(geom = "text",
           x = 9.85,
           y = 1.3,
           vjust = 0,
           label = "Higher elevation",
           angle = -90,
           size = 3) 
  
p + ggview::canvas(4,4)



# make blank plot with color scales
# Now: create dummy data for each colorbar legend
legend_df_a <- data.frame(year = unique(df_merge$year), 
                          value = 0, group = "Density Species")
legend_df_b <- data.frame(year = unique(df_merge$year), 
                          value = 0, group = "Percent Cover Species")

p_legend <- ggplot() +
  # These are transparent points used to generate the gradient legends
  geom_point(data = legend_df_a, aes(x = year, y = value, color = year), alpha = 0) +
  geom_point(data = legend_df_b, aes(x = year, y = value, fill = year), shape = 21, alpha = 0) +
  
  # Add color and fill scales that look like your gradients
  scale_color_gradientn(
    colors = colorRampPalette(c("grey10", "cyan"))(100),
    name = "Year\n(Percent Cover)"
  ) +
  scale_fill_gradientn(
    colors = colorRampPalette(c("grey10", "magenta"))(100),
    name = "Year\n(Density)"
  ) +
  theme_void() +
  guides(
    color = guide_colorbar(order = 1,
                           theme = theme(legend.title.position = "top")),
    fill = guide_colorbar(order = 2,
                          theme = theme(legend.title.position = "top"))
  ) +
  theme(legend.direction = "horizontal",
        legend.position = "bottom")

p_legend

# merge 
library(patchwork)

p_full <-  (p | p_legend) + plot_layout(guides = "collect",
                                        widths = c(1,0)) & theme(legend.position = 'bottom')

p_full2 <- p_full + 
  theme(legend.title = element_text(size = 8),
        legend.text = element_text(size = 6),
        legend.key.width = unit(5,"mm"),
        legend.key.height = unit(2.5,"mm"),
        legend.position = "bottom") 
p_full2 +ggview::canvas(4,5)

saveRDS(p_full2,
        file = "outputs/cti/p_by_level_by_abundance.rds")



