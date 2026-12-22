# per reviewer recommendation, filter occurrences to NW Atlantic
# Appledore Island and see if patterns still hold.


library(dplyr)
library(ggplot2)
library(sf)
library(ggtext)
library(tidyr)
library(broom)
theme_set(ggthemes::theme_few())

# data --------------------------------------------------------------------
obis_recs_joined <- readRDS( here::here("data-processed",
                                        "species-thermal-affinities",
                                        "obis_recs_matched_temp.rds"))

# count records
lapply(obis_recs_joined, nrow) %>% unlist() %>% sort()

# filter to records with matching SST
obis_recs_joined <- purrr::map(
  .x = obis_recs_joined,
  .f = ~.x %>% tidyr::drop_na(mean_monthly_sst)
)

# recount records
lapply(obis_recs_joined, nrow) %>% unlist() %>% sort()

world <- rnaturalearth::ne_countries(returnclass = "sf")
appledore <- readRDS("data-processed/appledore-island-env-data/appledore_shp.rds") %>%
  st_transform(crs = st_crs(world))
app_buffer <- st_buffer(appledore %>% st_centroid() %>% 
                          select(geometry),
                        1000*1000)


box <- matrix(c(-100, 15, 
                -100, 80, 
                -40, 80, 
                -40, 15, 
                -100, 15), 
              ncol = 2, byrow = TRUE) %>%
  list() %>%
  st_polygon()  %>%
  st_sfc(crs = st_crs(world))

ggplot() +
  geom_sf(data = world) +
  geom_sf(data = box, 
          color = "purple", fill = "transparent")

# make geometric points from lat/long coords ------------------------------
obis_recs_points <- purrr::map(
  .x = obis_recs_joined,
  .f = ~st_as_sf(.x, coords = c("decimalLongitude", "decimalLatitude"), crs = st_crs(world))
)

obis_recs_points_buffer <- purrr::map(
  .x = obis_recs_points,
  .f = ~.x[unlist(st_intersects(box, .x)),]
)

# view number of occurrences for each species without and with buffer
lapply(obis_recs_points, nrow) %>% unlist() %>% unname()
lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname()

# view mean numbers of occurences
mean(lapply(obis_recs_points, nrow) %>% unlist() %>% unname())
mean(lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname())
mean((lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname())[
  lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname() != 0
])

# view numer of nonzero spp:
sum(lapply(obis_recs_points, nrow) %>% unlist() %>% unname() != 0)
sum(lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname() != 0)

# set n_records threshold for NW Atlantic
n_threshold <- 100

# plot some
spp <- "Chondrus crispus"
map <- ggplot() +
  geom_sf(data = world,color = "white",fill = "grey80") + 
  geom_sf(data = box, color = "darkmagenta", fill = "transparent", linewidth = .5) +
  geom_sf(data = obis_recs_points[[spp]], color = "darkturquoise", shape = 16, alpha = .5, size = .2) +
  geom_sf(data = obis_recs_points_buffer[[spp]], color = "magenta", shape = 16, alpha = .5, size = .2) +
  labs(title = spp,
       subtitle = paste0("n within: ", 
                         nrow(obis_recs_points_buffer[[spp]]),
                         " / ",
                         scales::comma(nrow(obis_recs_points[[spp]])))) +
  coord_sf(expand = F) +
  theme(plot.title = element_text(face = "italic"))

map + ggview::canvas(5,3)



# find proportion of occurrences inside box
props <- purrr::map2(
  .x = obis_recs_points_buffer,
  .y = obis_recs_points,
  .f = ~data.frame(
    n_inside = nrow(.x),
    n_total = nrow(.y)
  )
) %>%
  bind_rows(.id = "organism") %>%
  mutate(prop = n_inside / n_total * 100)

p_props <- props %>%
  mutate(organism = forcats::fct_reorder(organism, prop)) %>%
  arrange(desc(organism)) %>%
  mutate(row = 1:n()) %>%
  ggplot(aes(y = prop,
             x = row)) +
  geom_col(width = .9, ) +
  scale_x_continuous(expand = expansion(mult = c(0.02,0.02)))+
  scale_y_continuous(expand = expansion(mult = c(0.0,0.02)),
                     labels = scales::percent_format(scale = 1))+
  labs(y = "Proportion of occurrences",
       x = "Organism (rank)") +
  ggthemes::theme_few(base_size = 8) 

p_props + ggview::canvas(4,2)






# calculate affinities ------------------------------------------------------------------


buffer_affinities <- purrr::map(
  .x = obis_recs_points_buffer,
  .f = ~.x %>%
    st_drop_geometry() %>%
    filter(!is.na(mean_monthly_sst)) %>%
    summarize(perc_monthly_min_05 = quantile(min_monthly_sst,.05),
              median_monthly_min = median(min_monthly_sst),
              mean_monthly_min = mean(min_monthly_sst),
              perc_monthly_min_95 = quantile(min_monthly_sst, .95),#min_monthly_min = min(min_monthly_sst),
              #mean_monthly_min = mean(min_monthly_sst),
              #median_monthly_min = median(min_monthly_sst),
              #min_monthly_mean = min(mean_monthly_sst),
              perc_monthly_mean_05 = quantile(mean_monthly_sst,.05),
              median_monthly_mean = median(mean_monthly_sst),
              mean_monthly_mean = mean(mean_monthly_sst),
              perc_monthly_mean_95 = quantile(mean_monthly_sst, .95),
              #max_monthly_mean = max(mean_monthly_sst),
              #mean_monthly_max = mean(max_monthly_sst),
              #median_monthly_max = median(max_monthly_sst),
              #max_monthly_max = max(max_monthly_sst),
              perc_monthly_max_05 = quantile(max_monthly_sst,.05),
              median_monthly_max = median(max_monthly_sst),
              mean_monthly_max = mean(max_monthly_sst),
              perc_monthly_max_95 = quantile(max_monthly_sst, .95),
              n_records = n())
) %>%
  bind_rows(.id = "organism") %>% 
  tidyr::drop_na(mean_monthly_mean) %>%
  
#  filter(n_records > 50) %>%
  # rank by monthly median
  mutate(organism = forcats::fct_reorder(organism, mean_monthly_mean)) %>%
  arrange(organism) %>%
  # add a numeric rank value
  mutate(spp_rank = c(1:n())) 




# upload original affinities ----------------------------------------------

orig_affinities <- readr::read_csv(
  "data-processed/species-thermal-affinities/spp_thermal_affinities.csv"
)




# test against abundance changes ------------------------------------------
counts <- readRDS("data-processed/abundance-data/abundance_change_slopes_counts_cattidalheight_HS.rds")
counts_buffer <- counts %>%  
  select(-contains("monthly"), -n_records, -spp_rank) %>%
  inner_join(buffer_affinities )


# make base plot -----------------------
temp <- read.csv(here::here(
  "data-processed",
  "appledore-island-env-data",
  "appledore_temps_1982_2023.csv"
))

# make models of temp to get the model-predicted min and max
tempmean_mod_minmax <- broom::augment(lm(data=temp, mean ~ sample_year)) %>% filter(sample_year %in% c(1982, 2023)) %>% pull(.fitted)

base_p <-  
  ggplot() +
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
  geom_hline(yintercept = 0,
             linetype = "longdash") +
  scale_x_continuous(   
    breaks = scales::pretty_breaks(),
    labels = ~paste0(.,"°"))  +
  labs(x = "Thermal Affinity\n(mean monthly average temperature of global and regional occurrences)",
       y = "Coefficient of Abundance Change") +
#  annotate(geom = "text",
#           x = xlim[1],
#           y = ann_y,
#           label = paste(sprintf('\u2191'),"Increasing\n   Abundance") ,
#           hjust = 0,
#           vjust = 1,
#           lineheight = .8) +
#  annotate(geom = "text",
#           x = xlim[1],
#           y = -ann_y,
#           label = paste(sprintf('\u2193'),"Decreasing\n   Abundance") ,
#           hjust = 0,
#           vjust = 0,
#           lineheight = .8) +
  geom_rug(data = temp,
           inherit.aes = F,
           aes(x = mean))




# plot
counts_both <- counts %>%
  mutate(buffergroup = "Global") %>% 
  select(-perc_monthly_min_0, -perc_monthly_max_100) %>%
  rbind(counts_buffer %>% mutate(buffergroup = "NW Atlantic")) %>%
  split(f = .$buffergroup)
  

counts_mods <- purrr::map(
  .x = counts_both,
  .f = ~lm(data = .x %>% filter(n_records > n_threshold),
           "slope ~ mean_monthly_mean")
)

counts_coefs <- purrr::map(
  .x = counts_mods,
  .f = ~broom::tidy(.x, conf.int = T)
) %>%
  bind_rows(.id = "buffergroup") %>%
  filter(term == "mean_monthly_mean") %>%
  mutate(sig = ifelse(p.value < .05,T,F))


counts_au <- purrr::map2(
  .x = counts_mods,
  .y = counts_both,
  .f = ~broom::augment(.x, interval = "confidence") %>%
    left_join(.y %>% select(organism, mean_monthly_mean, n_records))
) %>%
  bind_rows(.id = "buffergroup") %>%
  left_join(counts_coefs)

counts_ann <- counts_au %>%
  group_by(buffergroup) %>%
  summarize(slope = unique(estimate),
            std.error = unique(std.error),
            n = n()) %>%
  mutate(ann = paste0("slope: ", round(slope,3), " ± ", round(std.error,3),
                      "; n = ", n))

counts_p <- 
  base_p + 
  aes(x = mean_monthly_mean,
      y = slope,
      color = buffergroup,
      fill = buffergroup) +
 # ggplot(aes(x = mean_monthly_mean,
 #            y = slope,
 #            color = buffergroup,
 #            fill = buffergroup)) +
  geom_point(data = counts_both %>% bind_rows(.id = "buffergroup"),
             size = 2, alpha = .8, show.legend = F,
             aes(shape = n_records >= n_threshold)) +
  scale_shape_manual(values = c("TRUE"= 16,
                                "FALSE" = 4)) +
  geom_ribbon(data = counts_au,
              aes(ymin = .lower,
                  ymax = .upper),
              alpha = .2,
              color = "transparent") +
  geom_line(data = counts_au,
            aes(y = .fitted, linetype = sig), linewidth = 1,) +
  theme(legend.position = "inside",
        legend.position.inside = c(1,0),
        legend.justification = c(1,0),
        legend.background = element_rect(color = "black", linewidth = .2)) +
  labs(color = NULL,
       fill = NULL,
       title = "Density Species") +
  annotate(geom = "rect",
           xmin = 7.7,
           xmax = 11.5,
           ymin = -.27,
           ymax = -.19,
           fill = "white",
           color = "black",
           linewidth = .1) +
  geom_text(data = counts_ann,
            show.legend = F,
            inherit.aes=F,
            aes(x = 7.8,
                y = -.24,
                label = ann,
                color = buffergroup),
            position = position_dodge(width = .07,
                                      orientation = "y"),
            hjust = 0,
            vjust = 0,
            size = 3.5)  +
  guides(linetype = guide_none()) +
  scale_color_manual(values = c("darkmagenta",
                                colorspace::darken("darkturquoise",.2)),
                     breaks = c("NW Atlantic",
                                "Global")) +
  scale_fill_manual(values = c("magenta",
                               "turquoise"),
                    breaks = c("NW Atlantic",
                               "Global")) +
  coord_cartesian(xlim = c(7.5, 14.2),
                  ylim = c(-.3, .3),
                  expand = F)

counts_p + ggview::canvas(4,4)


counts_prop <- props %>%
  inner_join(counts %>% select(organism)) %>%
  ggplot(aes(x = "", 
             y = prop)) +
# geom_violin(fill = "grey70",
#             alpha = .5, color = "transparent") +
  geom_boxplot(width = .25, outliers = T, outlier.size = 1,
               color = "grey10", fill = "transparent",
               linewidth = .5) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank())

counts_prop2 <- props %>%
  inner_join(counts %>% select(organism)) %>%
  tidyr::pivot_longer(cols = c(n_inside,n_total),
                      values_to = "n_records",
                      names_to = "buffergroup") %>%
  ggplot(aes(#x = "", 
             y = n_records,
             fill = buffergroup)) +
  geom_density(color = "transparent", 
               alpha = .6) +
  scale_y_sqrt( labels= scales::label_number(scale_cut = c("k" = 1e3))) + 
  geom_rug(length = unit(.1,"cm"),linewidth = .15) +
  theme(legend.position = "none") +

  geom_hline(yintercept = n_threshold,
             linetype = "dashed", linewidth = .25) +
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank()) +
  scale_fill_manual(values = c("magenta",
                               "turquoise"),
                    breaks = c("n_inside",
                               "n_total")) +
  theme(#panel.background = element_blank(),
        #panel.border = element_blank(),
        axis.line.y = element_blank(),
        panel.spacing.x = unit(0.02,"cm"),
        strip.text = element_blank()) + 
  facet_wrap(~buffergroup, scales = "free_x") 

counts_prop2 + 
  ggview::canvas(1,2)


counts_p_both <- cowplot::plot_grid(counts_p,
                   counts_prop2,
                   nrow = 1, 
                   align = "h",
                   axis = "tb",
                   rel_widths = c(4,1),
                   labels = c("b","c")) 

counts_p_both +   ggview::canvas(5,4)



# cover -------------------------------------------------------------------
cover <- readRDS("data-processed/abundance-data/abundance_change_slopes_cover_cattidalheight_HS.rds") %>%
  tidyr::drop_na(mean_monthly_mean)
cover_buffer <- cover %>%  
  select(-contains("monthly"), -n_records, -spp_rank) %>%
  inner_join(buffer_affinities )


# plot
cover_both <- cover %>%
  mutate(buffergroup = "Global") %>% 
  select(-perc_monthly_min_0, -perc_monthly_max_100) %>%
  rbind(cover_buffer %>% mutate(buffergroup = "NW Atlantic")) %>%
  split(f = .$buffergroup)


cover_mods <- purrr::map(
  .x = cover_both,
  .f = ~lm(data = .x %>% filter(n_records >= n_threshold),
           "slope ~ mean_monthly_mean")
)

cover_coefs <- purrr::map(
  .x = cover_mods,
  .f = ~broom::tidy(.x, conf.int = T)
) %>%
  bind_rows(.id = "buffergroup") %>%
  filter(term == "mean_monthly_mean") %>%
  mutate(sig = ifelse(p.value < .05,T,F))

cover_au <- purrr::map2(
  .x = cover_mods,
  .y = cover_both,
  .f = ~broom::augment(.x, interval = "confidence") %>%
    left_join(.y %>% select(organism, mean_monthly_mean, n_records))
) %>%
  bind_rows(.id = "buffergroup") %>%
  left_join(cover_coefs)

cover_ann <- cover_au %>%
  group_by(buffergroup) %>%
  summarize(slope = unique(estimate),
            std.error = unique(std.error),
            n = n()) %>%
  mutate(ann = paste0("slope: ", round(slope,3), " ± ", round(std.error,3),
                      "; n = ", n))


cover_p <- 
  base_p +
  aes(x = mean_monthly_mean,
             y = slope,
             color = buffergroup,
             fill = buffergroup) +
  geom_point(data = cover_both %>% bind_rows(.id = "buffergroup"),
             size = 2, alpha = .8, show.legend = F,
             aes(shape = n_records > n_threshold)) +
  scale_linetype_manual(values = c("FALSE" = "dashed",
                                   "TRUE" = "solid")) +
  geom_ribbon(data = cover_au,
              aes(ymin = .lower,
                  ymax = .upper),
              alpha = .2,
              color = "transparent") +
  geom_line(data = cover_au,
            aes(y = .fitted, linetype = sig), linewidth = 1) +
  scale_shape_manual(values = c("TRUE" = 16,
                                "FALSE" = 4)) +
  theme(legend.position = "inside",
        legend.position.inside = c(1,0),
        legend.justification = c(1,0),
        legend.background = element_rect(color = "black", linewidth = .2)) +
  labs(color = NULL,
       fill = NULL,
       title = "Percent Cover Species") +
  annotate(geom = "rect",
           xmin = 6.7,
           xmax = 10.7,
           ymin = -.27,
           ymax = -.19,
           fill = "white",
           color = "black",
           linewidth = .1) +
  geom_text(data = cover_ann,
            show.legend = F,
            inherit.aes=F,
            aes(x = 6.8,
                y = -.24,
                label = ann,
                color = buffergroup),
            position = position_dodge(width = .07,
                                      orientation = "y"),
            hjust = 0,
            vjust = 0,
            size = 3.5)  +
  guides(linetype = guide_none()) +
  scale_color_manual(values = c("darkmagenta",
                                colorspace::darken("darkturquoise",.2)),
                     breaks = c("NW Atlantic",
                                "Global")) +
  scale_fill_manual(values = c("magenta",
                               "turquoise"),
                    breaks = c("NW Atlantic",
                               "Global")) +
  scale_x_continuous(labels = ~paste0(.,"°")) +
  coord_cartesian(xlim = c(6.5, 14.2),
                  ylim = c(-.3, .3),
                  expand = F) 

cover_p + ggview::canvas(4,4)


cover_prop <- props %>%
  inner_join(cover %>% select(organism)) %>%
  filter(prop > 0) %>%
  ggplot(aes(x = "", 
             y = prop)) +
  #geom_violin(fill = "grey70",
  #            alpha = .5, color = "transparent") +
  geom_boxplot(width = .25, outliers = T,
               outlier.size = 1,
               color = "grey10", fill = "transparent") +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank()) 

cover_prop + 
  ggview::canvas(1,2)


cover_prop2 <- props %>%
  inner_join(cover %>% select(organism)) %>%
  tidyr::pivot_longer(cols = c(n_inside,n_total),
                      values_to = "n_records",
                      names_to = "buffergroup") %>%
  ggplot(aes(#x = "", 
    y = n_records,
    fill = buffergroup)) +
  geom_density(color = "transparent", 
               alpha = .6) +
  scale_y_sqrt( labels= scales::label_number(scale_cut = c("k" = 1e3))) + 
  geom_rug(length = unit(.1,"cm"),linewidth = .15) +
  theme(legend.position = "none") +
  
  geom_hline(yintercept = n_threshold,
             linetype = "dashed", linewidth = .25) +
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank()) +
  scale_fill_manual(values = c("magenta",
                               "turquoise"),
                    breaks = c("n_inside",
                               "n_total")) +
  theme(#panel.background = element_blank(),
    #panel.border = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing.x = unit(0.02,"cm"),
    strip.text = element_blank()) + 
  facet_wrap(~buffergroup, scales = "free_x") 

cover_prop2 + 
  ggview::canvas(1,2)



cover_p_both <- cowplot::plot_grid(cover_p,
                                    cover_prop2,
                                    nrow = 1, 
                                    align = "h",
                                   axis = "tb",
                                    rel_widths = c(4,1),
                                    labels = c("d","e")) 

cover_p_both +   ggview::canvas(5,4)





# merge all ---------------------------------------------------------------

full <- 
cowplot::plot_grid(map,
                   counts_p_both,
                   cover_p_both,
                   nrow = 3,
                   labels = c("a","","")) 
  
full + ggview::canvas(5,10)

ggsave(full,
       filename = "outputs/r2_response/sensitivity_nw_atlantic.png",
       width = 5,
       height = 10,
       bg = "white")


library(patchwork)
full2 <- ((counts_p + theme(legend.position = "none") + 
             labs(title = "a) Density Species")) +
            (cover_p + 
               labs(title = "b) Percent Cover Species"))) + plot_layout( axes = "collect") 
  
full2 + ggview::canvas(8,4.4)

ggsave(full2,
       filename = "outputs/r2_response/sensitivity_nw_atlantic_2.png",
       width = 8,
       height = 4.4,
       bg = "white")



saveRDS(buffer_affinities,
        file = "outputs/r2_response/buffer_affinities.rds")




# see if STIs correlate ---------------------------------------------------
sti_merged <- orig_affinities %>% 
  select(organism, perc_monthly_min_05, mean_monthly_mean, perc_monthly_max_95, n_records) %>%
  left_join(buffer_affinities %>%
              select(organism, perc_monthly_min_05, mean_monthly_mean, perc_monthly_max_95, n_records) %>%
              rename_with(\(x) paste0("buffer_", x), .cols = 2:5)
  ) %>%
  tidyr::drop_na(buffer_perc_monthly_min_05) 


sti_merged_long <- sti_merged %>%
  filter(n_records >= 100 & buffer_n_records >= 100) %>%
  select(-n_records, -buffer_n_records) %>%
  rename_with(\(x) paste0("unbuffered_", x), c(mean_monthly_mean, starts_with("perc_"))) %>%
  tidyr::pivot_longer(
    cols = -organism,
    names_to = c("source", "variable"),
    names_pattern = "^(unbuffered|buffer)_(.*)$",
    values_to = "value"
  ) %>% 
  tidyr::pivot_wider(names_from = source, values_from = value) %>% 
  rename(sti = unbuffered, buffer_sti = buffer) %>%
  mutate(variable = recode(variable,
                           "mean_monthly_mean" = "Mean thermal affinity",
                           "perc_monthly_min_05" = "Thermal minimum",
                           "perc_monthly_max_95" = "Thermal maximum")) %>%
  mutate(variable = factor(variable, 
                           levels = c("Thermal minimum","Mean thermal affinity","Thermal maximum")))

group_corr <- sti_merged_long |>
  reframe(broom::tidy(cor.test(sti, buffer_sti, method = "pearson")), .by = variable) %>%
  mutate(ann = paste0("Pearson corr: ",round(estimate,2),ifelse(p.value < 0.05,"*","")))



p1 <- sti_merged_long %>%
  ggplot(aes(x = sti, 
             y = buffer_sti)) +
  geom_point() +
  geom_abline(slope = 1,
              intercept = 0) +
  facet_grid(~variable) +
  coord_equal(xlim = c(-3, 33),
              ylim = c(-3, 33),
              expand = F) +
  geom_text(data = group_corr,
            aes(x = 32.5, y = -2, label = ann),
            hjust = 1, vjust = 0,
            size = 3) +
  labs(x = "STI (all occurrences)",
       y = "STI (NW Atlantic only)")


p1 


p_dens <- sti_merged %>%
  select(organism,
         n_records,
         buffer_n_records) %>%
  tidyr::pivot_longer(cols = c("n_records","buffer_n_records"),
                      names_to = "group",
                      values_to = "records") %>%
  ggplot(aes(y = records,
             fill = group))+
  geom_density(color = "transparent", 
               alpha = .6) +
  scale_y_sqrt( labels= scales::label_number(scale_cut = c("k" = 1e3))) + 
  scale_x_continuous(expand = expansion(mult = c(0,.1))) +
  geom_rug(length = unit(.2,"cm"),linewidth = .15,
           aes(color = records < 100)) +
  scale_color_manual(values = c("black",'red')) +
  theme(legend.position = "none") +
  geom_hline(yintercept = n_threshold,
             linetype = "dashed", linewidth = .25) +
  theme(axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank()) +
  scale_fill_manual(values = c("magenta",
                               "turquoise"),) +
  theme(#panel.background = element_blank(),
    #panel.border = element_blank(),
    axis.line.y = element_blank(),
    panel.spacing.x = unit(0.02,"cm"),
    strip.text = element_blank()) + 
  facet_wrap(~group, scales = "free_x") 


p_dens +
  ggview::canvas(2,3)

top <- cowplot::plot_grid(map, p_dens,
                   nrow = 1,
                   rel_widths = c(4,1),
                   align = "h",
                   axis = "tb",
                   labels = c("a","b")) 
  
corrplot <- cowplot::plot_grid(top,
                   p1,
                   nrow = 2,
                   labels = c("","c")) 
  
corrplot + ggview::canvas(6,5.6)

ggsave(corrplot,
       filename = "outputs/r2_response/sti_corr_plot.png",
       width = 6,
       height = 5.6,
       bg = "white")


# show STIs ---------------------------------------------------------------

orig_short <- orig_affinities %>%
  select(organism,
         mean_monthly_mean, perc_monthly_min_05, perc_monthly_max_95, n_records) %>% mutate(group = "full")
buffer_short <- buffer_affinities %>%
  select(organism,
         mean_monthly_mean, perc_monthly_min_05, perc_monthly_max_95, n_records) %>% mutate(group = "buffer")


orig_short %>%
  rbind(buffer_short) %>% 
  filter(organism %in% c(unique(counts$organism), unique(cover$organism))) %>%
  mutate(organism = forcats::fct_reorder(organism, mean_monthly_mean)) %>%
  
  ggplot(aes(x = organism,
             y = mean_monthly_mean, 
             color = group)) +
  geom_pointrange(aes(ymin = perc_monthly_min_05, 
                      ymax = perc_monthly_max_95,
                      alpha = n_records > n_threshold),
                  position = position_dodge(.5)) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  ggview::canvas(12,3)
