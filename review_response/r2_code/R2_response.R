# # per reviewer recommendation, filter occurrences to 1000km from 
# # Appledore Island and see if patterns still hold.
# 
# 
# library(dplyr)
# library(ggplot2)
# library(sf)
# library(ggtext)
# 
# 
# # data --------------------------------------------------------------------
# obis_recs_joined <- readRDS( here::here("data-processed",
#                                         "species-thermal-affinities",
#                                         "obis_recs_matched_temp.rds"))
# 
# world <- rnaturalearth::ne_countries(returnclass = "sf")
# appledore <- readRDS("data-processed/appledore-island-env-data/appledore_shp.rds") %>%
#   st_transform(crs = st_crs(world))
# app_buffer <- st_buffer(appledore, 1000*1000)
# 
# ggplot() + 
#   geom_sf(data = world) + 
#   geom_sf(data = app_buffer, color = "red", fill = "transparent")
# 
# 
# 
# 
# 
# box <- data.frame(x = c(-90, 50, -90, -50, -90),
#                   y = c(0, 90, 90, 0, 0)) %>%
#   st_as_sf(coords = c("x","y"), crs = st_crs(world)) %>%
#   st_union() %>%
#   st_cast("POLYGON") %>%
#   st_as_sf()
# 
# box <- matrix(c(-90, 0, 
#                    -90, 90, 
#                    -40, 90, 
#                    -40, 0, 
#                    -90, 0), 
#                  ncol = 2, byrow = TRUE) %>%
#   list() %>%
#   st_polygon()  %>%
#   st_sfc(crs = st_crs(world))
# 
# ggplot() +
#   geom_sf(data = world) +
#   geom_sf(data = box, color = "red", fill = "transparent")
# 
# # make geometric points from lat/long coords ------------------------------
# obis_recs_points <- purrr::map(
#   .x = obis_recs_joined,
#   .f = ~st_as_sf(.x, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)
# )
# 
# obis_recs_points_buffer <- purrr::map(
#   .x = obis_recs_points,
#   .f = ~.x[unlist(st_intersects(box, .x)),]
# )
# 
# # view number of occurrences for each species without and with buffer
# lapply(obis_recs_points, nrow) %>% unlist() %>% unname()
# lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname()
# 
# # view mean numbers of occurences
# mean(lapply(obis_recs_points, nrow) %>% unlist() %>% unname())
# mean(lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname())
# mean((lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname())[
#   lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname() != 0
# ])
# 
# # view numer of nonzero spp:
# sum(lapply(obis_recs_points, nrow) %>% unlist() %>% unname() != 0)
# sum(lapply(obis_recs_points_buffer, nrow) %>% unlist() %>% unname() != 0)
# 
# 
# # plot some
# i <- 7
# ggplot() +
#   geom_sf(data = world,color = "white",fill = "grey") + 
#   geom_sf(data = box, color = "black", fill = "transparent", linewidth = 1) +
#   geom_sf(data = obis_recs_points[[i]], color = "red", shape = 16, alpha = .5, size = .2) +
#   geom_sf(data = obis_recs_points_buffer[[i]], color = "blue", shape = 16, alpha = .5, size = .2) +
#   labs(title = paste0(names(obis_recs_points)[i]),
#        subtitle = paste0("n within: ", 
#                          nrow(obis_recs_points_buffer[[i]]),
#                          " / ",
#                          scales::comma(nrow(obis_recs_points[[i]])))) +
#   theme_bw() +
#   coord_sf(expand = F)
# 
# # find proportion of occurrences inside box
# props <- purrr::map2(
#   .x = obis_recs_points_buffer,
#   .y = obis_recs_points,
#   .f = ~data.frame(
#     n_inside = nrow(.x),
#     n_total = nrow(.y)
#   )
# ) %>%
#   bind_rows(.id = "organism") %>%
#   mutate(prop = n_inside / n_total * 100)
# 
# p1 <- props %>%
#   mutate(organism = forcats::fct_reorder(organism, prop)) %>%
#   arrange(desc(organism)) %>%
#   mutate(row = 1:n()) %>%
#   ggplot(aes(y = prop,
#              x = row)) +
#   geom_col(width = .9, ) +
#   scale_x_continuous(expand = expansion(mult = c(0.02,0.02)))+
#   scale_y_continuous(expand = expansion(mult = c(0.0,0.02)),
#                      labels = scales::percent_format(scale = 1))+
#   labs(y = "Proportion of occurrences",
#        x = "Organism (rank)") +
#   ggthemes::theme_few(base_size = 8) 
#   
# p1 + ggview::canvas(4,2)
# 
# 
# 
# 
# 
# 
# obis_derived_affinities <- purrr::map(
#   .x = obis_recs_points_buffer,
#   .f = ~.x %>%
#     st_drop_geometry() %>%
#     filter(!is.na(mean_monthly_sst)) %>%
#     summarize(perc_monthly_min_05 = quantile(min_monthly_sst,.05),
#               median_monthly_min = median(min_monthly_sst),
#               mean_monthly_min = mean(min_monthly_sst),
#               perc_monthly_min_95 = quantile(min_monthly_sst, .95),#min_monthly_min = min(min_monthly_sst),
#               #mean_monthly_min = mean(min_monthly_sst),
#               #median_monthly_min = median(min_monthly_sst),
#               #min_monthly_mean = min(mean_monthly_sst),
#               perc_monthly_mean_05 = quantile(mean_monthly_sst,.05),
#               median_monthly_mean = median(mean_monthly_sst),
#               mean_monthly_mean = mean(mean_monthly_sst),
#               perc_monthly_mean_95 = quantile(mean_monthly_sst, .95),
#               #max_monthly_mean = max(mean_monthly_sst),
#               #mean_monthly_max = mean(max_monthly_sst),
#               #median_monthly_max = median(max_monthly_sst),
#               #max_monthly_max = max(max_monthly_sst),
#               perc_monthly_max_05 = quantile(max_monthly_sst,.05),
#               median_monthly_max = median(max_monthly_sst),
#               mean_monthly_max = mean(max_monthly_sst),
#               perc_monthly_max_95 = quantile(max_monthly_sst, .95),
#               n_records = n())
# ) %>%
#   bind_rows(.id = "organism") %>% 
#   tidyr::drop_na(mean_monthly_mean) %>%
#   # rank by monthly median
#   mutate(organism = forcats::fct_reorder(organism, mean_monthly_mean)) %>%
#   arrange(organism) %>%
#   # add a numeric rank value
#   mutate(spp_rank = c(1:n())) 
# 
# 
# 
# obis_derived_affinities2 <- obis_derived_affinities %>%
#   # separate genus and species
#   tidyr::separate(organism, into=c("genus","species")) %>%
#   
#   # keep only first letter of genus
#   mutate(genus = paste0(substr(genus,1,1),".")) %>%
#   
#   # make a G. species column, with asterisks for markdown code
#   mutate(organism = paste0("*",genus," ",species,"*")) %>%
#   
#   # delete genus and species separate columns
#   dplyr::select(-genus, -species) %>%
#   
#   # add rank, as the axis will be numeric,
#   # and label, numbering the abbreviated spp names
#   mutate(label = paste0(spp_rank,"\\. ",organism)) %>% 
#   
#   # turn label to ordered factor
#   mutate(label = forcats::fct_reorder(label, spp_rank))
# 
# 
# 
# 
# ## plot min, mean, max   ------------------------------
# color_max <- "#F21A00"
# color_mean <- "#EBCC2A"
# color_min <- "#3B9AB2"
# bump <- 8
# bump2 <- -4
# 
# p_min_mean_max <- obis_derived_affinities2 %>%  
#   
#   ggplot(aes(x=spp_rank, fill = label)) +
#   
#   ggthemes::theme_few(base_size = 11) +
#   
#   # add segment from min to max
#   geom_segment(aes(xend = spp_rank,
#                    y = perc_monthly_min_05, 
#                    yend = perc_monthly_max_95),
#                linewidth = .1) + 
#   
#   
#   # add mean thermal affinity: mean of monthly means
#   geom_point(aes(y=mean_monthly_mean), 
#              shape=19, color = color_mean, alpha=1, size=1, stroke=.4 ) +
#   
#   # add thermal minimum: 5th % of monthly min
#   geom_point(aes(y=perc_monthly_min_05), 
#              shape=17, color = color_min, alpha=1, size=1, stroke=.4 ) +
#   
#   # add thermal maxmimum: 95th % of monthly max
#   geom_point(aes(y=perc_monthly_max_95), 
#              shape=15, color = color_max, alpha=1, size=1, stroke=.4 ) +
#   
#   
#   # add a fake legend
#   annotate(geom = "rect",
#            xmin = 4 + bump2,
#            xmax = 47 + bump2,
#            ymin = 17+bump,
#            ymax = 25 + bump,
#            color = "white",
#            linewidth=.5,
#            fill = "white",
#            alpha = .8
#   )+
#   
#   annotate(geom = "segment",
#            x = 5 + bump2,
#            xend = 5 + bump2,
#            y = 18 + bump, 
#            yend = 24 + bump,
#            color = "black",
#            alpha = .5) +
#   
#   annotate(geom = "point",
#            x = 5 + bump2,
#            y = 24 + bump, 
#            color = color_max,
#            alpha = .9,
#            shape = 15) +
#   annotate(geom = "richtext",
#            x = 7 + bump2,
#            y = 24 + bump, 
#            label = "<b>Thermal Maximum</b><br><span style = 'font-size:7pt;'>95<sup>th</sup> Percentile Warmest Month of Occurrences</span>",
#            lineheight = .7, 
#            vjust = .5, 
#            hjust = 0,
#            size = 2.75,
#            fill = NA, label.color = NA,
#            label.padding = grid::unit(rep(0, 4), "pt")) +
#   
#   
#   annotate(geom = "point",
#            x = 5 + bump2,
#            y = 18 + bump, 
#            color = color_min,
#            alpha = .9,
#            shape = 17) +
#   annotate(geom = "richtext",
#            x = 7 + bump2,
#            y = 18+bump, 
#            label =  "<b>Thermal Minimum</b><br><span style = 'font-size:7pt;'>5<sup>th</sup> Percentile Coldest Month of Occurrences</span>",
#            lineheight = .7, 
#            vjust = .5, 
#            hjust = 0,
#            size = 2.75,
#            fill = NA, label.color = NA,
#            label.padding = grid::unit(rep(0, 4), "pt") ) +
#   
#   
#   annotate(geom = "point",
#            shape=19,
#            x = 5 + bump2,
#            y = 21 + bump, 
#            color = color_mean, 
#            size = 2) +
#   annotate(geom = "richtext",
#            x = 7 + bump2,
#            y = 21 + bump, 
#            label =  "<b>Mean Thermal Affinity</b><br><span style = 'font-size:7pt;'>Mean of Annual Mean Temp. of Occurrences</span>",
#            lineheight = .7, 
#            vjust = .5, 
#            hjust = 0,
#            size = 2.75,
#            fill = NA, label.color = NA,
#            label.padding = grid::unit(rep(0, 4), "pt")) +
#   
#   
#   # add summary violins and boxplots
#   geom_violin(aes(x = 93, 
#                   y = perc_monthly_min_05),
#               fill = color_min, 
#               color = "transparent",
#               width = 5,
#               alpha = .8) +
#   geom_violin(aes(x = 93, 
#                   y = perc_monthly_max_95),
#               fill = color_max, 
#               color = "transparent",
#               width = 5, alpha = .8) +
#   geom_violin(aes(x = 93, 
#                   y = mean_monthly_mean),
#               fill = color_mean, 
#               color = "transparent",
#               width = 5, alpha = .8) +
#   
#   geom_boxplot(aes(x = 93, 
#                    y = perc_monthly_min_05),
#                fill = "transparent", 
#                color = "black",
#                linewidth = .2,
#                outliers = F,
#                width = 1) +
#   geom_boxplot(aes(x = 93, 
#                    y = perc_monthly_max_95),
#                fill = "transparent", 
#                color = "black",
#                linewidth = .2,
#                outliers = F,
#                width = 1) +
#   geom_boxplot(aes(x = 93, 
#                    y = mean_monthly_mean),
#                fill = "transparent", 
#                color = "black",
#                linewidth = .2,
#                outliers = F,
#                width = 1) +
#   
#   
#   
#   scale_y_continuous(breaks = c(0,10,20,30),
#                      labels = c("0°","10°","20°","30°")
#   ) +
#   coord_cartesian(xlim = c(-.5, 94), expand = F, clip = "off") +
#   labs(y= "Thermal Affinity (°C)",
#        x = "Species",
#        title = "Occupancy-Derived Thermal Affinities",
#        subtitle = "Summary values of mean monthly sea surface temperature for OBIS occurrence records"
#   ) +
#   theme(legend.text = ggtext::element_markdown(size=7),
#         legend.key = element_blank(),
#         # Change legend key size and key width
#         legend.key.size = unit(0, "cm"),
#         legend.key.width = unit(0,"cm"),
#         legend.key.height = unit(.25,"cm"),
#         legend.background = element_blank(),
#         legend.box.margin = margin(0,0,0,-5, unit = "pt"),
#         legend.margin = margin(5,0,0,0, unit="pt")) +
#   guides(fill=guide_legend(ncol=3,
#                            title = NULL,
#                            override.aes=list(size = 0,
#                                              alpha = 0,
#                                              color = "transparent"))) +
#   
#   theme(plot.margin = margin(l=0,r=0,b=0,t=5,unit="pt"),
#         panel.border = element_blank(),
#         plot.title.position = "plot",
#         axis.line.x = element_line(linewidth  = .5),
#         axis.ticks = element_line(linewidth = .5),
#         panel.grid.major.y = element_line(linewidth = .25, 
#                                           color = "grey20", 
#                                           linetype = "longdash")) 
# 
# 
# p_min_mean_max + ggview::canvas(height = 4, width = 8.5)
# 
# 
# #ggsave(p_min_mean_max,
# #       file = here::here("outputs",
# #                         "Fig1_thermal_affinties_min_mean_max.png"),
# #       height = 4,
# #       width = 8.5,
# #       unit = "in"
# #)
# 
# orig_affinities <- readr::read_csv(
#   "data-processed/species-thermal-affinities/spp_thermal_affinities.csv"
# )
# orig_affinities_long <- orig_affinities %>%
#   select(organism, 
#          perc_monthly_min_05,
#          mean_monthly_mean, 
#          perc_monthly_max_95) %>%
#   tidyr::pivot_longer(cols = contains("monthly"),
#                       values_to = "temp",
#                       names_to = "metric") %>%
#   mutate(buffer = "no buffer")
# 
# 
# 
# obis_derived_affinities_long <- obis_derived_affinities %>% 
#   select(organism, 
#          perc_monthly_min_05,
#          mean_monthly_mean, 
#          perc_monthly_max_95) %>%
#   tidyr::pivot_longer(cols = contains("monthly"),
#                       values_to = "temp",
#                       names_to = "metric") %>%
#   mutate(buffer = "1000km")
# 
# orig_affinities_long %>%
#   rbind(obis_derived_affinities_long) %>%
#   mutate(metric = factor(metric, levels = c("perc_monthly_min_05",
#                                             "mean_monthly_mean",
#                                             "perc_monthly_max_95"))) %>%
#   ggplot(aes(x = temp,
#              fill = metric)) + 
#   geom_histogram(alpha = .7, position = "identity") + 
#   facet_grid(buffer~metric, scales = "free_x") +
#   scale_fill_manual(values = c(color_min, color_mean, color_max))
# 
# 
# 
# 
# # test against abundance changes ------------------------------------------
# counts <- readRDS("data-processed/abundance-data/abundance_change_slopes_counts_cattidalheight_HS.rds")
# counts_buffer <- counts %>%  
#   select(-contains("monthly"), -n_records, -spp_rank) %>%
#   inner_join(obis_derived_affinities )
# 
# 
# mod_min <- lm(data = counts_buffer,
#               formula = "slope ~ perc_monthly_min_05"
#            )
# summary(mod_min)
# 
# mod_mean <- lm(data = counts_buffer,
#               formula = "slope ~ mean_monthly_mean"
# )
# summary(mod_mean)
# 
# mod_max <- lm(data = counts_buffer,
#                formula = "slope ~ perc_monthly_max_95"
# )
# summary(mod_max)
# 
# 
# # view original plot
# counts %>% 
#   ggplot(aes(x = mean_monthly_mean,
#              y = slope)) +
#   geom_point() +
#   geom_smooth(method = "lm") +
#   geom_hline(yintercept = 0)
# 
# 
# # view with new data
# counts_buffer %>% 
#   ggplot(aes(x = mean_monthly_mean,
#              y = slope)) +
#   geom_point() +
#   geom_smooth(method = "lm") +
#   geom_hline(yintercept = 0)
# 
# 
# ggplot() +
#   aes(x = mean_monthly_mean,
#       y = slope) +
#   geom_point(data = counts, color = "purple") +
#   geom_smooth(data = counts, color = "purple", method = "lm") +
#   geom_point(data = counts_buffer, color = "darkblue") +
#   geom_smooth(data = counts_buffer, color = "darkblue", method = "lm") +
#   geom_hline(yintercept = 0)
# 
# mod1 <- lm(data = counts_buffer,
#            "slope ~ mean_monthly_mean")
# summary(mod1)
# 
# cover <- readRDS("data-processed/abundance-data/abundance_change_slopes_cover_cattidalheight_HS.rds") %>%
#   tidyr::drop_na(mean_monthly_mean)
# cover2 <- cover %>%   
#   select(-contains("monthly"), -n_records, -spp_rank) %>%
#   inner_join(obis_derived_affinities ) 
# 
# 
# # view original plot
# cover %>% 
#   ggplot(aes(x = mean_monthly_mean,
#              y = slope)) +
#   geom_point() +
#   geom_smooth(method = "lm") +
#   geom_hline(yintercept = 0)
# 
# 
# # view with new data
# cover2 %>%
#   ggplot(aes(x = mean_monthly_mean,
#              y = slope)) +
#   geom_point() +
#   geom_smooth(method = "lm") +
#   geom_hline(yintercept = 0)
# 
# mod_cover <- lm(data = cover2,
#                 "slope ~ mean_monthly_mean")
# 
# summary(mod_cover)
# 
# ggplot() +
#   aes(x = mean_monthly_mean,
#       y = slope) +
#   geom_point(data = cover, color = "purple") +
#   geom_smooth(data = cover, color = "purple", method = "lm") +
#   geom_point(data = cover2, color = "darkblue") +
#   geom_smooth(data = cover2, color = "darkblue", method = "lm") +
#   geom_hline(yintercept = 0)
# 
# 
# covermod1 <- lm(data = cover,
#                 slope ~ mean_monthly_mean)
# summary(covermod1)
# 
# 
# 
# 
# # find species' min/max latituders ----------------------------------------
# 
# obis_min_max <- purrr::map(
#   .x = obis_recs_points_buffer,
#   .f = ~.x %>% 
#     mutate(lat = st_coordinates(geometry)[,2]) %>% 
#     summarize(lat_05 = quantile(lat, .05),
#               lat_95 = quantile(lat, .95),
#               lat_50 = quantile(lat, .5),
#               lat_mean = mean(lat, na.rm=T)) %>%
#     st_drop_geometry
# )
# 
# obis_min_max <- obis_min_max %>%
#   bind_rows(.id = "organism") %>%
#   tidyr::drop_na(lat_50)
#   
# 
# 
# obis_min_max <- obis_min_max %>%
#   left_join(counts %>% select(organism, slope) %>%
#               rbind(cover %>% select(organism, slope))) %>%
#   tidyr::drop_na(slope)
# 
# obis_min_max %>% glimpse()
# 
# obis_min_max %>%
#   mutate(organism = forcats::fct_reorder(organism, lat_50)) %>%
#   ggplot(aes(x = organism, color = as.character(sign(slope)))) +
#   geom_segment(aes(xend = organism,
#                    y = lat_05,
#                    yend = lat_95)) +
#   geom_point(aes(y = lat_50)) +
#   geom_hline(yintercept = 42.989)
# 
# 
# 
# obis_recs_points_buffer[[1]] %>% mutate(lon  = st_coordinates(geometry)[,1],
#                                         lat = st_coordinates(geometry)[,2]) %>% glimpse()
# 
# st_coordinates(obis_recs_points_buffer[[1]]$geometry)[1,]
# 