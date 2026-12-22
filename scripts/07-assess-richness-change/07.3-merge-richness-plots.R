# script to merge and save richness plots



# libraries ---------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(patchwork)

# upload rich by level plot and join --------------------------------------
rich_by_level <- readRDS("outputs/richness_change/p2.2.2_no_zeros.rds")
overall_rich <- readRDS("outputs/richness_change/overall_rich_plot.rds")

theme_set(ggthemes::theme_few())

# add annotations to p2
rich_by_level_ann <- rich_by_level +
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


full_rich_plot <- (overall_rich +
                     theme(panel.border  = element_rect(linewidth = .7)) +
                     labs(title = "a) Overall richness")
                   | rich_by_level_ann + 
                     theme(panel.border  = element_rect(linewidth = .4)) +
                     labs(title = "b) Richness across shore levels")) 

full_rich_plot + ggview::canvas(width = 8*.95, height = 4*.95)

ggsave(full_rich_plot, 
       filename = "outputs/richness_change/full_rich_plot.png",
       width = 8*.95,
       height = 4*.95)


rm(list = ls())



# repeat without invasives -------------------------------------------------

rich_by_level <- readRDS("outputs/richness_change/p2.2.2_no_zeros_noninvasive.rds")
rich_by_level_hs <- readRDS("outputs/richness_change/p2.2.2_no_zeros_HS_noninvasive.rds")
overall_rich <- readRDS("outputs/richness_change/overall_rich_plot_noninvasive.rds")

rich_by_level <- rich_by_level + 
  labs(title = "b) Richness Aross Shore Levels (All)")

rich_by_level_hs <- rich_by_level_hs +
  labs(title = "c) Richness Aross Shore Levels (HS)")

rich_by_level_ann <- rich_by_level +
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

rich_by_level_hs_ann <- rich_by_level_hs +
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



layout <- "
AA##
BBCC
"

p_all_noninvasive <- overall_rich + rich_by_level_ann + rich_by_level_hs_ann  +
  plot_layout(design = layout,
              axes = "collect") 
  
p_all_noninvasive + 
  ggview::canvas(8,8)

ggsave(p_all_noninvasive,
    filename = "outputs/richness_change/full_rich_plot_noninvasive.png",
    width = 8, height = 8
)




