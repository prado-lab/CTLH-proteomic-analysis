
rm(list = ls())

# Load libraries ----

# pak::pak("Mikata-Project/ggthemr")

library(dplyr)
library(ggplot2)
library(ggthemr)

# Load data ----

df_bar <- readr::read_csv("data/extra_figures/Spermatogeensis_CTLH.csv")


# Barplot spermatogenesis ----

ggthemr("fresh") # Set theme

(figs9c <- df_bar %>% 
  rename(Gene = `...1`) %>% 
  tidyr::pivot_longer(!Gene, names_to = "tissue", values_to = "nTPM") %>% 
  mutate(tissue = factor(tissue,
                         levels = c("Late spermatids", "Early spermatids",
                                    "Spermatocytes", "Spermatogonia"))) %>% 
  ggplot(aes(reorder(Gene, nTPM, decreasing = T), nTPM, fill = tissue)) +
  geom_col(position = position_dodge(.8), width = .8,
           color = "grey20") +
  labs(x = NULL,
       fill = NULL) +
  theme(legend.position = c(0.7, 0.75),
        legend.key.size = unit(0.6, 'cm'),
        legend.key.spacing.y = unit(10, "pt"),
        legend.key.spacing.x = unit(10, "pt"),
        legend.background = element_rect(colour = "grey20"),
        legend.margin = margin(3,3,3,3)) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, 1520)) +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  guides(fill = guide_legend(ncol = 2)))

# ggsave("paper_figures/FigS9C_barplot_spermatogenesis.svg",
#        plot = figs9c,
#        width = 6,
#        height = 4)
