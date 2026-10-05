
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggrain)
library(readxl)
library(readr)

# Load data ----

deg_data <- read_excel("data/extra_figures/deg_scrnaseq_data.xlsx")

degs_5top <- read_excel("data/extra_figures/DEGs_5TOP.xlsx") %>% 
  janitor::clean_names() %>% 
  tibble::rowid_to_column("id") %>% 
  tidyr::pivot_longer(-id,
                      values_to = "vals",
                      names_to = "nams") %>% 
  tidyr::drop_na(vals)


# Plot Figure 2F ----

(bar_deg <- deg_data %>% 
  mutate(cellstate = factor(cellstate,
                            levels = deg_data$cellstate)) %>% 
  ggplot(aes(cellstate, DEGs)) +
  geom_col(color = "gray40",
           fill = "coral3",
           alpha = .8) +
  labs(x = "Cell State",
       y = "Number of DEGs\n (Ube2h cKO vs WT)") +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  scale_y_continuous(limits = c(0, 310), 
                     expand = c(0, 0)) +
   ggthemes::theme_foundation(base_size = 14, 
                              base_family = "helvetica") +
  theme(plot.title = element_text(face = "bold",
                                  size = rel(1.2), 
                                  hjust = 0.5),
        text = element_text(),
        panel.background = element_rect(colour = NA),
        plot.background = element_rect(colour = NA),
        panel.border = element_rect(colour = NA),
        axis.title = element_text(face = "bold",
                                  size = rel(1)),
        axis.title.y = element_text(angle=90, 
                                    vjust = 2),
        axis.title.x = element_text(vjust = -0.2),
        axis.text = element_text(), 
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(),
        panel.grid.major = element_line(colour = "#f0f0f0"),
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(10, 5, 5, 5), "mm"),
        strip.background=element_rect(colour = "#f0f0f0",
                                      fill = "#f0f0f0"),
        strip.text = element_text(face ="bold")))
  
# ggsave("paper_figures/Fig2F_deg_scrnaseq_barplot.svg",
#        bar_deg,
#        width = 3.5,
#        height = 5)


# Plot Figure 2G ----

# Linear regression
mod <- lm(vals ~ nams, data = degs_5top)
summary(mod)


# Plot
(fig_stop <- ggplot(degs_5top, aes(nams, vals, fill = nams)) +
  geom_violin(width = 1,
              alpha = .8) +
  geom_boxplot(width = 0.05,
               alpha = .75) +
  theme_classic() +
  scale_fill_brewer(palette = 'Dark2') +
  guides(fill = 'none', 
         color = 'none') +
  labs(x = NULL,
       y = expression(paste("Log" [2], "(cKO/WT)"))) +
  scale_x_discrete(guide = guide_axis(angle = 45),
                   labels = c("No 5'TOP - 262",
                              "5'TOP - 36")) +
  scale_y_continuous(limits = c(-4, 4), 
                     expand = c(0, 0)) +
  ggthemes::theme_foundation(base_size = 14, 
                             base_family = "helvetica") +
  theme(plot.title = element_text(face = "bold",
                                  size = rel(1.2), 
                                  hjust = 0.5),
        text = element_text(),
        panel.background = element_rect(colour = NA),
        plot.background = element_rect(colour = NA),
        panel.border = element_rect(colour = NA),
        axis.title = element_text(face = "bold",
                                  size = rel(1)),
        axis.title.y = element_text(angle=90, 
                                    vjust = 2),
        axis.title.x = element_text(vjust = -0.2),
        axis.text = element_text(), 
        axis.line = element_line(colour = "black"),
        axis.ticks = element_line(),
        panel.grid.major = element_line(colour = "#f0f0f0"),
        panel.grid.minor = element_blank(),
        plot.margin = unit(c(10, 5, 5, 5), "mm"),
        strip.background=element_rect(colour = "#f0f0f0",
                                      fill = "#f0f0f0"),
        strip.text = element_text(face ="bold")))


# ggsave("paper_figures/Fig2G_degs_5top_violin.svg",
#        fig_stop,
#        width = 3.5,
#        height = 4.5)
