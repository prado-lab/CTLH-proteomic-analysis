
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)

# Load data ----

metadata_vav_path <- "data/ypel5_vav1/metadata_ypel5_vav1.txt"
metadata_ypel5_path <- "data/add_backs/metadata_ypel5_add_back.txt"
metadata_xl_path <- "data/ypel5_xl/metadata.txt"

ypel5_vav <- readRDS("data/results/Ypel5_Vav1_PQ.rds")

meta_vav <- vroom::vroom(metadata_vav_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))

ypel5 <- readRDS("data/results/Ypel5_add_back_PQ.rds")

meta_ypel5 <- vroom::vroom(metadata_ypel5_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))

xl <- readRDS("data/results/Ypel5_xlms_PQ.rds")

meta_xl <- vroom::vroom(metadata_xl_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))

# Filtering ----
# 50%
ypel5_vav_50 <- ypel5_vav %>% # mouse
  filter((`Ypel5_vav1_ko-Ypel5_vav1_wt_adj.P.Val` < 0.05) & (`Ypel5_vav1_ko-Ypel5_vav1_wt_logFC` > 0.585)) %>% 
  pull(gene_symbol)

ypel5w_50 <- ypel5 %>% # mouse
  filter((`Wdr26_ypel5-Wdr26_adj.P.Val` < 0.05) & (`Wdr26_ypel5-Wdr26_logFC` > 0.585)) %>% 
  pull(gene_symbol)


xl_50 <- xl %>% 
  filter((`P.Value` < 0.05) & (logFC > 0.585)) %>% 
  pull(gene)

# Fig5A - Upset plot ----

id50_ov <- list(Ypel5_lysate = unique(ypel5_vav_50),
                Ypel5_addback_wdr26 = unique(ypel5w_50),
                XL = unique(xl_50))


df_upset <- tibble(
  uniprot = unique(unlist(id50_ov))
) %>%
  mutate(
    Ypel5_lysate = uniprot %in% id50_ov$Ypel5_lysate,
    Ypel5_addback_wdr26 = uniprot %in% id50_ov$Ypel5_addback_wdr26,
    XL = uniprot %in% id50_ov$XL
  )

(fig5a <- ComplexUpset::upset(
  df_upset,
  intersect = c("Ypel5_lysate", "Ypel5_addback_wdr26", "XL"),
  intersections = list(
    c("Ypel5_lysate"),
    c("XL"),
    c("Ypel5_addback_wdr26"),
    c("Ypel5_lysate", "XL"),
    c("Ypel5_lysate", "Ypel5_addback_wdr26"),
    c("Ypel5_addback_wdr26", "XL"),
    c("Ypel5_lysate", "Ypel5_addback_wdr26", "XL")),
  sort_intersections = FALSE))


# ggsave(filename = "paper_figures/Fig5A_tmt_xl_addback_50_upset.svg",
#        plot = fig5a,
#        width = 9,
#        height = 5)

# Export source data ----

# write.table(df_upset, 
#             "data/source_data_figures/data_fig5a.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
