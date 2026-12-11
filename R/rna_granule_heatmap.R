
rm(list = ls())

# Load libraries ----

library(dplyr)
library(readr)
library(ComplexHeatmap)

# Load stress granules and P bodies databases ----

# Upload the three databases (all come from the same one) - stress granules, P bodies, and stress granules AND P bodies. Filter each so that only proteins from tier 1 remain

P_bodies_and_Stress_granules <- read_csv("data/SG_databases/P_bodies_and_Stress_granules.csv") %>% 
  select(1:3) %>% 
  slice(-1) %>% 
  janitor::row_to_names(row_number = 1) %>% 
  type.convert(as.is = T) %>% 
  filter(Tier == 1)

P_bodies <- read_csv("data/SG_databases/P_bodies.csv") %>% 
  select(1:3) %>% 
  slice(-1) %>% 
  janitor::row_to_names(row_number = 1) %>% 
  type.convert(as.is = T) %>% 
  filter(Tier == 1)

Stress_granules <- read_csv("data/SG_databases/Stress_granules.csv") %>% 
  select(1:3) %>% 
  slice(-1) %>% 
  janitor::row_to_names(row_number = 1) %>% 
  type.convert(as.is = T) %>% 
  filter(Tier == 1)

# stress_prots <- unique(c(P_bodies$`Gene Name`,
#                          P_bodies_and_Stress_granules$`Gene Name`,
#                          Stress_granules$`Gene Name`))
# 
# write.table(stress_prots,
#             file = "data/results/stress_prots.txt",
#             sep = "\t",
#             quote = FALSE,
#             col.names = FALSE,
#             row.names = FALSE)



# Prep data ----

# Take DEP proteins from all four comparisons (Ube2h-Maea Vav1 and EpoR), and pull those proteins that overlap in at least three of them (see overlap_vav1_epor script)

orth_overlap <- readRDS("data/results/overlap_vav1_epor_3tmts_up_fdr.rds")


# Crossreference these proteins with those filtered from the three databases

table(orth_overlap$ortholog_name %in% P_bodies$`Gene Name`) # 18 proteins
table(orth_overlap$ortholog_name %in% P_bodies_and_Stress_granules$`Gene Name`) # 11 proteins
table(orth_overlap$ortholog_name %in% Stress_granules$`Gene Name`) # 46 proteins


# See what DE proteins are found in each category

in_p_bodies <- orth_overlap$SYMBOL[orth_overlap$ortholog_name %in% P_bodies$`Gene Name`]

in_stress_granules <- orth_overlap$SYMBOL[orth_overlap$ortholog_name %in% Stress_granules$`Gene Name`]

in_both <- orth_overlap$SYMBOL[orth_overlap$ortholog_name %in% P_bodies_and_Stress_granules$`Gene Name`]

ggv <- list(in_p_bodies = in_p_bodies,
            in_both = in_both,
            in_stress_granules = in_stress_granules) 

length(unique(purrr::flatten_chr(ggv))) # 58 unique proteins


# Create a varible, 'location', that indicates where this 58 proteins are found

df_loc <- orth_overlap %>% 
  mutate(in_p_bodies = case_when(SYMBOL %in% in_p_bodies ~ "y",
                                 .default = "n"),
         in_both = case_when(SYMBOL %in% in_both ~ "y",
                             .default = "n"),
         in_stress_granules = case_when(SYMBOL %in% in_stress_granules ~ "y",
                                        .default = "n")) %>% 
  tidyr::pivot_longer(!c("SYMBOL", "ortholog_name", "UNIPROT"),
                      names_to = "location",
                      values_to = "true") %>% 
  filter(true == "y",
         !UNIPROT %in% c("E9PVC5", "A0A0R4J259")) %>% # these two proteins are not really the ones found in the stress granule DB 
  select(!true) %>% 
  group_by(UNIPROT, SYMBOL, ortholog_name) %>% 
  summarise_all(toString)


# Add the log2FC(cKO(WT)) info, by first loading the results from each comparison and extracting the fold change 

ube2h_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  dplyr::select(Protein.IDs,
                `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`) %>% 
  dplyr::rename(Ube2h_Vav1 = `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
                UNIPROT = Protein.IDs)

maea_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  dplyr::select(Protein.IDs,
                `Maea_vav1_ko-Maea_vav1_wt_logFC`) %>% 
  dplyr::rename(Maea_Vav1 = `Maea_vav1_ko-Maea_vav1_wt_logFC`,
                UNIPROT = Protein.IDs)

ube2h_epor <- readRDS("data/results/Ube2h_EpoR_PQ.rds") %>%
  dplyr::select(Protein.IDs,
                `Ube2h_epor_ko-Ube2h_epor_wt_logFC`) %>% 
  dplyr::rename(Ube2h_epoR = `Ube2h_epor_ko-Ube2h_epor_wt_logFC`,
                UNIPROT = Protein.IDs)

maea_epor <- readRDS("data/results/Maea_EpoR_PQ.rds") %>% 
  dplyr::select(Protein.IDs,
                `Maea_epor_ko-Maea_epor_wt_logFC`) %>% 
  dplyr::rename(Maea_epoR = `Maea_epor_ko-Maea_epor_wt_logFC`,
                UNIPROT = Protein.IDs)


# Merge with the location df

df_plot <- df_loc %>% 
  left_join(ube2h_vav1, by = "UNIPROT") %>% 
  left_join(maea_vav1, by = "UNIPROT") %>% 
  left_join(ube2h_epor, by = "UNIPROT") %>% 
  left_join(maea_epor, by = "UNIPROT") %>% 
  ungroup() %>% 
  mutate(location = dplyr::case_when(grepl(",", location) ~ "in_both",
                                     .default = location),
         location = dplyr::recode_values(location,
                                         "in_both" ~ "SG+PB",
                                         "in_p_bodies" ~ "PB",
                                         "in_stress_granules" ~ "SG"))


# Heatmap ----

df_heat_ordered <- df_plot %>% 
  arrange(location)

df_heat <- select(df_heat_ordered, where(is.numeric))

rownames(df_heat) <- df_heat_ordered$SYMBOL


my_sample_col <- data.frame(Location = df_heat_ordered$location)
rownames(my_sample_col) <- df_heat_ordered$SYMBOL

df_heat <- t(df_heat)



col <- ggsci::pal_aaas("default")(4)[-2]
names(col) <- unique(df_heat_ordered$location)

column_ha <- HeatmapAnnotation(Location = df_heat_ordered$location,
                               annotation_legend_param = list(Location = list(title_position = "lefttop-rot", grid_height = unit(.7, "cm"), grid_width = unit(5, "mm"))),
                               col = list(Location = col))

col_fun = circlize::colorRamp2(c(-1, 0, 1), c("#3B4992FF", "white", "#EE0000FF"))


# svg(filename = "paper_figures/Fig1F_ube2h_maea_vav1_epor_sg_heatmap.svg",
#     width = 13,
#     height = 2)

Heatmap(df_heat,
        heatmap_legend_param = list(
          col_fun = col_fun, 
          title = "Log2FC", 
          title_position = "lefttop-rot",
          legend_height = unit(4, "cm")
        ),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        col = col_fun,
        na_col = "grey50",
        top_annotation = column_ha,
        column_order = df_heat_ordered$SYMBOL)


# dev.off()

# Export source data ----

# write.table(df_heat_ordered, 
#             "data/source_data_figures/data_fig1f.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
