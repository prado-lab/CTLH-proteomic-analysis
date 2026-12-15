
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggvenn)
library(ComplexHeatmap)
library(auxprot)
library(homologene)


# Upload data ----

metadata_ube2h_path <- "data/add_backs/metadata_ube2h_add_back.txt"
metadata_ypel5_path <- "data/add_backs/metadata_ypel5_add_back.txt"
metadata_hek_path <- "data/add_backs/metadata_hek_add_back.txt"
metadata_u2os_path <- "data/add_backs/metadata_u2os_arsenite_add_back.txt"


ube2h <- readRDS("data/results/Ube2h_add_back_PQ.rds") %>% 
  filter((`Wdr26_ypel5-Mkln1_adj.P.Val` < 0.05) & (`Wdr26_ypel5-Mkln1_logFC` > 0.322)) %>% 
  mutate(fc = case_when(between(`Wdr26_ypel5-Mkln1_logFC`, 0.322, 0.585) ~ "only_25",
                        .default = "all"))

meta_ube2h <- vroom::vroom(metadata_ube2h_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))


ypel5 <- readRDS("data/results/Ypel5_add_back_PQ.rds") %>% 
  filter((`Wdr26_ypel5-Mkln1_adj.P.Val` < 0.05) & (`Wdr26_ypel5-Mkln1_logFC` > 0.322)) %>% 
  mutate(fc = case_when(between(`Wdr26_ypel5-Mkln1_logFC`, 0.322, 0.585) ~ "only_25",
                        .default = "all"))

meta_ypel5 <- vroom::vroom(metadata_ypel5_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))


hek <-  readRDS("data/results/Hek_add_back_PQ.rds") %>% 
  filter(`Wdr26_ypel5-Mkln1_adj.P.Val` < 0.05 & `Wdr26_ypel5-Mkln1_logFC` > 0)

meta_hek <- vroom::vroom(metadata_hek_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))


u2os <-  readRDS("data/results/U2os_arsenite_add_back_PQ.rds") %>% 
  filter(`Wdr26_ypel5-Mkln1_adj.P.Val` < 0.05 & `Wdr26_ypel5-Mkln1_logFC` > 0)

meta_u2os <- vroom::vroom(metadata_u2os_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))



# Ube2h and Ypel5 retics ----
## Plot venn diagram ----
# At least 50% up

list_ov_50 <- list(ube2h = ube2h$gene_symbol[ube2h$fc == "all"],
                   ypel5 = ypel5$gene_symbol[ypel5$fc == "all"])

(figs7b <- ggvenn(list_ov_50,
                  fill_color = ggsci::pal_aaas("default")(4),
                  fill_alpha = 0.3)) # 107 proteins


# ggsave(filename = "paper_figures/FigS7B_ube2h_ypel5_add_back_overlap_up_50.svg",
#        plot = figs7b,
#        width = 5,
#        height = 4)

### Export source data ----

# df_exp <- tibble(
#   gene_symbol = unique(unlist(list_ov_50))
# ) %>%
#   mutate(ube2h = gene_symbol %in% list_ov_50$ube2h,
#          ypel5 = gene_symbol %in% list_ov_50$ypel5)
# 
# write.table(df_exp, 
#             "data/source_data_figures/data_ext_fig7b_venn.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


## GO enrichment ----

combs_50up <- VennDiagram::calculate.overlap(list_ov_50)$a3

ego_cc <- clusterProfiler::enrichGO(gene = unique(combs_50up), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db, 
                                    keyType = "SYMBOL", 
                                    ont = "CC", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

ego_bp <- clusterProfiler::enrichGO(gene = unique(combs_50up), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db,
                                    keyType = "SYMBOL", 
                                    ont = "BP", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

ego_mf <- clusterProfiler::enrichGO(gene = unique(combs_50up), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db, 
                                    keyType = "SYMBOL", 
                                    ont = "MF", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

to_exp <- list(CC = ego_cc@result,
               MF = ego_mf@result,
               BP = ego_bp@result)

# openxlsx::write.xlsx(to_exp, "data/results/ypel5_ube2h_addback_enrich_50.xlsx")

### Export source data ----

# to_exp_collapsed <- bind_rows(to_exp, .id = "ontology") %>% 
#   filter(p.adjust < 0.05)
# 
# write.table(to_exp_collapsed, 
#             "data/source_data_figures/data_ext_fig7b_go.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


## Heatmap ----

### Prep datasets ----

# Ube2h
dfheat_ube2h_40 <- ube2h %>% 
  filter(gene_symbol %in% combs_50up) %>% 
  select(gene_symbol,
         ube2h_c_ko_mkln1_1_sum:ube2h_c_ko_wdr26_ypel5_3_sum) %>% 
  tidyr::pivot_longer(!gene_symbol, 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_ube2h,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(gene_symbol,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, 
                                       na.rm = TRUE)) %>% # median of all replicates
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% # z score of all medians
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup()


# Ypel5
dfheat_ypel5_40 <- ypel5 %>% 
  filter(gene_symbol %in% combs_50up) %>% 
  select(gene_symbol,
         ypel5_c_ko_mkln1_1_sum:ypel5_c_ko_wdr26_ypel5_3_sum) %>% 
  tidyr::pivot_longer(!gene_symbol, 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_ypel5,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(gene_symbol,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>% 
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% 
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup()


### Plot heatmap ----

# Combine both datasets
df_heat <- dfheat_ube2h_40 %>% 
  rename_with(.,
              ~ paste0(.x, "_ube2h"),
              starts_with("M")) %>% 
  rename_with(.,
              ~ paste0(.x, "_ube2h"),
              starts_with("W")) %>% 
  full_join(dfheat_ypel5_40, by = "gene_symbol") %>% 
  rename_with(.,
              ~ paste0(.x, "_ypel5"),
              matches("[0-9]$"))


# First convert the mouse 107 proteins to human, so that it can be crossed with the SG database

mouse_genes <- ypel5$gene_symbol[which(ypel5$gene_symbol %in% combs_50up)]

orth_retic_ov <- homologene(
  genes = mouse_genes,
  inTax = 10090,   # mouse
  outTax = 9606  # human
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct()

orth_retic_ov <- orth_retic_ov %>% 
  tibble::add_row(human_gene = toupper(setdiff(mouse_genes, orth_retic_ov$mouse_gene)),
                  mouse_gene = setdiff(mouse_genes, orth_retic_ov$mouse_gene))



# orth_retic_ov <- gprofiler2::gorth(query = combs_50up,
#                                    source_organism = "mmusculus",
#                                    target_organism = "hsapiens",
#                                    mthreshold = Inf,
#                                    filter_na = FALSE) %>%
#   dplyr::select(input,
#                 ortholog_name) %>%
#   dplyr::distinct(input, .keep_all = TRUE) %>%
#   dplyr::rename(Protein.IDs = input) %>%
#   left_join(dplyr::select(df_heat, gene_symbol),
#             by = "Protein.IDs") %>%
#   dplyr::mutate(ortholog_name = case_when(Protein.IDs == "Q9CPR4" ~ "RPL17",
#                                           Protein.IDs == "Q9WV80" ~ "SNX1",
#                                           Protein.IDs == "P29341" ~ "PABPC1",
#                                           .default = ortholog_name))

# Load sg data

stress_prots <- readr::read_csv("data/results/stress_prots.txt", 
                         col_names = FALSE)

## Prep data for heatmap

df_heat <- df_heat %>% 
  left_join(orth_retic_ov, 
            by = c("gene_symbol" = "mouse_gene")) %>% 
  filter(human_gene %in% stress_prots$X1)


df_heat_both <- as.matrix(select(df_heat, where(is.numeric)))

rownames(df_heat_both) <- df_heat$gene_symbol


# Clustering // euclidean distance, complete method
row_dend = as.dendrogram(hclust(dist(df_heat_both)))

col_dend = dendsort::dendsort(hclust(dist(t(df_heat_both))))

# for clustering annotation and clusters below
factoextra::fviz_nbclust(df_heat_both, 
                         factoextra::hcut, 
                         method = 'silhouette', k.max = 8)

hc2 <- hclust(dist(df_heat_both), method = "complete")

hr <- cutree(hc2, 4)

cl_prots1 <- names(hr[hr == 1])
cl_prots2 <- names(hr[hr == 2])
cl_prots3 <- names(hr[hr == 3])
cl_prots4 <- names(hr[hr == 4])

row_anno <- rowAnnotation(Clusters = as.factor(hr),
                          col = list(Clusters = c("1" = "#A20056B3",
                                                  "2" = "#3B4992B3",
                                                  "3" = "#008B45B3",
                                                  "4" = "grey50")))


# Annotation
column_ha <- HeatmapAnnotation(cKO = c(rep("Ube2h", 3), rep("Ypel5", 3)),
                               col = list(cKO = c("Ube2h" = "#63187999",
                                                  "Ypel5" = "#5F559B99")))

col_fun = circlize::colorRamp2(c(-1.5, 0, 1.5), c("#3B4992FF", "white", "#BB0021FF"))


# Plot heatmap
fig4c <- Heatmap(df_heat_both,
                  heatmap_legend_param = list(
                    col_fun = col_fun,
                    title = "Z-score",
                    title_position = "lefttop-rot",
                    legend_height = unit(4, "cm")),
                  cluster_rows = row_dend,
                  col = col_fun,
                  na_col = "grey50",
                  show_column_dend = T,
                  cluster_columns = col_dend,
                  row_split = 4,
                  right_annotation = row_anno,
                  row_title = NULL,
                  border = TRUE,
                  top_annotation = column_ha,
                  column_labels = gsub("_ypel5$|_ube2h$", "", colnames(df_heat_both)),
                  use_raster = T
)

fig4c <- draw(fig4c)

# svg("paper_figures/Fig4C_add_back_ypel5_ube2h_heatmap_SG.svg",
# width = 4, height = 8)

fig4c

# dev.off()

### Export source data ----

# to_exp <- df_heat_both %>% 
#   as.data.frame() %>% 
#   mutate(gene_symbol = rownames(.), .before = 1)
# 
# write.table(to_exp,
#             "data/source_data_figures/data_fig4c.txt",
#             sep = "\t",
#             quote = FALSE,
#             col.names = TRUE,
#             row.names = FALSE)


# With Retics and HEK ----

## Get orthologs for HEK and U2OS ----

orth_hek <- homologene(
  genes = hek$gene_symbol,
  inTax = 9606,   # mouse
  outTax = 10090  # human
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct()

orth_hek <- orth_hek %>% 
  tibble::add_row(human_gene = setdiff(hek$gene_symbol, orth_hek$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(hek$gene_symbol, orth_hek$human_gene))) %>% 
  rename(ortholog_name = mouse_gene) %>% 
  dplyr::left_join(hek, by = c("human_gene" = "gene_symbol"))

# orth_hek <- gprofiler2::gorth(query = hek$gene_symbol,
#                               source_organism = "hsapiens",
#                               target_organism = "mmusculus",
#                               mthreshold = Inf,
#                               filter_na = FALSE) %>%
#   dplyr::select(input,
#                 ortholog_name) %>%
#   dplyr::distinct(input, .keep_all = TRUE) %>%
#   dplyr::rename(gene_symbol = input) %>%
#   dplyr::left_join(hek, by = "gene_symbol") %>%
#   dplyr::mutate(ortholog_name = case_when(gene_symbol == "HNRNPA1" ~ "Hnrnpa1",
#                                           gene_symbol == "HNRNPA3" ~ "Hnrnpa3",
#                                           gene_symbol == "PTMA" ~ "Ptma",
#                                           .default = ortholog_name))


orth_u2os <- homologene(
  genes = u2os$gene_symbol,
  inTax = 9606,   # mouse
  outTax = 10090  # human
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct()

orth_u2os <- orth_u2os %>% 
  tibble::add_row(human_gene = setdiff(u2os$gene_symbol, orth_u2os$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(u2os$gene_symbol, orth_u2os$human_gene))) %>% 
  rename(ortholog_name = mouse_gene) %>% 
  dplyr::left_join(u2os, by = c("human_gene" = "gene_symbol"))


# orth_u2os <- gprofiler2::gorth(query = u2os$gene_symbol, 
#                                source_organism = "hsapiens", 
#                                target_organism = "mmusculus", 
#                                mthreshold = Inf, 
#                                filter_na = FALSE) %>% 
#   dplyr::select(input,
#                 ortholog_name) %>%
#   dplyr::distinct(input, .keep_all = TRUE) %>% 
#   dplyr::rename(gene_symbol = input) %>% 
#   dplyr::left_join(u2os, by = "gene_symbol") %>% 
#   dplyr::mutate(ortholog_name = case_when(gene_symbol == "PABPC1" ~ "Pabpc1",
#                                           gene_symbol == "NPM1" ~ "Npm1",
#                                           gene_symbol == "RBM12" ~ "Rbm12",
#                                           gene_symbol == "COL7A1" ~ "Col7a1",
#                                           .default = ortholog_name))


## Venn diagram ----

ov_all <- list(Ube2h = ube2h$gene_symbol[ube2h$`Wdr26_ypel5-Mkln1_logFC` > 0.585],
               Ypel5 = ypel5$gene_symbol[ypel5$`Wdr26_ypel5-Mkln1_logFC` > 0.585],
               `HEK cells` = orth_hek$ortholog_name[orth_hek$`Wdr26_ypel5-Mkln1_logFC` > 0.585],
               `U2OS cells` = orth_u2os$ortholog_name[orth_u2os$`Wdr26_ypel5-Mkln1_logFC` > 0.585])

(figs7d <- ggvenn(ov_all,
                  fill_color = ggsci::pal_aaas("default")(4),
                  fill_alpha = 0.3))

# ggsave(filename = "paper_figures/FigS7D_ube2h_ypel5_hek_u2os_add_back_overlap_50.svg",
#        plot = figs7d,
#        width = 6,
#        height = 6)

### Export source data ----

# df_exp_4venn <- tibble(
#   gene_symbol = unique(unlist(ov_all))
# ) %>%
#   mutate(Ube2h = gene_symbol %in% ov_all$Ube2h,
#          Ypel5 = gene_symbol %in% ov_all$Ypel5,
#          `HEK cells` = gene_symbol %in% ov_all$`HEK cells`,
#          `U2OS cells` = gene_symbol %in% ov_all$`U2OS cells`)
# 
# write.table(df_exp_4venn, 
#             "data/source_data_figures/data_ext_fig7d.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


## GO enrichment ----

ids_ov_u2os  <- c(VennDiagram::calculate.overlap(ov_u2os)$a6,
                 VennDiagram::calculate.overlap(ov_u2os)$a12,
                 VennDiagram::calculate.overlap(ov_u2os)$a11,
                 VennDiagram::calculate.overlap(ov_u2os)$a5,
                 VennDiagram::calculate.overlap(ov_u2os)$a7)


combs_u2os_50up <- ube2h %>%
  select(gene_symbol, Protein.IDs) %>% 
  full_join(select(ypel5, gene_symbol, Protein.IDs)) %>% 
  filter(gene_symbol %in% ids_ov_u2os) %>% 
  pull(Protein.IDs) %>% unique

ego_u2os_50 <- enrich_prot(combs_u2os_50up, # universe in this case is the whole mouse proteome
                          org = "mouse")

list_go <- purrr::list_flatten(ego_u2os_50)


# for (i in 1:length(list_go)){
# 
#   foo <- list_go[[i]]@result
# 
#   openxlsx::write.xlsx(foo,
#                        file = paste0("data/results/20260420_CTLH_ypel5_ube2h_hek_u2os_add_back_up_50_enrichment_",
#                                      names(list_go)[i], ".xlsx"))
# 
# }


## Heatmap ----

# load full dfs for hek, u2os, ypel5 and ube2h

ube2h_all <- readRDS("data/results/Ube2h_add_back_PQ.rds")
ypel5_all <- readRDS("data/results/Ypel5_add_back_PQ.rds")
hek_all <- readRDS("data/results/Hek_add_back_PQ.rds")
u2os_all <- readRDS("data/results/U2os_arsenite_add_back_PQ.rds")

# find orthologs for all hek and u2os

orth_hek_all <- homologene(
  genes = hek_all$gene_symbol,
  inTax = 9606,   # human
  outTax = 10090  # mouse
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct(human_gene, .keep_all = TRUE)

orth_hek_all <- orth_hek_all %>% 
  tibble::add_row(human_gene = setdiff(hek_all$gene_symbol, orth_hek_all$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(hek_all$gene_symbol, orth_hek_all$human_gene))) %>% 
  rename(ortholog_name = mouse_gene) %>% 
  distinct(human_gene, .keep_all = TRUE) %>% 
  dplyr::left_join(hek_all, by = c("human_gene" = "gene_symbol"))

# orth_hek_all <- gprofiler2::gorth(query = hek_all$gene_symbol, 
#                                   source_organism = "hsapiens", 
#                                   target_organism = "mmusculus", 
#                                   mthreshold = Inf, 
#                                   filter_na = FALSE) %>% 
#   dplyr::select(input,
#                 ortholog_name) %>%
#   dplyr::distinct(input, .keep_all = TRUE) %>% 
#   dplyr::rename(gene_symbol = input) %>% 
#   dplyr::left_join(hek_all, by = "gene_symbol") %>% 
#   dplyr::mutate(ortholog_name = case_when(gene_symbol == "SREK1" ~ "Srek1",
#                                           gene_symbol == "PABPC1" ~ "Pabpc1",
#                                           gene_symbol == "PTMA" ~ "Ptma",
#                                           gene_symbol == "NPM1" ~ "Npm1",
#                                           gene_symbol == "RPL31" ~ "Rpl31",
#                                           gene_symbol == "SNRPD2" ~ "Snrpd2",
#                                           gene_symbol == "HMGB1" ~ "Hmgb1",
#                                           gene_symbol == "PEDS1-UBE2V1" ~ "Peds1",
#                                           .default = ortholog_name))


orth_u2os_all <- homologene(
  genes = u2os_all$gene_symbol,
  inTax = 9606,   # human
  outTax = 10090  # mouse
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct(human_gene, .keep_all = TRUE)

orth_u2os_all <- orth_u2os_all %>% 
  tibble::add_row(human_gene = setdiff(u2os_all$gene_symbol, orth_u2os_all$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(u2os_all$gene_symbol, orth_u2os_all$human_gene))) %>% 
  rename(ortholog_name = mouse_gene) %>% 
  distinct(human_gene, .keep_all = TRUE) %>% 
  dplyr::left_join(u2os_all, by = c("human_gene" = "gene_symbol"))


# orth_u2os_all <- gprofiler2::gorth(query = u2os_all$gene_symbol, 
#                                    source_organism = "hsapiens", 
#                                    target_organism = "mmusculus", 
#                                    mthreshold = Inf, 
#                                    filter_na = FALSE) %>% 
#   dplyr::select(input,
#                 ortholog_name) %>%
#   dplyr::distinct(input, .keep_all = TRUE) %>% 
#   dplyr::rename(gene_symbol = input) %>% 
#   dplyr::left_join(u2os_all, by = "gene_symbol") %>% 
#   dplyr::mutate(ortholog_name = case_when(gene_symbol == "PABPC1" ~ "Pabpc1",
#                                           gene_symbol == "NPM1" ~ "Npm1",
#                                           gene_symbol == "RBM12" ~ "Rbm12",
#                                           gene_symbol == "COL7A1" ~ "Col7a1",
#                                           .default = ortholog_name))



## convert human sg proteins to mouse orthologs

orth_sg <- homologene(
  genes = stress_prots$X1,
  inTax = 9606,   # human
  outTax = 10090  # mouse
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct(human_gene, .keep_all = TRUE)

orth_sg <- orth_sg %>% 
  tibble::add_row(human_gene = setdiff(stress_prots$X1, orth_sg$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(stress_prots$X1, orth_sg$human_gene))) %>% 
  rename(ortholog_name = mouse_gene)


# Get overlapping proteins

comb3 <- c(VennDiagram::calculate.overlap(ov_all)$a6,
           VennDiagram::calculate.overlap(ov_all)$a12,
           VennDiagram::calculate.overlap(ov_all)$a11,
           VennDiagram::calculate.overlap(ov_all)$a7)


# Prep dataset for heatmap

df_heat_u2os <- orth_u2os_all %>% 
  filter(ortholog_name %in% comb3) %>%
  select(Protein.IDs,
         ortholog_name,
         mkln1_1_sum:wdr26_ypel5_2_sum) %>% 
  tidyr::pivot_longer(!c(Protein.IDs, ortholog_name), 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_u2os,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(Protein.IDs,
                  ortholog_name,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>% 
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% 
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup() %>% 
  dplyr::rename(gene_symbol = ortholog_name) %>% 
  rename_with(.,
              ~ paste0(.x, "_u2os"),
              matches("[0-9]$"))


df_heat_hek <- orth_hek_all %>% 
  filter(ortholog_name %in% comb3) %>%
  select(Protein.IDs,
         ortholog_name,
         mkln1_1_sum:wdr26_ypel5_2_sum) %>% 
  tidyr::pivot_longer(!c(Protein.IDs, ortholog_name), 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_hek,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(Protein.IDs,
                  ortholog_name,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>% 
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% 
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup() %>% 
  dplyr::rename(gene_symbol = ortholog_name) %>% 
  rename_with(.,
              ~ paste0(.x, "_hek"),
              matches("[0-9]$"))

df_heat_ube2h <- ube2h_all %>% 
  filter(gene_symbol %in% comb3) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>% 
  select(Protein.IDs,
         gene_symbol,
         ube2h_c_ko_mkln1_1_sum:ube2h_c_ko_wdr26_ypel5_3_sum) %>% 
  tidyr::pivot_longer(!c(Protein.IDs, gene_symbol), 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_ube2h,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(Protein.IDs,
                  gene_symbol,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>% 
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% 
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup() %>% 
  rename_with(.,
              ~ paste0(.x, "_ube2h"),
              matches("[0-9]$"))


df_heat_ypel5 <- ypel5_all %>% 
  filter(gene_symbol %in% comb3) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>% 
  select(Protein.IDs,
         gene_symbol,
         ypel5_c_ko_mkln1_1_sum:ypel5_c_ko_wdr26_ypel5_3_sum) %>% 
  tidyr::pivot_longer(!c(Protein.IDs, gene_symbol), 
                      names_to = "key", 
                      values_to = "vals") %>% 
  dplyr::left_join(dplyr::select(meta_ypel5,
                                 key,
                                 Condition),
                   by = "key") %>% 
  dplyr::group_by(Protein.IDs,
                  gene_symbol,
                  Condition) %>% 
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>% 
  dplyr::mutate(median_val_zscore = cal_z_score(median_val)) %>% 
  dplyr::select(-median_val) %>% 
  tidyr::pivot_wider(names_from = Condition, values_from = median_val_zscore) %>% 
  dplyr::ungroup() %>% 
  rename_with(.,
              ~ paste0(.x, "_ypel5"),
              matches("[0-9]$"))



df_heat3 <- df_heat_ube2h %>%
  select(-Protein.IDs) %>% 
  full_join(select(df_heat_ypel5, -Protein.IDs), by = "gene_symbol") %>% 
  full_join(select(df_heat_hek, -Protein.IDs), by = "gene_symbol") %>% 
  full_join(select(df_heat_u2os, -Protein.IDs), by = "gene_symbol") %>% 
  filter(gene_symbol %in% comb3) %>% 
  distinct(gene_symbol, .keep_all = TRUE) %>% 
  filter(gene_symbol %in% orth_sg$ortholog_name)


# Plot heatmap

df_heat_triple <- as.matrix(dplyr::select(df_heat3, where(is.numeric)))

rownames(df_heat_triple) <- df_heat3$gene_symbol


# Clustering
row_dend = as.dendrogram(hclust(dist(df_heat_triple)))

col_dend = dendsort::dendsort(hclust(dist(t(df_heat_triple))))


# For clustering annotation and clusters below
factoextra::fviz_nbclust(df_heat_triple,
                         factoextra::hcut,
                         method = 'silhouette', k.max=8) # 2 clusters

hc2 <- hclust(dist(df_heat_triple), method = "complete")

hr <- cutree(hc2, 2)

cl_prots1 <- names(hr[hr == 1])
cl_prots2 <- names(hr[hr == 2])

row_anno <- rowAnnotation(Clusters = as.factor(hr),
                          col = list(Clusters = c("1" = "#A20056B3",
                                                  "2" = "#3B4992B3")))


# Annotation
column_ha <- HeatmapAnnotation(cKO = c(rep("Ube2h", 3), rep("Ypel5", 3), rep("Hek", 3), rep("U2OS", 3)),
                               col = list(cKO = c("Ube2h" = "#63187999",
                                                  "Ypel5" = "#5F559B99",
                                                  "Hek" = "darkolivegreen",
                                                  "U2OS" = "darkolivegreen4")))

col_fun = circlize::colorRamp2(c(-1.5, 0, 1.5), c("#3B4992FF", "white", "#BB0021FF"))


# Plot heatmap
figs7e <- Heatmap(df_heat_triple,
                  heatmap_legend_param = list(
                    col_fun = col_fun,
                    title = "Z-score",
                    title_position = "lefttop-rot",
                    legend_height = unit(4, "cm")),
                  cluster_rows = row_dend,
                  col = col_fun,
                  na_col = "grey50",
                  show_column_dend = T,
                  cluster_columns = col_dend,
                  column_split = 3,
                  row_split = 2,
                  right_annotation = row_anno,
                  row_title = NULL,
                  column_title = NULL,
                  border = TRUE,
                  top_annotation = column_ha,
                  column_labels = gsub("_ypel5$|_ube2h$|_hek$|_u2os$", "", colnames(df_heat_triple)),
                  use_raster = T
)


# svg("paper_figures/FigS7E_heatmap_overlap_hek_ube2h_ypel5_u2os_add_back_50_sg.svg",
# width = 5.5, height = 7)

figs7e

# dev.off()


### Export source data ----

# write.table(df_heat3, 
#             "data/source_data_figures/data_ext_fig7e.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
