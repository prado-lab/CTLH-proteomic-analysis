
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)
library(ComplexHeatmap)
library(dendextend)


# Load data ----

metadata_path <- "data/add_backs/metadata_ypel5_mutants_add_back.txt"
raw_path <- "data/add_backs/CTLH_add_back_16_Ypel5mut_v4_sum_NOnorm_protein_quant_32643.tsv"
comparison_path <- "data/add_backs/comparisons_ypel5_mutants_add_back.txt"
comparison2_path <- "data/add_backs/comparisons2_ypel5_mutants_add_back.txt"


metadata <- vroom::vroom(metadata_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))


raw <- vroom::vroom(raw_path, delim = "\t") %>%  # data
  rename_with(.,
              ~ janitor::make_clean_names(.)) %>%
  rename(Protein.IDs = protein_id) %>%
  filter(!grepl("_contaminant", Protein.IDs)) %>% 
  mutate(Protein.IDs = stringr::str_split(Protein.IDs, "\\|", simplify = TRUE)[,2]) %>% 
  filter(!grepl("#", description))

comp <- vroom::vroom(comparison_path, delim = "\t") %>% # comparisons
  mutate(across(Condition:Control, ~ stringr::str_to_title(.)))

comp2 <- vroom::vroom(comparison2_path, delim = "\t") %>% # comparisons
  mutate(across(Condition:Control, ~ stringr::str_to_title(.)))


# Prep data ----

df <- raw  %>%  # remove contaminants/decoys
  select(Protein.IDs,
         any_of(metadata$key)) %>%
  mutate(
    across(where(is.numeric), ~ na_if(.x, 0)),
    across(where(is.numeric), ~ na_if(.x, Inf)),
    across(where(is.numeric), ~ na_if(.x, -Inf)))


# QC ----

ggmice::plot_pattern(df, rotate = T)

df_filt <- filt_na(df, .9) 

boxplot(log2(df_filt[,-1]))

hist(unlist(log2(df_filt[,-1]))) # normal distribution


meta <- metadata %>% 
  mutate(Run = "Run",
         TechRepMixture = "TechRepMixture",
         Mixture = "Mixture",
         Fraction = "Fraction",
         Channel = "Channel")


# Normalization ----

df_to_norm <- log2(df_filt[,-1])

listy <- seq(2, ncol(df_to_norm), by = 2) %>%
  purrr::map(~ dplyr::select(df_to_norm, (.x - 1):.x))


listy_norm <- lapply(listy, function(x){
  
  preprocessCore::normalize.quantiles(as.matrix(x), copy = FALSE) %>% 
    as.data.frame() %>% 
    mutate(across(where(is.numeric), ~ 2 ^ .x))
  
})

df_norm <- bind_cols(listy_norm) %>%
  mutate(Protein.IDs = df_filt$Protein.IDs) %>%
  relocate(Protein.IDs, .before = 1)

boxplot(log2(df_norm[,-1]))


# Inference vs no complex ----

df_limma <- limma_de(df_norm, # the function already log2-transforms
                     metadata,
                     comp,
                     org = "mouse",
                     anova = FALSE)

result_table(df_limma)


# Selection of upregulated proteins ----

res <- list()

for (i in 1:length(df_limma)){
  
  temp <- df_limma[[i]]
  
  temp <- temp %>% 
    dplyr::filter(adj.P.Val < 0.05 & logFC > 0) # only significantly upregulated
  
  res[[i]] <- temp
  names(res)[i] <- names(df_limma)[i]
  
}

up_ids <- unique(purrr::list_c(purrr::modify_depth(res, 1, "Protein.IDs")))


df2 <- df_filt %>% 
  dplyr::select(!dplyr::contains("No_Complex")) %>% 
  dplyr::filter(Protein.IDs %in% up_ids)

metadata2 <- metadata %>% 
  dplyr::filter(!grepl("complex", Condition)) %>% 
  mutate(Run = "Run",
         TechRepMixture = "TechRepMixture",
         Mixture = "Mixture",
         Fraction = "Fraction",
         Channel = "Channel")


# PCA

meta <- as.data.frame(metadata2)
rownames(meta) <- metadata2$key

df_norm_g <- df2 %>% 
  left_join(select(raw, Protein.IDs, gene_symbol), by = "Protein.IDs") %>% 
  relocate(gene_symbol, .after = Protein.IDs) %>% 
  distinct(gene_symbol, .keep_all = TRUE)


df_pca <- as.data.frame(na.omit(prot_log2(df_norm_g, meta)[,-c(1,2)]))
rownames(df_pca) <- na.omit(prot_log2(df_norm_g, meta))$gene_symbol

p <- PCAtools::pca(df_pca, meta, removeVar = 0.1)


PCAtools::screeplot(p, axisLabSize = 10, titleLabSize = 12,
                    borderWidth = 1.5,
                    title = "Varianza explicada por PC")

(fig4h <- PCAtools::biplot(p, 
                           x = 'PC1', y = 'PC2',
                           colby = 'Condition',   
                           colkey = ggsci::pal_npg("nrc")(8),
                           colLegendTitle = 'Samples',
                           pointSize = 3.5,             
                           alpha = 0.7,
                           labSize = 3.5,
                           legendPosition = 'right',
                           legendIconSize = 4.0,
                           legendLabSize = 10) +
    theme(legend.position = "bottom") +
    ggplot2::theme_classic() +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_vline(xintercept = 0, linetype = 2))


# ggsave(filename = "paper_figures/Fig4H_ypel5_mutants_add_back_pca.svg",
#        plot = fig4h,
#        width = 9,
#        height = 7)


# Export source data PCA

# df_exp <- df_pca %>% 
#   mutate(symbol = rownames(.), .before = 1)
# 
# write.table(df_exp, 
#             "data/source_data_figures/data_fig4h.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


# Dendrogram

x <- t(as.matrix(df_pca))
rownames(x) <- gsub("_sum", "", rownames(x))

# Replicate same filtering (removing the lowest-variance 10% of proteins) and standardizing as in the PCA
keep <- apply(x, 2, var, na.rm = TRUE) > 0
x <- x[, keep, drop = FALSE]

vars <- apply(x, 2, var, na.rm = TRUE)
x <- x[, vars >= quantile(vars, 0.1), drop = FALSE]

x_scaled <- scale(x, center = TRUE, scale = FALSE)

# Cluster samples using Euclidean distance and complete method, as in heatmaps
hc <- hclust(dist(x_scaled), method = "complete")


# Plot dendrogram

dend_colors <- c("#E64B35", "#4DBBD5", "#00A087")

dend <- hc %>%
  as.dendrogram() %>% 
  set("branches_k_color", k = 3, value = dend_colors) %>% 
  set("branches_lwd", 2)

# svg("paper_figures/FigS8G_yepl5_addback_mut_dendrogram.svg", width = 5, height = 5)

par(mar = c(2.5, .5, 1.5, 12))  # bottom, left, top, right

plot(dend, horiz = TRUE, cex = 1)

rect.dendrogram(dend,
                k = 3,
                horiz = TRUE,
                # border = dend_colors,
                border = "grey40",
                lty = 5,
                lwd = 1.5)

# dev.off()


# Export source data dendrogram

# df_exp_dend <- x_scaled %>%
#   as.data.frame() %>% 
#   mutate(samples = rownames(.), .before = 1)
# 
# write.table(df_exp_dend,
#             "data/source_data_figures/data_ext_fig8g.txt",
#             sep = "\t",
#             quote = FALSE,
#             col.names = TRUE,
#             row.names = FALSE)


# Inference vs MKLN1 ----

df_limma2 <- limma_de(df_norm,
                      metadata2,
                      comp2,
                      org = "mouse",
                      anova = FALSE)

result_table(df_limma2)


res_limma2 <- export_results(df_limma2,
                             df_norm,
                             metadata2,
                             phospho = "no",
                             org = "mouse") %>% 
  mutate(across(any_of(metadata2$key), ~ 2^.)) %>% 
  dplyr::left_join(dplyr::select(raw,
                                 Protein.IDs,
                                 gene_symbol,
                                 description,
                                 group_id,
                                 number_of_peptides),
                   by = "Protein.IDs") %>% 
  dplyr::relocate(dplyr::where(is.character)) %>% 
  dplyr::relocate(group_id:number_of_peptides,
                  .after = description) %>% 
  dplyr::select(-ENTREZID,
                -SYMBOL,
                -GENENAME)


# openxlsx::write.xlsx(res_limma2,
#                      file = "data/results/Ypel5_mutants_add_back_PQ.xlsx")

# readr::write_rds(res_limma2, "data/results/Ypel5_mutants_add_back_PQ.rds")



# Overlap vs WT ----

for (i in 1:length(df_limma2)){
  
  df_limma2[[i]] <- df_limma2[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


ov_d_i <- list("WDR26-YPEL5 WT" = df_limma2$`Wdr26_ypel5-Mkln1`$gene_symbol[(df_limma2$`Wdr26_ypel5-Mkln1`$adj.P.Val < 0.05) & (df_limma2$`Wdr26_ypel5-Mkln1`$logFC > 0.585)],
               "WDR26-YPEL5 D" = df_limma2$`Wdr26_ypel5_d-Mkln1`$gene_symbol[(df_limma2$`Wdr26_ypel5_d-Mkln1`$adj.P.Val < 0.05) & (df_limma2$`Wdr26_ypel5_d-Mkln1`$logFC > 0.585)],
               "WDR26-YPEL5 I" = df_limma2$`Wdr26_ypel5_i-Mkln1`$gene_symbol[(df_limma2$`Wdr26_ypel5_i-Mkln1`$adj.P.Val < 0.05) & (df_limma2$`Wdr26_ypel5_i-Mkln1`$logFC > 0.585)])



(fig_ov_ypel5_mut <- ggvenn(ov_d_i,
                            fill_color = c("#3C5488FF", "#F39B7FFF", "#91D1C2FF")))


# ggsave(filename = "paper_figures/FigS8H_ypel5_addback_mut_overlap_fdr_50up.svg",
#        plot = fig_ov_ypel5_mut,
#        width = 7,
#        height = 7)


## Export source data ----

# df_exp_venn <- tibble(
#   gene_symbol = unique(unlist(ov_d_i))
# ) %>%
#   mutate(
#     `WDR26-YPEL5 WT` = gene_symbol %in% ov_d_i$`WDR26-YPEL5 WT`,
#     `WDR26-YPEL5 D` = gene_symbol %in% ov_d_i$`WDR26-YPEL5 D`,
#     `WDR26-YPEL5 I` = gene_symbol %in% ov_d_i$`WDR26-YPEL5 I`
#   ) 
 
# write.table(df_exp_venn, 
#             "data/source_data_figures/data_ext_fig8h.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


# Heatmap mutants ----

sg <- readr::read_csv("data/results/stress_prots.txt", 
                      col_names = FALSE)


sg_orth <- homologene::homologene(
  genes = sg$X1,
  inTax = 9606,   # mouse
  outTax = 10090  # human
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct()

sg_orth <- sg_orth %>% 
  tibble::add_row(human_gene = setdiff(sg$X1, sg_orth$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(sg$X1, sg_orth$human_gene))) %>% 
  rename(ortholog_name = mouse_gene) %>% 
  distinct(human_gene, .keep_all = TRUE)


# Prep dataset
comb3 <- VennDiagram::calculate.overlap(ov_d_i)$a5

df_heat <- df_norm %>% 
  select(!starts_with("no_complex")) %>% 
  left_join(select(raw,
                   Protein.IDs,
                   gene_symbol)) %>%
  distinct(gene_symbol, .keep_all = TRUE) %>% 
  filter(gene_symbol %in% comb3) %>% 
  filter(gene_symbol %in% sg_orth$ortholog_name)

df_heat_num <- select(df_heat, where(is.numeric))

mat_heat <- t(apply(df_heat_num, 1, cal_z_score, simplify = T))

rownames(mat_heat) <- toupper(df_heat$gene_symbol)


# Plot dendrogram

col_dend2 = dendsort::dendsort(hclust(dist(t(mat_heat))))

col_dend2 <- dendextend::rotate(col_dend2, order = c("mkln1_1_sum",
                                                     "mkln1_2_sum",
                                                     "mkln1_ypel5_wt_1_sum",
                                                     "mkln1_ypel5_wt_2_sum",
                                                     
                                                     "wdr26_1_sum",
                                                     "wdr26_2_sum",
                                                     "wdr26_ypel5_mut_m_1_sum",
                                                     "wdr26_ypel5_mut_m_2_sum",
                                                     "wdr26_ypel5_mut_f_2_sum",
                                                     "wdr26_ypel5_mut_f_1_sum",
                                                     
                                                     "wdr26_ypel5_wt_2_sum",
                                                     "wdr26_ypel5_mut_d_1_sum",
                                                     "wdr26_ypel5_mut_d_2_sum",
                                                     "wdr26_ypel5_mut_i_1_sum",
                                                     "wdr26_ypel5_mut_i_2_sum",
                                                     "wdr26_ypel5_wt_1_sum"))

row_dend = dendsort::dendsort(hclust(dist(mat_heat)))

column_ha <- HeatmapAnnotation(Group = c(rep("MKLN1", 2),
                                         rep("MKLN1-YPEL5 WT", 2),
                                         rep("WDR26", 2),
                                         rep("WDR26-YPEL5 WT", 2), 
                                         rep("WDR26-YPEL5 F", 2),
                                         rep("WDR26-YPEL5 M", 2),
                                         rep("WDR26-YPEL5 D", 2),
                                         rep("WDR26-YPEL5 I", 2)),
                               col = list(Group = c("MKLN1" = "#E64B35FF",
                                                    "MKLN1-YPEL5 WT" = "#4DBBD5FF",
                                                    "WDR26" = "#00A087FF",
                                                    "WDR26-YPEL5 WT" = "#3C5488FF",
                                                    "WDR26-YPEL5 D" = "#F39B7FFF",
                                                    "WDR26-YPEL5 F" = "#8491B4FF",
                                                    "WDR26-YPEL5 I" = "#91D1C2FF",
                                                    "WDR26-YPEL5 M" = "#DC0000FF")))


col_fun = circlize::colorRamp2(c(-1.5, 0, 1.5), c("#3B4992FF", "white", "#BB0021FF"))

(figs8g <- ComplexHeatmap::Heatmap(mat_heat,
                                   heatmap_legend_param = list(
                                     col_fun = col_fun,
                                     title = "Z-score",
                                     title_position = "lefttop-rot",
                                     legend_height = unit(4, "cm")),
                                   col = col_fun,
                                   na_col = "grey50",
                                   row_split = 4,
                                   column_split = 3,
                                   cluster_columns = col_dend2,
                                   cluster_rows = row_dend,
                                   top_annotation = column_ha,
                                   column_dend_reorder = T,
                                   row_dend_reorder = F,
                                   show_parent_dend_line = FALSE,
                                   row_title = NULL,
                                   column_title = NULL,
                                   column_labels = gsub("_", " ", gsub("sum", "", colnames(mat_heat))),
                                   border = TRUE,
                                   use_raster = T))

# svg("paper_figures/FigS8G_ypel5_mutants_add_back_heatmap_50_SG.svg",
# width = 7, height = 6)

figs8g

# dev.off()

## Export source data ----

# df_exp_heatmap <- mat_heat %>% 
#   as.data.frame() %>% 
#   mutate(gene_symbol = rownames(.), .before = 1)
 
# write.table(df_exp_heatmap, 
#             "data/source_data_figures/data_ext_fig8i.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
