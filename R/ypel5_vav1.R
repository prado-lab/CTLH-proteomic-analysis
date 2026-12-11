
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)

source("R/enrich_prot2.R")


# Load data ----

metadata_path <- "data/ypel5_vav1/metadata_ypel5_vav1.txt"
raw_path <- "data/ypel5_vav1/ypel5_vav1_ms3_sum.tsv"
comparison_path <- "data/ypel5_vav1/comparisons_ypel5_vav1.txt"


metadata <- vroom::vroom(metadata_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition),
         Mixture = "Mixture1",
         Run = "Run",
         TechRepMixture = "TechRepMixture",
         Fraction = "Fraction",
         Channel = "channel")


raw <- vroom::vroom(raw_path, delim = "\t") %>%  # data
  rename_with(.,
              ~ janitor::make_clean_names(.)) %>%
  rename(Protein.IDs = protein_id) %>%
  filter(!grepl("_contaminant", Protein.IDs)) %>% 
  mutate(Protein.IDs = stringr::str_split(Protein.IDs, "\\|", simplify = TRUE)[,2]) %>% 
  filter(!grepl("#", description))

comp <- vroom::vroom(comparison_path, delim = "\t") %>% # comparisons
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

ggmice::plot_pattern(df, rotate = T) # no proteins out

df_filt <- filt_na(df) 

boxplot(log2(df_filt[,-1])) # boxplots are mostly aligned

hist(unlist(log2(df_filt[,-1]))) # normal distribution


# Normalization ----

df_norm_sl <- SL_norm(df_filt, metadata) # Sample loading normalization

df_norm <- tmm_norm(df_norm_sl, metadata) # TMM normalization

boxplot(log2(df_norm[,-1]))


plot_pca(pca_prot(df_norm, metadata, scale = T), var_p = "Condition")


# Check that the Ypel5 is indeed KO
df_norm %>%
  filter(Protein.IDs == "P62700") %>%
  tidyr::pivot_longer(-Protein.IDs,
                      names_to = "key",
                      values_to = "vals") %>% 
  left_join(select(metadata, Condition, key),
            by = "key") %>% 
  left_join(select(raw, Protein.IDs, gene_symbol),
            by = "Protein.IDs") %>% 
  ggplot(aes(Condition, vals)) +
  geom_col() +
  theme_bw() +
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  labs(y = "Raw expression")


# Inference - limma ----

df_limma <- limma_de(df_norm,
                     metadata,
                     comp,
                     org = "mouse",
                     anova = FALSE)

result_table(df_limma)

res_limma <- export_results(df_limma,
                            df_norm,
                            metadata,
                            phospho = "no",
                            org = "mouse") %>% 
  mutate(across(any_of(metadata$key), ~ 2^.)) %>% 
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

colnames(res_limma)[grepl("default", colnames(res_limma))] <- metadata$BioReplicate[match(metadata$key, colnames(df_norm)[-1])]

# openxlsx::write.xlsx(res_limma,
#                      file = "data/results/Ypel5_Vav1_ms3_PQ.xlsx")

# readr::write_rds(res_limma, "data/results/Ypel5_Vav1_PQ.rds")


# Volcano plot ----

for (i in 1:length(df_limma)){
  
  df_limma[[i]] <- df_limma[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


## Volcano plot with yellow dots for SG+PB proteins
# Clean results
res_limma <- res_limma %>%
  select(Protein.IDs,
         gene_symbol,
         `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`,
         `Ypel5_vav1_ko-Ypel5_vav1_wt_adj.P.Val`) %>% 
  rename(adj.P.Val = `Ypel5_vav1_ko-Ypel5_vav1_wt_adj.P.Val`,
         logFC = `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`)

# Import SG and PB info - gold standards
gs <- readxl::read_excel("data/ube2h_maea_vav1/Gold_standards.xlsx", 
                         sheet = "ALL_Gold Standard", skip = 2) %>% 
  select(`Gene Name`,
         Tier) %>% 
  rename(gene_symbol = `Gene Name`) %>% 
  filter(Tier == 1) %>% 
  mutate(gene_symbol = tolower(gene_symbol))


toplot <- res_limma %>% 
  dplyr::mutate(dir = dplyr::case_when((adj.P.Val < 0.05) & (logFC > 0) & (!tolower(gene_symbol) %in% gs$gene_symbol) ~ "Up",
                                       (adj.P.Val < 0.05) & (logFC > 0) & (tolower(gene_symbol) %in% gs$gene_symbol) ~ "SG",
                                       (adj.P.Val < 0.05) & (logFC < 0) ~ "Down",
                                       .default = "Not significant"),
                lab = dplyr::case_when((adj.P.Val < 0.05) & (abs(logFC) >
                                                               1) ~ gene_symbol,
                                       .default = NA_character_)
  )



(fig3d <- toplot %>% 
    ggplot2::ggplot(ggplot2::aes(x = logFC, y = -log10(adj.P.Val))) +
    ggplot2::geom_hline(yintercept = -log10(0.05), 
                        col = "gray", 
                        linetype = 'dashed') +
    ggplot2::geom_point(data = toplot[toplot$dir != "SG",], ggplot2::aes(color = dir)) +
    ggplot2::geom_point(data = toplot[toplot$dir == "SG",], 
                        fill = "#E3FF00",
                        pch = 21) +
    ggplot2::scale_color_manual(values = c("#3B499266", 
                                           "grey",
                                           # "black",
                                           "#BB002166"
    )) +
    ggplot2::theme_classic(base_size = 14) +
    ggrepel::geom_text_repel(ggplot2::aes(label = lab),
                             max.overlaps = 20,
                             # box.padding = 0.5,
                             min.segment.length = 0, 
                             seed = 42) +
    ggplot2::theme(legend.position = "none") + 
    ggplot2::labs(color = "",
                  y = expression(-Log[10]*"(adjusted P value)"),
                  x = "LogFC") +
    labs(x = expression("Ypel5 Vav1-Cre " * Log[2] * 
                          "(cKO/WT)")))

# ggsave(filename = "paper_figures/Fig3D_ypel5_vav1_volcano_lime_SG.svg",
#        plot = fig3d,
#        width = 11,
#        height = 10)



# GO enrichment ----

df_norm <- df_norm %>% 
  dplyr::left_join(dplyr::select(raw,
                                 Protein.IDs,
                                 gene_symbol),
                   by = "Protein.IDs") 

list_prot_go <- list()

if (inherits(df_limma, "list")){
  
  for(i in 1:length(df_limma)){
    
    temp <- df_limma[[i]]
    
    if (nrow(temp[temp$adj.P.Val < .05,]) > 0){
      
      ids_up <- unique(temp$gene_symbol[(temp$adj.P.Val < .05) & (temp$logFC > 0)])
      
      ids_down <- unique(temp$gene_symbol[(temp$adj.P.Val < .05) & (temp$logFC < 0)])
      
      ego_up <- enrich_prot2(ids_up, unique(df_norm$gene_symbol), org = "mouse")
      
      ego_down <- enrich_prot2(ids_down, unique(df_norm$gene_symbol), org = "mouse")
      
      list_prot_go[[i]] <- list(prot_up = ego_up, prot_down = ego_down)
      names(list_prot_go)[i] <- names(df_limma)[i]
      
      cat(names(df_limma)[i])
      
    } else {
      
      cat("There were no diferentially expressed proteins in the comparison", 
          names(df_limma)[i], "\n")
      
    }
  }
}

list_prot_go <- purrr::list_flatten(purrr::list_flatten(list_prot_go))

names(list_prot_go) <- gsub("Ypel5_vav1_ko-Ypel5_vav1_wt_prot_", "", names(list_prot_go))


for (i in 1:length(list_prot_go)){
  
  list_prot_go[[i]] <- list_prot_go[[i]]@result
  
}


go_up <- list_prot_go[names(list_prot_go)[grepl("up", names(list_prot_go))]]
go_down <- list_prot_go[names(list_prot_go)[grepl("down", names(list_prot_go))]]

go_up_df <- bind_rows(go_up, .id = "ontology") %>% 
  mutate(ontology = toupper(gsub("go.", "", 
                                 stringr::word(ontology, 2, sep = "_"))))

go_down_df <- bind_rows(go_down, .id = "ontology") %>% 
  mutate(ontology = toupper(gsub("go.", "", stringr::word(ontology, 2, sep = "_"))))


go_exp = list(UP = go_up_df,
              DOWN = go_down_df)


# openxlsx::write.xlsx(go_exp, "20260511_ypel5_vav1_enrichment.xlsx")


# Correlation w/ Ube2h vav1 ----

# Load Ube2h and Ypel5 vav1 results
df_ube2h_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>% 
  dplyr::select(Protein.IDs,
                gene_symbol,
                `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
                `Ube2h_vav1_ko-Ube2h_vav1_wt_P.Value`,
                `Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val`) %>% 
  dplyr::rename(logFC_ube2h_vav1 = `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
                p.val_ube2h_vav1 = `Ube2h_vav1_ko-Ube2h_vav1_wt_P.Value`,
                adj.p.val_ube2h_vav1 = `Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val`)


df_ypel5_vav1 <- readRDS("data/results/Ypel5_Vav1_PQ.rds") %>% 
  dplyr::select(Protein.IDs,
                gene_symbol,
                `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`,
                `Ypel5_vav1_ko-Ypel5_vav1_wt_P.Value`,
                `Ypel5_vav1_ko-Ypel5_vav1_wt_adj.P.Val`) %>% 
  dplyr::rename(logFC_ypel5_vav1 = `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`,
                p.val_ypel5_vav1 = `Ypel5_vav1_ko-Ypel5_vav1_wt_P.Value`,
                adj.p.val_ypel5_vav1 = `Ypel5_vav1_ko-Ypel5_vav1_wt_adj.P.Val`)


# Merge to calculate correlation

ids_ube2h <- df_ube2h_vav1 %>% 
  filter(adj.p.val_ube2h_vav1 < 0.05 & logFC_ube2h_vav1 > 0) %>% 
  pull(Protein.IDs)

df_ube2h_cor <- df_ube2h_vav1 %>% 
  filter(Protein.IDs %in% ids_ube2h) %>% 
  select(Protein.IDs, gene_symbol, logFC_ube2h_vav1)

df_ypel5_cor <- df_ypel5_vav1 %>% 
  filter(Protein.IDs %in% ids_ube2h) %>% 
  select(Protein.IDs, gene_symbol, logFC_ypel5_vav1)

df_cor <- df_ube2h_cor %>% 
  inner_join(df_ypel5_cor, by = c("Protein.IDs", "gene_symbol"))


tocor <- df_cor %>% 
  na.omit() %>%
  mutate(lab = case_when(logFC_ube2h_vav1 < 1.5 & logFC_ypel5_vav1 < -0.3 ~ gene_symbol,
                         logFC_ube2h_vav1 > 2.1  ~ gene_symbol,
                         .default = NA_character_),
         col = case_when((logFC_ube2h_vav1 > 0) & (!tolower(gene_symbol) %in% gs$gene_symbol) ~ "up",
                         (logFC_ube2h_vav1 > 0) & (tolower(gene_symbol) %in% gs$gene_symbol) ~ "sg",
                         .default = "down"))


# Plot correlation plot

(corplot <- tocor %>% 
    ggplot(aes(logFC_ube2h_vav1, logFC_ypel5_vav1)) +
    geom_point(data = tocor[tocor$col != "sg",], color = "#BB002199", size = 2.5) +
    geom_point(data = tocor[tocor$col == "sg",], 
               fill = "#E3FF00",
               pch = 21,
               size = 2.6) +
    geom_smooth(data = tocor[tocor$col == "sg",], method = "lm", color = "grey30") +
    geom_hline(yintercept = 0,
               linetype = 2) +
    ylim(-3, 3.6) +
    ggpmisc::stat_correlation(data = tocor[tocor$col == "sg",],
                              ggpmisc::use_label("R", "R2", "P"),
                              label.x = "right",
                              label.y = "bottom") +
    theme_bw() +
    labs(x = expression("Ube2h EpoR " * Log[2] * "(cKO/WT)"),
         y = expression("Ypel5 EpoR  " * Log[2] * "(cKO/WT)")) +
    theme(legend.position = "none") +
    ggrepel::geom_text_repel(aes(label = lab), 
                             min.segment.length = 0, 
                             seed = 42, 
                             box.padding = 0.5))

# ggsave("paper_figures/Fig3F_corplot_ube2h_ypel5_vav1_up_SG.svg", 
#        corplot, 
#        height = 5, 
#        width = 6)

## Export source data ----

# write.table(tocor, 
#             "data/source_data_figures/data_fig3f.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)

# Venn diagram w/ Ypel5 EpoR ----

df_ypel5_epor <- readRDS("data/results/Ypel5_EpoR_PQ.rds") %>% 
  dplyr::select(Protein.IDs,
                gene_symbol,
                `Ypel5_epor_ko-Ypel5_epor_wt_logFC`,
                `Ypel5_epor_ko-Ypel5_epor_wt_P.Value`,
                `Ypel5_epor_ko-Ypel5_epor_wt_adj.P.Val`) %>% 
  dplyr::rename(logFC_ypel5_epor = `Ypel5_epor_ko-Ypel5_epor_wt_logFC`,
                p.val_ypel5_epor = `Ypel5_epor_ko-Ypel5_epor_wt_P.Value`,
                adj.p.val_ypel5_epor = `Ypel5_epor_ko-Ypel5_epor_wt_adj.P.Val`)

list_ov_ypel5s <- list("Ypel5 EpoR-Cre" = df_ypel5_epor$gene_symbol[which((df_ypel5_epor$logFC_ypel5_epor > 0) & (df_ypel5_epor$adj.p.val_ypel5_epor < 0.05))],
                       "Ypel5 Vav1-Cre" = res_limma$gene_symbol[which((res_limma$logFC > 0) & (res_limma$adj.P.Val < 0.05))])


(fig_ov_ypel5s <- ggvenn(list_ov_ypel5s,
                         fill_color = ggsci::pal_aaas("default")(4),
                         fill_alpha = 0.3,
                         text_size = 7))

# ggsave(filename = "paper_figures/FigS6C_ypel5_vav1_epor_overlap_fdr_up.svg",
#        plot = fig_ov_ypel5s,
#        width = 9,
#        height = 9)

# Export source data ----

# df_exp <- tibble(
#   symbol = unique(unlist(list_ov_ypel5s))) %>%
#   mutate(Ypel5_epor = symbol %in% list_ov_ypel5s$`Ypel5 EpoR-Cre`,
#          Ypel5_vav1 = symbol %in% list_ov_ypel5s$`Ypel5 Vav1-Cre`)
# 
# write.table(df_exp, 
#             "data/source_data_figures/data_ext_fig6c.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
