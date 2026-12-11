
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)

source("R/enrich_prot2.R")

# Load data ----

metadata_path <- "data/ube2h_maea_vav1/metadata_ube2h_maea.txt"
raw_path <- "data/ube2h_maea_vav1/Ube2_Maea_Vav1_sum.csv"
comparison_path <- "data/ube2h_maea_vav1/comparisons_ube2h_maea.txt"


metadata <- vroom::vroom(metadata_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition),
         Mixture = "Mixture1",
         Run = "Run",
         TechRepMixture = "TechRepMixture",
         Fraction = "Fraction",
         Channel = "channel")


raw <- vroom::vroom(raw_path, delim = ",") %>%  # data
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

ggmice::plot_pattern(df, rotate = T) # there's one protein (Q9CQG3 - Zmynd19) that's mostly absent - no impute // 3469 proteins final

df_filt <- filt_na(df) 

boxplot(log2(df_filt[,-1])) # boxplots are mostly aligned

hist(unlist(log2(df_filt[,-1]))) # normal distribution


# Normalization ----

df_norm_sl <- SL_norm(df_filt, metadata) # Sample loading normalization

df_norm <- tmm_norm(df_norm_sl, metadata) # TMM normalization

boxplot(log2(df_norm[,-1]))


plot_pca(pca_prot(df_norm, metadata, scale = T), var_p = "Condition")


# Check that the Maea and Ube2h are indeed KO
df_norm %>%
  filter(Protein.IDs %in% c("Q4VC33", "P62257")) %>%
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
  labs(y = "Raw expression") +
  facet_wrap(.~gene_symbol, scales = "free")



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
                                 ube2h_epo_r_vav1_peptides),
                   by = "Protein.IDs") %>% 
  dplyr::relocate(dplyr::where(is.character)) %>% 
  dplyr::relocate(group_id:ube2h_epo_r_vav1_peptides,
                  .after = description) %>% 
  dplyr::select(-ENTREZID,
                -SYMBOL,
                -GENENAME)

# openxlsx::write.xlsx(res_limma,
#                      file = "data/results/Ube2h_Maea_Vav1_PQ.xlsx")

# readr::write_rds(res_limma, "data/results/Ube2h_Maea_Vav1_PQ.rds")

# Volcano plots ----

for (i in 1:length(df_limma)){
  
  df_limma[[i]] <- df_limma[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


# Ube2h volcano plot

res_limma <- res_limma %>%
  select(Protein.IDs,
         gene_symbol,
         `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
         `Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val`) %>% 
  rename(adj.P.Val = `Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val`,
         logFC = `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`)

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
                                                               .95) ~ gene_symbol,
                                       .default = NA_character_)
  )


(fig1c <- toplot %>% 
    ggplot2::ggplot(ggplot2::aes(x = logFC, y = -log10(adj.P.Val))) +
    ggplot2::geom_hline(yintercept = -log10(0.05), 
                        col = "gray", 
                        linetype = 'dashed') +
    ggplot2::geom_point(data = toplot[toplot$dir != "SG",], 
                        ggplot2::aes(color = dir)) +
    ggplot2::geom_point(data = toplot[toplot$dir == "SG",], 
                        fill = "#E3FF00",
                        pch = 21) +
    ggplot2::scale_color_manual(values = c("#3B499266", 
                                           "grey",
                                           # "black",
                                           "#BB002166")) +
    ggplot2::theme_classic(base_size = 14) +
    ggrepel::geom_text_repel(ggplot2::aes(label = lab),
                             max.overlaps = Inf,
                             # box.padding = 0.5,
                             min.segment.length = 0, 
                             seed = 42) +
    ggplot2::theme(legend.position = "none") + 
    ggplot2::labs(color = "",
                  y = expression(-Log[10]*"(adjusted P value)"),
                  x = "LogFC") +
    ggbreak::scale_x_break(c(-6.8, -2.6),
                           scales = 6,
                           ticklabels = c(-7, -6.5, -2, -1, 0, 1, 2, 3)) +
    labs(x = expression("Ube2h Vav1-Cre " * Log[2] * 
                          "(cKO/WT)")))


# ggsave(filename = "paper_figures/Fig1C_ube2h_vav1_volcano_lime_sg.svg",
#        plot = fig1c,
#        width = 11,
#        height = 10)

# This figure was further processed with illustrator, as ggplot2 and ggbreak when used together generate overlapping labels



# Maea volcano plot
(figs2f <- volcano_prot(df_limma$`Maea_vav1_ko-Maea_vav1_wt`, 
                        "adj.P.Val", 
                        "gene_symbol") +
    labs(x = expression("Maea Vav1-Cre " * Log[2] * "(cKO/WT)")) +
    xlim(-5.5,6))

# ggsave(filename = "paper_figures/FigS2F_maea_vav1_volcano.svg",
#        plot = fig1c,
#        width = 11,
#        height = 10)


# Correlation Ube2h-Maea Vav1 ----

cor_ube2h <- df_limma$`Ube2h_vav1_ko-Ube2h_vav1_wt` %>%
  filter(adj.P.Val < 0.05) %>% 
  dplyr::select(Protein.IDs, gene_symbol, logFC) %>% 
  rename(logFC_Ube2h = logFC)

cor_maea <- df_limma$`Maea_vav1_ko-Maea_vav1_wt` %>% 
  filter(adj.P.Val < 0.05) %>% 
  dplyr::select(Protein.IDs, gene_symbol, logFC) %>% 
  rename(logFC_Maea = logFC) %>% 
  inner_join(cor_ube2h, by = c("Protein.IDs", "gene_symbol")) # overlap of DE proteins


tocor <- cor_maea %>% 
  na.omit() %>%
  mutate(lab = case_when(logFC_Maea > 2.6 ~ gene_symbol,
                         logFC_Maea < 0.95 & logFC_Ube2h > 1 ~ gene_symbol,
                         logFC_Maea < 0 & logFC_Ube2h > 0 ~ gene_symbol,
                         .default = NA_character_),
         col = case_when((logFC_Ube2h > 0) & (!tolower(gene_symbol) %in% gs$gene_symbol) ~ "up",
                         (tolower(gene_symbol) %in% gs$gene_symbol) ~ "sg",
                         .default = "down"))


(fig1e <- tocor %>% 
    ggplot(aes(logFC_Ube2h, logFC_Maea)) +
    geom_smooth(method = 'lm') +
    geom_point(data = tocor[tocor$col != "sg",], ggplot2::aes(color = col), size = 2.5) +
    geom_point(data = tocor[tocor$col == "sg",], 
               fill = "#E3FF00",
               pch = 21,
               size = 2.6) +
    ggplot2::scale_color_manual(values = c("#3B499299", 
                                           "#BB002199")) +
    geom_vline(xintercept = 0,
               linetype = 2) +
    geom_hline(yintercept = 0,
               linetype = 2) +
    ggpmisc::stat_correlation(ggpmisc::use_label("R", "R2", "P"),
                              label.x = "right",
                              label.y = "bottom") +
    theme_bw() +
    labs(x = expression("Ube2h Vav1-Cre " * Log[2] * "(cKO/WT)"),
         y = expression("Maea Vav1-Cre  " * Log[2] * "(cKO/WT)")) +
    theme(legend.position = "none") +
    ggrepel::geom_text_repel(aes(label = lab), 
                             min.segment.length = 0, 
                             seed = 42, 
                             box.padding = 0.5))


# ggsave(filename = "paper_figures/Fig1E_ube2h_maea_vav1_corplot_all_sg.svg",
#        plot = fig1e,
#        width = 11,
#        height = 9)

## Export source data ----

# write.table(tocor, 
#             "data/source_data_figures/data_fig1e.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)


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
      
      cat("There were no diferentially expressed proteins in the comparison", names(df_limma)[i], "\n")
      
    }
  }
}


list_prot_go <- purrr::list_flatten(purrr::list_flatten(list_prot_go))

# Clean names - otherwise too long for excel to handle
names(list_prot_go) <- gsub("_vav1_ko-Ube2h_vav1_wt_prot", "", names(list_prot_go))
names(list_prot_go) <- gsub("_vav1_ko-Maea_vav1_wt_prot", "", names(list_prot_go))


# saveRDS(list_prot_go, "data/results/go_enrich_ube2h_maea_vav1.rds")

# Extract results from object
for (i in 1:length(list_prot_go)){

  list_prot_go[[i]] <- list_prot_go[[i]]@result

}

go_up <- list_prot_go[names(list_prot_go)[grepl("up", names(list_prot_go))]]
go_down <- list_prot_go[names(list_prot_go)[grepl("down", names(list_prot_go))]]

go_up_df <- bind_rows(go_up, .id = "key") %>% 
  mutate(ontology = toupper(gsub("go.", "", stringr::word(key, 3, sep = "_"))),
         key = stringr::word(key, 1, sep = "_")) %>% 
  relocate(ontology, .after = key)

go_down_df <- bind_rows(go_down, .id = "key") %>% 
  mutate(ontology = toupper(gsub("go.", "", stringr::word(key, 3, sep = "_"))),
         key = stringr::word(key, 1, sep = "_")) %>% 
  relocate(ontology, .after = key)

go_exp = list(UP = go_up_df,
              DOWN = go_down_df)

# openxlsx::write.xlsx(go_exp, "data/results/ube2h_maea_vav1_enrichment.xlsx")

