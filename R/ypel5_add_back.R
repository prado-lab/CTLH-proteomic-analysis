
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)

# Load data ----

metadata_path <- "data/add_backs/metadata_ypel5_add_back.txt"
raw_path <- "data/add_backs/CTLH_add_back_TMT_05_3complexes_Ypel5_cKO_Protein_Quants_NOnorm.csv"
comparison_path <- "data/add_backs/comparisons_ypel5_add_back.txt"
comparison2_path <- "data/add_backs/comparisons2_ypel5_add_back.txt"


metadata <- vroom::vroom(metadata_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition))


raw <- vroom::vroom(raw_path, delim = ",") %>%  # data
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

ggmice::plot_pattern(df, rotate = T) # no proteins out

df_filt <- filt_na(df) 

boxplot(log2(df_filt[,-1]))

hist(unlist(log2(df_filt[,-1]))) # normal distribution


# Normalization ----

df_to_norm <- log2(df_filt[,-1])

listy <- seq(3, ncol(df_to_norm), by = 3) %>%
  purrr::map(~ dplyr::select(df_to_norm, (.x - 2):.x))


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


df2 <- df_norm %>% 
  dplyr::select(!dplyr::contains("No_complex")) %>% 
  dplyr::filter(Protein.IDs %in% up_ids)

metadata2 <- metadata %>% 
  dplyr::filter(!grepl("complex", Condition))


# Inference vs MKLN1 ----

df_limma2 <- limma_de(df2,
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
                                 ypel5_c_ko_peptides),
                   by = "Protein.IDs") %>% 
  dplyr::relocate(dplyr::where(is.character)) %>% 
  dplyr::relocate(group_id:ypel5_c_ko_peptides,
                  .after = description) %>% 
  dplyr::select(-ENTREZID,
                -SYMBOL,
                -GENENAME)


# openxlsx::write.xlsx(res_limma2,
#                      file = "data/results/Ypel5_add_back_PQ.xlsx")

# readr::write_rds(res_limma2, "data/results/Ypel5_add_back_PQ.rds")


# Volcano plot ----

for (i in 1:length(df_limma2)){
  
  df_limma2[[i]] <- df_limma2[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


# Volcano plot indicating SG proteins

sg <- readr::read_csv("data/results/stress_prots.txt", col_names = FALSE)

# Get orthologs so that SG information can be incorporated
# Using homologene instead of gprofiler2 because the latter is unstable and sometimes the api crashes

library(homologene)

sg_orth <- homologene(
  genes = sg$X1,
  inTax = 9606,   # human
  outTax = 10090  # mouse
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct()

sg_orth <- sg_orth %>% 
  tibble::add_row(human_gene = setdiff(sg$X1, sg_orth$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(sg$X1, sg_orth$human_gene)))



toplot <- df_limma2$`Wdr26_ypel5-Mkln1` %>% 
  dplyr::mutate(dir = dplyr::case_when((adj.P.Val < 0.05) & (logFC > 0.585) & (!gene_symbol %in% sg_orth$mouse_gene) ~ "Up",
                                       (adj.P.Val < 0.05) & (abs(logFC) > 0) & (gene_symbol %in% sg_orth$mouse_gene) ~ "SG",
                                       (adj.P.Val < 0.05) & (logFC < -0.585) ~ "Down",
                                       .default = "Not significant"),
                lab = dplyr::case_when((adj.P.Val < 0.05) & (logFC > 0.585) ~ gene_symbol,
                                       (adj.P.Val < 0.05) & (logFC < -0.585) ~ gene_symbol,
                                       (dir == "SG") & (logFC > 0.585) ~ gene_symbol,
                                       .default = NA_character_)
  )



(fig4b <- toplot %>% 
    ggplot2::ggplot(ggplot2::aes(x = logFC, y = -log10(adj.P.Val))) +
    ggplot2::geom_hline(yintercept = -log10(0.05), 
                        col = "gray", 
                        linetype = 'dashed') +
    ggplot2::geom_vline(xintercept = c(-0.585, 0.585), 
                        col = "gray", 
                        linetype = 'dashed') +
    ggplot2::geom_point(data = toplot[toplot$dir != "SG",], ggplot2::aes(color = dir)) +
    ggplot2::geom_point(data = toplot[toplot$dir == "SG",], 
                        fill = "#E3FF00",
                        pch = 21) +
    ggplot2::scale_color_manual(values = c("#3B499266", 
                                           "grey",
                                           # "black",
                                           "#BB002166")) +
    ggplot2::theme_classic(base_size = 14) +
    ggrepel::geom_text_repel(ggplot2::aes(label = lab),
                             max.overlaps = 30,
                             min.segment.length = 0, 
                             seed = 42) +
    ggplot2::labs(color = "",
                  y = expression(-Log[10]*"(adjusted P value)"),
                  x = "LogFC") +
    labs(x = expression(Log[2] * "(Wdr26-Ypel5/Mkln1)")))

# ggsave(filename = "paper_figures/Fig4B_add_back_ypel5_volcano_yellow_SG.svg",
#        plot = fig4b,
#        width = 11,
#        height = 10)
