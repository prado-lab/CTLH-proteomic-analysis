
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)


# Load data ----

metadata_path <- "data/add_backs/metadata_u2os_arsenite_add_back.txt"
raw_path <- "data/add_backs/20260320_CTLH_add_back_TMT17_U2OS_without As_protein_quant_2658_8plex.tsv"
comparison_path <- "data/add_backs/comparisons_u2os_arsenite_add_back.txt"
comparison2_path <- "data/add_backs/comparisons2_u2os_arsenite_add_back.txt"


metadata <- vroom::vroom(metadata_path, delim = "\t") %>% # metadata
  mutate(key = janitor::make_clean_names(key),
         Condition = stringr::str_to_title(Condition)) %>% 
  filter_out(grepl("^as", key))


raw <- vroom::vroom(raw_path, delim = "\t") %>%  # data
  rename_with(.,
              ~ janitor::make_clean_names(.)) %>%
  rename(Protein.IDs = protein_id) %>%
  filter(!grepl("_contaminant", Protein.IDs)) %>% 
  mutate(Protein.IDs = stringr::str_split(Protein.IDs, "\\|", simplify = TRUE)[,2]) %>% 
  filter(!grepl("#", description))


colnames(raw)[9:16] <- metadata$key


comp <- vroom::vroom(comparison_path, delim = "\t") %>% # comparisons
  mutate(across(Condition:Control, ~ stringr::str_to_title(.))) %>% 
  filter_out(grepl("^Ar", Control))

comp2 <- vroom::vroom(comparison2_path, delim = "\t") %>% # comparisons
  mutate(across(Condition:Control, ~ stringr::str_to_title(.))) %>% 
  filter_out(grepl("^Ar", Condition))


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
                     org = "human",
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
  dplyr::select(!dplyr::contains("no_comple")) %>% 
  dplyr::filter(Protein.IDs %in% up_ids)

metadata2 <- metadata %>% 
  dplyr::filter(!grepl("complex", Condition))


# Inference ----

df_limma2 <- limma_de(df2,
                      metadata2,
                      comp2,
                      org = "human",
                      anova = FALSE)

result_table(df_limma2)


res_limma2 <- export_results(df_limma2,
                             df_norm,
                             metadata2,
                             phospho = "no",
                             org = "human") %>% 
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
#                      file = "data/results/U2os_arsenite_add_back_PQ.xlsx")

# readr::write_rds(res_limma2, "data/results/U2os_arsenite_add_back_PQ.rds")

# Volcano plot ----

for (i in 1:length(df_limma2)){
  
  df_limma2[[i]] <- df_limma2[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


volcano_prot(df_limma2$`Wdr26_ypel5-Mkln1`, 
             "adj.P.Val", 
             "gene_symbol") +
    labs(x = expression(Log[2] * "(Wdr26-Ypel5/Mkln1)")) +
    xlim(-4, 3.5)
