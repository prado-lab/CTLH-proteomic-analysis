
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)

source("R/enrich_prot2.R")

# Load data ----

metadata_path <- "data/maea_epor/metadata_maea_epor.txt"
raw_path <- "data/maea_epor/Maea_EpoR_sum.csv"
comparison_path <- "data/maea_epor/comparisons_maea_epor.txt"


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

ggmice::plot_pattern(df, rotate = T) # no proteins out

df_filt <- filt_na(df) 

boxplot(log2(df_filt[,-1])) # boxplots are mostly aligned

hist(unlist(log2(df_filt[,-1]))) # normal distribution


# Normalization ----

df_norm_sl <- SL_norm(df_filt, metadata) # Sample loading normalization

df_norm <- tmm_norm(df_norm_sl, metadata) # TMM normalization

boxplot(log2(df_norm[,-1]))


plot_pca(pca_prot(df_norm, metadata, scale = T), var_p = "Condition")


# Check that the Maea is indeed KO
df_norm %>%
  filter(Protein.IDs == "Q4VC33") %>%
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
                                 maea_epo_r_peptides),
                   by = "Protein.IDs") %>% 
  dplyr::relocate(dplyr::where(is.character)) %>% 
  dplyr::relocate(group_id:maea_epo_r_peptides,
                  .after = description) %>% 
  dplyr::select(-ENTREZID,
                -SYMBOL,
                -GENENAME)

# openxlsx::write.xlsx(res_limma,
#                      file = "data/results/Maea_EpoR_PQ.xlsx")

# readr::write_rds(res_limma, "data/results/Maea_EpoR_PQ.rds")


# Volcano plot ----

for (i in 1:length(df_limma)){
  
  df_limma[[i]] <- df_limma[[i]] %>% 
    dplyr::left_join(dplyr::select(raw,
                                   Protein.IDs,
                                   gene_symbol),
                     by = "Protein.IDs")
  
}


volcano_prot(df_limma$`Maea_epor_ko-Maea_epor_wt`, 
             "adj.P.Val", 
             "gene_symbol") +
  labs(x = expression("Maea EpoR-Cre " * Log[2] * "(cKO/WT)"))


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

# Clean names - otherwise too long for excel to handle
names(list_prot_go) <- gsub("ko-Maea_epor_wt_prot_", "", names(list_prot_go))


# saveRDS(list_prot_go, "data/results/go_enrich_maea_epor.rds")

# Extract results from object
for (i in 1:length(list_prot_go)){
  
  list_prot_go[[i]] <- list_prot_go[[i]]@result
  
}


go_up <- list_prot_go[names(list_prot_go)[grepl("up", names(list_prot_go))]]
go_down <- list_prot_go[names(list_prot_go)[grepl("down", names(list_prot_go))]]

go_up_df <- bind_rows(go_up, .id = "ontology") %>% 
  mutate(ontology = toupper(gsub("go.", "", 
                                 stringr::word(ontology, 4, sep = "_"))))

go_down_df <- bind_rows(go_down, .id = "ontology") %>% 
  mutate(ontology = toupper(gsub("go.", "", stringr::word(ontology, 4, sep = "_"))))


go_exp = list(UP = go_up_df,
              DOWN = go_down_df)


# openxlsx::write.xlsx(go_exp, "data/results/maea_epor_enrichment.xlsx")
