
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggvenn)
library(auxprot)

# Load data ----
#FDR < 0.05 and logFC > 0

maea_epor <- readRDS("data/results/Maea_EpoR_PQ.rds") %>% 
  select(Protein.IDs,
         `Maea_epor_ko-Maea_epor_wt_logFC`,
         `Maea_epor_ko-Maea_epor_wt_adj.P.Val`) %>% 
  filter(`Maea_epor_ko-Maea_epor_wt_adj.P.Val` < 0.05 & `Maea_epor_ko-Maea_epor_wt_logFC` > 0) %>% 
  pull(Protein.IDs)

ube2h_epor <- readRDS("data/results/Ube2h_EpoR_PQ.rds") %>%
  select(Protein.IDs,
         `Ube2h_epor_ko-Ube2h_epor_wt_logFC`,
         `Ube2h_epor_ko-Ube2h_epor_wt_adj.P.Val`) %>% 
  filter(`Ube2h_epor_ko-Ube2h_epor_wt_adj.P.Val` < 0.05 & `Ube2h_epor_ko-Ube2h_epor_wt_logFC` > 0) %>% 
  pull(Protein.IDs)

maea_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  select(Protein.IDs,
         `Maea_vav1_ko-Maea_vav1_wt_logFC`,
         `Maea_vav1_ko-Maea_vav1_wt_adj.P.Val`) %>% 
  filter(`Maea_vav1_ko-Maea_vav1_wt_adj.P.Val` < 0.05 & `Maea_vav1_ko-Maea_vav1_wt_logFC` > 0) %>% 
  pull(Protein.IDs)


ube2h_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  select(Protein.IDs,
         `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
         `Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val`) %>% 
  filter(`Ube2h_vav1_ko-Ube2h_vav1_wt_adj.P.Val` < 0.05 & `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC` > 0) %>% 
  pull(Protein.IDs)

listy <- list(ube2h_epor = ube2h_epor,
              maea_epor = maea_epor,
              ube2h_vav1 = ube2h_vav1,
              maea_vav1 = maea_vav1)


# Overlap UP proteins ----

ggvenn(listy,
       fill_color = ggsci::pal_aaas("default")(4),
       fill_alpha = 0.3)


# Extract protein ids that overlap in at least 3 comparisons
combs <- VennDiagram::calculate.overlap(listy)

overlap_3tmts_all_fdr <- c(combs$a7, combs$a6, combs$a5, combs$a13, combs$a11)


# Orthologs ----

# There are two that had to be added manually, and then converted to human orthologs, so that it can be matched to the human symbols of the stress granule DB

df_anno <- clusterProfiler::bitr(overlap_3tmts_all_fdr, 
                                 fromType = "UNIPROT", 
                                 toType = "SYMBOL", 
                                 OrgDb = "org.Mm.eg.db") %>% 
  tibble::add_row(UNIPROT = c("H7BX08", "Q3UUU2"), 
                  SYMBOL = c("Camsap2", "Fubp1"))


orth <- gprofiler2::gorth(query = df_anno$SYMBOL, 
                          source_organism = "mmusculus", 
                          target_organism = "hsapiens", 
                          mthreshold = Inf, 
                          filter_na = FALSE) %>% 
  select(input,
         ortholog_name) %>%
  mutate(ortholog_name = dplyr::case_when(input == "Hspa8" ~ "HSPA8",
                                          input == "Hnrnpa3" ~ "HNRNPA3",
                                          .default = ortholog_name)) %>% 
  distinct(input, .keep_all = TRUE) %>% 
  mutate(ortholog_name = dplyr::case_when(input == "Usp32" ~ "USP32",
                                          .default = ortholog_name)) %>%
  rename(SYMBOL = input) %>% 
  left_join(df_anno, by = "SYMBOL")



# write_rds(orth, "data/results/overlap_vav1_epor_3tmts_up_fdr.rds")

# write.table(orth,
#             file = "data/results/overlap_vav1_epor_3tmts_up_fdr.txt",
#             sep = "\t",
#             quote = FALSE,
#             row.names = FALSE)
