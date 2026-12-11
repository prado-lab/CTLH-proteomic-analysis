
rm(list = ls())

# Load libraries ----

library(readxl)
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

# Load data ----
## Human ----
human_rna_raw <- read_excel("data/extra_figures/An_Blood_2014_3466-sup-tables3.xlsx", 
                            sheet = "AllExpData")

colnames(human_rna_raw) <- human_rna_raw[1,]  

human_rna <- human_rna_raw %>% 
  slice(-1) %>%
  type.convert(as.is = TRUE) %>% 
  select(GeneSymbol,
         ProElogRPKM,
         OrthologRPKM) %>% 
  mutate(log2FC = OrthologRPKM - ProElogRPKM)

## Mouse ----
mouse_rna <- read_delim("data/extra_figures/An2014_mouse.txt",
                        delim = "\t", 
                        escape_double = FALSE,
                        trim_ws = TRUE) %>% 
  select(Gene,
         matches("proery|ortho")) %>% 
  rowwise() %>% 
  mutate(ratio1 = mm_orthochromatic_1 - mm_proerythroblast_1,
         ratio2 = mm_orthochromatic_2 - mm_proerythroblast_2,
         ratio3 = mm_orthochromatic_3 - mm_proerythroblast_3,
         proery_median = median(mm_proerythroblast_1, 
                                mm_proerythroblast_2, 
                                mm_proerythroblast_3, 
                                na.rm = T),
         ortho_median = median(mm_orthochromatic_1, 
                               mm_orthochromatic_2, 
                               mm_orthochromatic_3, 
                               na.rm = T),
         median_fc = median(ratio1, ratio2, ratio3, na.rm = T),
         log2FC = ortho_median - proery_median)

## PN network data ----

PN_anno <- auxprot::pn_db

# There are some proteins that are going to be re-asigned
re_pn_anno <- read_excel("data/extra_figures/PN_branch_overlap_induced_proteins_Corrected.xlsx") %>% 
  filter(!input_gene == "DCAF12")


PN_anno <- PN_anno %>% 
  filter(!gene_symbol %in% re_pn_anno$input_gene) %>% 
  full_join(rename(re_pn_anno,
                   gene_symbol = input_gene),
            by = c("gene_symbol", "branch")) %>% 
  add_row(gene_symbol = c("YPEL3", "YPEL2", "YPEL1", "YPEL4"),
          branch = rep("Ubiquitin Proteasome System", 4))

# Ortholog conversion ----

gene_df <- orthogene::convert_orthologs(gene_df = mouse_rna$Gene,
                                        gene_input = "rownames", 
                                        gene_output = "rownames", 
                                        input_species = "mouse",
                                        output_species = "human",
                                        non121_strategy = "drop_both_species",
                                        method = "gprofiler")

beepr::beep()

# time-stamp: 20260605
# Total genes dropped after convert_orthologs :
#   8,765 / 23,283 (38%)
# Total genes remaining after convert_orthologs :
#   14,518 / 23,283 (62%)

ortholog <- gene_df %>% 
  select(-index) %>% 
  tibble::rownames_to_column("mm_ortho")


# Ortholog overlap ----
table(ortholog$mm_ortho %in% human_rna$GeneSymbol) # 7800

common_ids <- intersect(ortholog$mm_ortho, human_rna$GeneSymbol)

common_df <- ortholog %>% 
  filter(mm_ortho %in% common_ids)

# Overlap with PN network ----
table(human_rna$GeneSymbol %in% PN_anno$gene_symbol) # 2211
table(ortholog$mm_ortho %in% PN_anno$gene_symbol) # 2536
table(common_ids %in% PN_anno$gene_symbol) # 2074

# Get final dfs ----

hsa_df <- human_rna %>% 
  filter(GeneSymbol %in% common_ids) %>% 
  rename(input_gene = GeneSymbol,
         hsa = log2FC) %>% 
  select(input_gene,
         hsa)

mm_df <- mouse_rna %>% 
  select(Gene,
         log2FC) %>%
  rename(input_gene = Gene,
         mm = log2FC) %>% 
  right_join(common_df) %>% 
  select(mm_ortho,
         mm) %>% 
  rename(input_gene = mm_ortho)


# Create a single df

plot_df_org <- hsa_df %>% 
  left_join(mm_df) %>% 
  filter(input_gene %in% PN_anno$gene_symbol) %>% 
  left_join(rename(PN_anno, input_gene = gene_symbol)) %>% 
  distinct(.keep_all = T) %>% 
  mutate(color = case_when((hsa > 0) & (mm > 0) & (branch %in% "Ubiquitin Proteasome System") ~ "#732367",
                           (hsa > 0) & (mm > 0) & (branch %in% "Autophagy-Lysosome Pathway") ~ "#a85526",
                           (hsa > 0) & (mm > 0) & (branch %in% "Cytonuclear proteostasis") ~ "#224853",
                           (hsa > 0) & (mm > 0) & (branch %in% "ER proteostasis") ~ "#3c2f82",
                           (hsa > 0) & (mm > 0) & (branch %in% "Nuclear proteostasis") ~ "#136581",
                           (hsa > 0) & (mm > 0) & (branch %in% "PN regulation") ~ "#7d1441",
                           (hsa > 0) & (mm > 0) & (branch %in% "Translation") ~ "#246231",
                           .default = "grey40")) %>% 
  mutate(color = case_when((hsa > 0) & (mm > 0) & (branch %in% "Ubiquitin Proteasome System") ~ "#732367",
                           (hsa > 0) & (mm > 0) & (branch %in% "Autophagy-Lysosome Pathway") ~ "#a85526",
                           !color %in% c("#732367", "#a85526", "grey40") ~  "#136581",
                           .default = "grey41"),
         branch2 = dplyr::case_when(color == "#136581" ~ "Other branches",
                                    .default = branch))

# Protein atlas ----
# https://www.proteinatlas.org/about/assays+annotation#normalization_rna
# https://www.proteinatlas.org/about/assays+annotation#singlecell_rna

pt_db_raw <- read_delim("data/extra_figures/rna_single_cell_type_protein_atlas_20240524.tsv",
                        delim = "\t", 
                        escape_double = FALSE, 
                        trim_ws = TRUE) %>% 
  filter(`Gene name` %in% filter(plot_df_org, (mm >0) & (hsa >0))$input_gene)

pt_db <- pt_db_raw %>% 
  group_by(`Gene name`) %>% 
  mutate(median_ntpm = median(nTPM, na.rm = T) + 1, # added 1 to avoid expression medians of 0 (seem TRIM10) and then getting infinite when calculating the ratios
         log2ratio_pt = log2(nTPM[`Cell type` == "Erythroid cells"] / median_ntpm)) %>% 
  select(`Gene name`, log2ratio_pt) %>%
  rename(input_gene = `Gene name`) %>% 
  distinct()

plot_df <- plot_df_org %>% 
  left_join(pt_db) %>% 
  distinct(.keep_all = T) %>% 
  mutate(branch2 = factor(branch2,
                          levels = c("Ubiquitin Proteasome System",
                                     "Autophagy-Lysosome Pathway",
                                     "Other branches")))


## UPS ----

figa1 <- plot_df %>% 
  filter(branch2 == "Ubiquitin Proteasome System") %>% 
  ggplot(aes(hsa, mm)) +
  geom_point(color = "#73236780") +
  geom_point(data = distinct(filter(plot_df,
                                    (hsa > 0) & (mm > 0) & (branch2 == "Ubiquitin Proteasome System")),
                             input_gene, .keep_all = TRUE),
             aes(hsa, mm),
             size = 3,
             color = "#732367") +
  ggrepel::geom_label_repel(data = distinct(filter(plot_df, 
                                                   (hsa > 0) & (mm > 0) & (branch2 == "Ubiquitin Proteasome System")), 
                                            input_gene, .keep_all = TRUE),
                            aes(label = input_gene),
                            max.overlaps = 25) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_vline(xintercept = 0, linetype = 2) +
  theme_classic(base_size = 14) +
  theme(panel.border = element_blank(), 
        axis.line = element_line(),
        legend.title = element_text(angle = 90, 
                                    hjust = 0.5, 
                                    vjust = 0.5),
        legend.key.height= unit(1, 'cm')) +
  guides(color = guide_legend(title.position = "left")) +
  labs(x = expression(log[2]*"(induction human)"),
       y = expression(log[2]*"(induction mouse)"),
       title = "Ubiquitin Proteasome System")


# ggsave("paper_figures/Fig1A_scatter_pn_ups_all.svg",
#        figa1,
#        height = 8,
#        width = 11)


# Export source data ----

df_exp <- plot_df %>%
  filter(branch2 == "Ubiquitin Proteasome System") %>% 
  select(input_gene, hsa, mm, gene_name, branch, class) %>% 
  filter(mm > 0 & hsa > 0)

# write.table(df_exp, 
#             "data/source_data_figures/data_fig1a.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
