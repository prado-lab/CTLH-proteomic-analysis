
rm(list = ls())

# Load libraries ----

library(readr)
library(auxprot)
library(dplyr)
library(ComplexHeatmap)


# Load data ----

psm <- read_delim("data/size_exclusion/psm_sec_2.tsv", 
                  delim = "\t", escape_double = FALSE, 
                  trim_ws = TRUE)

anno <- read_delim("data/size_exclusion/annotation.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)


gid_prots <- c("Gid4",
               "Mkln1",
               "Wdr26",
               "Ypel5",
               "Armc8",
               "Gid8",
               "Ranbp9",
               "Ranbp10",
               "Rmnd5a",
               "Maea",
               "Ube2h")


df_common_pep <- readRDS("data/results/common_peptides.rds") # from in silico digestion



# Prep data ----

df <- tmt_integrator(psm,
                     anno,
                     org = "mouse",
                     tmt = "tmtpro",
                     fp_version = "23")


# Filter for common peptides ----

ctlh_df <- df$peptide %>% 
  dplyr::rename(uniprot = Protein.ID,
                peptide_sequence = Index,
                gene_symbol = Gene) %>% 
  filter((uniprot %in% df_common_pep$uniprot) & (peptide_sequence %in% df_common_pep$seq))

# Normalization ----
# Against core components: Armnc8 and Gid8

df_ratios_core <- dplyr::select(ctlh_df, gene_symbol, any_of(anno$key)) %>% 
  filter(gene_symbol %in% c("Armc8", "Gid8")) %>% 
  tidyr::pivot_longer(!gene_symbol, names_to = "key", values_to = "vals") %>% 
  dplyr::group_by(key) %>% 
  dplyr::summarise(sum = sum(vals)) %>% 
  dplyr::mutate(ratio = sum/max(sum),
                pq_ratio = max(sum)/sum) %>% 
  dplyr::left_join(anno, by = "key") %>% 
  arrange(anno$channel)


df_norm_core <- dplyr::select(ctlh_df, gene_symbol, any_of(anno$key)) %>% 
  tidyr::pivot_longer(!gene_symbol, 
                      names_to = "key", values_to = "vals") %>% 
  left_join(dplyr::select(df_ratios_core, key, pq_ratio),
            by = "key") %>% 
  mutate(norm_vals_pqr = vals * pq_ratio) %>%
  dplyr::select(gene_symbol,
                key,
                norm_vals_pqr) %>% 
  group_by(gene_symbol, key) %>% 
  summarise(sum_r = sum(norm_vals_pqr)) %>% 
  mutate(key = paste0(key, "_norm.core")) %>%
  tidyr::pivot_wider(names_from = key,
                     values_from = sum_r)


# Heatmap ----
# For figure 3A

df_heat <- df_norm_core %>% 
  tidyr::pivot_longer(!gene_symbol, names_to = "key", values_to = "vals") %>% 
  mutate(key = sub("_[^_]+$", "", key)) %>%
  left_join(anno, by = "key") %>% 
  mutate(group = gsub("_[0-9]$", "", key)) %>% 
  dplyr::group_by(gene_symbol,
                  group) %>% # calculate median of each group
  dplyr::summarise(median_val = median(vals, na.rm = TRUE)) %>%
  tidyr::pivot_wider(names_from = group, values_from = median_val) %>% 
  mutate(log2_retic_hek = log2(retic / hek), # fold changes
         log2_retic_n2a = log2(retic / n2a)
         # log2_hek_n2a = log2(hek / n2a)
         ) %>% 
  dplyr::select(gene_symbol,
                starts_with("log2")) %>% 
  ungroup()


mat_heat <- t(as.matrix(dplyr::select(df_heat, where(is.numeric))))

colnames(mat_heat) <- df_heat$gene_symbol

col_fun = circlize::colorRamp2(c(-1, 0, 1), c("#3B4992FF", "white", "#BB0021FF"))

heatm_sec <- Heatmap(mat_heat,
               heatmap_legend_param = list(
                 col_fun = col_fun,
                 title = "Log2FC",
                 title_position = "lefttop-rot",
                 legend_height = unit(4, "cm")
               ),
               col = col_fun,
               border = T,
               rect_gp = gpar(col = "grey40", lwd = 1),
               row_order = order(colnames(df_heat)[-1]),
               row_labels = gsub("log2_", "", rownames(mat_heat)),
               cell_fun = function(j, i, x, y, width, height, fill) {
                 grid.text(sprintf("%.2f", mat_heat[i, j]), x, y, 
                           gp = gpar(fontsize = 11))
               },
               use_raster = T
)

# svg("paper_figures/Fig3A_heatmap_sec.svg", width = 5.5, height = 4.5)
heatm_sec
# dev.off()

# Export source data ----

# write.table(df_heat, 
#             "data/source_data_figures/data_fig3a.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
