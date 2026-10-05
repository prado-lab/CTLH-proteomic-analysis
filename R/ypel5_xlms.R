
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(auxprot)

# Load data ----

metadata_path <- "data/ypel5_xl/metadata.txt"
raw_path <- "data/ypel5_xl/combined_protein.tsv"
comparison_path <- "data/ypel5_xl/comparisons.txt"

df0 <- data.table::fread(raw_path) %>% 
  janitor::clean_names() %>% 
  filter(!grepl("^contam", protein))

metadata <- data.table::fread(metadata_path) %>% 
  mutate(key = janitor::make_clean_names(key))

comp <- data.table::fread(comparison_path)

# Prep data ----

df <- df0 %>% 
  select(protein_id,
         gene,
         any_of(metadata$key)) %>% 
  mutate(across(where(is.numeric), ~ na_if(., 0))) %>% 
  rename(Protein.IDs = protein_id)

# QC ----

df_filt <- filt_na(df)

prot_barplot(df_filt, metadata)

prot_boxplot(prot_log2(df_filt, metadata), metadata, fill = "Condition")

# Normalization ----
# Normalization to the bait - Q9D7M1/Gid8

df_filt %>% 
  filter(Protein.IDs == "Q9D7M1") %>% 
  tidyr::pivot_longer(cols = any_of(metadata$key),
                      values_to = "vals",
                      names_to = "key") %>% 
  left_join(metadata, by = "key") %>% 
  ggplot(aes(key, vals)) +
  geom_col()

bait_id <- "Q9D7M1"
mat <- df_filt %>% 
  tibble::column_to_rownames("Protein.IDs") %>% 
  select(-gene) %>% 
  as.matrix()

bait_row <- mat[bait_id, ]
bait_row[bait_row == 0 | is.na(bait_row)] <- NA

# Divide all preys by bait intensity per sample
mat_norm <- sweep(mat, 2, bait_row, "/")

# Remove bait from prey matrix
mat_norm <- mat_norm[rownames(mat_norm) != bait_id, ]


# Inference ----

mat_limma <- mat_norm %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Protein.IDs")

res_ppi <- limma_de(mat_limma, 
                    metadata, 
                    comp, 
                    org = "mouse", 
                    anova = FALSE)


result_table(res_ppi)

# Export res ----

to_exp <- res_ppi$`wdr26_ypel5-wdr26` %>% 
  left_join(select(df_filt, Protein.IDs, gene), by = "Protein.IDs")

# openxlsx::write.xlsx(to_exp, "data/results/res_limma_ypel5_xlms_res.xlsx")

# readr::write_rds(to_exp, "data/results/Ypel5_xlms_PQ.rds")


# Volcano plot ----

sg <- readr::read_csv("data/results/stress_prots.txt", col_names = FALSE)

orth_sg <- homologene::homologene(
  genes = sg$X1,
  inTax = 9606,   # human
  outTax = 10090  # mouse
) %>% 
  select(
    human_gene = "9606",
    mouse_gene = "10090") %>% 
  distinct(human_gene, .keep_all = TRUE)

orth_sg <- orth_sg %>% 
  tibble::add_row(human_gene = setdiff(sg$X1, orth_sg$human_gene),
                  mouse_gene = stringr::str_to_title(setdiff(sg$X1, orth_sg$human_gene))) %>% 
  rename(ortholog_name = mouse_gene)



toplot <- res_ppi$`wdr26_ypel5-wdr26` %>% 
  left_join(select(df_filt, Protein.IDs, gene), by = "Protein.IDs") %>% 
  dplyr::mutate(dir = dplyr::case_when((P.Value < 0.05) & (logFC > 0.322) & (!gene %in% orth_sg$ortholog_name) ~ "Up",
                                       (P.Value < 0.05) & (abs(logFC) > 0) & (gene %in% orth_sg$ortholog_name) ~ "SG",
                                       (P.Value < 0.05) & (logFC < -0.322) ~ "Down",
                                       .default = "Not significant"),
                lab = dplyr::case_when((P.Value < 0.05) & (logFC > 0.585) ~ gene,
                                       (P.Value < 0.05) & (logFC < -0.322) ~ gene,
                                       (dir == "SG") & (logFC > 0) ~ gene,
                                       .default = NA_character_)
  )


toplot %>% 
    ggplot2::ggplot(ggplot2::aes(x = logFC, y = -log10(P.Value))) +
    ggplot2::geom_hline(yintercept = -log10(0.05), 
                        col = "gray", 
                        linetype = 'dashed') +
    ggplot2::geom_vline(xintercept = c(-0.322, 0.322), 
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
                             max.overlaps = 40,
                             box.padding = 0.5,
                             min.segment.length = 0, 
                             seed = 42) +
    ggplot2::labs(color = "",
                  y = expression(-Log[10]*"(P value)"),
                  x = "LogFC") +
    labs(x = expression(Log[2] * "(Wdr26-Ypel5/Wdr26)"))


# GO enrichment ----

ids50 <- res_ppi$`wdr26_ypel5-wdr26` %>% filter(P.Value < 0.05 & logFC > 0.585) %>% pull(Protein.IDs)

ids_entrezid <- clusterProfiler::bitr(ids50, 
                                      "UNIPROT", 
                                      "ENTREZID", 
                                      org.Mm.eg.db::org.Mm.eg.db, drop = TRUE)


ego_cc <- clusterProfiler::enrichGO(gene = unique(ids_entrezid$ENTREZID), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db, 
                                    # universe = universe, 
                                    keyType = "ENTREZID", 
                                    ont = "CC", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

ego_bp <- clusterProfiler::enrichGO(gene = unique(ids_entrezid$ENTREZID), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db, 
                                    # universe = universe, 
                                    keyType = "ENTREZID", 
                                    ont = "BP", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

ego_mf <- clusterProfiler::enrichGO(gene = unique(ids_entrezid$ENTREZID), 
                                    OrgDb = org.Mm.eg.db::org.Mm.eg.db, 
                                    # universe = universe, 
                                    keyType = "ENTREZID", 
                                    ont = "MF", 
                                    pAdjustMethod = "BH", 
                                    pvalueCutoff = 0.01, 
                                    qvalueCutoff = 0.05,
                                    readable = TRUE)

to_exp <- list(CC = ego_cc@result,
               MF = ego_mf@result,
               BP = ego_bp@result)

# openxlsx::write.xlsx(to_exp, "20260427_XL_ypel5_enrich_50.xlsx")

