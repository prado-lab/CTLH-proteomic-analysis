
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ComplexHeatmap)

# Proteins of the CTLH complex (mouse) ----
# There are a couple of them that are tr

ctlh_complex <- c("E9Q5D6", 
                  "A0A0R4J0G4", 
                  "G3X920", 
                  "O89050", 
                  "A0A494BB75", 
                  "Q9CPY6", 
                  "Q9D7M1",
                  "Q80YQ8", 
                  "Q4VC33",
                  "P62700", 
                  "P62257")


# Upload data from all Vav1 TMTs ----
# Select only those belonging to the gid complex

maea_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  filter(Protein.IDs %in% ctlh_complex) %>% 
  select(Protein.IDs,
         gene_symbol,
         `Maea_vav1_ko-Maea_vav1_wt_logFC`) %>% 
  rename(maea_vav1 = `Maea_vav1_ko-Maea_vav1_wt_logFC`,
         SYMBOL = gene_symbol)


ube2h_vav1 <- readRDS("data/results/Ube2h_Maea_Vav1_PQ.rds") %>%
  filter(Protein.IDs %in% ctlh_complex) %>% 
  select(Protein.IDs,
         gene_symbol,
         `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`) %>% 
  rename(ube2h_vav1 = `Ube2h_vav1_ko-Ube2h_vav1_wt_logFC`,
         SYMBOL = gene_symbol)

ypel5 <- readRDS("data/results/Ypel5_Vav1_PQ.rds") %>%
  filter(Protein.IDs %in% ctlh_complex) %>% 
  select(Protein.IDs,
         gene_symbol,
         `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`) %>% 
  rename(ypel5 = `Ypel5_vav1_ko-Ypel5_vav1_wt_logFC`,
         SYMBOL = gene_symbol)



# Join the information from all datasets ----

df_plot_cthl <- maea_vav1 %>%
  full_join(ube2h_vav1, by = c("Protein.IDs", "SYMBOL")) %>% 
  full_join(ypel5, by = c("Protein.IDs", "SYMBOL"))


# Heatmap ----

# For reordering column and row names
id.ord <- c("Gid4", "Mkln1", "Wdr26", "Ypel5",
            "Armc8", "Gid8", "Ranbp9", "Ranbp10",
            "Rmnd5a", "Maea", "Ube2h")

id.col.ord <- c("ube2h_vav1",
                "maea_vav1",
                "ube2h_epor",
                "maea_epor",
                "ypel5")

df_heat <- df_plot_cthl %>% 
  select(where(is.numeric)) %>% 
  select(any_of(id.col.ord))

rownames(df_heat) <- df_plot_cthl$SYMBOL


col_fun = circlize::colorRamp2(c(-2, 0, 2), c("#3B4992FF", "white", "#BB0021FF"))


# svg(filename = "paper_figures/Fig3C_gid_complex.svg",
#     width = 4,
#     height = 4)

Heatmap(as.matrix(df_heat),
        heatmap_legend_param = list(
          col_fun = col_fun,
          at = c(-2, -1, 0, 1, 2),
          title = "Log2FC",
          title_position = "lefttop-rot",
          legend_height = unit(4, "cm")
        ),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        col = col_fun,
        na_col = "grey60",
        row_order = id.ord,
        column_labels = c("Ube2h Vav1-Cre",
                          "Maea Vav1-Cre",
                          "Ypel5 Vav1-Cre"),
        rect_gp = gpar(col = "white", lwd = 1.5),
        border_gp = gpar(col = "grey", lty = 1),
        column_names_rot = 45, 
        column_names_side = "top",
        cell_fun = function(j, i, x, y, width, height, fill) {
          grid.text(sprintf("%.2f", df_heat[i, j]), x, y, gp = gpar(fontsize = 10))
        })


# dev.off()

# Export source data ----

# df_exp <- df_heat %>% 
#   mutate(symbol = rownames(.), .before = 1)
# 
# write.table(df_exp, 
#             "data/source_data_figures/data_fig3c.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
