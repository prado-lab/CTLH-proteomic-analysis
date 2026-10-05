
rm(list = ls())

# Load libraries ----

library(readxl)
library(ggvenn)
library(dplyr)

source("R/enrich_prot2.R")

# Load data ----

ube2o_ctlh_enrich_df <- read_excel("data/extra_figures/CTLH_UBE2O_fig_sup.xlsx") %>% 
  janitor::clean_names()


ube2o_ctlh_enrich_list <- as.list(ube2o_ctlh_enrich_df)

for (i in 1:length(ube2o_ctlh_enrich_list)){
  # remove NAs
  ube2o_ctlh_enrich_list[[i]] <- unique(purrr::discard(ube2o_ctlh_enrich_list[[i]], is.na))
  
}


# Venn diagram ----

for_venn <- ube2o_ctlh_enrich_list[grepl("vav1|ube2o", names(ube2o_ctlh_enrich_list))]

names(for_venn) <- c("UBE2H", "MAEA", "YPEL5", "UBE2O")

(figs9a <- ggvenn::ggvenn(for_venn,
                          fill_color = ggsci::pal_aaas("default")(4),
                          fill_alpha = 0.3))

# ggsave(filename = "paper_figures/FigS9A_ctlh_ube2o_overlap.svg",
#        plot = figs9a,
#        width = 7,
#        height = 7)


# GO enrichment ----

universe <- unique(read_excel("data/extra_figures/CTLH_UBE2O_fig_sup.xlsx", 
                       sheet = "Background")[[1]])


listy <- list("ctlh" = unique(VennDiagram::calculate.overlap(for_venn)$a12),
              "ube2o" = unique(VennDiagram::calculate.overlap(for_venn)$a3))


enrich_ctlh <- enrich_prot2(listy$ctlh,
                            universe,
                            org = "mouse")

enrich_ube2o <- enrich_prot2(listy$ube2o,
                             universe,
                             org = "mouse")



list_enrich <- purrr::list_flatten(list("CTLH" = enrich_ctlh,
                                        "UBE2O" = enrich_ube2o))


for (i in 1:length(list_enrich)){
  
  list_enrich[[i]] <- list_enrich[[i]]@result
  
}

go_df <- bind_rows(list_enrich, .id = "ontology") %>% 
  mutate(model = stringr::word(ontology, 1, sep = "_"),
         ontology = toupper(gsub("go.", "", 
                                 stringr::word(ontology, 2, sep = "_")))) %>% 
  relocate(model, .before = ontology)


# openxlsx::write.xlsx(go_df, "20260511_Ube2o_ctlh_enrichment.xlsx")

# openxlsx::write.xlsx(go_df, "data/results/Ube2o_ctlh_enrichment.xlsx")



# GO summary figure ----

go_ids <- c("GO:0036464", # cytoplasmic ribonucleoprotein granule
            "GO:0035770", # ribonucleoprotein granule
            "GO:0010494", # cytoplasmic stress granule
            # "GO:0003729", # mRNA binding
            "GO:0000932", # P-body
            "GO:0022626", # cytosolic ribosome
            "GO:0022625" # cytosolic large ribosomal subunit
            # "GO:0015934" # large ribosomal subunit
            )

# Prep for plotting

go_all_df_plot <- go_df %>% 
  filter(ID %in% go_ids) %>%
  filter_out(Count < .5) %>% 
  mutate(Description = paste0(Description, " (", ontology, ")"),
         model = factor(model,
                        levels = c("CTLH",
                                   "UBE2O")),
         Description = factor(Description,
                              levels = unique(Description[c(5, 6, 8, 1:4, 7)])))


(figs9b <- go_all_df_plot %>% 
    ggplot(aes(x = model, y = Description, color = -log10(p.adjust))) +
    geom_point(aes(size = Count)) +
    geom_point() +
    hrbrthemes::theme_ipsum(base_size = 18) +
    labs(title = "",
         y = "",
         x = "Model",
         color = expression(-log[10]*"(FDR)"),
         size = "Protein count") +
    theme(plot.title.position = "plot") +
    scale_x_discrete(guide = guide_axis(angle = 45)))


# ggsave(filename = "paper_figures/FigS9B_CTLH_UBE2O_GO_enrichment_dotplot.svg",
#        plot = figs9b,
#        width = 9,
#        height = 6)
