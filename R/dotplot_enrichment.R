
rm(list = ls())

# Load libraries ----

library(dplyr)
library(ggplot2)
library(ggvenn)
library(auxprot)
library(purrr)

# Load data ----

go_ube2h_maea_vav1 <- readRDS("data/results/go_enrich_ube2h_maea_vav1.rds")
go_maea_epor <- readRDS("data/results/go_enrich_maea_epor.rds")
go_ube2h_epor <- readRDS("data/results/go_enrich_ube2h_epor.rds")



# Filter and combine ----

# ube2h and maea vav1
for (i in 1:length(go_ube2h_maea_vav1)){
  
  go_ube2h_maea_vav1[[i]] <- go_ube2h_maea_vav1[[i]]@result %>% 
    filter(p.adjust < 0.05)
  
}


go_ube2h_maea_vav1 <- go_ube2h_maea_vav1[map(go_ube2h_maea_vav1, ~dim(.)[1]) > 0]

go_ube2h_maea_vav1_df <- bind_rows(go_ube2h_maea_vav1, .id = "id")


# maea epor
for (i in 1:length(go_maea_epor)){
  
  go_maea_epor[[i]] <- go_maea_epor[[i]]@result %>% 
    filter(p.adjust < 0.05)
  
}

go_maea_epor <- go_maea_epor[map(go_maea_epor, ~dim(.)[1]) > 0]
names(go_maea_epor) <- gsub("Maea_epor", "Maea.epor", names(go_maea_epor))

go_maea_epor_df <- bind_rows(go_maea_epor, .id = "id")


# ube2h epor
for (i in 1:length(go_ube2h_epor)){
  
  go_ube2h_epor[[i]] <- go_ube2h_epor[[i]]@result %>% 
    filter(p.adjust < 0.05)
  
}

go_ube2h_epor <- go_ube2h_epor[map(go_ube2h_epor, ~dim(.)[1]) > 0]
names(go_ube2h_epor) <- gsub("Ube2h_epor", "Ube2h.epor", names(go_ube2h_epor))

go_ube2h_epor_df <- bind_rows(go_ube2h_epor, .id = "id")

# Combine

go_all_df <- rbind(go_ube2h_epor_df,
                   go_ube2h_maea_vav1_df,
                   go_maea_epor_df) %>% 
  tidyr::separate_wider_delim(id, 
                              delim = "_", 
                              names = c("model",
                                        "direction",
                                        "ontology")) %>% 
  mutate(model = case_when(model == "Maea" ~ "Maea.vav1",
                           model == "Ube2h" ~ "Ube2h.vav1",
                           .default = model),
         ontology = gsub("go.", "", ontology))

# GO summary figure ----

go_ids <- c("GO:0036464",	# cytoplasmic ribonucleoprotein granule
            "GO:0016071",	# mRNA metabolic process
            "GO:0035770",	# ribonucleoprotein granule
            "GO:0010494",	# cytoplasmic stress granule
            "GO:0043488",	# regulation of mRNA stability
            "GO:0061157",	# mRNA destabilization
            "GO:0003729",	# mRNA binding
            "GO:0000932",	# P-body
            "GO:0030134"	# COPII-coated ER to Golgi transport vesicle
            )

# Prep for plotting

go_all_df_plot <- go_all_df %>% 
  filter(ID %in% go_ids) %>% 
  mutate(ontology = toupper(ontology),
         Description = paste0(Description, " (", ontology, ")"),
         model = gsub("\\.", " ", model),
         model = gsub("epor", "EpoR-Cre", model),
         model = gsub("vav1", "Vav1-Cre", model),
         model = factor(model,
                        levels = c("Ube2h Vav1-Cre",
                                   "Maea Vav1-Cre",
                                   "Ube2h EpoR-Cre",
                                   "Maea EpoR-Cre")))


(fig1d <- go_all_df_plot %>% 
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

  
# ggsave(filename = "paper_figures/Fig1d_summary_GO_enrichment_dotplot.svg",
#        plot = fig1d,
#        width = 10.5,
#        height = 6.5)


# Export source data ----

# write.table(go_all_df_plot, 
#             "data/source_data_figures/data_fig1d.txt", 
#             sep = "\t",
#             quote = FALSE, 
#             col.names = TRUE, 
#             row.names = FALSE)
