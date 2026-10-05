
rm(list = ls())

# Load libraries ----

library(cleaver)
library(UniProt.ws)
library(dplyr)

# Select species ----

hsa <- UniProt.ws(taxId = 9606)
mmus <- UniProt.ws(taxId = 10090)

# Human ----
## Download sequences ----

s_hsa <- UniProt.ws::select(hsa,
                            keys = c("Q8IVV7", "Q9UL63", "Q9H7D7", "P62699", "Q8IUR7", "Q9NWU2",
                                     "Q96S59", "Q6VN20", "Q9H871", "Q7L5Y9", "P62256"),
                            columns = "sequence",
                            keytype = "UniProtKB")

# Fetch only sequences
sequences_hsa <- setNames(s_hsa$Sequence, s_hsa$Entry)

# Remove whitespaces
sequences_hsa <- gsub("[[:space:]]", "", sequences_hsa)


## Run cleave ----

n_mss_cl <- 0:2 # number of missed cleavages

list_digest_hsa <- list()
for (i in 1:length(n_mss_cl)){
  
  missedCleavages <- n_mss_cl[i]
  
  temp <- cleave(sequences_hsa, enzym = "trypsin", missedCleavages = missedCleavages)
  
  list_digest_hsa[[i]] <- temp
  names(list_digest_hsa)[i] <- paste0(missedCleavages, "_missed_cleavage")
  
}


list_digest_hsa <- purrr::list_flatten(list_digest_hsa)

df_digest_hsa <- as.data.frame(do.call("cbind", lapply(list_digest_hsa, ts))) %>% 
  tibble::rowid_to_column("id") %>% 
  tidyr::pivot_longer(!id, names_to = "key", values_to = "seq") %>% 
  tidyr::separate_wider_delim(key, delim = "_", names = c("n_m_cl", "v1", "v2", "uniprot")) %>% 
  dplyr::select(-id,
                -v1,
                -v2) %>% 
  na.omit() %>% 
  mutate(n_aa = nchar(seq),
         org = "human") %>% 
  filter(n_aa > 3)



# Mouse ----
## Download sequences ----

s_mmus <- UniProt.ws::select(mmus,
                             keys = c("Q9CPY6", "O89050", "Q8C6G8", "P62700", "Q9DBR3",
                                      "Q9D7M1", "P69566", "Q6VN19","Q80YQ8", "Q4VC33",
                                      "P62257"),
                             columns = "sequence",
                             keytype = "UniProtKB")

# Fetch only sequences
sequences_mmus <- setNames(s_mmus$Sequence, s_mmus$Entry)

# Remove whitespaces
sequences_mmus <- gsub("[[:space:]]", "", sequences_mmus)


## Run cleave ----

list_digest_mmus <- list()
for (i in 1:length(n_mss_cl)){
  
  missedCleavages <- n_mss_cl[i]
  
  temp <- cleave(sequences_mmus, enzym = "trypsin", missedCleavages = missedCleavages)
  
  list_digest_mmus[[i]] <- temp
  names(list_digest_mmus)[i] <- paste0(missedCleavages, "_missed_cleavage")
  
}


list_digest_mmus <- purrr::list_flatten(list_digest_mmus)

df_digest_mmus <- as.data.frame(do.call("cbind", lapply(list_digest_mmus, ts))) %>% 
  tibble::rowid_to_column("id") %>% 
  tidyr::pivot_longer(!id, names_to = "key", values_to = "seq") %>% 
  tidyr::separate_wider_delim(key, delim = "_", names = c("n_m_cl", "v1", "v2", "uniprot")) %>% 
  dplyr::select(-id,
                -v1,
                -v2) %>% 
  na.omit() %>% 
  mutate(n_aa = nchar(seq),
         org = "mouse") %>% 
  filter(n_aa > 3)


# Join both ----

df_pep_in_silico <- rbind(df_digest_hsa,
                          df_digest_mmus)


# Get common peptides for both species ----

common_seq <- intersect(df_digest_hsa$seq, df_digest_mmus$seq)

df_pep_common <- df_pep_in_silico %>% 
  filter(seq %in% common_seq)

# saveRDS(df_pep_common, "data/results/common_peptides.rds")
