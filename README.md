
# Proteomic analysis for 'Programmed elimination of RNA-regulatory systems during erythroid differentiation', by Prado et al.

This repository contains all the data and related scripts for the [paper]().

### Table of contents

- [Data](#data)
- [Methods](#methods)
  * [TMT analysis of sorted blood reticulocytes](#tmt-analysis-of-sorted-blood-reticulocytes)
  * [CTLH size exclusion analysis](#ctlh-size-exclusion-analysis)
  * [Add backs, including Ypel5 mutants](#add-backs-including-Ypel5-mutants)
  * [Supplementary figures](#supplementary-figures)
- [References](#references)


### Data

All mass spectrometry proteomics data (Thermo .RAW data) were deposited to the ProteomeXchange Consortium through the PRIDE partner repository with identifier PXD080505. Details on the acquisition method can be found on the Methods section of the paper.

Protein intensity matrixes generated with both FragPipe [[1](https://doi.org/10.1038/nmeth.4256)] and a suite of in-house pipelines (GFY‐Core Version 3.8, Harvard University), as well as all the related metadata to perform the analyses can be found in the corresponding subdirectories of [data](data). On the other hand, all the results saved as .rds files as a result of running the different scripts can be found in [results](data/results). Some of these files are called several times throughout the analysis.

All proteomic analyses were conducted in R (v4.6.0) and RStudio (v2026.5.0.218). Key packages included dplyr (v1.2.1) and tidyr (v1.3.2) for data manipulation, and edgeR (v4.10.0) and limma (v3.67.3) for normalization and data modeling, respectively. Additional Bioconductor packages included clusterProfiler (v4.20.0) and org.Mm.eg.db (v3.23.0) for enrichment analysis, UniProt.ws (v2.52.0) and cleaver (v1.50.0) for in silico protein digestion, gprofiler2 (v0.2.3), orthogene (v1.18.1) and homologene (v1.4.68) for ortholog translation; and ggplot2 (v4.0.3), factoextra (v2.0.0), PCAtools (v2.24.0), ggrepel (v0.9.8), ggpmisc (v0.7.0), ggvenn (v0.1.19), and complexHeatmap (v2.28.0) for data visualization. 

Extra functions used for handling proteomic data were developed in-house and can be found at: https://github.com/patmartinezb/auxprot.

### Methods

#### TMT analysis of sorted blood reticulocytes

This analysis includes the following scripts:

  * [ube2h_maea_vav1](R/ube2h_maea_vav1.R) - Figs. 1C, E and supp. fig. 2F
  * [ube2h_epor](R/ube2h_epor.R) - Supp. fig. 2G
  * [maea_epor](R/maea_epor.R)
  * [overlap_vav1_epor](R/overlap_vav1_epor.R)
  * [rna_granule_heatmap](R/rna_granule_heatmap.R) - Fig. 1F
  * [dotplot_enrichment](R/dotplot_enrichment.R) - Fig. 1D
  * [ypel5_vav1.R](R/ypel5_vav1.R) - Fig. 3D, F and supp. fig. 6C
  * [ypel5_epor](R/ypel5_epor.R) - Supp. fig. 6A
  * [gid_complex_heatmap](R/gid_complex_heatmap.R) - Fig. 3C

Data was filtered based on missing value presence to remove (list-wise deletion) low quality proteins, and was further subject to a two-step normalization to account for both sample loading and compositional biases. The former computes normalization factors for each channel/sample based on how much the total intensity of each channel deviates from the mean of said intensities, with the goal of bringing the total signal in each channel to the same value. Compositional bias was addressed by using *calcNormFactors*. 

Differential protein expression analysis was performed between each pair of *cKO* and *WT* samples for *Ube2h*, *Maea* and *Ypel5* models, both Vav1-Cre and EpoR-Cre, with wildtype as the reference group. Normalized intensities were log2-transformed before being incorporated into the limma framework [[2](https://doi.org/10.1093/nar/gkv007)]. A separate model was fitted for each protein using *lmFit*, comparisons of interest were incorporated via *makeContrasts* and *contrasts.fit*, and subsequently fed to *eBayes*. This last function implements a statistical method called parametric empirical Bayes that borrows information across proteins to moderate the residual variances. This ensures that inference is stable when the number of replicates per group is small, as it is the case. Additionally, *eBayes* incorporates a mean-variance trend (*trend = TRUE*) that accounts for lower intensities being less reliable. Lastly, results were extracted using *topTable*, and those proteins with adjusted p-values < 0.05 (Benjamin-Hochberg [BH] correction) were considered significant.

Gene ontology (GO) enrichment analyses were performed to assess whether known biological processes or functions were over-represented in the set of differentially expressed proteins, subsetted by direction of the change. A hypergeometric distribution (equivalent to one-sided Fisher’s exact test) was implemented using *enrichGO*, with the set of all proteins quantified in the specific experiment acting as background, and *org.Mm.eg.db* as the mouse GO (biological process, molecular function and cellular compartment) database (2026-01). Terms with adjusted p-values < 0.05 (BH correction) were considered significant.

To be able to compare datasets from mouse and human origin, either *homologene* or *gprofiler2* were used to translate protein identifiers from the former organism to the latter (ortholog translation). When using *gprofiler2*'s *gorth*, the parameter *mthreshold* was set to infinite to allow one-to-many relationships, which were manually curated later. Additionally, if a mouse protein was not assigned to a human ortholog, it was searched manually or removed if none was found.


#### CTLH size exclusion analysis

This analysis includes the following scripts:
  * [in_silico_digestion](R/in_silico_digestion.R)
  * [size_exclusion](R/size_exclusion.R) - Fig. 3A

First, since replicates from blood reticulocytes (mouse), N2A (mouse) and HEK (human) cells were all run in the same TMT experiment and searched against a mouse database, only those peptides common between the two species were considered for the analysis. To assess this, first the sequences of all the proteins belonging to the CTLH complex (Gid4, Mkln1, Wdr26, Ypel5, Armc8, Gid8, Ranbp9, Ranbp10, Rmnd5a, Maea and Ube2h), for both human and mouse, were cleaved in silico using *cleave*, indicating trypsin as the digestion enzyme and allowing up to two missed cleavage sites. The overlapping peptides between the two species were further used.

For all PSMs corresponding to a TMT-labeled peptide, intensities were extracted from the corresponding MS2 scans. The PSM table generated as Philosopher output file was filtered for quantitation quality: minimum peptide probability was set to 0.9, precursor ion purity ≥ 50%, minimum MS1 intensity 0.05%, and summed MS2 intensity ≥ 5%. PSMs mapping to common contaminants were excluded. Lastly, PSMs were aggregated to peptides by summing the corresponding intensities. This was achieved with *tmt_integrator*, with default parameters.

For the CTLH size exclusion analysis, only those peptides found to be common between human and mouse were used for protein assembly, and their intensities summed for protein quantification.  To account for sample loading biases, normalization factors for each channel were derived exclusively from two 'core' CTLH proteins: ARMC8 and GID8. For each channel/sample, the summed intensities of these proteins were calculated and converted into scaling factors relative to the channel with the highest total signal. These factors were then applied to rescale the rest of the CTLH components. 


#### Add backs, including Ypel5 mutants

This analysis includes the following scripts:
  * [ube2h_add_back](R/ube2h_add_back.R)
  * [ypel5_add_back](R/ypel5_add_back.R) - Fig. 4B
  * [hek_add_back](R/hek_add_back.R)
  * [u2os_add_back](R/u2os_add_back.R)
  * [add_back_overlap](R/add_back_overlap.R)- Fig. 4C and supp. figs. 7B, D and E
  * [ypel5_mutants_add_back](R/ypel5_mutants_add_back.R) - Fig. 4H and supp. fig. 8G

Raw data was filtered based on missing value presence to remove (list-wise deletion) low quality proteins, normalized by group using quantiles, and fed to the limma framework (see above 3.4.3) for differential expression analysis. Each CTLH complex (MKLN1, WDR26 and WDR26/YPEL5) was compared against the no complex group. Differentially expressed proteins with an adjusted p-value < 0.05 (BH correction) and fold change (log2FC) > 0, and fed again to limma for comparisons against MKLN1. Again, proteins with an adjusted p-value < 0.05 were deemed significant.

Principal component analysis (PCA) was performed using prcomp and plotted with *fviz_pca_ind*. Hierarchical clustering conducted on Fig. 4C and figs. S7E, S8G and S19E relied on the Euclidean distance (*dist*) and the complete method (*hclust*), and the number of clusters were chosen based on a combination of the silhouette method (*fviz_nbclust*, *method = 'silhouette'*) and biological insight.


#### Extra and supplementary figures

Code for making main and supplementary figures not listed above can be found in the following scripts:
  * Figure 1A: [UPS_induction_erys_human_mouse](R/UPS_induction_erys_human_mouse.R)
  * Figures 2F and G: [sc_rnaseq_extra_figs](R/sc_rnaseq_extra_figs.R)
  * Figure 5A: [ypel5_xlms](R/ypel5_xlms.R) and [overlap_tmt_xl_addback](R/overlap_tmt_xl_addback.R)
  * Supp. figure 2I: [larp_argonaute_heatmap](R/larp_argonaute_heatmap.R)
  * Supp. figures 9A and B: [overlap_ube2o](R/overlap_ube2o.R)
  * [spermatogenesis_barplot](R/spermatogenesis_barplot.R)


### References

1. Kong, A. T., Leprevost, F. V., Avtonomov, D. M., Mellacheruvu, D., & Nesvizhskii, A. I. (2017). MSFragger: ultrafast and comprehensive peptide identification in mass spectrometry-based proteomics. Nature methods, 14(5), 513–520. [https://doi.org/10.1038/nmeth.4256](https://doi.org/10.1038/nmeth.4256)
2. Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., & Smyth, G. K. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic acids research, 43(7), e47. [https://doi.org/10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)