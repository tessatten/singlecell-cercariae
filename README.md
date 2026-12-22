# singlecell-cercariae
This repository contains the scripts used for the analysis of single cell RNA-seq data from S. mansoni cercariae and 2-day schistosomula.

import_QC_cercariae.Rmd - the script to initially import all eight cercariae, and perform initial QC and data exploration 
import_QC_somules.Rmd - the script to initially import all eight schistosomula samples, and perform initial QC and data exploration 
try_soupx.Rmd - installing soupx and running it on all the cerc samples 
soupx_on_somules.Rmd - running soupx it on all the som samples 
init_filt_on_soupxed.Rmd - performing an initial filtering and clustering on the soupxed cerc samples to see how they compare to without soupx.
init_filt_on_soupxed_soms.Rmd - performing an initial filtering and clustering on the soupxed som samples to see how they compare to without soupx.
cercariae_MBL.Rmd - filtering, clustering, and annotating the cerc dataset
somules_MBL.Rmd - filtering, clustering, and annotating the som dataset
metadata_UMAPs.Rmd - plot the cerc metadata
metadata_UMAPs_somules.Rmd - plot the cerc metadata
looking_for_tegument.Rmd - checking for tegument cells in the som dataset
updating_somules.Rmd - updating the somule dataset naming style to match the cercs
subcluster_neuron1.Rmd - subcluster and chracterise the cerc undefined neural cluster

eisa_shared_functions.R - setting up functions to be used across EISA analyses
eisa_pipeline_bystage.R - applying EISA analysis across the stages on the pooled clusters
eisa_pipeline_percluster.R - applying EISA analysis across the stages on the individual cluster pairs
half_eisa_1.Rmd -  - applying EISA analysis across the stages on the individual cluster pairs, odd samples only
half_eisa_2.Rmd -  - applying EISA analysis across the stages on the individual cluster pairs, even samples only
parenchyma_specific.Rmd -testing unspliced enrichment in parenchyma
parenchyma_specific_half1.Rmd - testing unspliced enrichment in parenchyma, odd samples only
parenchyma_specific_half2.Rmd - testing unspliced enrichment in parenchyma, even samples only
eisa_pipeline_percluster_forall.R - run EISA and calculate unspliced % for all clusters

GO_cercariae.Rmd - prepping and running GO on cerc clusters

tai_on_cerc_som.Rmd - run TAI on cercs and soms
tai_on_adults.Rmd - run TAI on adults
tai_on_mira.Rmd - run TAI on miracidia
cerc_som_remove_signal_secreted.Rmd - remove the signal/secreted genes and re-plot TAI
cercsom_minus_selectionpressure.Rmd - remove the genes under selection pressure and re-plot TAI
normalise_the_downsample.Rmd - downsample and normalise the 4 stages and do TAI analysis
modelling_check.Rmd - using modelling to check impact of technical factors on TAI score

easy_check_cercariae.Rmd - script to import the cerc object and quickly check gene expression etc

v10_ribosomalgenes_2024-01-11.csv - list of ribosomal genes
v10_genes_with_descriptions_WBPS19_2024-11-19.csv - list of genes and descriptions
v10_genes_with_descriptions_2023-04-17.csv - older list of genes and descriptions
GOterms_v10_fromWBPS19.txt - GO terms from WBPS19
