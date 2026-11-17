# singlecell-cercariae
This repository contains the scripts used for the analysis of single cell RNA-seq data from S. mansoni cercariae and 2-day schistosomula.


import_QC_cercariae.Rmd - the script to initially import all eight cercariae, and perform initial QC and data exploration
import_QC_somule.Rmd - the script to initially import all eight schistosomula samples, and perform initial QC and data exploration
try_soupx.Rmd - installing soupx and running it on all the cerc samples
init_filt_on_soupxed.Rmd - perfomitng a similar initiql filtering, clustering on the soupxed samples to see how they compare to without soupx.
