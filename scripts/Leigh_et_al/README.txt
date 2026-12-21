This directory contains scripts for processing the data from Leigh et al. 2018. 

01) This prepares the genome. The fasta headers are not compatible with the downstream steps. It also adds mitochondrial genes to the genome. 
02) Creates a bowtie index for aligning data. 
03) 03_download_align_process_limb is a directory containing scripts for 
	i. downloading the homeostatic limb data
	ii. aligning data to the genome
	iii. cleaning output matrices with Cellbender
	iv. preparing Cellbender output for use in Seurat
	v. An R script for save Seurat objects for these data. The count matrices are quite large and this may be helpful depending on RAM available. 
	vi. limb.yaml file. This is to be used when processing the data. You will need to change the directory at the top of the yaml file for this to work. 
04) Same as 03 but for  3dpa and some of the 23dpa samples
05) same as 03 but for 14dpa and some of the 23dpa samples
06) Script for functional annotation of axolotl proteome using eggnog
07) Conslidating eggnog output so each gene contains info from all of it's respective isoforms
08) Creating an org.db for axolotl. This org.db is also provided in the container (in the cellar). 

	 
