This directory contains the following

1) Each library has a directory labeled based on the time point it was collected. In each directory is a script that fixes headers in one of the FASTQ files. Since each library had a different number of reads this script needed to be unique for each set of FASTQ files. The alternative is to download these FASTQs from CNGB (accession CNP0000706) directly, but we experienced download times that precluded this approach and thus resorted to SRA followed by manual fixes.
 
2) An example script for souporcell. To use this script one needs to change the inputs (barcodes.tsv and BAM) that is output for each library via Cellranger. Remember to gunzip the barcodes.tsv file or this script will fail. 

3) A fix for Cellbender that is described here: https://github.com/broadinstitute/CellBender/issues/323. 

4) An example Cellbender script. As noted in the script we only changed the learning rate for the control/0dpa sample. All other samples were processed with default settings. 
