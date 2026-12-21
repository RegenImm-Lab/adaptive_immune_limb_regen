#!/bin/bash

module load  GCCcore/13.3.0 pigz/2.8

set -o pipefail

awk '
NR%4==1 {
    split($1, a, ".")
    corrected = (a[2] + 0) - 690948140
    expected = (NR+3)/4

    if (corrected != expected) {
        print "ERROR: Spot ID mismatch at read " expected > "/dev/stderr"
        exit 1
    }

    printf "@SRR10445716.%.0f %.0f length=98\n", corrected, corrected
    next
}
NR%4==3 {
    n = (NR+1)/4
    printf "+SRR10445716.%.0f %.0f length=98\n", n, n
    next
}
{print}
END {
    if (NR != 2763792560) {
        print "ERROR: Unexpected FASTQ line count: " NR > "/dev/stderr"
        exit 1
    }
}
' SRR10445716_2.fastq | \
pigz -p 16 -1 > 33dpa_S1_L001_R2_001.fastq.gz.partial && \
pigz -t 33dpa_S1_L001_R2_001.fastq.gz.partial && \
mv 33dpa_S1_L001_R2_001.fastq.gz.partial \
   33dpa_S1_L001_R2_001.fastq.gz

pigz -p 16 -1 -c SRR10445716_1.fastq > 33dpa_S1_L001_R1_001.fastq.gz
~
q
