#!/bin/bash
module load  GCCcore/13.3.0 pigz/2.8

set -o pipefail

awk '
NR%4==1 {
    split($1, a, ".")
    corrected = (a[2] + 0) - 657171949
    expected = (NR+3)/4

    if (corrected != expected) {
        print "ERROR: Spot ID mismatch at read " expected > "/dev/stderr"
        exit 1
    }

    printf "@SRR10445723.%.0f %.0f length=26\n", corrected, corrected
    next
}
NR%4==3 {
    n = (NR+1)/4
    printf "+SRR10445723.%.0f %.0f length=26\n", n, n
    next
}
{print}
END {
    if (NR != 2628687796) {
        print "ERROR: Unexpected FASTQ line count: " NR > "/dev/stderr"
        exit 1
    }
}
' SRR10445723_1.fastq | \
pigz -p 16 -1 > control_S1_L001_R1_001.fastq.gz.partial && \
pigz -t control_S1_L001_R1_001.fastq.gz.partial && \
mv control_S1_L001_R1_001.fastq.gz.partial \
   control_S1_L001_R1_001.fastq.gz
