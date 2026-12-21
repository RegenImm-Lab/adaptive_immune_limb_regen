#!/bin/bash
#SBATCH --job-name=souporcell
#SBATCH --nodes=1
#SBATCH --time=7-00:00:00
#SBATCH -o %x_%j.out
#SBATCH -e %x_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=250G
#should you want to use this script to repeat the analyses you need to have souporcell working (which may or may not require the python directory SOUP="${BASE}/souporcell_python" depending on your setup. You will need to run this individually on each sample so changing out the BARCODES, BAM, AND OSOUPORCELL_OUTDIR each time. Always remember to gunzip your barcodes.tsv.gz before running!


set -euo pipefail

pwd; hostname; date


BARCODES=/outs/filtered_feature_bc_matrix/barcodes.tsv
BAM=/outs/possorted_genome_bam.bam
SOUPORCELL_OUTDIR=/outs/souporcell_out_piecewise
FASTA=GCF_040938575.1_UKY_AmexF1_1_genomic.fna

THREADS="${SLURM_CPUS_PER_TASK}"
N=5 #number of biological replicates 

BASE=/lunarc/nobackup/projects/regen_immuno
SOUP="${BASE}/souporcell_python"

SIF="$(realpath Demuxafy.sif)"

mkdir -p "${SOUPORCELL_OUTDIR}"
mkdir -p "${SOUPORCELL_OUTDIR}/logs"

# Check input files
for FILE in "${BARCODES}" "${BAM}" "${FASTA}" "${SIF}"; do
    if [[ ! -s "${FILE}" ]]; then
        echo "ERROR: Missing or empty file: ${FILE}"
        exit 1
    fi
done

# Index FASTA if needed
if [[ ! -s "${FASTA}.fai" ]]; then
    singularity exec --cleanenv \
      --bind "${BASE}:${BASE}" \
      --env "PYTHONPATH=${SOUP}" \
      "${SIF}" \
      samtools faidx "${FASTA}"
fi

# 1. Extract reads and barcode/UMI information
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  python /opt/souporcell/renamer.py \
    --bam "${BAM}" \
    --barcodes "${BARCODES}" \
    --out "${SOUPORCELL_OUTDIR}/fq.fq"


# 2. Remap reads using minimap2
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  minimap2 -ax splice -t "${THREADS}" -I 35G \
    -G50k -k 21 -w 11 --sr \
    -A2 -B8 -O12,32 -E2,1 \
    -r200 -p.5 -N20 -f1000,5000 \
    -n2 -m20 -s40 -g2000 -2K50m \
    --secondary=no \
    "${FASTA}" \
    "${SOUPORCELL_OUTDIR}/fq.fq" \
  > "${SOUPORCELL_OUTDIR}/minimap.sam" \
  2> "${SOUPORCELL_OUTDIR}/logs/minimap.err"


# 3. Restore cell barcode and UMI tags
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  python /opt/souporcell/retag.py \
    --sam "${SOUPORCELL_OUTDIR}/minimap.sam" \
    --out "${SOUPORCELL_OUTDIR}/minitagged.bam"
# 4. Sort BAM
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  samtools sort \
    -@ "${THREADS}" \
    -m 1G \
    -o "${SOUPORCELL_OUTDIR}/minitagged_sorted.bam" \
    "${SOUPORCELL_OUTDIR}/minitagged.bam"


# 5. Index BAM
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  samtools index -c -@ "${THREADS}" \
  "${SOUPORCELL_OUTDIR}/minitagged_sorted.bam"

# 6. Generate FreeBayes regions
singularity exec --cleanenv --bind "${BASE}:${BASE}" "${SIF}" fasta_generate_regions.py "${FASTA}.fai" 100000 > "${SOUPORCELL_OUTDIR}/freebayes_regions.txt"

# 7. Run FreeBayes in parallel
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  freebayes-parallel \
    "${SOUPORCELL_OUTDIR}/freebayes_regions.txt" "${THREADS}" \
    -f "${FASTA}" \
    -iXu -C 2 -q 20 -n 3 -E 1 -m 30 \
    --min-coverage 6 \
    --limit-coverage 100000 \
    "${SOUPORCELL_OUTDIR}/minitagged_sorted.bam" \
  > "${SOUPORCELL_OUTDIR}/freebayes_parallel.vcf" \
  2> "${SOUPORCELL_OUTDIR}/logs/freebayes.err"


# 8. Sort and index the VCF
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  bcftools sort \
    -T "${SOUPORCELL_OUTDIR}/bcftools_tmp" \
    -Oz \
    -o "${SOUPORCELL_OUTDIR}/freebayes_parallel.sorted.vcf.gz" \
    "${SOUPORCELL_OUTDIR}/freebayes_parallel.vcf"

singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  "${SIF}" \
  bcftools index -f -c \
    "${SOUPORCELL_OUTDIR}/freebayes_parallel.sorted.vcf.gz"


# 9. Count reference and alternative alleles with Vartrix
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  vartrix --umi --mapq 30 \
    -b "${SOUPORCELL_OUTDIR}/minitagged_sorted.bam" \
    -c "${BARCODES}" \
    --scoring-method coverage \
    --threads "${THREADS}" \
    --ref-matrix "${SOUPORCELL_OUTDIR}/ref.mtx" \
    --out-matrix "${SOUPORCELL_OUTDIR}/alt.mtx" \
    -v "${SOUPORCELL_OUTDIR}/freebayes_parallel.sorted.vcf.gz" \
    --fasta "${FASTA}"

# 10. Cluster cells using Souporcell
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  /opt/souporcell/souporcell/target/release/souporcell \
    -a "${SOUPORCELL_OUTDIR}/alt.mtx" \
    -r "${SOUPORCELL_OUTDIR}/ref.mtx" \
    -b "${BARCODES}" \
    -k "${N}" \
    -t "${THREADS}" \
  > "${SOUPORCELL_OUTDIR}/clusters_tmp.tsv" \
  2> "${SOUPORCELL_OUTDIR}/logs/clusters.err"


# 11. Detect doublets using Troublet
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  "${SIF}" \
  /opt/souporcell/troublet/target/release/troublet \
    --alts "${SOUPORCELL_OUTDIR}/alt.mtx" \
    --refs "${SOUPORCELL_OUTDIR}/ref.mtx" \
    --clusters "${SOUPORCELL_OUTDIR}/clusters_tmp.tsv" \
  > "${SOUPORCELL_OUTDIR}/clusters.tsv" \
  2> "${SOUPORCELL_OUTDIR}/logs/doublets.err"


# 12. Estimate ambient RNA and cluster genotypes
singularity exec --cleanenv \
  --bind "${BASE}:${BASE}" \
  --env "PYTHONPATH=${SOUP}" \
  "${SIF}" \
  python /opt/souporcell/consensus.py \
    -c "${SOUPORCELL_OUTDIR}/clusters.tsv" \
    -a "${SOUPORCELL_OUTDIR}/alt.mtx" \
    -r "${SOUPORCELL_OUTDIR}/ref.mtx" \
    --soup_out "${SOUPORCELL_OUTDIR}/ambient_rna.txt" \
    -v "${SOUPORCELL_OUTDIR}/freebayes_parallel.sorted.vcf.gz" \
    --vcf_out "${SOUPORCELL_OUTDIR}/cluster_genotypes.vcf" \
    --output_dir "${SOUPORCELL_OUTDIR}"


echo "Souporcell workflow completed successfully"
date

