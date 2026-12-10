#!/bin/bash
#SBATCH --job-name=wally
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=05:00:00
#SBATCH --account=class-407009-ws-2026
#SBATCH --output=/data/users/ankunzimana/cancer-genomics-practical2/logs/out/03_%x_%j.out
#SBATCH --error=/data/users/ankunzimana/cancer-genomics-practical2/logs/err/03_%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=andy.nkunzimana@students.unibe.ch

set -euo pipefail
TUMOR="/data/courses/cancergenomics/2026/bam/AD2881.recal.bam"
CONTROL="/data/courses/cancergenomics/2026/bam/AD2882.recal.bam"
WORKDIR="/data/users/ankunzimana/cancer-genomics-practical2"
DELLY_IN="/data/users/ankunzimana/cancer-genomics-practical2/results/delly"
MANTA_IN="/data/users/ankunzimana/cancer-genomics-practical2/results/manta/results"
OUT_TABLES="/data/users/ankunzimana/cancer-genomics-practical2/results/tables"
OUT_WALLY="/data/users/ankunzimana/cancer-genomics-practical2/results/wally"
WALLY_SIF="/data/courses/cancergenomics/2026/containers/wally.sif"
REF_FASTA="/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta"

DELLY_BCF="/data/users/ankunzimana/cancer-genomics-practical2/results/delly/delly.somatic.bcf"
MANTA_VCF="/data/users/ankunzimana/cancer-genomics-practical2/results/manta/results/variants/somaticSV.vcf.gz" 

cd $WORKDIR
mkdir -p $OUT_TABLES $OUT_WALLY

#create tables for each tool to calll wally on
module load BCFtools 2>/dev/null || true
command -v bcftools >/dev/null || { echo "bcftools not found - load the module first"; exit 1; }

bcftools view -f PASS $DELLY_BCF -Oz -o $DELLY_IN/delly.somatic.pass.vcf.gz
bcftools index -t $DELLY_IN/delly.somatic.pass.vcf.gz
bcftools view -f PASS $MANTA_VCF -Oz -o $MANTA_IN/somatic.pass.vcf.gz
bcftools index -t $MANTA_IN/somatic.pass.vcf.gz

bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%ID\n' $DELLY_IN/delly.somatic.pass.vcf.gz > $OUT_TABLES/delly.tsv
bcftools query -f '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%ID\n' $MANTA_IN/somatic.pass.vcf.gz > $OUT_TABLES/manta.tsv


#create bed files from each tool's output
make_bed () {
  awk -v OFS='\t' -v w=500 '
    function s(x){return x-w<0?0:x-w}
    { id=$5; gsub(/[:\/]/,"_",id)
      print $1, s($2), $2+w, id"_bp1"
      if ($4!="BND" && $3!="." && $3!="") print $1, s($3), $3+w, id"_bp2"
    }' "$1" | sort -k1,1 -k2,2n > "$2"
}

make_bed $OUT_TABLES/delly.tsv $OUT_TABLES/delly.bed
make_bed $OUT_TABLES/manta.tsv $OUT_TABLES/manta.bed
wc -l $OUT_TABLES/*.bed

for tool in delly manta; do
  mkdir -p $OUT_WALLY/$tool
  cd $OUT_WALLY/$tool
  apptainer exec --bind /data $WALLY_SIF wally region \
      -p \
      -R $OUT_TABLES/$tool.bed \
      -g $REF_FASTA \
      $TUMOR $CONTROL
done
