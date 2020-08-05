
Once the migration parameter was optimized for each demographic model, we simulated genotypes for a larger genome (200Mb) for all downstream analyses (e.g. GWAS and polygenic risk calculations) using _msprime_ and carried out principal components using common and rare variants. The steps are as follows:

1. Simulate genotypes for a larger genome (200Mb) under each demographic model.

2. Convert to PLINK format and split into training, testing, and sibling sets.

3. Carry out PCA on genotypes for common and rare variants in the training set.

The scripts for these analyses can be found in /simulating_genotypes/grid and /simulating_genotypes/ukb directories. An example pipeline is shown below for the `recent' structure demographic model.

`bash popstructure/simulating_genotypes/grid/t100/generate_genos_gridt100_wrapper.sh`


  #!/bin/bash

  chr=${1}

  python generate_genos_grid.py \
   --sample_size 750 \
   --chr ${chr} \
   --outpre genotypes/genos_gridt100_l1e7_ss750_m0.05 \
   --migrate 0.05

  #step 1. save header to a separate file
  cat genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.vcf | head -n6 > genotypes/header_${chr}.txt

  #step 2: use awk to replace the ref/alt alleles with A/T, then concatenate with header and then bgzip
  #also, add ID column to each variant
  cat genotypes/header_${chr}.txt <(cat genotypes/genos_gridt100_l1e7_ss750_m${m}_chr${chr}.vcf | awk -v OFS="\t" 'NR>6 {$3=$1"_"$2"_A_T";
  $4="A"; $5="T"; print ;}') | bgzip > genotypes/genos_gridt100_l1e7_ss750_m${m}_chr${chr}.ids.vcf.gz

  #Index the vcf file
  bcftools index genotypes/genos_gridt100_l1e7_ss750_m${m}_chr${chr}.ids.vcf.gz
