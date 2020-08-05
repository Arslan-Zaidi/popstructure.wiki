
## Introduction

Once the migration parameter was optimized for each demographic model, we simulated genotypes for a larger genome (200Mb) for all downstream analyses (e.g. GWAS and polygenic risk calculations) using _msprime_ and carried out principal components using common and rare variants.

## Implementation

The scripts for these analyses can be found in /simulating_genotypes/grid and /simulating_genotypes/ukb directories. An example pipeline is shown below for the `recent' structure demographic model.

### 1. Simulate genotypes for a larger genome (200Mb) under each demographic model.

Script used:
`bash popstructure/simulating_genotypes/grid/tau100/generate_genos_gridt100_wrapper.sh`

details of script

```
#!/bin/bash

chr=${1}

#run msprime and output vcf file
python popstructure/simulating_genotypes/grid/generate_genos_grid.py \
 --sample_size 750 \
 --chr ${chr} \
 --outpre genotypes/genos_gridt100_l1e7_ss750_m0.05 \
 --migrate 0.05

#save header to a separate file
cat genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.vcf | head -n6 > genotypes/header_${chr}.txt

#use awk to replace the ref/alt alleles with A/T, then concatenate with header and then bgzip
#also, add ID column to each variant
cat genotypes/header_${chr}.txt <(cat genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.vcf | awk -v OFS="\t" 'NR>6 {$3=$1"_"$2"_A_T";
$4="A"; $5="T"; print ;}') | bgzip > genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.ids.vcf.gz

#Index the vcf file
bcftools index genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.ids.vcf.gz

```

### Step 2. Convert to PLINK format and split into training, testing, and sibling sets.

script used: `/popstructure/simulating_genotypes/grid/tau100/vcf2plink_t100.sh`

```
#!/bin/bash

echo "merging vcf files"

bcftools concat genotypes/genos_gridt100_l1e7_ss750_m0.05_chr*.ids.vcf.gz \
-o genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.ids.vcf.gz \
-O z

echo "converting to pgen format"
plink2 \
--double-id \
--make-pgen \
--out genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20 \
--vcf genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.ids.vcf.gz

echo "splitting vcf into test and training set"
plink2 \
--keep iid_train.txt \
--make-pgen \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--pfile genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20 \
--rm-dup exclude-all

plink2 \
--keep iid_test.txt \
--make-pgen \
--out test/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.test \
--pfile genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20 \
--rm-dup exclude-all

echo "splitting vcf into sibling set"
plink2 \
--keep iid_sib.txt \
--make-pgen \
--out sibs/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.sib \
--pfile genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20 \
--rm-dup exclude-all

```

### Step 3. Carry out PCA on genotypes for common and rare variants in the training set.

script used: `popstructure/simulating_genotypes/grid/tau100/pca_t100.sh`

```
#!/bin/bash

echo "separating rare and common variants and variant thinning"

#filter rare variants
plink2 \
--mac 2 \
--max-mac 4 \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.re.all \
--pfile train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--write-snplist

#filter common variants
plink2 \
--maf 0.05 \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.cm \
--pfile train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--write-snplist

echo "carrying out common PCA"

plink2 \
--pfile train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--extract train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.cm.snplist \
--thin-count 200000 \
--pca 100 \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.cm.200k

echo "carrying out rare PCA"

plink2 \
--pfile	train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--extract train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.re.all.snplist \
--thin-count 1000000 \
--pca 100 \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.re.1M

echo "calculating allele frequency"

plink2 \
--pfile	train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--mac 1 \
--write-snplist \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps

plink2 \
--pfile train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
--extract train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps \
--freq \
--out train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps.frq

```
