
## Introduction

Our goal was to simulate genetic data in a population where the degree of genetic structure is similar to that of the UKB. To accomplish this, we used a stepping stone migration model and ran the simulations under a range of the migration parameter. For each value of the parameter, we measured Fst and genomic inflation (on birthplace) and tried to get it as close as possible to their values observed in the UK Biobank.

## Implementation

The scripts for this analysis can be found under: `/optimize_migration_rate/grid and /optimize_migration_rate/complex`

The basic steps involved are (shown below for the recent structure demographic model):

### Step 1. Simulate genotypes for 10Mb genome (10 x 1Mb chromosomes) under the specified migration rate. Convert vcf output to PLINK format.

```
migrate=${1}
chr=${3}

#simulate genotypes and output vcf
python popstructure/simulating_genotypes/grid/generate_genos_grid.py \
--sample_size 250 \
--tmove 100 \
--chr 1 \
--length 1000000 \
--migrate ${migrate} \
--outpre genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}

#add variant IDs
cat genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.vcf | head -n6 > genotypes/header.txt

cat genotypes/header.txt <(cat genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.vcf | \
awk -v OFS="\t" 'NR>6 {$3=$1"_"$2"_A_T"; $4="A"; $5="T"; print ;}') | \
gzip > genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.vcf.gz

rm genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.vcf

#convert vcf file to plink format
plink2 \
--vcf genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.vcf.gz \
--make-pgen \
--double-id \
--out genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}

```

### Step 2. Carry out GWAS on latitude and longitude of each individual. The results will be used to estimate genomic inflation.

```
#carry out birthplace GWAS
plink2 \
--mac 1 \
--pfile genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr} \
--glm hide-covar \
--pheno genos_grid_t${tau}_d36_s250.pop \
--out bplace_gwas/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}

```

### Step 3. Estimate mean Fst between demes.

```
#calculate fst across demes using plink
#prune for LD
plink2 \
--pfile genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr} \
--maf 0.05 \
--indep-pairwise 100 10 0.1 \
--write-snplist \
--out genotypes/genos_grid_t${tau}_d36_s250_m${migrate}_chr${chr}.cmpruned

plink2 \
--pfile genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr} \
--extract genotypes/genos_grid_t${tau}_d36_s250_m${migrate}_chr${chr}.cmpruned.prune.in \
--make-bed --out genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.cmpruned.b

#calculate fst using PLINK
plink --bfile genotypes/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.cmpruned.b \
--fst \
--within genos_grid_t${tau}_d36_s250.pop \
--out fst/genos_grid_t${tau}_l1e7_ss250_m${migrate}_chr${chr}.cmpruned.b.fst

```
