## Introduction

This page demonstrates how linear mixed model (LMM) based GWAS were carried out. For illustration, the code just shows how this was done for genotypes simulated under the recent structure demographic model.

## Implementation

### Step 1: Construct genome-wide GRM

This is first done with variants from all chromosomes (either common or rare)

```
#bin/bash

freq=${1} # environmental variable indicating indicating whether common (cm.200k) or rare (re.all) variants should be used.

gcta_b \
--pfile genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps \
--extract genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${freq}.snplist
--make-grm \
--out train/genotypes/grms/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${freq}

```

### Step 2: Generate GRMs for each chromosome.

This will be important for the LOCO (leave one chromosome out) step.

```
chr=${2} # chromosome for which the GRM should be constructed

gcta_b \
--pfile genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps \
--extract grms/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.rmdup.train.${freq}.snplist  \
--make-grm \
--out grms/grm_gridt100_l1e7_ss750_m0.05_chr${chr}.rmdup.train.${freq}

```

### Step 3: Run GCTA-LOCO.

During this step, the chromosome-specific GRM is 'subtracted' from the genome-wide GRM to omit the contribution of that chromosome in the mixed model.

```

phenotype=${3} # path to phenotype file
pheno_ix=${4} # index of phenotype column (e.g 1 for smooth, 2 for sharp)
out=${5} # output prefix

gcta_b --bfile train/genotypes/beds/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.snps.all \
--mlma \
--grm train/genotypes/grms/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${freq} \
--pheno ${phenotype} \
--threads 12 \
--chr ${chr} \
--out ${out} \
--mpheno ${pheno_ix} \
--qcovar train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${freq}.eigenvec \
--mlma-subtract-grm train/genotypes/grms/grm_gridt100_l1e7_ss750_m0.05_chr${chr}.rmdup.train.${freq}

```
