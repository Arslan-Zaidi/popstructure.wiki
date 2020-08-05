## Introduction

There are slight variations in the GWAS pipeline that depend on:
(a) whether the phenotype is heritable or not,
(b) the model used (e.g. PCA, LMM etc)

I have provided an example below of the pipeline for the fixed-effects GWAS carried out with genotypes simulated under the recent structure model where the phenotype simulated is heritable. The phenotype was simulated 20 times and therefore, the GWAS carried out 20 times.

## Implementation

### Step 1: Simulate heritable phenotype

```
#!/bin/bash

rep=${1} #random iteration of the phenotype - this also serves as the random seed in downstream scripts

echo "simulating heritable phenotypes"

#args: (1) genotype file; (2) file containing deme, latitude, longitude for each individual; (3) output file path

bash popstructure/gwas/grid/tau100/scripts/simphenotype/simphenotype_ge_wrapper.sh \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
iid_train.txt \
phenotypes/ge/pheno_gridt100_ge_s9k.train.${rep}.txt \
${rep}

```

### Step 2: Carry out GWAS on the simulated phenotypes

```
echo "running GWAS on heritable phenotypes"
## genetic phenotypes

#args for gwas.sh:
#1. genotype file
#2. phenotype file
#3. output file prefix
#4. (if correction required) eigenvector file

#1. no correction
bash popstructure/gwas/grid/tau100/scripts/gwas/gwas.sh \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
phenotypes/ge/pheno_gridt100_ge_s9k.train.${rep}.txt \
train/gwas_results/fixed_effects/ge/gwas_gridt100_train.ge.${rep}.pcs0

#2. common pca

bash popstructure/gwas/grid/tau100/scripts/gwas/gwas.sh \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
phenotypes/ge/pheno_gridt100_ge_s9k.train.${rep}.txt \
train/gwas_results/fixed_effects/ge/gwas_gridt100_train.ge.${rep}.cm \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.cm.200k.eigenvec

#3. rare pca
bash popstructure/gwas/grid/tau100/scripts/gwas/gwas.sh \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
phenotypes/ge/pheno_gridt100_ge_s9k.train.${rep}.txt \
train/gwas_results/fixed_effects/ge/gwas_gridt100_train.ge.${rep}.re \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.re.all.eigenvec

#4. both common and rare
bash popstructure/gwas/grid/tau100/scripts/gwas/gwas.sh \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train \
phenotypes/ge/pheno_gridt100_ge_s9k.train.${rep}.txt \
train/gwas_results/fixed_effects/ge/gwas_gridt100_train.ge.${rep}.cmre \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.cmre.eigenvec

echo "Zipping glm results"
gzip -f train/gwas_results/fixed_effects/ge/*.${rep}.*.glm.linear

```
