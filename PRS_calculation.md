## Introduction

The polygenic score calculation involves two main steps: (1) pick significant SNPs from GWAS results, and (2) use the significant hits to calculate polygenic scores.

My implementation is a bit messy in that I wrote different scripts for GWAS using PCA-based correction, mixed models, and siblings as the output format was different in each case. In principle, I could standardize the output and use the same set of scripts. The basic calculation/machinery is the same though. Below, I'm illustrating how this was done for the PCA-based GWAS.

## Implementation

The wrapper script used was: `popstructure/gwas/prs_wrapper.sh` which calls a different script `popstructure/gwas/scripts/prs/cal_prs.sh` for each phenotype and each random iteration of the causal variants.

```
rep=${1} #which set of causal variants were used to generate the phenotype

#smooth phenotype
bash scripts/prs/cal_prs.sh smooth ${rep}

#sharp phenotype
bash scripts/prs/cal_prs.sh sharp ${rep}

```

The cal_prs.sh carries out the following steps:

## Step 1: Pick list of significant hits with which to calculate polygenic scores

We generated three lists of variants for polygenic score calculation:
1) All (known) causal variants
2) Causal variants with p-value < 5e-04
3) Lead SNPs; most significant SNP in each 100Kb window (window around each causal variant) with p-value < 5e-04


```

#!/bin/bash

phenotype=${1} # e.g. smooth or sharp
rep=${2} # iteration of the causal variants

mkdir -p train/betas
mkdir -p test/prs/${phenotype}

echo "picking significant associations"

#Rscript used to find independent hits
#args: (1) file with true genetic effects, (2) file with gwas statistics, (3) output prefix
Rscript scripts/prs/clump.R \
train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${rep}.thinned_100kb.effects \
train/gwas_results/fixed_effects/ge/gwas_gridt100_train.ge.${rep} \
${phenotype} \
train/betas/est_effects.${rep}.${phenotype}

```

This will output one file for each phenotype and iteration of the causal variant set containing results from uncorrected GWAS, common-PCA, and rare-PCA.

## Calculate polygenic score

We used each of the three lists of variants mentioned above to generate polygenic scores in an independent ('test') sample.

```
echo "constructing PRS in test cases"

#all causal variants
plink2 --pfile \
test/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.test \
--score train/betas/est_effects.${rep}.${phenotype}.c.betas cols=dosagesum,scoresums \
--out test/prs/${phenotype}/gridt100_prs_${phenotype}.${rep}.c \
--score-col-nums 3,4,5,6

#causal variants with P<5e-04
plink2 --pfile \
test/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.test \
--score train/betas/est_effects.${rep}.${phenotype}.c.p.betas cols=dosagesum,scoresums \
--out test/prs/${phenotype}/gridt100_prs_${phenotype}.${rep}.c.p \
--score-col-nums 3,4,5,6

#lead SNPs with P<5e-04
plink2 --pfile \
test/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.test \
--score train/betas/est_effects.${rep}.${phenotype}.nc.betas cols=dosagesum,scoresums \
--out test/prs/${phenotype}/gridt100_prs_${phenotype}.${rep}.nc \
--score-col-nums 3,4,5,6

```

## Calculate 'true' genetic values

We calculated the 'true' genetic value of each individual in the test set to get a sense of how biased the PRS was to its expected value.

```

plink2 --pfile test/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.test \
--score train/genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20.rmdup.train.${rep}.thinned_100kb.effects cols=dosagesum,scoresums \
--out test/gvalue/genos_grid_d36_m0.05_s500_t100.rmdup.test.${rep}.gvalue

```
