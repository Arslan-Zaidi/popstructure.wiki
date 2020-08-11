## Introduction

For sibling GWAS, I used the the genotypes simulated by _msprime_ under the recent srtucture model, carried out 'matings', and generated haplotypes of a pair of children for each mate pair.

## Implementation

### Step 1: Carry out matings and output mate pairs

script used: popstructure/sib_analysis/grid/wrapper_generate_sib_haplotypes.sh

```
#!/bin/bash

echo "carrying out matings"

# carry out mating using one of the vcf files - not for each file separately
# this is only necessary to get the names of the individuals in the vcf files

#args: (1) vcf file, (2) input iteration, (3) output prefix

for i in {1..4}; do
python popstructure/sib_analysis/grid/mate4sibs.py \
-v genotypes/genos_gridt100_l1e7_ss750_m0.05_chr1.rmdup.sib.vcf.gz \
-i ${i} \
-o mates/genos_gridt100; done


```

### Step 2: Generate sibling haplotypes  

```

chr=${1} # chromosome number
echo "generating sib haplotypes assortatively"

#generate sibling haplotypes based on the matings
#done for each chromosome separately
#args: (1) vcf file, (2) file listing mate pairs, (3) output prefix

python make_sib_haplotypes.py \
-v genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}.rmdup.sib.vcf.gz \
-m mates/genos_gridt100_assort_1_4.sample \
-o genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}_sibs_assort

```

### Step 3: Generate (heritable) phenotypes for siblings

This is done by first calculating the genetic value and then adding structured environmental variation on top. We generated 20 random iterations of the phenotype; one for each set of causal variants.

```
#!/bin/bash

## Generate genetic value
#which set of causal variant do you want to use (1 through 20)
effects_i=${2}

#python script to generate genetic value: generate_gvalue_sib.py
#takes 2 arguments: (1) chromosome number, (2) iteration of causal variant set
 for j in {1..20}; do \
python popstructure/sib_analysis/grid/generate_gvalue_sib.py --chr ${j} --effect_i ${effects_i}; \
echo $j; \
done

#concatenate genetic value across chromosomes
for j in {1..20}; do \
  tail -n+2 -q gvalues/genos_gridt100_l1e7_ss750_m0.05_chr${j}_e${effects_i}_sibs_assort.sscore | awk -v j=$j -v OFS="\t" '{print j,$0}'; \
done

### Add environmental effects to these values
#Rscript generates phenotypes: simphenotype_sibs_ge.R
# takes 3 arguments: (1) file with genetic values for each individual and each chromosome, (2) sample file with individuals' info, (3) output file name, (3) iteration no. for causal variant set

Rscript popstructure/sib_analysis/grid/simphenotype_sibs_ge.R \
gvalues/genos_gridt100_l1e7_ss750_m0.05_chr1_20_e${effects_i}_sibs_assort.sscore \
mates/genos_gridt100_assort_1_4.sample \
phenotypes/genos_gridt100_l1e7_ss750_m0.05_chr1_20_e${effects_i}_sibs_assort.pheno \
${effects_i}

```

### Step 4: Sib-based GWAS

```

npairs=${3}

#python script carries out: GWAS sib_gwas.py
#takes 6 arguments: (1) phenotype file, (2) path to haplotype array, (3) legend file containing SNP info, (4) output prefix, (5) file with individual info and sibling info, (6) no. of sibling pairs

python popstructure/sib_analysis/grid/sib_gwas.py \
--phenotypes phenotypes/genos_gridt100_l1e7_ss750_m0.05_chr20_e${effects_i}_sibs_assort.pheno \
--haplotypes genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}_sibs_assort.haps.npz \
--legend genotypes/genos_gridt100_l1e7_ss750_m0.05_chr${chr}_sibs_assort.legend \
--outpre gwas_results/gwas_gridt100_l1e7_ss750_m0.05_chr${chr}_e${effects_i}_n${npairs}_sibs_assort \
--sample mates/genos_gridt100_assort_1_4.sample \
--npairs ${npairs}

gzip gwas_results/gwas_gridt100_l1e7_ss750_m0.05_chr${chr}_e${effects_i}_n${npairs}_sibs_assort.*.linear

```
