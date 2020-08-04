## Overview

Our goal was to simulate genetic data in a population where the degree of genetic structure is similar to that of the UKB. To accomplish this, we used a stepping stone migration model and ran the simulations under a range of the migration parameter. For each value of the parameter, we measured Fst and genomic inflation (on birthplace) and tried to get it as close as possible to their values observed in the UK Biobank.

The basic steps involved are, under each demographic model and each value of the migration parameter:

1. Simulate genotypes. 

2. Carry out GWAS on latitude and longitude of each individual and estimate genomic inflation.

3. Estimate mean Fst between demes.

The scripts for this analysis can be found under /optimize_migration_rate/grid and /optimize_migration_rate/complex.
