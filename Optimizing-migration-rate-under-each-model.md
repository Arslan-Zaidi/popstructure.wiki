## Overview

Our goal was to simulate genetic data in a population where the degree of genetic structure is similar to that of the UKB. To accomplish this, we used a stepping stone migration model and ran the simulations under a range of the migration parameter. For each value of the parameter, we measured Fst and genomic inflation (on birthplace) and tried to get it as close as possible to their values observed in the UK Biobank.

The scripts for this analysis can be found under /optimize_migration_rate/grid and /optimize_migration_rate/complex.