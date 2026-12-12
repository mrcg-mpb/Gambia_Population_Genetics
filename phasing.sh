# Phasing QCed prunned data using Beagle for downstream analysis
#¡/bin/bash
module load singularity
module load java
echo "phasing QCed prunned data using Beagle"
# phase the qced prunned dat using Beagle
beagle gt=dataset_unrelated_2nddegree out=phased_2nddegree_unrelated_dataset_pruned nthreads=4
beagle gt=dataset_unrelated_4thdegree out=phased_4thdegree_unrelated_dataset_pruned nthreads=4lea