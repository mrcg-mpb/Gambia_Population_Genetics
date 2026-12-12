vcftools --gvcf merged.vcf.gz --plink --out myplink
plink --noweb --file data_in --indep-pairwise 50 5 0.2 --out data_out
plink --file myplink --extract plink.prune.in --make-bed --out pruneddata
plink --bfile pruneddata --recode vcf --out vcf_pruned
plink --bfile pruneddata --freq --missing --out pruneddata_stats
plink --bfile pruneddata --pca 10 --out pca_pruned


