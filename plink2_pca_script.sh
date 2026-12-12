#vcftools --gvcf merged.vcf.gz --plink --out myplink
#plink --noweb --file data_in --indep-pairwise 50 5 0.2 --out data_out
#plink --file myplink --extract plink.prune.in --make-bed --out pruneddata
#plink --bfile pruneddata --recode vcf --out vcf_pruned
plink --pfile dataset_unrelated_2nddegree --freq --missing --out pruneddata_stats_2nddegree
plink --pfile dataset_unrelated_2nddegree --pca 10 --out pca_pruned_2nd degree

# plink for 4th degree unrelated individuals
plink2 --pfile dataset_unrelated_4thdegree --freq --missing --out prunneddata_stats_4thdegree
plink2 --pfile dataset_unrelated_4thdegree --pca 10 --out pca_prunned_4thdegree


