# in case we need to Quality control
# convert vcf to plink format
plink2 --vcf merged.vcf --make-bed --out output/merged

# Remove samples with call rate <95%
plink2 --pfile dataset --mind 0.05 --make-pgen --out dataset_step1

# Remove variants with call rate <95%
plink2 --pfile dataset_step1 --geno 0.05 --make-pgen --out dataset_step2

# Hardy-Weinberg p < 1e-6 
plink2 --pfile dataset_step2 --hwe 1e-6 midp --make-pgen --out dataset_step3

# Minor allele frequency < 1%
plink2 --pfile dataset_step3 --maf 0.01 --make-pgen --out dataset_step4

# Remove strand ambiguous SNPs (A/T or C/G) – array data only
# Extract ambiguous SNPs list from bim file by using awk
awk '($5=="A" && $6=="T") || ($5=="T" && $6=="A") || ($5=="C" && $6=="G") || ($5=="G" && $6=="C") {print $2}' dataset_step4.bim > ambiguous_snps.txt
plink2 --pfile dataset_step4 --exclude ambiguous_snps.txt --make-pgen --out dataset_step5


# verify sample contamination using verifyBamID will not be performed here as we do not have bam files which comes from sequencing reads
# verifyBamID --vcf merged.vcf --bam sample.bam --out verify_output
# plink will suffice for our purpose here

# check sex discordance
plink2 --pfile dataset_step5 --check-sex --out sexcheck    
cat sexcheck.sexcheck # review sexcheck.sexcheck file for discordant samples
plink2 --pfile dataset_step5 --remove sex_discordant.txt --make-pgen --out dataset_step6 # Remove discordant-sex individuals manually by creating exclude list and running:

# Outlier depth/extreme heterozygosity/missingness (plink2)
plink2 --pfile dataset_step6 --het --out hetstats
plink2 --pfile dataset_step6 --missing --out missingstats
# Review hetstats.het and missingstats.imiss to identify outliers and create exclude list (outlier_samples.txt)     
plink2 --pfile dataset_step6 --remove outlier_samples.txt --make-pgen --out dataset_step7 # Remove outlier samples

# Relatedness filtering wth KING and Plink2
king -b dataset_step7.bed --kinship --prefix king_output
# Review king_output.kin0 to identify related samples (e.g., kinship coefficient > 0.0884 for 2nd degree relatives)
plink2 --pfile dataset_step7 --remove related_samples.txt --make-pgen --out dataset_unrelated_2nddegree

# Create a parallel dataset with threshold 0.1875 (≤4th-degree)
plink2 --pfile dataset_step7 --king-cutoff 0.1875 --make-pgen --out dataset_unrelated_4thdegree

# ld prunning for PCA and admixture analysis
plink2 --pfile dataset_unrelated_2nddegree --indep-pairwise 50 10 0.2 --out pruned_data_2nddegree
plink2 --pfile dataset_unrelated_2nddegree --extract pruned_data_2nddegree.prune.in --make-pgen --out dataset_pruned
# we used the dataset_pruned for PCA and admixture analysis


