#!/bin/bash
#########################################################################
#                  Updating QC rsids for only Gambians                       
#########################################################################
# extract the gambia population from the intersect_full.vcf.gz

bcftools view -S gambia_sample_ids.txt -Oz -o intersect_full_gambia.vcf.gz intersect_full.vcf.gz
bcftools index -t intersect_full_gambia.vcf.gz

# convert to plink format
plink --vcf intersect_full_gambia.vcf.gz --make-bed --out intersect_full_gambia_plink

cut -f1,4 intersect_full_gambia_plink.bim | sed 's/\t/:/g' > intersect_full_gambia_plink_pos.txt
cut -f2 intersect_full_gambia_plink.bim > intersect_full_gambia_plink_ids.txt
paste intersect_full_gambia_plink_pos.txt intersect_full_gambia_plink_ids.txt > update_ids.txt 

bcftools annotate \
  -x ID \
  -Oz \
  -o intersect_full_gambia.noID.vcf.gz \
  intersect_full_gambia.vcf.gz

tabix -p vcf intersect_full_gambia.noID.vcf.gz

# convert to plink format --set-missing-var-ids worked with snp id changed 1:xxxxxx
plink \
  --vcf intersect_full_gambia.noID.vcf.gz \
  --set-missing-var-ids @:# \ 
  --double-id \
  --make-bed \
  --out intersect_full_gambia_pos

plink -bfile intersect_full_gambia_pos --freq --out intersect_full_gambia_pos

perl HRC-1000G-check-bim.pl \
    -b intersect_full_gambia_pos.bim \
    -f intersect_full_gambia_pos.frq \
    -r /mnt/nas2/mdibbasey/1000GP_Phase3_combined.legend.gz \
    -g \
    -n \
    -p "AFR"

bash run-plink.sh
# the analysis generated intersect_full_gambia_pos-updated as the updated files matched with 1000G cordinates and strand, ready for downstream analysis
# the fst_estimation.sh script


 #########################################################################
#                      	Perform QCs                        
 #########################################################################

# perform qcs and prunning
# QC1: Basic filters
plink --bfile intersect_full_gambia_pos-updated \
       --mind 0.1 \
       --geno 0.1 \
       --hwe 1e-6 \
       --maf 0.01 \
       --make-bed \
       --out intersect_full_gambia_pos-updated_qc1

# QC2: Heterozygosity & relatedness
# remove individuals based on het and ibc results manually and generate a new fam file

# heterozygozity and missigness 
plink --bfile intersect_full_gambia_pos-updated_qc1 \
    --het \
    --out heterozygosity # generated the heterozygocity.het to decide which sample to remove

# 80 individuals were removed after heterozygozity estimation remaining with 4156 indviduals
plink \
  --bfile intersect_full_gambia_pos-updated_qc1 \
  --remove heterozygosity_outliers.txt \
  --make-bed \
  --out intersect_full_gambia_pos-updated_qc2

# no missing genotype found in the samples
plink --bfile intersect_full_gambia_pos-updated_qc1 \
      --missing --out missingness
# 204 ind were excluded from the analysis given a total remaining of 3953
plink2 --bfile intersect_full_gambia_pos-updated_qc2 \
    --king-cutoff 0.0884 \
    --make-bed \
    --out intersect_full_gambia_pos-updated_qc3_plink2

# 301 were excluded by the analysis given a total remaing og 3855
plink --bfile intersect_full_gambia_pos-updated_qc2 \
    --rel-cutoff 0.125 \
    --make-bed \
    --out intersect_full_gambia_pos-updated_qc3


# Prune for FST (50kb windows, r²<0.2 - Gambia optimized)
plink --bfile intersect_full_gambia_pos-updated_qc3 \
    --indep-pairwise 5 50 0.2 \
    --make-bed \
    --out intersect_full_gambia_pos-updated_qced_prunned
# the prunning result should be in the prnning log. 114333 markers left after prunning, 952128 removed from 1066461
# extract the prunned snps from the qced data

# Extract independent SNPs
plink --bfile intersect_full_gambia_pos-updated_qc3 \
    --extract intersect_full_gambia_pos-updated_qced_prunned.prune.in \
    --recode vcf \
    --make-bed \
    --out intersect_full_gambia_fst_pruned

plink --vcf intersect_full_fst_pruned.vcf \
    --within pops.txt \
    --keep pops.txt \
    --fst \
#    --out intersect_full_fst_results


plink \
   --bfile intersect_full_gambia_pos-updated_qced_prunned \
   --freq \
   --within ethnic.ids.txt \
   --out fst_results

--keep ethnic.ids.txt


 #########################################################################
#    Perform Pairwise FST Estimation using Smartpca hudson with only Gambian pops                   
 #########################################################################
# smartpca-hudson pairwise fast
# run a smartpca analysis (PCA) using EIGENSOFT
#!/bin/bash
smartpca -p par.smartpca > smartpca.log
# The parameter file (par.smartpca) contain the following lines:
# genotypename: intersect_full_fst_pruned.bed
# snpname: intersect_full_fst_pruned.bim
#indivname: intersect_full_fst_pruned.fam
#evecoutname: smartpca.evec
#evaloutname: smartpca.eval
#numoutevec: 10
#altnormstyle: NO
#lsqproject: YES
#outliermode: YES
#outlieriter: 10
#outliertune: 6
#maxmissing: 0.1
#fstonly: YES
# After running, review smartpca_output.log for results and any potential issues.
# The resulting smartpca.evec file will contain the principal components for each individual.
# The smartpca.eval file will contain the eigenvalues corresponding to each principal component.
# You can visualize the PCA results using R or Python for further interpretation.
# finishing smartpca analysis
echo "smartpca analysis completed"

genotypename: gambia.eigenstratgeno
snpname:      gambia.snp
indivname:    gambia.ind

evecoutname: smartpca.evec
evaloutname: smartpca.eval

altnormstyle: NO
familynames: NO
numchrom: 22


# for pca eigen value
genotypename: gambia.eigenstratgeno
snpname:      gambia.snp
indivname:    gambia.ind

evecoutname:  smartpca.evec
evaloutname:  smartpca.eval

numoutevec:   10
altnormstyle: NO
familynames:  NO
numchrom:     22

lsqproject:   YES
outliermode:  YES
outlieriter:  10
outliertune:  6
maxmissing:   0.1
ldregress


 #########################################################################
# Perform Pairwise FST Estimation using Smartpca hudson with global population                       
 #########################################################################



# merged the 1KGP with the study data
for chr in {1..22}: do
    bcftools concat ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz --Oz -o merged_1KGP.vcf.gz
    bcftools index -p tabix merged_1KGP_phased.vcf.gz
    plink --vcf merged_1KGP_phased.vcf.gz --make-bed merged_1KGP_phased
done


# FST estimation between fula 1 and fula 2 populations
plink --vcf fula_fula_vcf.gz --make-bed --out fula1_fula2
plink --bfile fula1_fula2 --fst --out fula1_fula2_fst_results --within fula1_fula2_within.txt
