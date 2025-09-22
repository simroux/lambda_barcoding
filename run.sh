conda activate lambda
## Short reads:
# Wild type Lambda at T0
./get_snps_of_interest-illumina.pl -i reads/7328_batch/7328_001_S96_R1_001.fastq.gz -b regions_clean.bed -r PROKKA_01012024.fna
# 7247_004_S285 - iL.T14.D21 
./get_snps_of_interest-illumina.pl -i reads/7247_batch/7247_Illumina/7247_004_S285_R1_001.fastq.gz -b regions_clean.bed -r PROKKA_01012024.fna
# 7247_005_S293 - iL.T14.D25
./get_snps_of_interest-illumina.pl -i reads/7247_batch/7247_Illumina/7247_005_S293_R1_001.fastq.gz -b regions_clean.bed -r PROKKA_01012024.fna 
# 7247_006_S294 - iL.T14.D30
./get_snps_of_interest-illumina.pl -i reads/7247_batch/7247_Illumina/7247_006_S294_R1_001.fastq.gz -b regions_clean.bed -r PROKKA_01012024.fna

### Try some short reads assembly
./get_denovo_assembly.pl -i reads/7328_batch/7328_001_S96_R1_001.fastq.gz


### Long reads
for i in $(ls reads/7247_batch/7247_Nanopore/fastq_pass/*/*.fastq.gz) 
do 
echo $i
./get_snps_of_interest-nanopore.pl -i $i -b regions.bed -r PROKKA_01012024.fna
done
##

### Extract barcodes:
extract_all_barcodes.sh


### Future work
# Extract and store barcode of each read
# Open sam file with pysam, and use the pileup function to get a pysam.PileupColumn for each position, then the base for each read at this position
#### See https://pysam.readthedocs.io/en/latest/api.html
# For each barcode -> get an allele frequency
