# Current processing of long-read and short-read sequencing of barcoded lambda phage genomes
Overall idea is to use short reads to identify the position of potential SNPs, and then use long-read to connect individual barcodes to individual alleles at these SNP positions.  
Dependencies are handled with pixi, but overall include relatively standard read and mapping softwares:
- fastp
- samtools, bcftools
- bbmap
- minimap
- pysam  

We expect the reference genome NC_001416.1 to be available in a file called PROKKA_01012024.fna

## Step 1 - from short-read sequencing, prepare a list of SNP
This is a small Perl script that justs chain some bash calls (read trimming, then mapping with minimap2 and variant calling with bcftool, and mapping with bbmap and variant calling with bbtools callvariants).  
```
$ pixi run snp_from_short -i reads/7328_batch/7328_001_S96_R1_001.fastq.gz -r PROKKA_01012024.fna
$ for f in reads/7247_batch/7247_Illumina/*R1_001.fastq.gz; do
    echo $f
    pixi run snp_from_short -i $f -r PROKKA_01012024.fna
done
```  

Once this is done, we can prepare a table of all positions where we have what looks like a SNP in at least 1 of the samples (excluding the barcode region). Again using a simple Perl script.  
```
$ pixi run summarize_short_snps
```


## Step 2 - get a sam file for each ONT (sub-)library
This is another small Perl script that simply run some basic QC / trimming on ONT reads then map against the same reference as above.  
```
$ for f in reads/6343_Nanopore/fastq_pass/*/*.fastq.gz; do
    echo $f
    pixi run map_ont -i $f -r PROKKA_01012024.fna
done
$ for f in reads/7247_batch/7247_Nanopore/fastq_pass/*/*.fastq.gz; do
    echo $f
    pixi run map_ont -i $f -r PROKKA_01012024.fna
done
```  
Note: I call it sub-library because each library seems to have ~ 6 fastq files, and for now we process them separately.  

## Step 3 - connect barcodes to alleles for each ONT (sub-)library
Once this is done, we can put all this together and get tables showing allele frequency for each barcode and each snp, still by fastq for now, then we aggregate it all. Because this process is a bit more involved, this is a python script ("link_barcode_to_snp.py"). This uses a file "barcode_location.tsv" that indicates where we expect the barcode and the flanking sequences (to be able to extract barcodes from noisy ONT reads), as well as a file "list_snp.tsv" that was generated above (based on the short read mapping).    
```
$ for f in wdir/*pass*.sam; do
    echo $f
    pixi run barcode_to_snp -i $f -b barcode_location.tsv -s list_snps.tsv -o results/barcode_to_snp_ont/
done
```  
Note that this part is not really optimized in any way, because we don't anticipate having to run this too often. But if needed, there are probably ways to make it much quicker.  

## Step 4 - compiling all the allele calls in a single table
This is back to a simple Perl script to merge all the calls made, and get a clean "allele frequency per barcode and per sample" table
```
$ pixi run compile_alleles
``` 
One limitation right now is that this step and the previous one (I think ?) only outputs single nucleotides as alleles (i.e. substitution). We may need to modify it to also consider indels one day.  
