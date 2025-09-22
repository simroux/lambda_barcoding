#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
use Custom::Utils;
# use Parallel::ForkManager;
my $h=0;
my $in_file="";
my $bed_file="";
my $ref_file="";
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file);
if ($h==1 || $in_file eq ""){ # If asked for help or did not set up any argument
    print "# Script to get snps of interest
# Arguments :
# -i: fastq file (to be trimmed) - from Illumina - we expect R1 here
";
    die "\n";
}

my $wdir="wdir/";

$in_file=~/(.*?)([^\/]+)_R1_001\.fastq\.gz/;
my $folder=$1;
my $id=$2;
print "Working with $in_file - $id\n";

my $in_file_r2=$folder.$id."_R2_001.fastq.gz";

print "R2 file will be $in_file_r2\n";

my $trimmed_file_r1=$wdir.$id."_R1-trimmed.fastq.gz";
my $trimmed_file_r2=$wdir.$id."_R2-trimmed.fastq.gz";
print "Step 1 - trimming -> $trimmed_file_r1\n";
if (-e $trimmed_file_r1){
    print "\t".$trimmed_file_r1." already here\n";
}
else{
    # &run_cmd("trim_galore --paired --nextera $in_file $in_file_r2 -o $wdir --basename $id.trimmed");
    ## Try FastP for auto-detection of adapters and first quality trim
    &run_cmd("fastp --in1 $in_file --in2 $in_file_r2 -q 30 -u 20 --out1 $trimmed_file_r1 --out2 $trimmed_file_r2");
    # -q 30 -u 20 => at least 80% of the bases are Q30 or better
}

my $trimmed_bis=$wdir.$id."_il_trimmed_twice.fastq.gz";
print "Step 1 bis - second trimming just to be sure -> $trimmed_bis\n";
if (-e $trimmed_bis){
    print "\t".$trimmed_bis." already here\n";
}
else{
    &run_cmd("bbduk.sh in1=$trimmed_file_r1 in2=$trimmed_file_r2 out=$trimmed_bis qtrim=r trimq=20 maq=20");
}

## Moving to another wdir for the actual mapping
my $wdir="results/".$id."_de_novo_assembly/";
print "Step 2 - de novo assembly -> $wdir\n";
if (!(-d $wdir)){&run_cmd("mkdir $wdir");}


my $norm_fq=$wdir.$id."_il_normed.fastq.gz";
print "\t normalizing -> $norm_fq\n";
if (-e $norm_fq){
    print "\t".$norm_fq." already here\n";
}
else{
    &run_cmd("bbnorm.sh in=$trimmed_bis out=$norm_fq target=100 min=2 --threads=6 -Xmx5g");
}

my $contig_file=$wdir.$id.".spades_isolate/contigs.fasta";
print "\t assembling -> $contig_file\n";
if (-e $contig_file){
    print "\t".$contig_file." already here\n";
}
else{
    &run_cmd("spades.py --isolate --12 $norm_fq -o ".$wdir.$id.".spades_isolate/ -t 6 -m 5 -k 21,33,55,77,99,121");
}

my $contig_file_filt=$wdir.$id.".spades_isolate/contigs_2k.fasta";
print "\t filtering -> $contig_file_filt\n";
if (-e $contig_file_filt){
    print "\t".$contig_file_filt." already here\n";
}
else{
    &run_cmd("reformat.sh in=$contig_file out=$contig_file_filt minlength=2000");
}

my $genomad_result=$wdir.$id.".spades_isolate/contigs_2k.fasta.genomad/contigs_2k_summary/contigs_2k_virus.fna";
print "\t genomading -> $genomad_result\n";
if (-e $genomad_result){
    print "\t".$genomad_result." already here\n";
}
else{
    &run_cmd("genomad end-to-end $contig_file_filt ".$wdir.$id.".spades_isolate/contigs_2k.fasta.genomad/ /clusterfs/jgi/groups/science/metagen/virus/database/genomad_db_1.7/ --conservative --threads 6");
}


