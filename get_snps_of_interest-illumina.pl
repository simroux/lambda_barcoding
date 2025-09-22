#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
my $h=0;
my $in_file="";
my $ref_file="";
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file, 'r=s'=>\$ref_file);
if ($h==1 || $in_file eq "" || $ref_file eq ""){ # If asked for help or did not set up any argument
    print "# Script to get snps of interest
# Arguments :
# -i: fastq file (to be trimmed) - from Illumina - we expect R1 here
# -r: fasta file of the reference genome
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

my $sam_file=$wdir.$id.".sam";
print "Step 2 - mapping -> $sam_file\n";
if (-e $sam_file){
    print "\t".$sam_file." already here\n";
}
else{
    &run_cmd("minimap2 -ax sr --MD -N 20 --secondary=no $ref_file $trimmed_bis -o $sam_file");
}

## Moving to another wdir for the actual mapping
my $wdir="results/".$id."_mapping_to_ref_minimap/";
print "Step 3 - loading regions of interest -> $wdir\n";
if (!(-d $wdir)){&run_cmd("mkdir $wdir");}


my $out_bam=$wdir.$id."_sorted.bam";
print "\tsorting sam file -> $out_bam\n";
if (!(-e $out_bam)){
    &run_cmd("samtools sort -o $out_bam $sam_file");
    &run_cmd("samtools index $out_bam");
}

my $out_variants=$wdir.$id."_variants.vcf";
print "\tcalling variants -> $out_variants\n";
if (!(-e $out_variants)){
    &run_cmd("bcftools mpileup -d 10000 -f $ref_file $out_bam | bcftools call --ploidy 1 -v -m > $out_variants");
}

## Adding a bbmap processing as well
$wdir="wdir/";
my $sam_file=$wdir.$id.".bbmap.sam";
print "Step 2 again - mapping this time with bbmap -> $sam_file\n";
if (-e $sam_file){
    print "\t".$sam_file." already here\n";
}
else{
    &run_cmd("bbmap.sh in=$trimmed_bis ref=$ref_file out=$sam_file");
}

## Moving to another wdir for the actual mapping
my $wdir="results/".$id."_mapping_to_ref_bbmap/";
print "Step 3 - loading regions of interest -> $wdir\n";
if (!(-d $wdir)){&run_cmd("mkdir $wdir");}

my $out_variants=$wdir.$id."_callvariants.vcf";
print "\tcalling variants -> $out_variants\n";
if (!(-e $out_variants)){
    &run_cmd("callvariants.sh in=$sam_file ref=$ref_file vcf=$out_variants rarity=0.05 minallelefraction=0.05");
}


sub run_cmd(){
        my $cmd=$_[0];
        if ($_[1] ne "veryquiet"){print "$cmd\n";}
        if ($_[1] ne "dummy"){
                my $out=`$cmd`;
                if ($_[1] ne "quiet" && $_[1] ne "veryquiet"){
                        if ($_[1] eq "stderr"){print STDERR "$out\n";}
                        else{print "$out\n";}
                }
                return($out);
        }
        else{
                print " ### dummy run\n";
        }
}



sub filter_sam(){
    my $in_sam=$_[0];
    my $out_sam=$_[1];
    my $ref_start=$_[2];
    my $ref_end=$_[3];
    my %seen;
    open my $s1,">",$out_sam;
    open my $sam,"<",$in_sam;
    while(<$sam>){
        chomp($_);
        my @tab=split("\t",$_);
        if ($_=~/^@/){print $s1 $_."\n"; next;}
        my $read=$tab[0];
        if ($tab[2] eq "*"){next;} ## Ignore unmapped
        if ($tab[1] & 2048){
            # print "flag is $tab[1], we avoid\n";
            # <STDIN>;
            next;
        }
        # if ($tab[1]==0){}
        # elsif($tab[1]==16){
            # $tab[9]=&revcomp($tab[9]);
            # next;
        # }
        # else{
            # print "flag is $tab[1], we avoid\n";
            # <STDIN>;
            # next;
        # }
        my $len=length($tab[9]);
        my $start=$tab[3];
        my $last=$start+$len;
        ## We can't have reads overlapping the whole region this time, so we select reads overlapping at least partially
        if ($start>=$ref_start && $start<=$ref_end){
            print "$read - $start - $len\n";
            print "\t full overlap for start, we keep\n";
            print $s1 $_."\n";
        }
        elsif($last>=$ref_start && $last<=$ref_end){
            print "$read - $start - $len\n";
            print "\t full overlap for last, we keep\n";
            print $s1 $_."\n";
        }
        # print "$read - $start - $len\n";
        # if ($start>$ref_start){
        #     # print "\t starts after start, we avoid\n";
        # }
        # else{
        #     my $last=$start+$len;
        #     if ($last<$ref_end){
        #         # print "\t ends before end, we avoid\n";
        #     }
        #     else{
        #         print "$read - $start - $len\n";
        #         print "\t full overlap, we keep\n";
        #         print $s1 $_."\n";
        #     }
        # }
        # <STDIN>;
    }
    close $sam;
    close $s1;
}