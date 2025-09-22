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
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file, 'b=s'=>\$bed_file, 'r=s'=>\$ref_file);
if ($h==1 || $in_file eq "" || $bed_file eq "" || $ref_file eq ""){ # If asked for help or did not set up any argument
    print "# Script to get snps of interest
# Arguments :
# -i: fastq file (to be trimmed) - from ONT
# -b: bed regions of interest
# -r: fasta file of the reference genome
";
    die "\n";
}

my $wdir="wdir/";
$in_file=~/.*?([^\/]+)\.fastq\.gz/;
my $id=$1;
print "Working with $in_file - $id\n";

my $trimmed_file=$wdir.$id."-trimmed.fastq.gz";
print "Step 1 - trimming -> $trimmed_file\n";
if (-e $trimmed_file){
    print "\t".$trimmed_file." already here\n";
}
else{
    &run_cmd("chopper -q 15 --trim 34 -i $in_file | gzip -c > $trimmed_file");
}

my $sam_file=$wdir.$id.".sam";
print "Step 2 - mapping -> $sam_file\n";
if (-e $sam_file){
    print "\t".$sam_file." already here\n";
}
else{
    &run_cmd("minimap2 -ax map-ont --secondary=no $ref_file $trimmed_file -o $sam_file");
}


## Moving to another wdir for the actual mapping
my $wdir="results/".$id."_mapping_to_ref_minimap/";
print "Step 3 - loading regions of interest -> $wdir\n";
if (!(-d $wdir)){&run_cmd("mkdir $wdir");}
my %ref;
print "\t loading $bed_file\n";
open my $tsv,"<",$bed_file;
while(<$tsv>){
    chomp($_);
    my @tab=split("\t",$_);
    $ref{$tab[0]}{"start"}=$tab[1];
    $ref{$tab[0]}{"end"}=$tab[2];
    $ref{$tab[0]}{"length"}=$tab[2]-$tab[1]+1;
}
close $tsv;
print "\t loading $ref_file\n";
my $seq_ref="";
open my $fna,"<",$ref_file;
while(<$fna>){
    chomp($_);
    if ($_=~/^>/){}
    else{$seq_ref.=$_;}
}
close $fna;

foreach my $region (sort keys %ref){
    print ".. Processing $region\n";
    my $out_sam=$wdir.$id."_".$region.".sam";
    my $out_fasta=$wdir.$id."_".$region."_ref.fasta";
    my $out_aligned=$wdir.$id."_".$region."_aligned.fasta";
    my $out_snp=$wdir.$id."_".$region."_snp.csv";
    my $out_summary=$wdir.$id."_".$region."_snp_summary.csv";
    print "\tfiltering sam file -> $out_sam\n";
    if (!(-e $out_sam)){
        &filter_sam($sam_file,$out_sam,$ref{$region}{"start"},$ref{$region}{"end"});
    }
    print "\tpreparing the ref fasta -> $out_fasta\n";
    if (!(-e $out_fasta)){
        open my $s1,">",$out_fasta;
        print $s1 ">".$region."\n";
        print $s1 substr($seq_ref,$ref{$region}{"start"}-1,$ref{$region}{"length"})."\n"; ## Note: -1 because Perl counts from 0
        close $s1;
    }
    print "\texporting an aligned fasta -> $out_aligned\n";
    if (!(-e $out_aligned)){
        &run_cmd("gofasta sam toMultiAlign -s $out_sam --start ".$ref{$region}{"start"}." --end ".$ref{$region}{"end"}." -o $out_aligned");
    }
    print "\t calcaluting snps -> $out_snp\n";
    if (!(-e $out_snp)){
        &run_cmd("gofasta snps -r $out_fasta -q $out_aligned -o $out_snp");
    }
    print "\t calcaluting snps summary -> $out_summary\n";
    if (!(-e $out_summary)){
        &run_cmd("gofasta snps -r $out_fasta -q $out_aligned -o $out_summary --aggregate");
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
        if ($tab[1]==0){}
        elsif($tab[1]==16){
            # $tab[9]=&revcomp($tab[9]);
            # next;
        }
        else{
            print "flag is $tab[1], we avoid\n";
            # <STDIN>;
            next;
        }
        my $len=length($tab[9]);
        my $start=$tab[3];
        print "$read - $start - $len\n";
        if ($start>$ref_start){
            print "\t starts after start, we avoid\n";
        }
        else{
            my $last=$start+$len;
            if ($last<$ref_end){
                print "\t ends before end, we avoid\n";
            }
            else{
                print "\t full overlap, we keep\n";
                print $s1 $_."\n";
            }
        }
        # <STDIN>;
    }
    close $sam;
    close $s1;
}