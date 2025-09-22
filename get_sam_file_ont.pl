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
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file, 'r=s'=>\$ref_file);
if ($h==1 || $in_file eq "" || $ref_file eq ""){ # If asked for help or did not set up any argument
    print "# Script to get snps of interest
# Arguments :
# -i: fastq file (to be trimmed) - from ONT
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
    &run_cmd("chopper -q 15 --trim-approach trim-by-quality --cutoff 34 -i $in_file | gzip -c > $trimmed_file");
}

my $sam_file=$wdir.$id.".sam";
print "Step 2 - mapping -> $sam_file\n";
if (-e $sam_file){
    print "\t".$sam_file." already here\n";
}
else{
    &run_cmd("minimap2 -ax map-ont --secondary=no $ref_file $trimmed_file -o $sam_file");
}

