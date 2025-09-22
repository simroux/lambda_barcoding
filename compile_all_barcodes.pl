#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
use Custom::Utils;
# use Parallel::ForkManager;
my $h=0;
# my $in_file;
# my $out_dir_root="Results/";
GetOptions ('help' => \$h, 'h' => \$h); # , 'i=s'=>\$in_file, 'r=s'=>\$out_dir_root);
if ($h==1 || $ARGV[0] eq ""){ # If asked for help or did not set up any argument
    print "# Script to compile all barcodes
# Arguments :
# toto
";
    die "\n";
}

my $sample_list="sample_list.txt";
my %info;
open my $tsv,"<",$sample_list;
while(<$tsv>){
    chomp($_);
    my @tab=split("\t",$_);
    $info{$tab[0]}{"sample"}=$tab[1];
    $info{$tab[0]}{"seq"}=$tab[2];
}
close $tsv;

my %check_samples;
my %store;
foreach my $tsv_file (<extracted_barcodes/*.tsv>){
# foreach my $tsv_file (<extracted_barcodes/7247_002_PBE94906_pass_7247_2_2346f344_f2ddec97_2_barcodes.tsv>){
    $tsv_file=~/.*\/([^\/]+)_barcodes\.tsv/;
    my $id=$1;
    if ($id=~/pass/){
        my @t=split("_",$id);
        $id=$t[0]."_".$t[1];
    }
    print "Reading $tsv_file - $id\n";
    $check_samples{$id}=1;
    open my $tsv,"<",$tsv_file;
    while(<$tsv>){
        chomp($_);
        my @tab=split("\t",$_);
        if ($tab[0] eq "read_id"){next;}
        if ($tab[2] eq "coordinates" || $tab[2] eq "both_anchors"){
            $store{$tab[1]}{$id}++;
        }
        else{
            $store{"no_barcode"}{$id}++;
            # print $_." is a no barcode\n";
        }
    }
    close $tsv;
}

my @list_sample=sort {$info{$a}{"sample"} cmp $info{$b}{"sample"} or $info{$a}{"seq"} cmp $info{$b}{"seq"} or $a cmp $b} keys %check_samples;

my $out_file="All_barcode_counts.csv";
open my $s1,">",$out_file;
my $line="barcode";
foreach my $sample (@list_sample){
    # print $sample."_".$info{$sample}{"sample"}."_".$info{$sample}{"seq"}."\n";
    $line.=",".$sample."_".$info{$sample}{"sample"}."_".$info{$sample}{"seq"};
}
print $s1 "$line\n";
foreach my $barcode (sort keys %store){
    my $line=$barcode;
    foreach my $sample (@list_sample){
        if (defined($store{$barcode}{$sample})){
            $line.=",".$store{$barcode}{$sample};
        }
        else{
            $line.=",0";
        }
    }
    print $s1 $line."\n";
}
close $s1;