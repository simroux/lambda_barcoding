#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
my $h=0;
# my $out_dir_root="Results/";
GetOptions ('help' => \$h, 'h' => \$h); # , 'i=s'=>\$in_file, 'r=s'=>\$out_dir_root);
if ($h==1 || $ARGV[0] eq ""){ # If asked for help or did not set up any argument
    print "# Script to get a single table listing alleles of interest per barcode per sample (across libraries)
# Arguments :
# none
";
    die "\n";
}

my $out_file="results/all_alleles_to_barcodes_counts.tsv";

my %store;
my %header;
my %check_barcode;
foreach my $in_file (<results/barcode_to_snp_ont/*.tsv>){
    $in_file=~/.*\/(\d+_\d+)[^\/]+\.tsv/;
    my $sample_id=$1;
    print "reading $in_file - $sample_id\n";
    # <STDIN>;
    %header=();
    open my $tsv,"<",$in_file;
    while(<$tsv>){
        chomp($_);
        my @tab=split("\t",$_);
        if ($tab[0] eq "snp_coord"){
            for (my $i=0;$i<=$#tab;$i++){
                $header{$i}=$tab[$i];
            }
        }
        else{
            for (my $i=2;$i<=$#tab;$i++){
                $store{$sample_id}{$tab[0]}{$tab[1]}{$header{$i}}+=$tab[$i];
                $check_barcode{$sample_id}{$tab[1]}=1;
            }
        }
    }
    close $tsv;
}

print "writing $out_file\n";
my $n=0;
my $line="";
open my $s1,">",$out_file;
my @list_bases=("A","T","C","G");
print $s1 "sample\tsnp_coord\tbarcode\t".join("\t",@list_bases)."\n";
foreach my $sample_id (sort keys %store){
    my @list_barcodes=sort keys %{$check_barcode{$sample_id}};
    foreach my $snp_c (sort {$a <=> $b} keys %{$store{$sample_id}}){
        foreach my $barcode (@list_barcodes){
            $line=$sample_id."\t".$snp_c."\t".$barcode;
            $n=0;
            foreach my $base (@list_bases){
                if (defined($store{$sample_id}{$snp_c}{$barcode}{$base})){$line.="\t".$store{$sample_id}{$snp_c}{$barcode}{$base};$n++;}
                else{$line.="\t0";}
            }
            if ($n>0){
                print $s1 $line."\n";
            }
        }
    }
}
close $s1;