#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
use Custom::Utils;
# use Parallel::ForkManager;
my $h=0;
my $sample_id="";
# my $out_dir_root="Results/";
GetOptions ('help' => \$h, 'h' => \$h, 's=s'=>\$sample_id); # , 'i=s'=>\$in_file, 'r=s'=>\$out_dir_root);
if ($h==1 || $sample_id eq ""){ # If asked for help or did not set up any argument
    print "# Script to get a single table of alleles of interest per sample (across libraries)
# Arguments :
# -s: sample id (e.g. 6343_001)
";
    die "\n";
}

my $out_file="test_toto/".$sample_id."_all_counts.tsv";

my %store;
my %header;
my %check_barcode;
foreach my $in_file (<test_toto/$sample_id*.tsv>){
    if ($in_file eq $out_file){next;}
    print "reading $in_file\n";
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
                $store{$tab[0]}{$tab[1]}{$header{$i}}+=$tab[$i];
                $check_barcode{$tab[1]}=1;
            }
        }
    }
    close $tsv;
}

print "writing $out_file\n";
open my $s1,">",$out_file;
my @list_barcodes=sort keys %check_barcode;
my @list_bases=("A","T","C","G");
print $s1 "snp_coord\tbarcode\t".join("\t",@list_bases)."\n";
foreach my $snp_c (sort keys %store){
    foreach my $barcode (@list_barcodes){
        my $line=$snp_c."\t".$barcode;
        foreach my $base (@list_bases){
            if (defined($store{$snp_c}{$barcode}{$base})){$line.="\t".$store{$snp_c}{$barcode}{$base};}
            else{$line.="\t0";}
        }
        print $s1 $line."\n";
    }
}
close $s1;