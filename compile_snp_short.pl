#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
my $h=0;
# my $in_file;
# my $out_dir_root="Results/";
GetOptions ('help' => \$h, 'h' => \$h); # , 'i=s'=>\$in_file, 'r=s'=>\$out_dir_root);
if ($h==1 || $ARGV[0] eq ""){ # If asked for help or did not set up any argument
    print "# Script to get a single table of all SNP positions based on short reads
# Arguments :
# toto
";
    die "\n";
}

my $out_file="list_snps.tsv";

my $barcode_file="barcode_location.tsv";
my $b_s;
my $b_e;
open my $tsv,"<",$barcode_file;
while(<$tsv>){
    chomp($_);
    my @tab=split("\t",$_);
    if ($tab[0] eq "5"){$b_s=$tab[1];}
    if ($tab[0] eq "3"){$b_e=$tab[1];}
}
close $tsv;
print "Barcode should be between $b_s and $b_e\n";

my %store;
foreach my $vcf_file (<results/*/*.vcf>){
    print "reading file $vcf_file ... \n";
    open my $tsv,"<",$vcf_file;
    while(<$tsv>){
        chomp($_);
        if ($_=~/^#/){next;}
        my @tab=split("\t",$_);
        if ($tab[1]>=$b_s && $tab[1]<=$b_e){
            print "\t ignoring $tab[1] - it's in the barcode region\n";
        }
        elsif($tab[1] eq "21732"){
            print "\t this is the deletion in 21732, we know about it, so we ignore\n";
        }
        # elsif(length($tab[2])>1 || length($tab[])) ## We take all types of variants for now, but the python script later assumes a substitution. maybe something to improve later ?
        else{
            $store{$tab[0]}{$tab[1]}{$tab[3]}{$tab[4]}=1;
        }
    }
    close $tsv;
}


open my $s1,">",$out_file;
print $s1 "Chromosome\tPosition\tRef\tAlt\n";
foreach my $chrom (sort {$a cmp $b} keys %store){
    foreach my $pos (sort {$a <=> $b} keys %{$store{$chrom}}){
        foreach my $ref (sort {$a cmp $b} keys %{$store{$chrom}{$pos}}){
            my $alt=join("",sort {$a cmp $b} keys %{$store{$chrom}{$pos}{$ref}});
            print $s1 $chrom."\t".$pos."\t".$ref."\t".$alt."\n";
        }
    }
}
close $s1;