#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
use Custom::Utils;
my $h=0;
my $in_file="";
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file);
if ($h==1 || $in_file eq ""){ # If asked for help or did not set up any argument
    print "# Script to get barcode from short read, to try
# Arguments :
# -i: sam file from a long read, e.g. ../First_test_June2025/6343_001_PBC63263_pass_6343_1_ace01301_d6097a46_1.sam
";
    die "\n";
}

my $barcode_file="barcode_location.tsv";
my $expected_br_len=20; ## harcoded for now

$in_file=~/.*\/([^\/]+)\.sam/;
my $id=$1;
my $out_file="extracted_barcodes/".$id."_barcodes.tsv";
print $id."\n";


my %ref;
open my $tsv,"<",$barcode_file;
while(<$tsv>){
    chomp($_);
    my @tab=split("\t",$_);
    if ($tab[0] eq "5'"){
        $ref{"5"}{"coord"}=$tab[1];
        my $seq=$tab[2];
        $seq=substr($seq,length($seq)-10,10); ## take the last 10 bp
        $seq=~tr/[a-z]/[A-Z]/;
        $ref{"5"}{"seq"}=$seq;
        print "5' -> ".$ref{"5"}{"coord"}."\t".$ref{"5"}{"seq"}."\n";
    }
    if ($tab[0] eq "3'"){
        $ref{"3"}{"coord"}=$tab[1];
        my $seq=$tab[2];
        $seq=substr($seq,0,10); ## take the first 10 bp
        $seq=~tr/[a-z]/[A-Z]/;
        $ref{"3"}{"seq"}=$seq;
        print "3' -> ".$ref{"3"}{"coord"}."\t".$ref{"3"}{"seq"}."\n";
    }
}
close $tsv;

my $regex="(.*".$ref{"5"}{"seq"}.")([ATCG]{20})(".$ref{"3"}{"seq"}.".*)";
my $regex_upstream="(.*".$ref{"5"}{"seq"}.")([ATCG]{20})(.*)";
my $regex_downstream="(.*)([ATCG]{20})(".$ref{"3"}{"seq"}.".*)";

my %count_summary;
my %count_barcodes;
open my $s1,">",$out_file;
print $s1 "read_id\tbarcode\tmethod\n";
open my $tsv,"<",$in_file;
while(<$tsv>){
    chomp($_);
    if ($_=~/^\@/){next;}
    my @tab=split("\t",$_);
    my $read=$tab[0];
    my $start=$tab[3];
    my $seq=$tab[9];
    my $seq_len=length($seq);
    my $end=$start+$seq_len;
    my $cigar=$tab[5];
    if ($start<=$ref{"5"}{"coord"} && $end>=$ref{"3"}{"coord"}){
        print "Read $tab[0] should overlap the barcode region: $start / $end\n";
        my $br_start_on_read=$ref{"5"}{"coord"}-$start+1;
        if ($seq=~/$regex/){
            print "We found the expected prefix and suffix sequences\n";
            my $prefix=$1;
            my $barcode=$2;
            my $suffix=$3;
            my $length=length($prefix);
            print "We found this barcode at $length when we expected $br_start_on_read\n";
            $count_barcodes{$barcode}++;
            $count_summary{"barcode"}++;
            print $s1 $read."\t".$barcode."\tboth_anchors\n";
        }
        elsif($seq=~/$regex_upstream/){
            print "We found the expected prefix only, that's the best we'll have\n";
            my $prefix=$1;
            my $barcode=$2;
            my $suffix=$3;
            my $length=length($prefix);
            print "We found this barcode at $length when we expected $br_start_on_read\n";
            $count_barcodes{$barcode}++;
            $count_summary{"barcode"}++;
            print $s1 $read."\t".$barcode."\tupstream_only\n";
        }
        elsif($seq=~/$regex_downstream/){
            print "We found the expected suffix only, that's the best we'll have\n";
            my $prefix=$1;
            my $barcode=$2;
            my $suffix=$3;
            my $length=length($prefix);
            print "We found this barcode at $length when we expected $br_start_on_read\n";
            $count_barcodes{$barcode}++;
            $count_summary{"barcode"}++;
            print $s1 $read."\t".$barcode."\tdownstream_only\n";
        }
        else{
            print "We did not find our anchors\n";
            $count_summary{"pblm_pref_or_suf"}++;
            print $s1 $read."\tNA\tno_anchors\n";
        }
        # $br_start_on_read=$br_start_on_read+$tmp{"shift"};
        # my $br_end_on_read=$br_start_on_read+$expected_br_len;
        # my $prefix=substr($seq,0,$br_start_on_read); ## Take the prefix upstream from the barcode
        # if (length($prefix)>10){$prefix=substr($prefix,length($prefix)-10,10);} ## If longer than 10bp, take only the last 10bp
        # my $barcode=substr($seq,$br_start_on_read,20); ## That's where we expect the barcode
        # my $suffix=substr($seq,$br_end_on_read,$seq_len-$br_end_on_read); ## Take the suffix just downstream from the barcode
        # if (length($suffix)>10){$suffix=substr($suffix,0,10);} ## If longer than 10bp, take only the first 10bp
        # print $prefix."\t".$barcode."\t".$suffix."\n";
        # # <STDIN>;
        # my $tag=0; ## verifying that all sequences match expectations
        # ## Checking prefix
        # if (length($prefix)>=10){
        #     if ($prefix eq $ref{"5"}{"seq"}){}
        #     else{
        #         $tag=1;
        #         print "## Pblm with prefix\n";
        #         # <STDIN>;
        #     }
        # }
        # else{
        #     my $tmp=substr($ref{"5"}{"seq"},length($ref{"5"}{"seq"})-length($prefix),length($prefix));
        #     if ($prefix eq $tmp){}
        #     else{
        #         $tag=1;
        #         print "## Pblm with prefix\n";
        #         # <STDIN>;
        #     }
        #     # <STDIN>;
        # }
        # ## Checking suffix
        # if (length($suffix)>=10){
        #     if ($suffix eq $ref{"3"}{"seq"}){}
        #     else{
        #         $tag=1;
        #         print "## Pblm with suffix\n";
        #         # <STDIN>;
        #     }
        # }
        # else{
        #     my $tmp=substr($ref{"3"}{"seq"},0,length($suffix));
        #     if ($suffix eq $tmp){}
        #     else{
        #         $tag=1;
        #         print "## Pblm with suffix\n";
        #         # <STDIN>;
        #     }
        # }
        # if ($tag==1){
        #     print "we don't store barcodes, we are unsure what's happening\n";
        #     $count_summary{"pblm_pref_or_suf"}++;
        # }
        # else{
        #     print "One more for ".$barcode."\n";
        #     $count_barcodes{$barcode}++;
        #     $count_summary{"barcode"}++;
        # }
        # <STDIN>;
    }
    # if ($tab[0] eq "6b57f948-1a44-4823-ba83-3b3fcf0d2e43"){<STDIN>;}
}
close $tsv;
close $s1;

print "#########################\n";
foreach my $barcode (sort {$count_barcodes{$a} <=> $count_barcodes{$b}} keys %count_barcodes){
    print $barcode."\t".$count_barcodes{$barcode}."\n";
}
print "#########################\n";
foreach my $summary (sort {$count_summary{$b} <=> $count_summary{$a}} keys %count_summary){
    print $summary."\t".$count_summary{$summary}."\n";
}