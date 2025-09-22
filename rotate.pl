#!/usr/bin/env perl
use strict;
use autodie;
use Getopt::Long;
use Cwd;
use Custom::Utils;
# use Parallel::ForkManager;
my $h=0;
my $in_file="";
my $new_start="";
my $tag_rc=0;
GetOptions ('help' => \$h, 'h' => \$h, 'i=s'=>\$in_file, 'c=s'=>\$new_start, 'r'=>\$tag_rc); # , 'i=s'=>\$in_file, 'r=s'=>\$out_dir_root);
if ($h==1 || $in_file eq "" || $new_start eq ""){ # If asked for help or did not set up any argument
    print "# Script to rotate the Lambda genome
# Arguments :
# -i: input file
# -c: new origin
# -r: RT or not (flag)
";
    die "\n";
}

$in_file=~/(.*)\.[^\.]+$/;
my $out_file=$1."_rotate_".$new_start.".fna";
if ($tag_rc==1){
    $out_file=$1."_rotate_".$new_start."_RC.fna";
}
print "$in_file => $out_file\n";

my $tag=0;
my $id_seq;
my $seq;
open my $fna,"<",$in_file;
while(<$fna>){
    chomp($_);
    if ($_=~/>(\S+)/){
        my $id=$1;
        if ($tag==1){
            print "there are multiple sequences in the fasta file, we will only rotate the first one\n";
            last;
        }
        $id_seq=$id;
        $tag=1;
    }
    else{
        $seq.=$_;
    }
}
close $fna;

my $size=length($seq);
my $s_t=$size-$new_start;
my $new_seq=substr($seq,$new_start,$s_t);
$new_seq.=substr($seq,0,$new_start);

if ($tag_rc==1){
    $new_seq=&revcomp($new_seq);
}

open my $s1,">",$out_file;
print $s1 ">".$id_seq."|".$new_start;
if ($tag_rc==1){print $s1 "|RC";}
print $s1 "\n";
print $s1 $new_seq."\n";
close $s1;
	
	
