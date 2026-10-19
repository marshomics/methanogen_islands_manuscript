#! /usr/bin/perl
use strict; use warnings;
use 5.10.0;
use File::Spec;

die "Usage: perl $0 Island File\n" unless @ARGV == 1;
my $study = $ARGV[0]; 
my $dir = File::Spec->rel2abs($0); $dir =~ s/\/[^\/]+$//;

# meth_islands patch 10 (CC-37): every typing step is checked. A failed phage/ICE search is an error, never a
# silent fall-through to type 'other'. An input without islands gives an empty islesFinal.gff.
sub Run {my $cmd = shift; my $rc = system $cmd; die "ERROR: typing.pl: '$cmd' failed with status $rc\n" if $rc}
open STUDY, $study or die "ERROR: typing.pl: cannot read $study: $!\n";
my $nStudy = grep {/\S/ and not /^#/} <STUDY>; close STUDY;
if ($nStudy == 0) {
 open OUT, ">islesFinal.gff" or die "ERROR: typing.pl: cannot write islesFinal.gff: $!\n"; close OUT;
 print "typing.pl: no islands in $study; wrote an empty islesFinal.gff\n";
 exit 0;
}
mkdir 'Isles' unless -d 'Isles'; die "ERROR: typing.pl: cannot create Isles/: $!\n" unless -d 'Isles';
Run("perl $dir/gff2fa.pl $study > isles.fa");
Run("perl $dir/splitFa.pl");
Run("perl $dir/makejobs.pl");
Run("bash -e job");  # -e: the job file's last command is a cd, which would mask a failed ice.pl/phage.pl
#system "perl $dir/transposaser.pl $study"; 
#system "perl $dir/selfblast.pl isles.fa > isles.invrep";
Run("cat Isles/*/phage.txt > Isles/phage.txt");
Run("cat Isles/*/ICE.txt > Isles/ICE.txt");

my (%isles, %cats, %phage, %ice, %transposases, %invRep, $topSupp);

#for (`cat transposase.txt`) {chomp; my @f = split "\t"; $transposases{$f[0]} = $f[1]}
#for (`cat isles.invrep`) {my @f = split "\t"; $invRep{$f[0]} = $f[3]-$f[2]+1} 
for (`cat Isles/phage.txt`) {chomp; my @f = split "\t"; $phage{$f[0]} = $f[3]}
for (`cat Isles/ICE.txt`) {chomp; my @f = split "\t"; $ice{$f[0]} = $f[9]}

my (%uniqIsles, %gnmnames);
my (%intfams, @outIsles, $lastgnm);
open OUT, ">islesFinal.gff" or die "ERROR: typing.pl: cannot write islesFinal.gff: $!\n";
for (`cat $study`) {
 my @f = split "\t";
 my %i; while ($f[8] =~ s/^([^=;]+)=([^;]*);//g) {$i{$1} = $2}
 die unless $i{ID} =~ /^([^\.]+)/; my $nick = $1;		
 my ($name, %intcats, $intsum, $int, $longest) = ($i{ID});
 for (split ',', $i{ints}) {
  die unless s/:(\d+)-(\d+)$//;
  my $len = (abs($1-$2)+1)/3;
  $longest = $len unless $longest and $longest > $len;
  if (/Y-Int/) {$intcats{Tyr}++; $int='Tyr'} else {s/\..*//; $intcats{$_}++; $int = $_}
 }
 $i{intLongest} = $longest;
# if (keys %intcats == 1) {
#  my $fam = 'S'; $fam = 'Y' if $intcats{Tyr}; $cats{$i{target}}{$fam} ++;
#   $intfams{$i{ID}} = $int;
# }
# elsif (not $intcats{Tyr}) {$intfams{$i{ID}} = 'Multi-Ser'}
# else {$intfams{$i{ID}} = 'Multi-TyrAndSer'}
# $cats{$i{target}}{ct} ++;
# $i{intsum} = $intfams{$i{ID}};
 $name =~ s/\.\d+$//;
 $name =~ s/^(([^\.]+)\.[^\.]+\.)//;
 my $id = $i{ID};
 $id =~ s/\|//g;
 $id =~ s/\'//g;
 $id =~ s/fa//;
 $id =~ s/\?/trna/;
 $id =~ s/\s+//;
 $id =~ s/\,/x/g;
 $id =~ s/\(/x/g;
 $id =~ s/\)/x/g;
# if ($lastgnm and $lastgnm ne $2) {print OUT join('', @outIsles); @outIsles = ()}
 $lastgnm = $2;
 $uniqIsles{$id} ++;
 if ($uniqIsles{$id} == 2) {for (@outIsles) {last if s/\tID=\Q$id\E;/\tID=$id.1;/}}
 if ($uniqIsles{$id} > 1) {$id .= ".$uniqIsles{$id}"}
 for (qw/target gnm OL OU OR/) {if ($isles{$i{ID}}{$_ . 'new'}) {$i{$_ . 'old'} = $i{$_}; $i{$_} = $isles{$i{ID}}{$_ . 'new'}}}
 $i{dirOnU} = $isles{$i{ID}}{dirOnU} if $isles{$i{ID}}{dirOnU};
 $i{source} = $f[1];
 #$i{tnps} = $transposases{$id};
 #$i{invRep} = ''; $i{invRep} = $invRep{$id} if defined $invRep{$id};
 # meth_islands patch 10 (CC-37): every island must have phage and ICE results
 die "ERROR: typing.pl: no phage.txt result for island $id (each island needs its own Isles/ directory; duplicated island names share one)\n" unless defined $phage{$id};
 die "ERROR: typing.pl: no ICE.txt result for island $id (each island needs its own Isles/ directory; duplicated island names share one)\n" unless defined $ice{$id};
 $i{ice} = ''; $i{ice} = $ice{$id} if defined $ice{$id}; 
 $i{phage} = ''; $i{phage} = $phage{$id} if defined $phage{$id};
 $id = $i{ID};  
 my $stripParenth = $id;
 $stripParenth =~ s/\([^\)]*\)//g;
# $i{target} =~ s/\([^\)]*\)//g;
# $topSupp = $i{supp} unless $topSupp and $topSupp > $i{supp};
 push @outIsles, join("\t", @f[0..7]) . "\tID=$stripParenth;";
 $i{type} = ''; 
   if ($i{phage} eq '1' and $i{ice} eq '1') {$i{type} = 'PhageICE'}
   elsif ($i{phage} eq '1' and $i{ice} eq '2') {$i{type} = 'PhageICE'}
   elsif (($i{phage} eq '2' or $i{phage} eq '3' or $i{phage} eq '4') and ($i{ice} eq '1')){$i{type} = 'ICE1'}
   elsif (($i{phage} eq '2' or $i{phage} eq '3' or $i{phage} eq '4') and ($i{ice} eq '2')){$i{type} = 'ICE2'}
   elsif ($i{phage} eq '1'){$i{type} = 'Phage1'}
   elsif ($i{phage} eq '2' or $i{phage} eq '3'){$i{type} = 'Phage2'}
   elsif ($i{phage} eq '4'){$i{type} = 'PhageFil'}
   elsif ($i{ice} eq '1'){$i{type} = 'ICE1'}
   elsif ($i{ice} eq '2'){$i{type} = 'ICE2'}
   else {$i{type} = 'other'}
 $i{typeok} = $i{type};
 my ($size, $coord) = (0, $i{coord});
 while ($coord =~ s/[^\/]+\/(\d+)-(\d+)//) {
  $size += abs($2-$1)+1;  # meth_islands patch 11 (CC-38): sum all segments (cross / circle islands), not the last one
 }
 if ($i{crossover} and $i{crossover} >= 300) {
  $i{typeok} = 'Reject';
 } elsif ($size < 5000) {
  $i{typeok} = 'Reject';
 } elsif (not $i{ints} =~ /Y-Int|S-Int|S-Core_IS607/) {
  $i{typeok} = 'Reject';
 }
 for (qw/supp intLongest compose coord crossover type phage ice source OLL OLR ORL ORR int_site int_site_type trna_dupe tRNA_len qStart qEnd bit_score
  context contextsum isleLseq unintSeq isleRseq gnm dirOnU OL OU OR division phylum order class family
 genus species org ints deltaside len deltaint foreign housekeep hypoth delta_GC dinuc tandem tandem_power tandem_pos idok typeok gnmok db/) {
 #for (qw/len type supp target intsum crossover phage ice gnm OL OU OR species ints intLongest deltaside deltaint tandem invRep tnps isleLseq unintSeq isleRseq/) {
  if (defined $i{$_}) {$outIsles[-1] .= "$_=$i{$_};"} else {$outIsles[-1] .= "$_=;"}
 }
 $outIsles[-1] .= "\n";
}
#for (@outIsles) {
# /supp=([^;]*)/; 
# my $supp = sprintf("%.2f", 100*$1 /$topSupp) unless $topSupp == 0;
# }
print OUT join('', @outIsles); @outIsles = ();
close OUT or die "ERROR: typing.pl: cannot close islesFinal.gff: $!\n";

#my %sums;
#for (sort {$cats{$b}{ct} <=> $cats{$a}{ct}} keys %cats) {
# my ($r) = ('');
# if (/\|/) {$r = 'Inter-feature'}
# elsif (/\+/) {$r = 'Multi-feature'}
# elsif (/^[A-Z]q*$/) {$r = 'tRNA'}
# elsif (/_r*RNA$/) {$r = 'RNA'}
# elsif (/^CRISPR$/) {$r = 'CRISPR'}
# else {$r = 'Protein'}
# $sums{$r} += $cats{$_}{ct};
# for my $int (qw/Y S/) {$cats{$_}{$int} = 0 unless $cats{$_}{$int}}
#}
#for (sort {$sums{$b} <=> $sums{$a}} keys %sums) {print "$_\t$sums{$_}\n"}
