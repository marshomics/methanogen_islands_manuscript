#! /usr/bin/perl
use strict; use warnings;
use 5.10.0;
use File::Spec;

my ($nick, $name, %l, %ICE, @ICE, @ICE_list, @other, @HYP, $ICEtot, $otherTot, $HYPtot, $perICE, $perHYP, $perother, $tot, $HYP_ICE, @ICEpfam);
my ($ICEcall) = (0);

die "Usage: perl $0 FastaFile\n" unless @ARGV >= 1;
my $dir = File::Spec->rel2abs($0); $dir =~ s/\/[^\/]+$//;
my $file = $ARGV[0]; 
$file = File::Spec->rel2abs($file);
die unless $file =~ /([^\/]+)\/([^\/]+)$/; ($name, $nick) = ($1, $2); $name =~ s/\.x$//; $nick =~ s/\.fa//;  # meth_islands patch 15: strip only the trailing cross-contig '.x'

mkdir 'protein';
# meth_islands patch 14: db/ICE.hmm holds protein profiles (RepSAv2, the replication protein of actinobacterial ICEs),
# but upstream searched it against the island's nucleotide sequence, so no ICE.hmm domain was ever found. The island
# is now annotated first (tater.pl: prokka genes and proteins, Pfam-A, integrases), ICE.hmm is searched against the
# translated genes (protein/protein.faa), and the hits are merged into the annotation through tater.pl -extraDoms as
# upstream intended: the products of the domain merge are removed and tater.pl runs again, reusing prokka, the Pfam
# search and the IS searches. $ICE_EVALUE is the per-sequence and per-domain E-value cutoff (ICE.hmm has no GA/TC
# cutoffs; dom_to_gff.pl keeps every reported domain, so the cutoff is what decides an ICE.hmm annotation).
my $ICE_EVALUE = '1e-5';
unless (-f "$nick.gff") {system("perl $dir/tater.pl $file") == 0 or die "ERROR: ice.pl: tater.pl failed on $file (status $?)\n"}
die "ERROR: ice.pl: $nick.gff missing after annotating $file\n" unless -f "$nick.gff";
die "ERROR: ice.pl: protein/protein.faa missing after annotating $file\n" unless -f "protein/protein.faa";
my $icedom = "protein/${name}_ICE.domtbl";
if (-s "protein/protein.faa") {
  system("$dir/hmmsearch --noali -E $ICE_EVALUE --domE $ICE_EVALUE --domtblout $icedom $dir/../db/ICE.hmm protein/protein.faa > /dev/null 2>&1") == 0
    or die "ERROR: ice.pl: hmmsearch of ICE.hmm failed on protein/protein.faa of $file (status $?)\n";
  my $check = `tail -n 1 $icedom`; die "ERROR: ice.pl: $icedom incomplete\n" unless $check =~ /^# \[ok\]/;
} else {open my $fh, '>', $icedom or die "ERROR: ice.pl: cannot write $icedom: $!\n"; close $fh}  # no genes, no domains
unlink "$nick.gff", map {"protein/protein.$_"} qw/pfam.gff domains.gff phage xer integrons/;
system("perl $dir/tater.pl -extraDoms $icedom $file") == 0 or die "ERROR: ice.pl: tater.pl -extraDoms failed on $file (status $?)\n";
die "ERROR: ice.pl: $nick.gff missing after merging the ICE.hmm domains of $file\n" unless -f "$nick.gff";

for (`cat $dir/../db/ICEhmm.txt`){chomp; my @g = split "\t"; push @ICE_list, $g[0];}

for (`cat $nick.gff`){
  chomp; 
  next unless /\S+\t\S+\t\S+\t\S+\t\S+\t\S+\t\S+\t\S+/;
  my @f = split "\t";  
  %l = (dna => $f[0], type => $f[2], L => $f[3], R => $f[4], dir => $f[6]);
  while ($f[8] =~ s/^([^=;]+)=([^;]+);//g) {$l{$1} = $2};
  if ($l{pfam1} ~~ \@ICE_list) {push @ICE, $l{ID}; push @ICEpfam, $l{pfam1}}
   elsif ($l{rpt_family}){push @other, $l{rpt_family}}
   elsif ($l{product} and $l{product} eq 'hypothetical protein'){push @HYP, $l{ID}}
   else {push @other, $l{ID}};  
  $ICEtot = scalar @ICE; 
  $otherTot = scalar @other; 
  $HYPtot = scalar @HYP; 
 }

my $len = 0; for (`cat $file`) {next if /^>/; chomp; $len += length $_}
$tot = $ICEtot + $HYPtot + $otherTot;
$tot ||= 1;  # meth_islands patch 10 (CC-37): an island without annotated features is 0 % ICE, not a division by zero
$perICE = sprintf'%.0f',100 * $ICEtot/$tot;
$perother = sprintf'%.0f',100 * $otherTot/$tot;
$perHYP	= sprintf'%.0f',100 * $HYPtot/$tot;
$HYP_ICE = $perICE + $perHYP;

if ($len <= 10000){
  if ($ICEtot >= 7 or $perICE >= 15){$ICEcall = 1}
  elsif ($ICEtot > 2 or $perICE >= 12){$ICEcall=2}
} else {
  if ($ICEtot >= 7 or $perICE >= 15){$ICEcall = 1}
  elsif ($ICEtot > 2){$ICEcall = 2}
  elsif ($perICE > 7) {$ICEcall = 2}
}

open (OUT, "> ICE.txt");
print OUT "#nick\t\%ICE\t\%HYP\t\%other\tICEtot\tHYPtot\totherTot\ttot\tICEpfams\tICEcall\n";
$nick =~ s/.*\///;
print OUT "$name\t$perICE\t$perHYP\t$perother\t$ICEtot\t$HYPtot\t$otherTot\t$tot\t", join(',', @ICEpfam), "\t$ICEcall\n"; 
close (OUT);



