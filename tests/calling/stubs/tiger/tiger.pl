#!/usr/bin/env perl
# Test stub of TIGER's tiger.pl (tests/calling). Writes genome.island.merge.gff with STUB_TIGER_ROWS rows
# (default 1; per genome STUB_TIGER_ROWS_FOR="gid:n,..."). A genome listed in STUB_TIGER_NOINT prints TIGER's
# 'No integrases found in genome' and writes nothing; one listed in STUB_FAIL_TIGER exits 2;
# STUB_TIGER_NOGFF=1 exits 0 without output.
use strict; use warnings; use FindBin; use lib $FindBin::Bin; use StubLib;
stub_log("tiger.pl", @ARGV);
my %o; for (my $i = 0; $i < @ARGV; $i++) { if ($ARGV[$i] =~ /^-(fasta|db|cross|circle|nickname|tax|cpu)$/) { $o{$1} = $ARGV[++$i] } }
my $gid = genome_id();
if (gid_listed("STUB_FAIL_TIGER", $gid)) { print STDERR "ERROR: stub tiger failure\n"; exit 2 }
if (gid_listed("STUB_TIGER_NOINT", $gid)) { print "No integrases found in genome\n"; exit 0 }
exit 0 if $ENV{STUB_TIGER_NOGFF};
my @c = contigs($o{fasta} // "genome.fa");
write_rows("genome.island.merge.gff", "TIGER", $c[0], rows_for("STUB_TIGER_ROWS_FOR", $ENV{STUB_TIGER_ROWS} // 1, $gid));
exit 0;
