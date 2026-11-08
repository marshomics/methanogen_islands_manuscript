#!/usr/bin/env perl
# Test stub of resolve3.pl (tests/calling): resolve3.pl MODE LOGIC PREFIX TIGER_FILE ISLANDER_FILE; writes
# resolve3.gff with every TIGER and Islander row. STUB_FAIL_RESOLVE=1 exits 1; STUB_RESOLVE_STRIP_SUFFIX=1 drops a
# trailing .N from every ID, as resolve3.pl rebuilds IDs from TIGER's short name (patch 16 tests);
# STUB_RESOLVE_UNPLACED=1 adds an Inferred row without a sequence name, as for GCA_030607735.1 (patch 17 tests).
use strict; use warnings; use FindBin; use lib $FindBin::Bin; use StubLib;
stub_log("resolve3.pl", @ARGV);
exit 1 if $ENV{STUB_FAIL_RESOLVE};
die "Usage: resolve3.pl mode logic prefix TIGER_file ISLANDER_file\n" unless @ARGV == 5;
my @rows = (read_rows($ARGV[3]), read_rows($ARGV[4]));
if ($ENV{STUB_RESOLVE_STRIP_SUFFIX}) { s/(\tID=[^;]*?)\.\d+;/$1;/ for @rows }
push @rows, join("\t", "", "Inferred", "island", 6534, 8283, "0.427", "-", "0", "ID=Inferred_1;coord=/8283-6534;compose=simple;len=1750;") . "\n"
  if $ENV{STUB_RESOLVE_UNPLACED};
open my $fh, ">", "resolve3.gff" or die; print $fh @rows; close $fh;
exit 0;
