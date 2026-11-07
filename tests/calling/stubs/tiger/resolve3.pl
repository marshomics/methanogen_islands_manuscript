#!/usr/bin/env perl
# Test stub of resolve3.pl (tests/calling): resolve3.pl MODE LOGIC PREFIX TIGER_FILE ISLANDER_FILE; writes
# resolve3.gff with every TIGER and Islander row. STUB_FAIL_RESOLVE=1 exits 1; STUB_RESOLVE_STRIP_SUFFIX=1 drops a
# trailing .N from every ID, as resolve3.pl rebuilds IDs from TIGER's short name (patch 16 tests).
use strict; use warnings; use FindBin; use lib $FindBin::Bin; use StubLib;
stub_log("resolve3.pl", @ARGV);
exit 1 if $ENV{STUB_FAIL_RESOLVE};
die "Usage: resolve3.pl mode logic prefix TIGER_file ISLANDER_file\n" unless @ARGV == 5;
my @rows = (read_rows($ARGV[3]), read_rows($ARGV[4]));
if ($ENV{STUB_RESOLVE_STRIP_SUFFIX}) { s/(\tID=[^;]*?)\.\d+;/$1;/ for @rows }
open my $fh, ">", "resolve3.gff" or die; print $fh @rows; close $fh;
exit 0;
