#!/usr/bin/env perl
# Test stub of TIGER's islander.pl (tests/calling). Writes islander.gff in the current directory with
# STUB_ISLANDER_ROWS rows (default 0; per genome: STUB_ISLANDER_ROWS_FOR="gid:n,..."). Exits 1 like the
# patched islander.pl when the genome is listed in STUB_FAIL_ISLANDER; STUB_ISLANDER_NOGFF=1 exits 0 without
# writing islander.gff.
use strict; use warnings; use FindBin; use lib $FindBin::Bin; use StubLib;
stub_log("islander.pl", @ARGV);
my $gid = genome_id();
if (gid_listed("STUB_FAIL_ISLANDER", $gid)) {
  print "Command \"perl tater.pl -tax A genome\" failed with error message 512\n"; exit 1;
}
exit 0 if $ENV{STUB_ISLANDER_NOGFF};
my @c = contigs($ARGV[-1]);
write_rows("islander.gff", "Islander", $c[0], rows_for("STUB_ISLANDER_ROWS_FOR", $ENV{STUB_ISLANDER_ROWS} // 0, $gid));
exit 0;
