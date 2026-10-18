#!/usr/bin/env perl
# Test stub of typing.pl (tests/calling): copies the rows of its input to islesFinal.gff (an empty input gives
# an empty file, like the patched typing.pl). STUB_FAIL_TYPING=1 exits 1; STUB_TYPING_DROP=1 drops the last row.
use strict; use warnings; use FindBin; use lib $FindBin::Bin; use StubLib;
stub_log("typing.pl", @ARGV);
exit 1 if $ENV{STUB_FAIL_TYPING};
my @rows = read_rows($ARGV[0]);
pop @rows if $ENV{STUB_TYPING_DROP} && @rows;
open my $fh, ">", "islesFinal.gff" or die; print $fh @rows; close $fh;
exit 0;
