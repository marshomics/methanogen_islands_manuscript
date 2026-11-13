package StubLib;
# Shared helpers of the TIGER test stubs (tests/calling). The stubs stand in for islander.pl, tiger.pl,
# resolve3.pl and typing.pl so that bin/run_one_genome.sh and run_pipeline.sh can be tested without TIGER's
# tools. Behaviour is set through STUB_* environment variables (see each stub); every call is appended to
# $STUB_LOG as: name TAB cwd TAB args joined by \x1f.
use strict; use warnings; use Cwd qw(getcwd);
use Exporter 'import';
our @EXPORT = qw(stub_log genome_id contigs rows_for gid_listed write_rows read_rows);

sub stub_log {
  my ($name, @args) = @_;
  return unless $ENV{STUB_LOG};
  open my $fh, ">>", $ENV{STUB_LOG} or die "stub: cannot append to $ENV{STUB_LOG}: $!\n";
  print $fh join("\t", $name, getcwd(), join("\x1f", @args)), "\n";
  close $fh;
  if ($ENV{STUB_ENV_LOG}) {   # STUB_ENV_KEYS=A,B: append name TAB A=value TAB B=value ('<unset>' when absent)
    open my $eh, ">>", $ENV{STUB_ENV_LOG} or die "stub: cannot append to $ENV{STUB_ENV_LOG}: $!\n";
    # STUB_ENV_ISDIR=A: also append A.isdir=1|0 (whether the value of A is an existing directory at call time)
    my @isdir = map { "$_.isdir=" . ((defined $ENV{$_} && -d $ENV{$_}) ? 1 : 0) } split /,/, ($ENV{STUB_ENV_ISDIR} // "");
    print $eh join("\t", $name, (map { "$_=" . ($ENV{$_} // "<unset>") } split /,/, ($ENV{STUB_ENV_KEYS} // "")), @isdir), "\n";
    close $eh;
  }
}
sub genome_id {            # per_genome/<gid>/ or per_genome/<gid>/islander/
  my $d = getcwd(); $d =~ s{/islander$}{}; $d =~ s{.*/}{}; return $d;
}
sub contigs {
  my ($fa) = @_; my @c;
  open my $fh, "<", $fa or die "stub: cannot read $fa: $!\n";
  while (<$fh>) { push @c, $1 if /^>(\S+)/ }
  return @c;
}
sub gid_listed {           # gid_listed(VAR, gid): VAR is a comma-separated list of genome ids
  my ($var, $gid) = @_;
  return scalar grep { $_ eq $gid } split /,/, ($ENV{$var} // "");
}
sub rows_for {             # rows_for(VAR, default, gid): VAR = "gidA:2,gidB:0" overrides the default
  my ($var, $default, $gid) = @_;
  for (split /,/, ($ENV{$var} // "")) { my ($g, $n) = split /:/; return $n if defined $n && $g eq $gid }
  return $default;
}
sub write_rows {
  my ($file, $source, $contig, $n) = @_;
  # STUB_TIGER_SUFFIX_IDS=1 (TIGER rows only): IDs TIGER_1, TIGER_1.2, TIGER_1.3, ... with coord attributes, the way
  # TIGER names non-overlapping calls of one target (patch 16 tests); otherwise TIGER_1, TIGER_2, ...
  my $suffix = $ENV{STUB_TIGER_SUFFIX_IDS} && $source eq "TIGER";
  open my $fh, ">", $file or die "stub: cannot write $file: $!\n";
  for my $i (1 .. $n) {
    my ($l, $r) = (10000 * $i, 10000 * $i + 8000);
    my $id = $suffix ? ($i == 1 ? "${source}_1" : "${source}_1.$i") : "${source}_$i";
    my $coord = $suffix ? "coord=$contig/$l-$r;" : "";
    print $fh join("\t", $contig, $source, "island", $l, $r, ".", "+", ".",
                   "ID=$id;${coord}len=8001;"), "\n";
  }
  close $fh;
}
sub read_rows {
  my ($file) = @_; my @r;
  return @r unless defined $file && -f $file;
  open my $fh, "<", $file or die; while (<$fh>) { next if /^#/; my @f = split /\t/; push @r, $_ if @f >= 9 } close $fh;
  return @r;
}
1;
