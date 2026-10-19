# Shadows the real IPC::Run3 when its directory comes first in PERL5LIB (tests/calling, scenario S04): loading
# fails exactly as for a missing module.
die "Can't locate IPC/Run3.pm in \@INC (hidden by tests/calling/stubs/perl_hide)\n";
