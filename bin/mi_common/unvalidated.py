"""Guard for standalone helpers that run_pipeline.sh does not call and that were not validated with the 2026 fixes.

These helpers read layouts of another project (island_analysis/...) and the pre-fix vocabulary, and several repeat
defects that the audit fixed in the pipeline's own scripts. They refuse to run unless --unvalidated is given; with it
they run unchanged and print their known issues to stderr. --help is always available.
"""
import sys

FLAG = "--unvalidated"
EXIT_REFUSED = 2
PREAMBLE = ("is not part of run_pipeline.sh and was not validated with the 2026 fixes "
            "(docs/UNVALIDATED_HELPERS.md)")


def guard(script, issues, argv=None):
    """Refuse to run (exit 2) unless FLAG is in argv; with FLAG, remove it and warn. Mutates argv (sys.argv)."""
    argv = sys.argv if argv is None else argv
    listing = "\n".join(f"  - {x}" for x in issues)
    if any(a in ("-h", "--help") for a in argv[1:]):
        return
    if FLAG in argv[1:]:
        while FLAG in argv:
            argv.remove(FLAG)
        sys.stderr.write(f"WARNING: {script} {PREAMBLE}; results are UNVALIDATED. Known issues:\n{listing}\n")
        return
    sys.stderr.write(f"{script}: refusing to run: this helper {PREAMBLE}. Known issues:\n{listing}\n"
                     f"Pass {FLAG} to run it anyway; its results are then not validated.\n")
    sys.exit(EXIT_REFUSED)
