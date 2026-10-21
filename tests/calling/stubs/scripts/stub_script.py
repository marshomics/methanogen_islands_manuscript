#!/usr/bin/env python3
"""Test stub of a pipeline script (tests/calling), installed under the real script's name in a temporary copy
of the repository so run_pipeline.sh can be tested without the other leaves' code.

--help lists every contract section 7 option (and the interface options of the returned leaves) except those in
STUB_HELP_DROP (comma-separated); such dropped
options are also rejected at run time (exit 2), like a script that predates the contract. Each call is appended
to $STUB_LOG (name TAB cwd TAB args joined by \\x1f). STUB_RC_<name> (name without extension, '-' -> '_') sets
the exit status; 3 prints a NOT_APPLICABLE line. Outputs named on the command line are created.
"""
import os
import sys

NAME = os.path.basename(sys.argv[0])
KEY = NAME.rsplit(".", 1)[0].replace("-", "_")
CONTRACT = ["--genome-table", "--domain", "--families", "--group-cols", "--allow-missing-metadata", "--genome-list",
            "--assembly-info", "--design", "--env-cols", "--threads", "--jobs", "--metadata", "--species-col",
            "--island-sequences", "--island-calls", "--island-classification", "--curated-cargo", "--defense-islands-dir"]
drop = [o for o in os.environ.get("STUB_HELP_DROP", "").split(",") if o]
args = sys.argv[1:]
if "--help" in args or "-h" in args:
    print("usage: %s [options]\n\noptions:\n  %s" % (NAME, "\n  ".join(o for o in CONTRACT if o not in drop)))
    sys.exit(0)
if os.environ.get("STUB_LOG"):
    with open(os.environ["STUB_LOG"], "a") as fh:
        fh.write("%s\t%s\t%s\n" % (NAME, os.getcwd(), "\x1f".join(args)))
if os.environ.get("STUB_ENV_LOG"):  # STUB_ENV_KEYS=A,B: name TAB A=value TAB B=value ('<unset>' when absent)
    with open(os.environ["STUB_ENV_LOG"], "a") as fh:
        keys = [k for k in os.environ.get("STUB_ENV_KEYS", "").split(",") if k]
        fh.write("\t".join([NAME] + ["%s=%s" % (k, os.environ.get(k, "<unset>")) for k in keys]) + "\n")
bad = [o for o in args if o in drop]
if bad:
    sys.stderr.write("%s: error: unrecognized arguments: %s\n" % (NAME, " ".join(bad))); sys.exit(2)
rc = int(os.environ.get("STUB_RC_" + KEY, "0"))
if rc == 3:
    print("NOT_APPLICABLE: stub %s has nothing to test" % NAME); sys.exit(3)
if rc:
    print("stub %s failed on purpose" % NAME); sys.exit(rc)


def opt(k):
    return args[args.index(k) + 1] if k in args and args.index(k) + 1 < len(args) else None


def write(path, text):
    if path:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w") as fh:
            fh.write(text)


if NAME == "collect_islands.py":
    outbase, glist = opt("--outbase"), opt("--genome-list")
    gids = []
    if glist:
        for ln in open(glist):
            b = os.path.basename(ln.strip())
            b = b[:-3] if b.endswith(".gz") else b
            gids.append(b.rsplit(".", 1)[0])
    else:    # like the pre-contract collect_islands.py: every per-genome directory on disk
        gids = sorted(d for d in os.listdir(outbase) if not d.startswith("."))
    calls, summ, fasta = ["island_uid\taccession\tcontig\tstart\tend"], ["accession\tstatus\tn_islands"], []
    for g in gids:
        st = os.path.join(outbase, g, "status.tsv")
        kv = dict(l.rstrip("\n").split("\t", 1) for l in open(st)) if os.path.exists(st) else {}
        rows = []
        f = os.path.join(outbase, g, "islesFinal.gff")
        if os.path.exists(f):
            rows = [l.split("\t") for l in open(f) if not l.startswith("#") and len(l.split("\t")) >= 9]
        for i, r in enumerate(rows, 1):
            calls.append("%s|%s|%s|%s\t%s\t%s\t%s\t%s" % (g, r[0], r[3], r[4], g, r[0], r[3], r[4]))
            fasta.append(">%s|%s|%s|%s\nACGT\n" % (g, r[0], r[3], r[4]))
        summ.append("%s\t%s\t%s" % (g, kv.get("outcome", "not_run"), kv.get("n_islands", "")))
    write(opt("--out-table"), "\n".join(calls) + "\n")
    write(opt("--out-summary"), "\n".join(summ) + "\n")
    write(opt("--out-genes"), "island_uid\tgene\n")
    write(opt("--out-replicons"), "accession\tcontig\treplicon_type\n")
    write(opt("--out-missing"), "")
    write(opt("--fasta"), "".join(fasta))
elif NAME == "cluster_islands.py":
    d = opt("--outdir")
    write(os.path.join(d, "island_families.tsv"), "island_uid\tfamily\n")
    write(os.path.join(d, "family_presence_absence.tsv"), "accession\tF1\n")
elif NAME == "classify_and_analyze_islands.py":
    d = opt("--outdir")
    write(os.path.join(d, "island_mge_classification.tsv"), "island_uid\tmge_class\n")
    write(os.path.join(d, "per_genome_class_counts.tsv"), "accession\tphage\n")
elif NAME == "island_replication_arcogs.py":
    d = opt("--outdir")
    write(os.path.join(d, "replication_arcog_hits.tsv"), "accession\tisland_uid\tgene_id\tarCOG\ttier\n")
elif NAME == "island_reblast.py":
    write(opt("--out-status"), "island_uid\tsubject\tstatus\n")
    write(opt("--out-summary"), "island_uid\tn_present\n")
elif opt("--outdir"):
    os.makedirs(opt("--outdir"), exist_ok=True)
print("stub %s done" % NAME)
