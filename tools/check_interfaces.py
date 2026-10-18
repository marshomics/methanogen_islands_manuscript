#!/usr/bin/env python3
"""Integration oracle for contract section 7 (driver interface).

    python tools/check_interfaces.py

1. help: every script named in the contract accepts the options the contract assigns to it (its --help text lists
   them); every script that offers a metadata option (--metadata, --meta, --compare, --taxonomy) also offers
   --allow-missing-metadata; run_pipeline.sh -h lists the new driver options.
2. wiring: run_pipeline.sh passes those options at each invocation of the script (on the invocation's logical
   line or through a bash array the invocation expands, e.g. "${CA_OPT[@]}").
Prints INTERFACES_OK when both hold.
"""
import os
import re
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GT = ["compare_groups.py", "classify_and_analyze_islands.py", "defense_islands.py", "adaptive_cargo.py",
      "island_rda.py", "island_betadiv.py", "family_occupancy.py", "island_replication_arcogs.py",
      "island_genome_ecology.py", "island_mge_cooccurrence.py", "island_phylo_signal.py",
      "island_marker_sensitivity.py", "plot_islands.py"]
DOM = ["classify_and_analyze_islands.py", "adaptive_cargo.py", "island_replication_arcogs.py",
       "island_marker_sensitivity.py", "island_genome_ecology.py", "island_mge_cooccurrence.py",
       "island_phylo_signal.py", "plot_islands.py"]
FAM = ["defense_islands.py", "adaptive_cargo.py", "classify_and_analyze_islands.py", "island_replication_arcogs.py",
       "crispr_match.py"]
GRP = ["compare_groups.py", "defense_islands.py", "adaptive_cargo.py", "classify_and_analyze_islands.py",
       "island_betadiv.py", "island_rda.py"]
DRIVER_OPTS = ["--ref-meta", "--gtdb-meta", "--allow-missing-metadata", "--group-cols", "--assembly-info",
               "--tiger-mode", "--reblast-threads", "--rda-env-cols"]
DESIGN = ["island_genome_ecology.py", "island_mge_cooccurrence.py", "island_marker_sensitivity.py", "island_phylo_signal.py"]
WIRED = {"--genome-table": GT, "--domain": DOM, "--group-cols": GRP, "--genome-list": ["collect_islands.py"],
         "--design": DESIGN, "--env-cols": ["island_rda.py"]}  # crispr_match gets --families via run_crispr.sh


def required():
    req = {}
    for opt, scripts in (("--genome-table", GT), ("--domain", DOM), ("--families", FAM), ("--group-cols", GRP),
                         ("--genome-list", ["collect_islands.py"]), ("--assembly-info", ["collect_islands.py"]),
                         ("--design", DESIGN), ("--env-cols", ["island_rda.py"])):
        for s in scripts:
            req.setdefault(s, set()).add(opt)
    return req


def help_text(script):
    p = subprocess.run([sys.executable, os.path.join(REPO, "bin", script), "--help"], capture_output=True, text=True,
                       cwd=REPO, timeout=120)
    return p.returncode, p.stdout + p.stderr


def logical_lines(path):
    out, buf = [], ""
    for line in open(path):
        s = line.rstrip("\n")
        if s.rstrip().endswith("\\"):
            buf += s.rstrip()[:-1] + " "
        else:
            out.append(buf + s)
            buf = ""
    if buf:
        out.append(buf)
    return out


def main():
    errs = []
    for script, opts in sorted(required().items()):
        rc, txt = help_text(script)
        if rc != 0:
            errs.append(f"{script} --help exits {rc}: {txt.strip()[-200:]}")
            continue
        for o in sorted(opts):
            if o not in txt:
                errs.append(f"{script} does not accept {o}")
        if re.search(r"--(metadata|meta|compare|taxonomy)\b", txt) and "--allow-missing-metadata" not in txt:
            errs.append(f"{script} has a metadata option but no --allow-missing-metadata")
    drv = os.path.join(REPO, "run_pipeline.sh")
    p = subprocess.run(["bash", drv, "-h"], capture_output=True, text=True, cwd=REPO, timeout=60)
    for o in DRIVER_OPTS + ["-m"]:
        if o not in p.stdout + p.stderr:
            errs.append(f"run_pipeline.sh -h does not list {o}")
    lines = logical_lines(drv)
    arrays = {}
    for ln in lines:
        for m in re.finditer(r"\b([A-Z_][A-Z0-9_]*)\+?=\((.*?)\)", ln):
            arrays.setdefault(m.group(1), []).append(m.group(2))
    for opt, scripts in WIRED.items():
        for s in scripts:
            inv = [ln for ln in lines if re.search(r"(\$\{?BIN\}?|bin)/" + re.escape(s), ln) and not ln.lstrip().startswith("#")]
            if not inv:
                errs.append(f"run_pipeline.sh never invokes {s}")
                continue
            for ln in inv:
                used = re.findall(r"\$\{([A-Z_][A-Z0-9_]*)\[@\]\}", ln)
                pool = ln + " " + " ".join(" ".join(arrays.get(a, [])) for a in used)
                if opt not in pool:
                    errs.append(f"run_pipeline.sh invokes {s} without {opt}: {ln.strip()[:120]}")
    if errs:
        print(f"INTERFACES: {len(errs)} problem(s)")
        for e in errs:
            print(" -", e)
        sys.exit(1)
    print("INTERFACES_OK")


if __name__ == "__main__":
    main()
