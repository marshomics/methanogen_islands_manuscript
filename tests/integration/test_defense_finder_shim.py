"""tests/integration/shims/defense-finder (before side of latent_cargo.sh): adds a worker count to a 'run' call that
sets none, changes nothing else, and logs every call with its exit status."""
import os
import stat
import subprocess

SHIM = os.path.join(os.path.dirname(os.path.abspath(__file__)), "shims", "defense-finder")


def fake_real(tmp_path, rc=0):
    p = tmp_path / "real-defense-finder"
    p.write_text('#!/bin/sh\nprintf "%s\\n" "$*" >> "' + str(tmp_path / "received.txt") + '"\necho real-output\n'
                 f"exit {rc}\n")
    p.chmod(p.stat().st_mode | stat.S_IEXEC)
    return p


def call(tmp_path, args, rc=0):
    env = dict(os.environ, DF_REAL=str(fake_real(tmp_path, rc)), DF_SHIM_WORKERS="3",
               DF_SHIM_LOG=str(tmp_path / "calls.tsv"), DF_SHIM_OUT=str(tmp_path / "df.log"))
    p = subprocess.run(["bash", SHIM] + args, env=env, capture_output=True, text=True)
    received = (tmp_path / "received.txt").read_text().splitlines()[-1]
    calls = (tmp_path / "calls.tsv").read_text().splitlines()
    return p.returncode, received, calls


def test_run_without_worker_count_gets_one(tmp_path):
    rc, received, calls = call(tmp_path, ["run", "-o", "out dir", "island_proteins.faa"])
    assert rc == 0 and received == "run -o out dir island_proteins.faa -w 3"
    assert calls[0] == "arguments\tadded\texit_status" and calls[1] == "run -o out dir island_proteins.faa\t-w 3\t0"
    assert "real-output" in (tmp_path / "df.log").read_text()


def test_explicit_worker_counts_and_other_subcommands_are_untouched(tmp_path):
    for args in (["run", "-w", "2", "p.faa"], ["run", "--workers=5", "p.faa"], ["run", "-w8", "p.faa"], ["version"]):
        rc, received, calls = call(tmp_path, args)
        assert rc == 0 and received == " ".join(args), args
        assert calls[-1] == " ".join(args) + "\t\t0", args


def test_exit_status_is_passed_through_and_logged(tmp_path):
    rc, received, calls = call(tmp_path, ["run", "p.faa"], rc=1)
    assert rc == 1 and received == "run p.faa -w 3" and calls[-1] == "run p.faa\t-w 3\t1"
