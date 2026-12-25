#!/usr/bin/env python3
"""Self-test of the server-safe hadd engine (python/SafeHadd.py) using a FAKE `hadd`.

No ROOT and no real merging. Nothing goes to /tmp: everything lives under
$SAFE_HADD_TEST_BASE (default: tests/audit/_safe_hadd_selftest in this checkout) and is
deleted afterwards. Each test uses -j 2 and small dummy files. The whole suite runs in
about 1-2 minutes.

What is checked:
  * Static: no psutil / process_iter / subprocess.PIPE in the hadd scripts, and
    DO_hadd_Meta.py:strip_meta deduplicates multi-cycle keys via fin.Get(name).
  * A fake hadd that writes 1 MB to stdout AND stderr (well past the 64 KB pipe buffer)
    does not deadlock, and there are never more than 2 hadd processes at once.
  * Children get TMPDIR inside OUT_DIR (never /tmp). Staging dirs are removed on success.
    Inputs are untouched.
  * A failed sub-merge removes any partial output and blocks the final merge. A failed final
    merge leaves the previous output untouched. The exit code is 1.
  * --skip-bad-files passes -k ONLY to sub-merges (never to the final merge), and skipped
    staging inputs are reported in the summary.
  * --skip-copy and --skip-small refuse incomplete/unmarked staging or sub-merges, and
    succeed when completion markers and all files are intact.
  * Concurrent runs on the same -odir are rejected via flock without disturbing run 1.
  * A broken symlink in one dataset fails only that dataset (later datasets still merge),
    and stray .root files not matching <dataset>_*.root are ignored with a warning.
  * SIGTERM to the driver stops and reaps every hadd child.
  * Wrapper _stop_child_group() waits for the entire process group and escalates to SIGKILL
    if a stubborn member ignores SIGTERM after bash exits.
  * The watchdog kills a hadd that makes no I/O progress.
  * -odir overlapping -idir (or on the root filesystem) is refused before anything runs.
  * --dry-run creates, deletes and runs nothing (DO_hadd.py and DO_hadd_Meta.py).

Run on the login node (only after approval), from the repository root:
    SAFE_HADD_TEST_BASE=/home/$USER/hadd_selftest nice -n 19 timeout 900 python3 tests/audit/test_safe_hadd_fake.py
"""
import importlib.util
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DO_HADD = os.path.join(REPO_ROOT, "scripts", "DO_hadd.py")
DO_HADD_META = os.path.join(REPO_ROOT, "scripts", "DO_hadd_Meta.py")
HADD_EC = os.path.join(REPO_ROOT, "scripts", "HADD_EventCount.py")
HADD_HISTS = os.path.join(REPO_ROOT, "scripts", "HADD_Hists.py")
BASE = os.path.abspath(os.environ.get(
    "SAFE_HADD_TEST_BASE", os.path.join(REPO_ROOT, "tests", "audit", "_safe_hadd_selftest")))

FAKE_HADD = r'''#!/usr/bin/env bash
# Fake hadd: floods stdout+stderr past the 64 KB pipe buffer, records args/concurrency/TMPDIR,
# honours FAKE_HADD_FAIL (substring of the output path -> exit 3, optionally writing partial file
# first to mimic a real failing hadd) and FAKE_HADD_SLEEP.
state="${FAKE_HADD_STATE:?FAKE_HADD_STATE not set}"
out=""
inputs=()
for a in "$@"; do
  case "$a" in
    -*) ;;
    *) if [ -z "$out" ]; then out="$a"; else inputs+=("$a"); fi ;;
  esac
done
echo "$$ $out" >> "$state/calls"
echo "$*" >> "$state/argvs"
touch "$state/running.$$"
ls "$state" | grep -c '^running\.' >> "$state/concurrency"
echo "${TMPDIR:-unset}" >> "$state/tmpdirs"
child=""
cleanup() { [ -n "$child" ] && kill "$child" 2>/dev/null; rm -f "$state/running.$$"; exit 143; }
trap cleanup TERM INT HUP
head -c "${FAKE_HADD_BYTES:-262144}" /dev/zero | tr '\0' 'x'
printf '\n'
head -c "${FAKE_HADD_BYTES:-262144}" /dev/zero | tr '\0' 'y' >&2
printf '\n' >&2
sleep "${FAKE_HADD_SLEEP:-1}" &
child=$!
wait "$child"
child=""
rm -f "$state/running.$$"
if [ -n "${FAKE_HADD_FAIL:-}" ] && [ "${out#*${FAKE_HADD_FAIL}}" != "$out" ]; then
  echo "partial-corrupt" > "$out"
  exit 3
fi
cat "${inputs[@]}" > "$out" || exit 4
exit 0
'''


# ------------------------------------------------------------------------------------ helpers
def _case(name):
    os.makedirs(BASE, exist_ok=True)
    root = tempfile.mkdtemp(prefix=name + "_", dir=BASE)
    p = {k: os.path.join(root, k) for k in ("in", "out", "logs", "state", "bin", "cwd")}
    p["root"] = root
    for k in ("in", "state", "bin", "cwd"):
        os.makedirs(p[k])
    hadd = os.path.join(p["bin"], "hadd")
    with open(hadd, "w") as fh:
        fh.write(FAKE_HADD)
    os.chmod(hadd, 0o755)
    return p


def _make_inputs(in_dir, n_targets, n_files):
    targets = []
    for t in range(n_targets):
        name = "Dataset%d_TuneCP5_13p6TeV_Summer22EE_130X" % t
        d = os.path.join(in_dir, name)
        os.makedirs(d)
        for k in range(n_files):
            with open(os.path.join(d, "%s_%d.root" % (name, k)), "w") as fh:
                fh.write("fake input %d\n" % k)
        targets.append(name)
    return targets


def _snapshot(path):
    snap = {}
    for dirpath, _, files in os.walk(path):
        for f in files:
            full = os.path.join(dirpath, f)
            if os.path.islink(full) and not os.path.exists(full):
                snap[full] = "<broken-symlink>"
                continue
            with open(full) as fh:
                snap[full] = fh.read()
    return snap


def _env(p, **knobs):
    env = os.environ.copy()
    env["PATH"] = p["bin"] + os.pathsep + env.get("PATH", "")
    env["FAKE_HADD_STATE"] = p["state"]
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for k, v in knobs.items():
        env["FAKE_HADD_" + k.upper()] = str(v)
    return env


def _args(p, script=DO_HADD, odir=None, extra=()):
    return [sys.executable, "-u", script, "-idir", p["in"], "-odir", odir or p["out"],
            "--log-dir", p["logs"], "-j", "2", "--min-free-gb", "0", "--no-preload"] + list(extra)


def _run(p, env, script=DO_HADD, odir=None, extra=(), timeout=300):
    # Output goes to a file, not a pipe (practising what the engine preaches).
    out_path = os.path.join(p["root"], "driver_%d.log" % int(time.time() * 1000))
    with open(out_path, "w") as fh:
        rc = subprocess.run(_args(p, script, odir, extra), cwd=p["cwd"], env=env,
                            stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.STDOUT,
                            timeout=timeout).returncode
    with open(out_path) as fh:
        return rc, fh.read()


def _lines(path):
    if not os.path.exists(path):
        return []
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def _alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _assert_all_gone(pids, timeout=15):
    deadline = time.time() + timeout
    while time.time() < deadline:
        alive = [pid for pid in pids if _alive(pid)]
        if not alive:
            return
        time.sleep(0.5)
    raise AssertionError("hadd children still alive after driver exit: %s" % alive)


# -------------------------------------------------------------------------------------- tests
def test_static_no_psutil_no_pipe_and_cycle_dedup():
    for rel in ("scripts/DO_hadd.py", "scripts/DO_hadd_Meta.py", "python/SafeHadd.py"):
        with open(os.path.join(REPO_ROOT, rel)) as fh:
            src = fh.read()
        assert not re.search(r"^\s*(import|from)\s+psutil", src, re.M), "%s imports psutil" % rel
        assert "process_iter" not in src, "%s scans the process table" % rel
        assert "subprocess.PIPE" not in src, "%s uses subprocess.PIPE" % rel
    with open(DO_HADD_META) as fh:
        meta_src = fh.read()
    assert "seen = set()" in meta_src and "fin.Get(name)" in meta_src, \
        "DO_hadd_Meta.py:strip_meta must deduplicate multi-cycle keys via fin.Get(name)"


def test_help():
    for script in (DO_HADD, DO_HADD_META, HADD_EC, HADD_HISTS):
        res = subprocess.run([sys.executable, script, "--help"], stdin=subprocess.DEVNULL,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=60)
        assert res.returncode == 0, "%s --help failed" % script


def test_flood_no_deadlock_and_global_cap():
    p = _case("flood")
    try:
        targets = _make_inputs(p["in"], 3, 40)
        before = _snapshot(p["in"])
        rc, out = _run(p, _env(p, bytes=1048576, sleep=1), timeout=300)
        assert rc == 0, out[-3000:]
        for t in targets:
            with open(os.path.join(p["out"], t + ".root")) as fh:
                lines = fh.read().splitlines()
            assert len(lines) == 40, "%s expected 40 merged lines, got %d" % (t, len(lines))
            assert not os.path.exists(os.path.join(p["out"], t)), "staging dir left for %s" % t
            err_log = os.path.join(p["logs"], t + ".err")
            assert os.path.exists(err_log), "stderr of final merge not captured for %s" % t
            assert os.path.getsize(err_log) < 2.2 * 1024 * 1024, "stderr log not capped"
        assert not os.path.exists(os.path.join(p["out"], ".hadd.lock")), "lock file left behind"
        calls = _lines(os.path.join(p["state"], "calls"))
        assert len(calls) == 3 * (10 + 1), "expected 33 hadd calls, got %d" % len(calls)
        conc = [int(x) for x in _lines(os.path.join(p["state"], "concurrency"))]
        assert max(conc) <= 2, "more than 2 concurrent hadd: %s" % conc
        tmpdirs = set(_lines(os.path.join(p["state"], "tmpdirs")))
        expected_tmp = os.path.join(os.path.abspath(p["out"]), ".tmp_hadd")
        assert tmpdirs == {expected_tmp}, "children TMPDIR not confined to OUT_DIR: %s" % tmpdirs
        assert not os.path.exists(expected_tmp), ".tmp_hadd not cleaned up"
        assert _snapshot(p["in"]) == before, "inputs were modified"
        assert "End... all done!" in out
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_sub_merge_failure_blocks_final_and_removes_partial():
    p = _case("subfail")
    try:
        bad, good = _make_inputs(p["in"], 2, 20)
        rc, out = _run(p, _env(p, bytes=1024, sleep=0, fail="%s_3.root" % bad))
        assert rc == 1, out[-3000:]
        assert not os.path.exists(os.path.join(p["out"], bad + ".root"))
        assert os.path.exists(os.path.join(p["out"], good + ".root"))
        assert not os.path.exists(os.path.join(p["out"], bad, "%s_3.root" % bad)), \
            "partial output from failed sub-merge should have been removed"
        assert not os.path.exists(os.path.join(p["out"], bad, ".submerges_complete.json")), \
            "submerges marker must not exist after a failed sub-merge"
        outs = [ln.split(" ", 1)[1] for ln in _lines(os.path.join(p["state"], "calls"))]
        assert not any(o.startswith(os.path.join(p["out"], bad, "_merged_tmp")) for o in outs), \
            "final merge ran although a sub-merge failed"
        with open(os.path.join(p["logs"], bad, "%s_3.err" % bad)) as fh:
            assert "return code 3" in fh.read()
        assert os.path.isdir(os.path.join(p["out"], bad)), "failed staging should be kept for debugging"
        assert "FAILED datasets" in out and bad in out
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_skip_bad_files_never_passed_to_final_and_reports_skips():
    p = _case("skipbad")
    try:
        (t,) = _make_inputs(p["in"], 1, 20)
        # Add a broken symlink that looks like a valid input file; --skip-bad-files should skip & report it
        os.symlink("/nonexistent/missing_input.root", os.path.join(p["in"], t, "%s_999.root" % t))
        rc, out = _run(p, _env(p, bytes=512, sleep=0), extra=("--skip-bad-files",))
        assert rc == 0, out[-3000:]
        argvs = _lines(os.path.join(p["state"], "argvs"))
        sub_argvs = [a for a in argvs if "_merged_tmp.root" not in a]
        final_argvs = [a for a in argvs if "_merged_tmp.root" in a]
        assert len(sub_argvs) == 10 and len(final_argvs) == 1
        assert all(" -k " in (" " + a + " ") for a in sub_argvs), "expected -k on sub-merges: %s" % sub_argvs
        assert all(" -k " not in (" " + a + " ") for a in final_argvs), \
            "-k must NEVER be passed to final merge: %s" % final_argvs
        assert "skipped 1 bad input file(s)" in out, "skipped input not reported in summary:\n%s" % out
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_skip_copy_and_skip_small_require_markers():
    p = _case("skipmarkers")
    try:
        (t,) = _make_inputs(p["in"], 1, 20)
        work = os.path.join(p["out"], t)
        # 1) Simulate a killed staging (partial bucket dir, no .staged_complete.json) -> --skip-copy MUST refuse
        os.makedirs(os.path.join(work, "%s_0" % t))
        with open(os.path.join(work, "%s_0" % t, "%s_0.root" % t), "w") as fh:
            fh.write("partial\n")
        rc, out = _run(p, _env(p, bytes=512, sleep=0), extra=("--skip-copy",))
        assert rc == 1 and "--skip-copy refused" in out, out[-3000:]
        assert not os.path.exists(os.path.join(p["out"], t + ".root"))

        # 2) Run a sub-merge failure so staging marker exists, but sub-merges marker does NOT -> --skip-small MUST refuse
        rc, out = _run(p, _env(p, bytes=512, sleep=0, fail="%s_2.root" % t))
        assert rc == 1, out[-3000:]
        assert os.path.isfile(os.path.join(work, ".staged_complete.json"))
        assert not os.path.exists(os.path.join(work, ".submerges_complete.json"))
        rc, out = _run(p, _env(p, bytes=512, sleep=0), extra=("--skip-small",))
        assert rc == 1 and "--skip-small refused" in out, out[-3000:]
        assert not os.path.exists(os.path.join(p["out"], t + ".root"))

        # 3) --skip-copy WITH intact staging marker succeeds cleanly
        rc, out = _run(p, _env(p, bytes=512, sleep=0), extra=("--skip-copy",))
        assert rc == 0, out[-3000:]
        with open(os.path.join(p["out"], t + ".root")) as fh:
            assert len(fh.read().splitlines()) == 20

        # 4) Fail ONLY the final merge so .submerges_complete.json exists -> --skip-small succeeds cleanly
        rc, out = _run(p, _env(p, bytes=512, sleep=0, fail="_merged_tmp.root"))
        assert rc == 1, out[-3000:]
        assert os.path.isfile(os.path.join(work, ".submerges_complete.json"))
        rc, out = _run(p, _env(p, bytes=512, sleep=0), extra=("--skip-small",))
        assert rc == 0, out[-3000:]
        with open(os.path.join(p["out"], t + ".root")) as fh:
            assert len(fh.read().splitlines()) == 20
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_concurrent_flock_rejected():
    p = _case("flock")
    proc1 = None
    try:
        (t,) = _make_inputs(p["in"], 1, 10)
        log1 = open(os.path.join(p["root"], "run1.log"), "w")
        proc1 = subprocess.Popen(_args(p), cwd=p["cwd"], env=_env(p, bytes=512, sleep=2),
                                 stdin=subprocess.DEVNULL, stdout=log1, stderr=subprocess.STDOUT,
                                 start_new_session=True)
        lock_path = os.path.join(p["out"], ".hadd.lock")
        deadline = time.time() + 30
        while time.time() < deadline and not os.path.exists(lock_path):
            time.sleep(0.2)
        assert os.path.exists(lock_path), "run 1 did not create .hadd.lock"

        # Second concurrent run against the same -odir must be immediately refused
        rc2, out2 = _run(p, _env(p, bytes=512, sleep=0), timeout=60)
        assert rc2 != 0 and "already active" in out2, "run 2 was not blocked by flock:\n%s" % out2

        rc1 = proc1.wait(timeout=120)
        log1.close()
        assert rc1 == 0, "run 1 failed after blocked run 2"
        with open(os.path.join(p["out"], t + ".root")) as fh:
            assert len(fh.read().splitlines()) == 10
        assert not os.path.exists(lock_path), "lock file not cleaned up after run 1"
    finally:
        if proc1 is not None and proc1.poll() is None:
            os.killpg(proc1.pid, signal.SIGKILL)
            proc1.wait()
        shutil.rmtree(p["root"], ignore_errors=True)


def test_broken_symlink_isolated_and_stray_root_ignored():
    p = _case("symlink_stray")
    try:
        bad, good = _make_inputs(p["in"], 2, 10)
        # Broken symlink in dataset 0 must fail ONLY dataset 0 (not crash dataset 1)
        os.symlink("/nonexistent/broken.root", os.path.join(p["in"], bad, "%s_999.root" % bad))
        # Stray .root file in dataset 1 not matching <target>_*.root must be ignored with a warning
        with open(os.path.join(p["in"], good, "%s.root" % good), "w") as fh:
            fh.write("STRAY_SHOULD_NOT_MERGE\n" * 5)
        with open(os.path.join(p["in"], good, "debug_extra.root"), "w") as fh:
            fh.write("STRAY2\n")

        rc, out = _run(p, _env(p, bytes=512, sleep=0))
        assert rc == 1, out[-3000:]
        assert not os.path.exists(os.path.join(p["out"], bad + ".root"))
        assert os.path.exists(os.path.join(p["out"], good + ".root")), "good dataset skipped after bad symlink!"
        with open(os.path.join(p["out"], good + ".root")) as fh:
            merged_txt = fh.read()
        assert "STRAY" not in merged_txt and len(merged_txt.splitlines()) == 10, \
            "stray .root files were merged into output!"
        assert "ignoring 2 stray .root file(s)" in out, "missing stray-file warning:\n%s" % out
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_final_failure_keeps_previous_output():
    p = _case("finalfail")
    try:
        (t,) = _make_inputs(p["in"], 1, 10)
        os.makedirs(p["out"])
        previous = os.path.join(p["out"], t + ".root")
        with open(previous, "w") as fh:
            fh.write("previous good output\n")
        rc, out = _run(p, _env(p, bytes=1024, sleep=0, fail="_merged_tmp.root"))
        assert rc == 1, out[-3000:]
        with open(previous) as fh:
            assert fh.read() == "previous good output\n", "previous output was overwritten"
        assert not os.path.exists(os.path.join(p["out"], t, "_merged_tmp.root"))
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_sigterm_stops_and_reaps_children():
    p = _case("sigterm")
    proc = None
    pids = []
    try:
        _make_inputs(p["in"], 1, 20)
        log_fh = open(os.path.join(p["root"], "driver.log"), "w")
        proc = subprocess.Popen(_args(p), cwd=p["cwd"], env=_env(p, bytes=1024, sleep=120),
                                stdin=subprocess.DEVNULL, stdout=log_fh, stderr=subprocess.STDOUT,
                                start_new_session=True)
        calls_path = os.path.join(p["state"], "calls")
        deadline = time.time() + 60
        while time.time() < deadline and len(_lines(calls_path)) < 2:
            time.sleep(0.5)
        pids = [int(ln.split()[0]) for ln in _lines(calls_path)]
        assert len(pids) >= 2, "hadd children never started"
        os.kill(proc.pid, signal.SIGTERM)  # exactly what `kill <pid>` does
        rc = proc.wait(timeout=90)
        log_fh.close()
        assert rc == 128 + signal.SIGTERM, "driver exit code %s" % rc
        _assert_all_gone(pids)
    finally:
        if proc is not None and proc.poll() is None:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
        for pid in pids:
            if _alive(pid):
                try:
                    os.kill(pid, signal.SIGKILL)
                except OSError:
                    pass
        shutil.rmtree(p["root"], ignore_errors=True)


def test_wrapper_stop_child_group_escalates_sigkill():
    """When bash dies on SIGTERM but a child ignores SIGTERM, _stop_child_group must escalate to SIGKILL."""
    p = _case("pgkill")
    pidfile = os.path.join(p["root"], "stubborn.pid")
    stubborn_pid = None
    try:
        spec = importlib.util.spec_from_file_location("HADD_EventCount_test", HADD_EC)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        mod._SIGTERM_GRACE_S = 1.5
        mod._SIGKILL_GRACE_S = 5.0

        # Launch a bash session that spawns a child ignoring SIGTERM, then waits
        env = os.environ.copy()
        env["STUBBORN_PIDFILE"] = pidfile
        py_code = (
            "import os, signal, time; "
            "signal.signal(signal.SIGTERM, signal.SIG_IGN); "
            "open(os.environ['STUBBORN_PIDFILE'], 'w').write(str(os.getpid())); "
            "time.sleep(120)"
        )
        cmd = "%s -c %s & wait" % (shlex.quote(sys.executable), shlex.quote(py_code))
        mod._CHILD = subprocess.Popen(["bash", "-o", "pipefail", "-c", cmd], env=env,
                                      stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                      stderr=subprocess.DEVNULL, start_new_session=True)
        deadline = time.time() + 20
        while time.time() < deadline and not os.path.exists(pidfile):
            time.sleep(0.2)
        with open(pidfile) as fh:
            stubborn_pid = int(fh.read().strip())
        assert _alive(stubborn_pid), "stubborn child did not start"

        mod._stop_child_group()
        mod._CHILD = None
        _assert_all_gone([stubborn_pid], timeout=10)
    finally:
        if stubborn_pid and _alive(stubborn_pid):
            try:
                os.kill(stubborn_pid, signal.SIGKILL)
            except OSError:
                pass
        shutil.rmtree(p["root"], ignore_errors=True)


def test_watchdog_kills_stalled_hadd():
    p = _case("stall")
    try:
        (t,) = _make_inputs(p["in"], 1, 4)
        rc, out = _run(p, _env(p, bytes=1024, sleep=600), extra=("--stall-timeout-min", "0.05"),
                       timeout=240)
        assert rc == 1, out[-3000:]
        assert "WATCHDOG" in out, out[-3000:]
        assert not os.path.exists(os.path.join(p["out"], t + ".root"))
        pids = [int(ln.split()[0]) for ln in _lines(os.path.join(p["state"], "calls"))]
        _assert_all_gone(pids)
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_overlap_and_rootfs_guards():
    p = _case("guards")
    try:
        _make_inputs(p["in"], 1, 5)
        before = _snapshot(p["in"])
        bad_odirs = [p["in"], os.path.join(p["in"], "sub"), p["root"]]
        if os.stat("/tmp").st_dev == os.stat("/").st_dev:  # e.g. CMS Connect
            bad_odirs.append("/tmp/safe_hadd_selftest_must_not_exist/out")
        for odir in bad_odirs:
            rc, out = _run(p, _env(p, bytes=1024, sleep=0), odir=odir, timeout=60)
            assert rc != 0 and "REFUSING" in out, "odir %s was not refused:\n%s" % (odir, out[-2000:])
        assert not os.path.exists("/tmp/safe_hadd_selftest_must_not_exist")
        assert _snapshot(p["in"]) == before, "inputs were modified"
        assert not _lines(os.path.join(p["state"], "calls")), "hadd ran despite refusal"
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


def test_dry_run_has_no_side_effects():
    p = _case("dryrun")
    try:
        _make_inputs(p["in"], 2, 12)
        before = _snapshot(p["in"])
        for script in (DO_HADD, DO_HADD_META):
            rc, out = _run(p, _env(p), script=script, extra=("--dry-run",), timeout=60)
            assert rc == 0, out[-3000:]
            assert "'hadd'" in out, "dry run did not print hadd commands"
            assert not os.path.exists(p["out"]), "%s --dry-run created OUT_DIR" % script
            assert not os.path.exists(p["logs"]), "%s --dry-run created log dir" % script
            assert not os.listdir(p["cwd"]), "%s --dry-run wrote into cwd" % script
        assert not _lines(os.path.join(p["state"], "calls")), "hadd ran in dry-run"
        assert _snapshot(p["in"]) == before
    finally:
        shutil.rmtree(p["root"], ignore_errors=True)


TESTS = [
    test_static_no_psutil_no_pipe_and_cycle_dedup,
    test_help,
    test_flood_no_deadlock_and_global_cap,
    test_sub_merge_failure_blocks_final_and_removes_partial,
    test_skip_bad_files_never_passed_to_final_and_reports_skips,
    test_skip_copy_and_skip_small_require_markers,
    test_concurrent_flock_rejected,
    test_broken_symlink_isolated_and_stray_root_ignored,
    test_final_failure_keeps_previous_output,
    test_sigterm_stops_and_reaps_children,
    test_wrapper_stop_child_group_escalates_sigkill,
    test_watchdog_kills_stalled_hadd,
    test_overlap_and_rootfs_guards,
    test_dry_run_has_no_side_effects,
]

if __name__ == "__main__":
    failures = 0
    for test in TESTS:
        t0 = time.time()
        try:
            test()
            print("PASS %-56s (%.1f s)" % (test.__name__, time.time() - t0), flush=True)
        except Exception:
            failures += 1
            print("FAIL %-56s (%.1f s)" % (test.__name__, time.time() - t0), flush=True)
            traceback.print_exc()
    try:
        os.rmdir(BASE)
    except OSError:
        pass
    print("test_safe_hadd_fake: %s (%d/%d passed)" % (
        "PASS" if not failures else "FAIL", len(TESTS) - failures, len(TESTS)), flush=True)
    sys.exit(1 if failures else 0)
