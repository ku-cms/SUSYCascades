"""Server-safe hadd orchestration shared by scripts/DO_hadd.py and scripts/DO_hadd_Meta.py.

Background: on 2026-12-23 DO_hadd_Meta.py spun for 18h42m on the shared CMS Connect login
node. It scanned the whole system process table with psutil in loops with no sleep (flooding
sssd with user lookups that filled /), while hadd children sat blocked forever on un-drained
stdout pipes. See PATCH_CHANGELOG.md ("Server-safe hadd").

Rules enforced here:
  * Track only our own Popen children. Never scan the system process table.
  * Never give hadd a pipe: stdout -> /dev/null, stderr -> a file next to the output.
  * One global cap (-j) on concurrent hadd processes, sub-merges and final merges together.
  * Waiting blocks in Popen.wait(timeout=1) on our own child, so there are no busy loops.
  * Exclusive non-blocking flock on OUT_DIR so two runs cannot clobber each other's staging.
  * Only `<dataset>_*.root` inputs are merged; stray `.root` files are ignored with a warning.
  * Every sub-merge of a target must exit 0 before that target's final merge starts; `-k`
    (--skip-bad-files) is passed ONLY to sub-merges, never to the final merge.
  * `--skip-copy` and `--skip-small` require explicit completion markers so an interrupted
    or partially failed run can never publish an incomplete output.
  * The final merge goes to a staging file that is renamed into place only on success,
    so a failed merge never overwrites a previous good output.
  * Nothing is written to the root filesystem (/ and /tmp), nothing is deleted outside
    OUT_DIR or the log dir, and OUT_DIR may not overlap IN_DIR.
  * SIGTERM, SIGHUP (unless already ignored, e.g. under nohup) and Ctrl-C stop and reap
    every child before exiting. On Linux, children also get SIGTERM if this process dies.
  * A watchdog kills a hadd that makes no I/O progress for --stall-timeout-min minutes,
    exceeds --max-runtime-hours (if set), or spams >100 MB of stderr to disk.
"""
import argparse
import errno
import fcntl
import json
import os
import shutil
import signal
import subprocess
import sys
import time

N_BUCKETS = 10
STAGED_FINAL_NAME = "_merged_tmp.root"
STAGED_MARKER = ".staged_complete.json"
SUBMERGES_MARKER = ".submerges_complete.json"
LOCK_FILE_NAME = ".hadd.lock"
ERR_CAP_BYTES = 2 * 1024 * 1024
MAX_LIVE_STDERR_BYTES = 100 * 1024 * 1024
KILL_GRACE_S = 10
KILL_HARD_S = 30
TFILE_CP_TAG = "TFile::Cp"

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STARTUP_SO = os.path.join(REPO_ROOT, "scripts", "startup_C.so")


class _AbortRun(Exception):
    """Stop launching new work (e.g. low disk space); running merges are allowed to finish."""


def log(msg=""):
    """print() that never raises: stdout may be a `tee` pipe that is already gone at shutdown."""
    try:
        print(msg, flush=True)
    except (BrokenPipeError, OSError):
        pass


def _die(msg, code=2):
    log("REFUSING: " + msg)
    sys.exit(code)


# --------------------------------------------------------------------------------------------
# Filesystem safety & locking
# --------------------------------------------------------------------------------------------
def _existing_ancestor(path):
    path = os.path.realpath(path)
    while not os.path.exists(path):
        parent = os.path.dirname(path)
        if parent == path:
            break
        path = parent
    return path


def _same_or_nested(a, b):
    return a == b or a.startswith(b + os.sep) or b.startswith(a + os.sep)


def assert_safe_dirs(in_dir, out_dir, log_dir):
    """Refuse to run if OUT_DIR/log dir overlap IN_DIR or would write to the root filesystem."""
    i = os.path.realpath(in_dir)
    o = os.path.realpath(out_dir)
    lg = os.path.realpath(log_dir)
    if not os.path.isdir(i):
        _die("input directory does not exist: %s" % i)
    if _same_or_nested(i, o):
        _die("-odir %s overlaps -idir %s (staging cleanup could delete inputs)" % (o, i))
    if _same_or_nested(i, lg):
        _die("log dir %s overlaps -idir %s" % (lg, i))
    home = os.path.realpath(os.path.expanduser("~"))
    if o in ("/", home):
        _die("-odir may not be / or your home directory: %s" % o)
    root_dev = os.stat("/").st_dev
    for name, path in (("-odir", o), ("log dir", lg)):
        if os.stat(_existing_ancestor(path)).st_dev == root_dev:
            _die("%s %s is on the root filesystem (/), which must not be written to" % (name, path))


def safe_rmtree(path, root):
    """shutil.rmtree, but only for a real directory strictly inside `root`."""
    if os.path.islink(path):
        raise RuntimeError("refusing to delete symlink %s" % path)
    rp = os.path.realpath(path)
    rr = os.path.realpath(root)
    if rp == rr or not rp.startswith(rr + os.sep):
        raise RuntimeError("refusing to delete %s: not strictly inside %s" % (rp, rr))
    shutil.rmtree(rp)


def _acquire_out_lock(out_dir, script_name):
    """Take a non-blocking exclusive flock on OUT_DIR so two runs cannot collide."""
    lock_path = os.path.join(out_dir, LOCK_FILE_NAME)
    fd = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o644)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except (BlockingIOError, OSError) as exc:
        if getattr(exc, "errno", None) not in (errno.EAGAIN, errno.EACCES, errno.EWOULDBLOCK):
            os.close(fd)
            raise
        holder = ""
        try:
            os.lseek(fd, 0, os.SEEK_SET)
            holder = os.read(fd, 512).decode("utf-8", errors="replace").strip()
        except OSError:
            pass
        os.close(fd)
        detail = (" (%s)" % holder) if holder else ""
        _die("another hadd run is already active on %s%s" % (out_dir, detail))
    try:
        os.ftruncate(fd, 0)
        os.lseek(fd, 0, os.SEEK_SET)
        info = "pid=%d script=%s start=%s\n" % (
            os.getpid(), script_name, time.strftime("%Y-%m-%dT%H:%M:%S"))
        os.write(fd, info.encode("utf-8"))
        os.fsync(fd)
    except OSError:
        pass
    return fd, lock_path


def _release_out_lock(fd, lock_path):
    """Remove the lock file while still holding the non-blocking lock, then release and close."""
    if fd is None:
        return
    try:
        if lock_path and os.path.exists(lock_path):
            os.remove(lock_path)
    except OSError:
        pass
    try:
        fcntl.flock(fd, fcntl.LOCK_UN)
    except OSError:
        pass
    try:
        os.close(fd)
    except OSError:
        pass


def _is_safe_name(name):
    return bool(name) and not name.startswith(".") and os.sep not in name


def _list_target_inputs(in_target, target):
    """Return (matched_paths, stray_names) for `.root` files in `in_target`.

    Only `<target>_*.root` files are merged; any other `.root` file (e.g. a stray merged
    `<target>.root`) is ignored and reported so it cannot silently double-count events.
    """
    prefix = target + "_"
    matched = []
    stray = []
    for name in sorted(os.listdir(in_target)):
        if not name.endswith(".root"):
            continue
        if name.startswith(prefix):
            matched.append(os.path.join(in_target, name))
        else:
            stray.append(name)
    return matched, stray


def _write_json_atomic(path, payload):
    tmp = "%s.tmp.%d" % (path, os.getpid())
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


def _read_json(path):
    if not os.path.isfile(path):
        return None
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def _append_log(path, lines, rc=0):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "a", encoding="utf-8", errors="replace") as fh:
        for line in lines:
            fh.write(line + "\n")
        if rc != 0:
            fh.write("[hadd exited with return code %d]\n" % rc)


def _read_stderr_lines(path):
    """Read (at most ERR_CAP_BYTES of) a child's stderr file, delete it, drop TFile::Cp noise."""
    try:
        size = os.path.getsize(path)
        with open(path, "rb") as fh:
            if size <= ERR_CAP_BYTES:
                data = fh.read()
            else:
                half = ERR_CAP_BYTES // 2
                head = fh.read(half)
                fh.seek(size - half)
                tail = fh.read(half)
                note = "\n[... %d bytes of stderr truncated ...]\n" % (size - 2 * half)
                data = head + note.encode() + tail
        os.remove(path)
    except OSError:
        return []
    text = data.decode("utf-8", errors="replace")
    return [ln for ln in text.splitlines() if ln.strip() and TFILE_CP_TAG not in ln]


# --------------------------------------------------------------------------------------------
# Child environment and process control
# --------------------------------------------------------------------------------------------
def build_hadd_env(tmp_dir, use_preload):
    """Environment for hadd children only (the parent's os.environ is left untouched)."""
    env = os.environ.copy()
    for key in ("TMPDIR", "TMP", "TEMP"):
        env[key] = tmp_dir  # never the 99%-full /tmp
    if use_preload:
        if not os.path.exists(STARTUP_SO):
            log("Compiling %s" % STARTUP_SO)
            subprocess.run(["root.exe", "-b", "-l", "-q", "startup.C+"],
                           cwd=os.path.dirname(STARTUP_SO), env=env,
                           stdin=subprocess.DEVNULL, check=True)
        prev = env.get("LD_PRELOAD", "")
        env["LD_PRELOAD"] = STARTUP_SO + (":" + prev if prev else "")
    return env


def lower_priority(increment):
    if increment > 0:
        try:
            os.nice(increment)  # inherited by every hadd child
        except OSError:
            pass


def _pdeathsig_prefix():
    """On Linux, wrap hadd in `setpriv --pdeathsig TERM` so it dies if this process is killed."""
    if not sys.platform.startswith("linux"):
        return []
    setpriv = shutil.which("setpriv")
    if not setpriv:
        return []
    try:
        res = subprocess.run([setpriv, "--help"], stdin=subprocess.DEVNULL,
                             capture_output=True, universal_newlines=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return []
    return [setpriv, "--pdeathsig", "TERM", "--"] if "--pdeathsig" in res.stdout else []


def install_signal_handlers():
    """Turn SIGTERM/SIGHUP into SystemExit so `finally:` blocks stop and reap all children."""
    def _handler(signum, frame):
        for sig in (signal.SIGTERM, signal.SIGHUP):
            try:
                signal.signal(sig, signal.SIG_IGN)  # let cleanup finish undisturbed
            except (OSError, ValueError):
                pass
        log("Received signal %d: stopping all hadd children and exiting" % signum)
        raise SystemExit(128 + signum)

    signal.signal(signal.SIGTERM, _handler)
    if signal.getsignal(signal.SIGHUP) != signal.SIG_IGN:  # keep nohup semantics
        signal.signal(signal.SIGHUP, _handler)
    if signal.getsignal(signal.SIGINT) != signal.SIG_IGN:  # ROOT may have replaced it
        signal.signal(signal.SIGINT, signal.default_int_handler)


def _stop_process(proc):
    """SIGTERM, wait, SIGKILL, wait. Returns False if the process would not die (e.g. D state)."""
    if proc.poll() is not None:
        return True
    for send, grace in ((proc.terminate, KILL_GRACE_S), (proc.kill, KILL_HARD_S)):
        try:
            send()
        except OSError:
            pass
        try:
            proc.wait(timeout=grace)
            return True
        except subprocess.TimeoutExpired:
            continue
    return False


def _progress_signature(job):
    """Bytes read/written by the child (Linux /proc, own processes only) plus output file sizes."""
    sig = []
    try:
        with open("/proc/%d/io" % job.proc.pid) as fh:
            for line in fh:
                if line.startswith("rchar:") or line.startswith("wchar:"):
                    sig.append(int(line.split()[1]))
    except (OSError, ValueError):
        pass
    for path in job.watch_paths + [job.err_path]:
        try:
            sig.append(os.path.getsize(path))
        except OSError:
            sig.append(-1)
    return tuple(sig)


class _Job(object):
    def __init__(self, target, label, proc, err_fh, err_path, watch_paths, on_done):
        now = time.time()
        self.target = target
        self.label = label
        self.proc = proc
        self.err_fh = err_fh
        self.err_path = err_path
        self.watch_paths = list(watch_paths)
        self.on_done = on_done
        self.start = now
        self.last_progress = now
        self.last_check = now
        self.last_sig = None
        self.kill_reason = None


class HaddPool(object):
    """Runs at most `max_procs` hadd children at once and reaps them without busy-waiting."""

    def __init__(self, max_procs, env, stall_timeout_s, max_runtime_s, failed_targets):
        self.max_procs = max(1, int(max_procs))
        self.env = env
        self.stall_timeout_s = stall_timeout_s
        self.max_runtime_s = max_runtime_s
        self.failed_targets = failed_targets
        self.jobs = []
        self.abandoned = []
        self._prefix = None
        if stall_timeout_s > 0:
            self.watch_interval_s = max(1.0, min(60.0, stall_timeout_s / 4.0))
        else:
            self.watch_interval_s = 60.0

    def submit(self, target, label, cmd, err_path, watch_paths, on_done):
        self.wait_for_slot()
        if self._prefix is None:
            self._prefix = _pdeathsig_prefix()
        err_fh = open(err_path, "wb")
        try:
            proc = subprocess.Popen(self._prefix + cmd, stdin=subprocess.DEVNULL,
                                    stdout=subprocess.DEVNULL, stderr=err_fh,
                                    env=self.env, close_fds=True)
        except BaseException:
            err_fh.close()
            raise
        self.jobs.append(_Job(target, label, proc, err_fh, err_path, watch_paths, on_done))

    def wait_for_slot(self):
        while len(self.jobs) >= self.max_procs:
            self._service()

    def wait_until(self, predicate):
        while not predicate():
            if not self.jobs:
                raise RuntimeError("internal error: waiting on a condition with no hadd running")
            self._service()

    def wait_all(self):
        self.wait_until(lambda: not self.jobs)

    def _service(self):
        """Block up to ~1 s on our oldest child, then reap finished children and run the watchdog."""
        try:
            self.jobs[0].proc.wait(timeout=1.0)
        except subprocess.TimeoutExpired:
            pass
        self._reap()

    def _reap(self):
        now = time.time()
        for job in list(self.jobs):
            rc = job.proc.poll()
            if rc is None:
                self._watchdog(job, now)
                rc = job.proc.poll()
                if rc is None and job.kill_reason:
                    log("WATCHDOG: could not kill %s (pid %d); abandoning it" % (job.label, job.proc.pid))
                    self.abandoned.append(job.proc)
                    rc = -9
                elif rc is None:
                    continue
            self.jobs.remove(job)
            self._finish(job, rc)

    def _watchdog(self, job, now):
        if now - job.last_check < self.watch_interval_s:
            return
        job.last_check = now
        reason = None
        try:
            if os.path.getsize(job.err_path) > MAX_LIVE_STDERR_BYTES:
                reason = "stderr file exceeded %d MB" % (MAX_LIVE_STDERR_BYTES // (1024 * 1024))
        except OSError:
            pass
        if reason is None:
            sig = _progress_signature(job)
            if sig != job.last_sig:
                job.last_sig = sig
                job.last_progress = now
            if self.stall_timeout_s > 0 and now - job.last_progress >= self.stall_timeout_s:
                reason = "no I/O progress for %.1f min" % ((now - job.last_progress) / 60.0)
            elif self.max_runtime_s > 0 and now - job.start >= self.max_runtime_s:
                reason = "running for %.2f h (> --max-runtime-hours)" % ((now - job.start) / 3600.0)
        if reason:
            job.kill_reason = "watchdog killed %s: %s" % (job.label, reason)
            log("WATCHDOG: " + job.kill_reason)
            _stop_process(job.proc)

    def _finish(self, job, rc):
        if not job.err_fh.closed:
            job.err_fh.close()
        lines = _read_stderr_lines(job.err_path)
        if job.kill_reason:
            lines.append(job.kill_reason)
        try:
            job.on_done(rc, lines)
        except Exception as exc:  # one bad target must not take down the whole run
            log("ERROR: post-processing of %s failed: %r" % (job.label, exc))
            if job.target not in self.failed_targets:
                self.failed_targets.append(job.target)

    def terminate_all(self):
        if not self.jobs:
            return
        log("Stopping %d running hadd process(es)" % len(self.jobs))
        for job in self.jobs:
            if job.proc.poll() is None:
                try:
                    job.proc.terminate()
                except OSError:
                    pass
        deadline = time.time() + KILL_GRACE_S
        for job in self.jobs:
            try:
                job.proc.wait(timeout=max(0.1, deadline - time.time()))
            except subprocess.TimeoutExpired:
                if not _stop_process(job.proc):
                    self.abandoned.append(job.proc)
            if not job.err_fh.closed:
                job.err_fh.close()
        self.jobs = []


# --------------------------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------------------------
def build_parser(description):
    p = argparse.ArgumentParser(description=description, allow_abbrev=False)
    p.add_argument("-idir", dest="in_dir", required=True,
                   help="input directory with one subdirectory of ROOT files per dataset")
    p.add_argument("-odir", dest="out_dir", required=True,
                   help="output directory (one merged <dataset>.root per dataset)")
    p.add_argument("--redo", action="store_true", help="only process datasets in the script's redo_list")
    p.add_argument("--skip-bad-files", action="store_true",
                   help="pass -k to sub-merges (never final merge) and skip unreadable inputs")
    p.add_argument("--skip-copy", action="store_true",
                   help="reuse existing completed staging dirs (requires .staged_complete.json)")
    p.add_argument("--skip-small", action="store_true",
                   help="reuse existing completed sub-merges (requires .submerges_complete.json)")
    p.add_argument("--dry-run", "--dryrun", dest="dry_run", action="store_true",
                   help="print the hadd commands; create, delete or run nothing")
    p.add_argument("-j", "--max-procs", type=int, default=2,
                   help="max concurrent hadd processes in total (default: 2, for shared login nodes)")
    p.add_argument("--only-target", action="append", default=[], metavar="DATASET",
                   help="only process this dataset subdirectory (repeatable)")
    p.add_argument("--stall-timeout-min", type=float, default=120.0,
                   help="kill a hadd with no I/O progress for this many minutes (0 = never; default 120)")
    p.add_argument("--max-runtime-hours", type=float, default=0.0,
                   help="kill a hadd running longer than this many hours (0 = no limit; default)")
    p.add_argument("--min-free-gb", type=float, default=50.0,
                   help="stop launching new datasets if OUT_DIR has less free space (default 50)")
    p.add_argument("--log-dir", default="HADD_logs", help="directory for .err logs (default: ./HADD_logs)")
    p.add_argument("--nice", type=int, default=10, help="nice increment for this process and children (default 10)")
    p.add_argument("--no-preload", action="store_true",
                   help="do not LD_PRELOAD scripts/startup_C.so (1.5 TB max tree size)")
    return p


# --------------------------------------------------------------------------------------------
# Merge driver
# --------------------------------------------------------------------------------------------
class _Merger(object):
    def __init__(self, opts, script_name, skip_list, redo_list, stage_file,
                 hashes_from_inputs, finalize_output):
        self.opts = opts
        self.script_name = script_name
        self.skip_list = list(skip_list)
        self.redo_list = list(redo_list)
        self.stage_file = stage_file
        self.hashes_from_inputs = hashes_from_inputs
        self.finalize_output = finalize_output
        self.in_dir = os.path.abspath(opts.in_dir)
        self.out_dir = os.path.abspath(opts.out_dir)
        self.log_dir = os.path.abspath(opts.log_dir)
        self.failed = []
        self.merged = []
        self.skipped_inputs = {}
        self.pool = None

    def _fail(self, target):
        if target not in self.failed:
            self.failed.append(target)

    def _hadd_cmd(self, output, inputs, skip_bad=False):
        cmd = ["hadd", "-f"]
        if skip_bad:
            cmd.append("-k")
        return cmd + [output] + list(inputs)

    def _select_targets(self):
        targets = sorted(t for t in os.listdir(self.in_dir) if os.path.isdir(os.path.join(self.in_dir, t)))
        only = set(self.opts.only_target)
        unknown = sorted(only - set(targets))
        if unknown:
            _die("--only-target not found in %s: %s" % (self.in_dir, ", ".join(unknown)))
        selected = []
        for t in targets:
            if not _is_safe_name(t):
                log("WARNING: skipping unsafe dataset name %r" % t)
                continue
            if any(s in t for s in self.skip_list):
                continue
            if self.opts.redo and t not in self.redo_list:
                continue
            if only and t not in only:
                continue
            selected.append(t)
        return selected

    def run(self):
        o = self.opts
        start = time.time()
        log("%s: Start... go go go!" % self.script_name)
        log("------------------------------")
        log("Input Directory: %s" % self.in_dir)
        log("Output Directory: %s" % self.out_dir)
        log("Max concurrent hadd processes: %d" % o.max_procs)
        if o.max_procs < 1:
            _die("-j/--max-procs must be >= 1")
        assert_safe_dirs(self.in_dir, self.out_dir, self.log_dir)
        targets = self._select_targets()

        tmp_dir = os.path.join(self.out_dir, ".tmp_hadd")
        env = None
        lock_fd = None
        lock_path = None
        if o.dry_run:
            log("mkdir -p %s" % self.out_dir)
            log("mkdir -p %s" % self.log_dir)
        else:
            if shutil.which("hadd") is None:
                _die("hadd not found in PATH (run cmsenv first)")
            install_signal_handlers()
            os.makedirs(self.out_dir, exist_ok=True)
            lock_fd, lock_path = _acquire_out_lock(self.out_dir, self.script_name)
            try:
                os.makedirs(self.log_dir, exist_ok=True)
                os.makedirs(tmp_dir, exist_ok=True)
                env = build_hadd_env(tmp_dir, not o.no_preload)
                lower_priority(o.nice)
            except BaseException:
                _release_out_lock(lock_fd, lock_path)
                raise

        self.pool = HaddPool(o.max_procs, env, o.stall_timeout_min * 60.0,
                             o.max_runtime_hours * 3600.0, self.failed)
        abort_reason = None
        try:
            for target in targets:
                log("Target: %s" % target)
                try:
                    self._merge_target(target)
                except _AbortRun as exc:
                    abort_reason = str(exc)
                    log("ABORTING: %s (letting running merges finish)" % abort_reason)
                    break
                except Exception as exc:
                    log("ERROR: unexpected error while processing %s: %r" % (target, exc))
                    self._fail(target)
            self.pool.wait_all()
        finally:
            self.pool.terminate_all()
            if not o.dry_run:
                try:
                    os.rmdir(tmp_dir)  # only succeeds if empty
                except OSError:
                    pass
                _release_out_lock(lock_fd, lock_path)

        elapsed = time.time() - start
        log("Finished Merging Files")
        log("------------------------------")
        ok = not (self.failed or abort_reason)
        log("%s: End... %s" % (self.script_name, "all done!" if ok else "FINISHED WITH ERRORS"))
        log("Total time: {0:.2f} seconds = {1:.2f} minutes = {2:.2f} hours".format(
            elapsed, elapsed / 60.0, elapsed / 3600.0))
        if not o.dry_run:
            log("Datasets merged: %d, failed: %d" % (len(self.merged), len(self.failed)))
        if self.skipped_inputs:
            total_skipped = sum(self.skipped_inputs.values())
            log("WARNING: skipped %d bad input file(s) during staging across %d dataset(s):" % (
                total_skipped, len(self.skipped_inputs)))
            for t, cnt in sorted(self.skipped_inputs.items()):
                log("  - %s: %d skipped" % (t, cnt))
        if not o.dry_run and o.skip_bad_files:
            log("NOTE: --skip-bad-files (-k) was enabled on sub-merges; check %s for any inputs skipped by hadd" % self.log_dir)
        if abort_reason:
            log("ABORTED: %s" % abort_reason)
        if self.failed:
            log("FAILED datasets (previous outputs left untouched, details in %s):" % self.log_dir)
            for t in self.failed:
                log("  - %s" % t)
        return 0 if ok else 1

    def _check_disk_space(self, target, input_files):
        total_bytes = 0
        broken = []
        for f in input_files:
            try:
                total_bytes += os.path.getsize(f)
            except OSError as exc:
                broken.append((f, exc))
        if broken and not self.opts.skip_bad_files:
            log("ERROR: unreadable/broken input file(s) in %s (e.g. %s: %s)" % (
                target, broken[0][0], broken[0][1]))
            return False
        need = max(4 * total_bytes, self.opts.min_free_gb * 1e9)  # staging + parts + final + old final
        free = shutil.disk_usage(self.out_dir).free
        if free < need:
            raise _AbortRun("only %.1f GB free on %s, need >= %.1f GB" % (free / 1e9, self.out_dir, need / 1e9))
        return True

    def _print_dry_run(self, target, input_files, work_dir):
        sub_outs = []
        for i in range(N_BUCKETS):
            bucket = input_files[i::N_BUCKETS]
            if not bucket:
                continue
            bucket_dir = os.path.join(work_dir, "%s_%d" % (target, i))
            staged = [os.path.join(bucket_dir, os.path.basename(f)) for f in bucket]
            sub_out = os.path.join(work_dir, "%s_%d.root" % (target, i))
            if not self.opts.skip_small:
                log(str(self._hadd_cmd(sub_out, staged, skip_bad=self.opts.skip_bad_files)))
            sub_outs.append(sub_out)
        log(str(self._hadd_cmd(os.path.join(self.out_dir, target + ".root"), sub_outs, skip_bad=False)))

    def _merge_target(self, target):
        o = self.opts
        in_target = os.path.join(self.in_dir, target)
        work_dir = os.path.join(self.out_dir, target)
        target_log_dir = os.path.join(self.log_dir, target)
        final_log = os.path.join(self.log_dir, target + ".err")
        input_files, stray_files = _list_target_inputs(in_target, target)
        if stray_files:
            sample = ", ".join(stray_files[:5]) + (" ..." if len(stray_files) > 5 else "")
            log("WARNING: ignoring %d stray .root file(s) in %s not matching '%s_*.root': %s" % (
                len(stray_files), in_target, target, sample))
        reuse = o.skip_copy or o.skip_small

        if o.dry_run:
            self._print_dry_run(target, input_files, work_dir)
            return
        if not reuse and not input_files:
            log("ERROR: no '%s_*.root' input files in %s" % (target, in_target))
            self._fail(target)
            return

        if not self._check_disk_space(target, [] if reuse else input_files):
            self._fail(target)
            return

        # Fresh logs and (unless reusing) a fresh staging area for this dataset.
        if os.path.isdir(target_log_dir):
            safe_rmtree(target_log_dir, self.log_dir)
        if os.path.isfile(final_log):
            os.remove(final_log)
        if not reuse and os.path.isdir(work_dir):
            safe_rmtree(work_dir, self.out_dir)
        if not reuse:
            os.makedirs(work_dir, exist_ok=True)
        elif not os.path.isdir(work_dir):
            log("ERROR: --skip-copy/--skip-small requested but staging dir %s does not exist" % work_dir)
            self._fail(target)
            return

        staged_marker_path = os.path.join(work_dir, STAGED_MARKER)
        submerges_marker_path = os.path.join(work_dir, SUBMERGES_MARKER)
        hashes = set()
        subs = []

        if not o.skip_small:
            if not o.skip_copy:
                staged_manifest = {}
                skipped_here = 0
                buckets = [input_files[i::N_BUCKETS] for i in range(N_BUCKETS)]
                for i in range(N_BUCKETS):
                    if not buckets[i]:
                        continue
                    bucket_dir = os.path.join(work_dir, "%s_%d" % (target, i))
                    os.makedirs(bucket_dir, exist_ok=True)
                    bucket_staged = []
                    for src in buckets[i]:
                        dst = os.path.join(bucket_dir, os.path.basename(src))
                        try:
                            hashes.update(self.stage_file(src, dst) or ())
                            bucket_staged.append(dst)
                        except Exception as exc:
                            if os.path.exists(dst):
                                try:
                                    os.remove(dst)
                                except OSError:
                                    pass
                            _append_log(os.path.join(target_log_dir, "%s_%d.err" % (target, i)),
                                        ["staging failed for %s: %r" % (src, exc)])
                            if not o.skip_bad_files:
                                log("ERROR: staging failed for %s (use --skip-bad-files to skip)" % src)
                                self._fail(target)
                                return
                            skipped_here += 1
                    if bucket_staged:
                        staged_manifest[str(i)] = [os.path.basename(p) for p in bucket_staged]
                        sub_out = os.path.join(work_dir, "%s_%d.root" % (target, i))
                        subs.append((i, sub_out, self._hadd_cmd(sub_out, bucket_staged, skip_bad=o.skip_bad_files)))
                if skipped_here:
                    self.skipped_inputs[target] = self.skipped_inputs.get(target, 0) + skipped_here
                if not subs:
                    log("ERROR: nothing to merge for %s" % target)
                    self._fail(target)
                    return
                _write_json_atomic(staged_marker_path, {
                    "target": target,
                    "buckets": staged_manifest,
                    "hashes": sorted(hashes),
                    "skipped_inputs": skipped_here,
                })
            else:
                marker = _read_json(staged_marker_path)
                buckets_map = marker.get("buckets") if marker else None
                if not marker or marker.get("target") != target or not isinstance(buckets_map, dict) or not buckets_map:
                    log("ERROR: --skip-copy refused for %s: staging incomplete or missing %s (re-run without --skip-copy)"
                        % (target, STAGED_MARKER))
                    self._fail(target)
                    return
                for key in sorted(buckets_map.keys(), key=lambda x: int(x)):
                    i = int(key)
                    names = buckets_map[key]
                    bucket_dir = os.path.join(work_dir, "%s_%d" % (target, i))
                    if not isinstance(names, list) or not names:
                        log("ERROR: --skip-copy refused for %s: invalid bucket %s in %s" % (target, key, STAGED_MARKER))
                        self._fail(target)
                        return
                    staged = [os.path.join(bucket_dir, n) for n in names]
                    missing = [p for p in staged if not os.path.isfile(p)]
                    if missing:
                        log("ERROR: --skip-copy refused for %s: missing %d staged file(s), e.g. %s"
                            % (target, len(missing), missing[0]))
                        self._fail(target)
                        return
                    sub_out = os.path.join(work_dir, "%s_%d.root" % (target, i))
                    subs.append((i, sub_out, self._hadd_cmd(sub_out, staged, skip_bad=o.skip_bad_files)))
                hashes.update(marker.get("hashes") or ())
                if marker.get("skipped_inputs"):
                    self.skipped_inputs[target] = self.skipped_inputs.get(target, 0) + int(marker["skipped_inputs"])

            if os.path.exists(submerges_marker_path):
                os.remove(submerges_marker_path)

            # 1) Sub-merges. They share the global -j cap with final merges still running for earlier
            #    datasets, and ALL of them must finish before this dataset's final merge starts.
            state = {"pending": 0, "failed": False}
            for i, sub_out, cmd in subs:
                if os.path.exists(sub_out):
                    os.remove(sub_out)
                self.pool.submit(target, "%s_%d" % (target, i), cmd,
                                 os.path.join(work_dir, ".hadd_sub_%d.stderr" % i), [sub_out],
                                 self._on_sub_done(target, i, sub_out, target_log_dir, state))
                state["pending"] += 1
            self.pool.wait_until(lambda: state["pending"] == 0)
            if state["failed"]:
                log("ERROR: a sub-merge failed for %s; final merge skipped (staging kept in %s)" % (target, work_dir))
                self._fail(target)
                return

            parts = [s for _, s, _ in subs]
            missing = [s for s in parts if not os.path.isfile(s) or os.path.getsize(s) == 0]
            if missing:
                log("ERROR: sub-merged files missing/empty for %s: %s" % (target, missing))
                self._fail(target)
                return

            if not hashes and reuse and self.hashes_from_inputs and input_files:
                try:
                    hashes.update(self.hashes_from_inputs(input_files))
                except Exception as exc:
                    log("WARNING: could not read git hashes for %s: %r" % (target, exc))

            _write_json_atomic(submerges_marker_path, {
                "target": target,
                "parts": [os.path.basename(p) for p in parts],
                "hashes": sorted(hashes),
            })
        else:
            marker = _read_json(submerges_marker_path)
            part_names = marker.get("parts") if marker else None
            if not marker or marker.get("target") != target or not isinstance(part_names, list) or not part_names:
                log("ERROR: --skip-small refused for %s: sub-merges incomplete or missing %s (re-run without --skip-small)"
                    % (target, SUBMERGES_MARKER))
                self._fail(target)
                return
            parts = [os.path.join(work_dir, n) for n in part_names]
            missing = [p for p in parts if not os.path.isfile(p) or os.path.getsize(p) == 0]
            if missing:
                log("ERROR: --skip-small refused for %s: missing/empty sub-merge file(s), e.g. %s"
                    % (target, missing[0]))
                self._fail(target)
                return
            hashes.update(marker.get("hashes") or ())
            if not hashes and self.hashes_from_inputs and input_files:
                try:
                    hashes.update(self.hashes_from_inputs(input_files))
                except Exception as exc:
                    log("WARNING: could not read git hashes for %s: %r" % (target, exc))

        # 2) Final merge into a staging file; NEVER pass -k here. Renamed over <dataset>.root only on rc==0.
        staged_final = os.path.join(work_dir, STAGED_FINAL_NAME)
        if os.path.exists(staged_final):
            os.remove(staged_final)
        final_out = os.path.join(self.out_dir, target + ".root")
        self.pool.submit(target, "%s (final)" % target, self._hadd_cmd(staged_final, parts, skip_bad=False),
                         os.path.join(work_dir, ".hadd_final.stderr"), [staged_final],
                         self._on_final_done(target, work_dir, staged_final, final_out, final_log,
                                             sorted(hashes)))

    def _on_sub_done(self, target, i, sub_out, target_log_dir, state):
        def done(rc, lines):
            state["pending"] -= 1
            if rc != 0:
                state["failed"] = True
                if os.path.exists(sub_out):
                    try:
                        os.remove(sub_out)
                    except OSError:
                        pass
            if lines or rc != 0:
                _append_log(os.path.join(target_log_dir, "%s_%d.err" % (target, i)), lines, rc)
        return done

    def _on_final_done(self, target, work_dir, staged_final, final_out, final_log, hashes):
        def done(rc, lines):
            if lines or rc != 0:
                _append_log(final_log, lines, rc)
            if rc != 0:
                if os.path.exists(staged_final):
                    os.remove(staged_final)
                log("ERROR: final merge failed for %s (rc=%d); previous %s left untouched"
                    % (target, rc, final_out))
                self._fail(target)
                return
            if self.finalize_output:
                self.finalize_output(staged_final, hashes)
            os.replace(staged_final, final_out)
            safe_rmtree(work_dir, self.out_dir)
            self.merged.append(target)
        return done


def run(opts, script_name, skip_list=(), redo_list=(), stage_file=None,
        hashes_from_inputs=None, finalize_output=None):
    """Merge every dataset subdirectory of opts.in_dir. Returns a process exit code."""
    if stage_file is None:
        raise ValueError("stage_file is required")
    return _Merger(opts, script_name, skip_list, redo_list, stage_file,
                   hashes_from_inputs, finalize_output).run()
