#!/usr/bin/env python3
"""Merge every <era>_EventCount directory into root/EventCount/<era>/<dataset>.root.

Each era runs scripts/DO_hadd_Meta.py (server-safe engine, see python/SafeHadd.py).

Recommended launch on the shared login node (stop everything with: kill -TERM <pid>):
   cd $CMSSW_BASE/src/SUSYCascades && cmsenv
   nohup nice -n 19 ionice -c2 -n7 python3 -u scripts/HADD_EventCount.py --only Summer22EE_130X -j 2 > HADD_EventCount.debug 2>&1 &
"""
import os, argparse, shlex, signal, subprocess, sys, time

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
_CHILD = None
_SIGTERM_GRACE_S = 60
_SIGKILL_GRACE_S = 30


def _group_alive(pgid):
    try:
        os.killpg(pgid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def _stop_child_group():
    """SIGTERM (then SIGKILL) the whole `DO_hadd_Meta.py | tee` group and wait until every member exits."""
    proc = _CHILD
    if proc is None:
        return
    pgid = proc.pid
    for sig, grace in ((signal.SIGTERM, _SIGTERM_GRACE_S), (signal.SIGKILL, _SIGKILL_GRACE_S)):
        try:
            os.killpg(pgid, sig)
        except ProcessLookupError:
            pass
        deadline = time.time() + grace
        while True:
            if proc.poll() is None:
                rem = deadline - time.time()
                if rem > 0:
                    try:
                        proc.wait(timeout=min(0.5, rem))
                    except subprocess.TimeoutExpired:
                        pass
            if proc.poll() is not None and not _group_alive(pgid):
                return
            if time.time() >= deadline:
                break
            time.sleep(0.2)


def _install_signal_handlers():
    def _handler(signum, frame):
        for sig in (signal.SIGTERM, signal.SIGHUP):
            signal.signal(sig, signal.SIG_IGN)
        print(f"Received signal {signum}: stopping the running era and exiting", flush=True)
        raise SystemExit(128 + signum)

    signal.signal(signal.SIGTERM, _handler)
    if signal.getsignal(signal.SIGHUP) != signal.SIG_IGN:  # keep nohup semantics
        signal.signal(signal.SIGHUP, _handler)


def run_command(command, dryrun):
    global _CHILD
    if dryrun:
        print(f"Command to be executed: {command}", flush=True)
        return
    print(f"Executing: {command}", flush=True)
    # Own process group, so the whole pipeline can be stopped together on SIGTERM/SIGHUP/Ctrl-C.
    _CHILD = subprocess.Popen(["bash", "-o", "pipefail", "-c", command], start_new_session=True)
    try:
        rc = _CHILD.wait()
    except BaseException:
        _stop_child_group()
        raise
    finally:
        _CHILD = None
    if rc != 0:
        raise subprocess.CalledProcessError(rc, command)


def process_event_count_dirs(input_dir, output_dir, dryrun, only=None, skip=None, max_procs=2,
                             extra_args=(), keep_going=False):
    if dryrun:
        print("Doing dryrun")
    else:
        # Ensure output and log directories exist
        os.makedirs(output_dir, exist_ok=True)
        os.makedirs("HADD_logs", exist_ok=True)

    excluded_dirs = [] + list(skip or [])  # e.g. ["102X"] # preUL
    # List all subdirectories in input_dir that contain '_EventCount'
    # Excluding directories that we want to skip
    subdirs = [
        d for d in sorted(os.listdir(input_dir))
        if "_EventCount" in d and os.path.isdir(os.path.join(input_dir, d))
        and not any(excluded in d for excluded in excluded_dirs)
    ]
    if only:
        wanted = set(only)
        subdirs = [d for d in subdirs if d in wanted or d.replace("_EventCount", "") in wanted]
        matched = set(subdirs) | {d.replace("_EventCount", "") for d in subdirs}
        unknown = sorted(wanted - matched)
        if unknown:
            print(f"ERROR: --only names not found (or excluded by --skip) in {input_dir}: {unknown}", flush=True)
            sys.exit(2)
    print("Subdirs to process", subdirs, flush=True)

    script = os.path.join(REPO_ROOT, "scripts", "DO_hadd_Meta.py")
    failed_eras = []
    for subdir in subdirs:
        subdir_cleaned = subdir.replace("_EventCount", "")
        input_path = os.path.join(input_dir, subdir)
        output_path = os.path.join(output_dir, subdir_cleaned)
        if not dryrun:
            os.makedirs(output_path, exist_ok=True)
        args = ["python3", "-u", script, "-idir", input_path, "-odir", output_path,
                "-j", str(max_procs)] + list(extra_args)
        command = (
            " ".join(shlex.quote(a) for a in args)
            + " | tee " + shlex.quote(os.path.join("HADD_logs", f"HADD_{subdir}.debug"))
        )
        try:
            run_command(command, dryrun)
        except subprocess.CalledProcessError as exc:
            if not keep_going:
                raise
            print(f"ERROR: era {subdir} failed (exit code {exc.returncode}); continuing (--keep-going)", flush=True)
            failed_eras.append((subdir, exc.returncode))

    if failed_eras:
        print(f"ERROR: {len(failed_eras)} era(s) failed:", flush=True)
        for subdir, rc in failed_eras:
            print(f"  - {subdir} (exit code {rc})", flush=True)
        raise subprocess.CalledProcessError(1, "HADD_EventCount.py")


def default_output_dir():
    cmssw_base = os.getenv("CMSSW_BASE")
    if cmssw_base:
        return os.path.join(cmssw_base, "src", "SUSYCascades", "root", "EventCount")
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    return os.path.join(repo_root, "root", "EventCount")


if __name__ == "__main__":
    start_time = time.time()
    parser = argparse.ArgumentParser(description="Process EventCount directories and merge ROOT files.")
    parser.add_argument("-i", "--input", default=f"/ospool/cms-user/{os.getenv('USER', 'user')}/EventCount/root/", help="Input directory")
    parser.add_argument("-o", "--output", default=default_output_dir(), help="Output directory")
    parser.add_argument("--dryrun", action='store_true', help="Do not run commands, just print to terminal")
    parser.add_argument("--only", nargs="+", default=None, metavar="ERA",
                        help="only these eras (e.g. Summer22EE_130X or Summer22EE_130X_EventCount)")
    parser.add_argument("--skip", nargs="+", default=None, metavar="SUBSTR",
                        help="skip input dirs containing any of these substrings")
    parser.add_argument("-j", "--max-procs", type=int, default=2,
                        help="max concurrent hadd processes per era (default: 2)")
    parser.add_argument("--stall-timeout-min", type=float, default=None,
                        help="passed to DO_hadd_Meta.py (default there: 120)")
    parser.add_argument("--max-runtime-hours", type=float, default=None,
                        help="passed to DO_hadd_Meta.py (default there: no limit)")
    parser.add_argument("--min-free-gb", type=float, default=None,
                        help="passed to DO_hadd_Meta.py (default there: 50)")
    parser.add_argument("--keep-going", action='store_true',
                        help="continue to later eras if one era has failed datasets (still exits 1 at end)")
    args = parser.parse_args()

    extra = []
    if args.stall_timeout_min is not None:
        extra += ["--stall-timeout-min", str(args.stall_timeout_min)]
    if args.max_runtime_hours is not None:
        extra += ["--max-runtime-hours", str(args.max_runtime_hours)]
    if args.min_free_gb is not None:
        extra += ["--min-free-gb", str(args.min_free_gb)]

    if not args.dryrun:
        _install_signal_handlers()
    try:
        process_event_count_dirs(args.input, args.output, args.dryrun, only=args.only, skip=args.skip,
                                 max_procs=args.max_procs, extra_args=extra, keep_going=args.keep_going)
    except subprocess.CalledProcessError as exc:
        print(f"ERROR: an era failed (exit code {exc.returncode}); stopping. See HADD_logs/.", flush=True)
        sys.exit(1)

    print("Finished Merging All Files")
    print("------------------------------")
    end_time = time.time()

    total_time_seconds = end_time - start_time
    total_time_minutes = total_time_seconds / 60
    total_time_hours = total_time_minutes / 60

    print("Total for all files time: {0:.2f} seconds = {1:.2f} minutes = {2:.2f} hours".format(total_time_seconds, total_time_minutes, total_time_hours))
