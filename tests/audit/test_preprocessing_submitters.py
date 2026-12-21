#!/usr/bin/env python3
"""Validation tests for 106X/130X preprocessing submitters and companion scripts."""

import os
import re
import shlex
import subprocess
import sys
import tempfile

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "python"))

from HaddHelpers import resolve_hadd_root_files, run_hadd  # noqa: E402

EXPECTED_LISTS = {
    # 106X UL MC background (4)
    "samples/NANO/Lists/Summer20UL16APV_106X.list",
    "samples/NANO/Lists/Summer20UL16_106X.list",
    "samples/NANO/Lists/Summer20UL17_106X.list",
    "samples/NANO/Lists/Summer20UL18_106X.list",
    # 106X UL SMS (4)
    "samples/NANO/Lists/Summer20UL16APV_106X_SMS.list",
    "samples/NANO/Lists/Summer20UL16_106X_SMS.list",
    "samples/NANO/Lists/Summer20UL17_106X_SMS.list",
    "samples/NANO/Lists/Summer20UL18_106X_SMS.list",
    # 106X UL SMS FastSim (4)
    "samples/NANO/Lists/Summer20UL16APV_106X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer20UL16_106X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer20UL17_106X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer20UL18_106X_SMS_FastSim.list",
    # 106X UL SMS LLP (4)
    "samples/NANO/Lists/Summer20UL16APV_106X_SMS_LLP.list",
    "samples/NANO/Lists/Summer20UL16_106X_SMS_LLP.list",
    "samples/NANO/Lists/Summer20UL17_106X_SMS_LLP.list",
    "samples/NANO/Lists/Summer20UL18_106X_SMS_LLP.list",
    # 130X Run 3 MC background (6)
    "samples/NANO/Lists/Summer22_130X.list",
    "samples/NANO/Lists/Summer22EE_130X.list",
    "samples/NANO/Lists/Summer23_130X.list",
    "samples/NANO/Lists/Summer23BPix_130X.list",
    "samples/NANO/Lists/Summer24_130X.list",
    "samples/NANO/Lists/Summer25_130X.list",
    # 130X Run 3 SMS FastSim (6)
    "samples/NANO/Lists/Summer22_130X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer22EE_130X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer23_130X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer23BPix_130X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer24_130X_SMS_FastSim.list",
    "samples/NANO/Lists/Summer25_130X_SMS_FastSim.list",
    # 130X Run 3 SMS FullSim (6)
    "samples/NANO/Lists/Summer22_130X_SMS_FullSim.list",
    "samples/NANO/Lists/Summer22EE_130X_SMS_FullSim.list",
    "samples/NANO/Lists/Summer23_130X_SMS_FullSim.list",
    "samples/NANO/Lists/Summer23BPix_130X_SMS_FullSim.list",
    "samples/NANO/Lists/Summer24_130X_SMS_FullSim.list",
    "samples/NANO/Lists/Summer25_130X_SMS_FullSim.list",
    # 130X Run 3 SMS private (1)
    "samples/NANO/Lists/Summer22_130X_SMS_private.list",
    # 130X Run 3 Cascades (2)
    "samples/NANO/Lists/Summer22_130X_Cascades.list",
    "samples/NANO/Lists/Summer23BPix_130X_Cascades.list",
}

assert len(EXPECTED_LISTS) == 37, f"Expected 37 lists, got {len(EXPECTED_LISTS)}"


def parse_submitter_shell(rel_path):
    full_path = os.path.join(REPO_ROOT, rel_path)
    with open(full_path, "r") as fh:
        content = fh.read()
    assert "102X" not in content, f"{rel_path} still contains legacy 102X reference"

    entries = {}
    for lineno, raw in enumerate(content.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if not line.startswith("python3 "):
            continue
        tokens = shlex.split(line)
        assert "-list" in tokens, f"{rel_path}:{lineno}: missing -list"
        list_path = tokens[tokens.index("-list") + 1]
        assert list_path not in entries, f"{rel_path}:{lineno}: duplicate list {list_path}"
        entries[list_path] = set(tokens)
    return entries


def test_shell_wrappers_and_lists():
    obsolete = os.path.join(REPO_ROOT, "scripts", "submit_histograms.sh")
    assert not os.path.exists(obsolete), "scripts/submit_histograms.sh must be removed"

    ec_entries = parse_submitter_shell("scripts/submit_event_count.sh")
    hist_entries = parse_submitter_shell("scripts/hist_submitter.sh")

    for name, entries in [
        ("scripts/submit_event_count.sh", ec_entries),
        ("scripts/hist_submitter.sh", hist_entries),
    ]:
        missing = EXPECTED_LISTS - set(entries.keys())
        extra = set(entries.keys()) - EXPECTED_LISTS
        assert not missing, f"{name} missing lists: {sorted(missing)}"
        assert not extra, f"{name} unexpected lists: {sorted(extra)}"

    # Verify every .list and referenced .txt exists on disk
    for list_rel in sorted(EXPECTED_LISTS):
        list_abs = os.path.join(REPO_ROOT, list_rel)
        assert os.path.isfile(list_abs), f"Missing list file: {list_rel}"
        with open(list_abs, "r") as fh:
            for raw in fh:
                entry = raw.strip()
                if not entry or "#" in entry:
                    continue
                txt_abs = os.path.join(REPO_ROOT, entry)
                assert os.path.isfile(txt_abs), f"{list_rel} references missing file: {entry}"

    # Verify flag invariants
    for list_rel, flags in ec_entries.items():
        assert "--connect" in flags, f"submit_event_count.sh missing --connect on {list_rel}"
        if "_SMS" in list_rel:
            assert "--sms" in flags, f"submit_event_count.sh missing --sms on {list_rel}"
        if "_SMS_LLP" in list_rel:
            assert "--llp" in flags, f"submit_event_count.sh missing --llp on {list_rel}"
        if "_SMS_private" in list_rel:
            assert "--privateMC" in flags, f"submit_event_count.sh missing --privateMC on {list_rel}"
        if "_Cascades" in list_rel:
            assert "--cascades" in flags, f"submit_event_count.sh missing --cascades on {list_rel}"
            assert "--sms" not in flags, f"submit_event_count.sh should not pass --sms on {list_rel}"

    for list_rel, flags in hist_entries.items():
        assert "--force" in flags, f"hist_submitter.sh missing --force on {list_rel}"
        if "_SMS" in list_rel:
            assert "--sms" in flags, f"hist_submitter.sh missing --sms on {list_rel}"
        if "_SMS_FastSim" in list_rel:
            assert "--fastsim" in flags, f"hist_submitter.sh missing --fastsim on {list_rel}"
        else:
            assert "--fastsim" not in flags, f"hist_submitter.sh unexpected --fastsim on {list_rel}"
        if "_SMS_LLP" in list_rel:
            assert "--llp" in flags, f"hist_submitter.sh missing --llp on {list_rel}"
        else:
            assert "--llp" not in flags, f"hist_submitter.sh unexpected --llp on {list_rel}"
        if "_SMS_private" in list_rel:
            assert "--privateMC" in flags, f"hist_submitter.sh missing --privateMC on {list_rel}"
        if "_Cascades" in list_rel:
            assert "--cascades" in flags, f"hist_submitter.sh missing --cascades on {list_rel}"
            assert "--sms" not in flags, f"hist_submitter.sh should not pass --sms on {list_rel}"


def test_help_cli():
    scripts = [
        "scripts/condor_submit_nano_cmslpc_eventCount.py",
        "scripts/condor_submit_nano_connect_histograms.py",
        "scripts/HADD_EventCount.py",
        "scripts/HADD_Hists.py",
    ]
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for script in scripts:
        proc = subprocess.run(
            [sys.executable, os.path.join(REPO_ROOT, script), "--help"],
            cwd=REPO_ROOT,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert proc.returncode == 0, f"{script} --help failed (rc={proc.returncode}): {proc.stderr}"
        assert "TypeError" not in proc.stderr and "Traceback" not in proc.stderr, (
            f"{script} --help raised error: {proc.stderr}"
        )


def test_hadd_dryrun():
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("CMSSW_BASE", None)

    with tempfile.TemporaryDirectory() as tmp:
        ec_in = os.path.join(tmp, "ec_in")
        ec_out = os.path.join(tmp, "ec_out")
        os.makedirs(os.path.join(ec_in, "Summer24_130X_SMS_FastSim_EventCount"))

        proc = subprocess.run(
            [
                sys.executable,
                os.path.join(REPO_ROOT, "scripts", "HADD_EventCount.py"),
                "-i", ec_in,
                "-o", ec_out,
                "--dryrun",
            ],
            cwd=tmp,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert proc.returncode == 0, f"HADD_EventCount.py --dryrun failed: {proc.stderr}"
        assert not os.path.exists(ec_out), "HADD_EventCount.py --dryrun must not create output dir"
        assert not os.path.exists(os.path.join(tmp, "HADD_logs")), (
            "HADD_EventCount.py --dryrun must not create HADD_logs"
        )
        assert os.path.join(ec_out, "Summer24_130X_SMS_FastSim") in proc.stdout

        h_in = os.path.join(tmp, "h_in")
        h_out = os.path.join(tmp, "h_out")
        os.makedirs(os.path.join(h_in, "Summer24_130X_SMS_FastSim"))
        os.makedirs(os.path.join(h_in, "Summer24_130X_SMS_HISTS"))

        proc = subprocess.run(
            [
                sys.executable,
                os.path.join(REPO_ROOT, "scripts", "HADD_Hists.py"),
                "-i", h_in,
                "-o", h_out,
                "--dryrun",
            ],
            cwd=tmp,
            env=env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert proc.returncode == 0, f"HADD_Hists.py --dryrun failed: {proc.stderr}"
        assert not os.path.exists(h_out), "HADD_Hists.py --dryrun must not create output dir"
        assert not os.path.exists(os.path.join(tmp, "HADD_logs")), (
            "HADD_Hists.py --dryrun must not create HADD_logs"
        )
        assert "_HISTS_HISTS" not in proc.stdout, f"Double _HISTS appended: {proc.stdout}"
        assert os.path.join(h_out, "Summer24_130X_SMS_FastSim_HISTS") in proc.stdout
        assert os.path.join(h_out, "Summer24_130X_SMS_HISTS") in proc.stdout


def test_hadd_glob_deduplication():
    with tempfile.TemporaryDirectory() as tmp:
        # BtagSF overlapping SMS dirs
        btag_base = os.path.join(tmp, "BtagSF")
        dirs = [
            "Summer24_130X_SMS_HISTS",
            "Summer24_130X_SMS_FastSim_HISTS",
            "Summer24_130X_SMS_FullSim_HISTS",
            "Summer24_130X_SMS_TChiWZ_HISTS",
        ]
        for d in dirs:
            os.makedirs(os.path.join(btag_base, d))

        def touch(rel):
            with open(os.path.join(btag_base, rel), "w") as fh:
                fh.write("")

        touch("Summer24_130X_SMS_HISTS/SMS-TChiWZ_Summer24_130X.root")
        touch("Summer24_130X_SMS_HISTS/SMS-LegacyOnly_Summer24_130X.root")
        touch("Summer24_130X_SMS_FastSim_HISTS/SMS-TChiWZ_Summer24_130X.root")
        touch("Summer24_130X_SMS_FullSim_HISTS/SMS-FullSimOnly_Summer24_130X.root")
        touch("Summer24_130X_SMS_TChiWZ_HISTS/SMS-TChiWZ_Summer24_130X.root")

        resolved = resolve_hadd_root_files(
            btag_base, "Summer24_130X", do_sms=True, suffix="_HISTS", warn=False
        )
        basenames = [os.path.basename(p) for p in resolved]
        assert len(basenames) == len(set(basenames)), f"Duplicate basenames: {resolved}"
        assert set(basenames) == {
            "SMS-TChiWZ_Summer24_130X.root",
            "SMS-LegacyOnly_Summer24_130X.root",
            "SMS-FullSimOnly_Summer24_130X.root",
        }
        tchiwz_path = [p for p in resolved if os.path.basename(p) == "SMS-TChiWZ_Summer24_130X.root"][0]
        assert "Summer24_130X_SMS_FastSim_HISTS" in tchiwz_path, (
            f"Expected FastSim split dir to take precedence, got {tchiwz_path}"
        )

        # EventCount overlapping SMS dirs
        ec_base = os.path.join(tmp, "EventCount")
        for d in ["Summer24_130X_SMS", "Summer24_130X_SMS_FastSim"]:
            os.makedirs(os.path.join(ec_base, d))
            with open(os.path.join(ec_base, d, "SMS-TChiWW_Summer24_130X.root"), "w") as fh:
                fh.write("")
        ec_resolved = resolve_hadd_root_files(
            ec_base, "Summer24_130X", do_sms=True, suffix="", warn=False
        )
        assert len(ec_resolved) == 1
        assert "Summer24_130X_SMS_FastSim" in ec_resolved[0]


def test_hist_checkfiles():
    path = os.path.join(REPO_ROOT, "scripts", "hist_checkfiles.sh")
    with open(path, "r") as fh:
        lines = fh.readlines()
    content = "".join(lines)

    for era in ("Summer20UL16APV_106X", "Summer20UL16_106X", "Summer20UL17_106X", "Summer20UL18_106X"):
        assert f"{era}_SMS_FastSim_HISTS/" in content, f"hist_checkfiles.sh missing {era}_SMS_FastSim_HISTS"

    for era in ("Summer22_130X", "Summer22EE_130X", "Summer23_130X", "Summer23BPix_130X", "Summer24_130X", "Summer25_130X"):
        assert f"{era}_SMS_FastSim_HISTS/" in content, f"hist_checkfiles.sh missing {era}_SMS_FastSim_HISTS"
        assert f"{era}_SMS_FullSim_HISTS/" in content, f"hist_checkfiles.sh missing {era}_SMS_FullSim_HISTS"

    for lineno, line in enumerate(lines, start=1):
        if "CheckFiles.py" not in line:
            continue
        assert len(re.findall(r"(?:^|\s)-l\s", line)) <= 1, f"hist_checkfiles.sh:{lineno}: duplicate -l"
        assert len(re.findall(r"(?:^|\s)-t\s", line)) <= 1, f"hist_checkfiles.sh:{lineno}: duplicate -t"


def test_dryrun_preserves_existing_target():
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    with tempfile.TemporaryDirectory() as tmp:
        ds_txt = os.path.join(tmp, "DummyDataset.txt")
        with open(ds_txt, "w") as fh:
            fh.write("root://cmseos.fnal.gov//store/user/dummy/Summer24_130X/DummyDataset.root\n")

        list_path = os.path.join(tmp, "Summer24_130X_DryRunTest.list")
        with open(list_path, "w") as fh:
            fh.write(ds_txt + "\n")

        # Pre-create existing TARGET dirs with sentinel files
        ec_target = os.path.join(tmp, "Summer24_130X_DryRunTest_EventCount")
        ec_sentinel = os.path.join(ec_target, "sentinel.txt")
        os.makedirs(ec_target)
        with open(ec_sentinel, "w") as fh:
            fh.write("keep-ec\n")

        hist_target = os.path.join(tmp, "Summer24_130X_DryRunTest_HISTS")
        hist_sentinel = os.path.join(hist_target, "sentinel.txt")
        os.makedirs(hist_target)
        with open(hist_sentinel, "w") as fh:
            fh.write("keep-hist\n")

        run_env = env.copy()
        run_env["PWD"] = tmp

        ec_proc = subprocess.run(
            [
                sys.executable,
                os.path.join(REPO_ROOT, "scripts", "condor_submit_nano_cmslpc_eventCount.py"),
                "--connect",
                "-list", list_path,
                "--dry-run",
            ],
            cwd=REPO_ROOT,
            env=run_env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert ec_proc.returncode == 0, f"EventCount --dry-run failed: {ec_proc.stderr}\n{ec_proc.stdout}"
        assert os.path.isfile(ec_sentinel), "EventCount --dry-run deleted existing TARGET dir!"
        assert os.path.isdir(ec_target + "_dryrun"), "EventCount --dry-run did not redirect to _dryrun dir"

        hist_proc = subprocess.run(
            [
                sys.executable,
                os.path.join(REPO_ROOT, "scripts", "condor_submit_nano_connect_histograms.py"),
                "--force",
                "-list", list_path,
                "--dry-run",
            ],
            cwd=REPO_ROOT,
            env=run_env,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        assert hist_proc.returncode == 0, f"Histograms --dry-run failed: {hist_proc.stderr}\n{hist_proc.stdout}"
        assert os.path.isfile(hist_sentinel), "Histograms --dry-run deleted existing TARGET dir!"
        assert os.path.isdir(hist_target + "_dryrun"), "Histograms --dry-run did not redirect to _dryrun dir"


def test_hadd_return_code_checks():
    import importlib.util

    for script_name in ("HADD_EventCount.py", "HADD_Hists.py"):
        script_path = os.path.join(REPO_ROOT, "scripts", script_name)
        spec = importlib.util.spec_from_file_location(script_name[:-3], script_path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        # Dry-run must not execute the failing pipeline
        mod.run_command("false | tee /dev/null", dryrun=True)

        # Non-dryrun must detect failure in left side of `| tee` via pipefail
        raised = False
        try:
            mod.run_command("false | tee /dev/null", dryrun=False)
        except subprocess.CalledProcessError as exc:
            raised = exc.returncode != 0
        assert raised, f"{script_name}: run_command swallowed non-zero pipeline exit code"

    # condor_submit_nano_connect_ntuples.py must use run_hadd for FilterEff.root
    submitter_path = os.path.join(REPO_ROOT, "scripts", "condor_submit_nano_connect_ntuples.py")
    with open(submitter_path, "r") as fh:
        submitter_src = fh.read()
    assert 'run_hadd(config + "FilterEff.root"' in submitter_src, (
        "condor_submit_nano_connect_ntuples.py must use run_hadd for FilterEff.root"
    )
    assert 'os.system("hadd "+config+"FilterEff.root' not in submitter_src, (
        "condor_submit_nano_connect_ntuples.py must not use unchecked os.system for FilterEff hadd"
    )
    assert "if ec_files or not DO_DATA:" in submitter_src, (
        "condor_submit_nano_connect_ntuples.py must allow empty EventCount glob for Data while keeping MC strict"
    )
    assert "if fe_files or DO_SMS:" in submitter_src, (
        "condor_submit_nano_connect_ntuples.py must allow empty FilterEff glob for non-SMS/Data while keeping SMS strict"
    )
    assert "if btag_files or not DO_DATA:" in submitter_src, (
        "condor_submit_nano_connect_ntuples.py must allow empty BtagSF glob for Data while keeping MC strict"
    )

    # run_hadd must raise RuntimeError on empty input list
    with tempfile.TemporaryDirectory() as tmp:
        empty_raised = False
        try:
            run_hadd(os.path.join(tmp, "FilterEff.root"), [])
        except RuntimeError:
            empty_raised = True
        assert empty_raised, "run_hadd did not raise RuntimeError on empty input list"


def test_a2_jes_submitter_flags():
    """Item A2: condor_submit_nano_connect_ntuples.py validates --JESreduced/--JESfull and forwards on MC only."""
    submitter = os.path.join(REPO_ROOT, "scripts", "condor_submit_nano_connect_ntuples.py")

    # 1. --JESreduced without --sys must fail non-zero
    r1 = subprocess.run(
        [sys.executable, submitter, "--JESreduced"],
        capture_output=True, text=True, cwd=REPO_ROOT
    )
    assert r1.returncode != 0, "Expected non-zero exit for --JESreduced without --sys"
    assert "require --sys" in r1.stderr, f"Unexpected stderr: {r1.stderr}"

    # 2. --JESfull without --sys must fail non-zero
    r2 = subprocess.run(
        [sys.executable, submitter, "--JESfull"],
        capture_output=True, text=True, cwd=REPO_ROOT
    )
    assert r2.returncode != 0, "Expected non-zero exit for --JESfull without --sys"
    assert "require --sys" in r2.stderr, f"Unexpected stderr: {r2.stderr}"

    # 3. --sys --JESreduced --JESfull must fail non-zero (mutually exclusive)
    r3 = subprocess.run(
        [sys.executable, submitter, "--sys", "--JESreduced", "--JESfull"],
        capture_output=True, text=True, cwd=REPO_ROOT
    )
    assert r3.returncode != 0, "Expected non-zero exit for --sys --JESreduced --JESfull"
    assert "mutually exclusive" in r3.stderr, f"Unexpected stderr: {r3.stderr}"

    # 4. Verify write_sh and write_sh_single forwarding for MC vs Data
    import importlib.util
    spec = importlib.util.spec_from_file_location("condor_sub_a2", submitter)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    # Set required module globals used by write_sh / write_sh_single
    mod.jobEXE = "run.sh"
    mod.TREE = "Events"
    mod.DO_SMS = 0
    mod.DO_LLP = 0
    mod.DO_CASCADES = 0
    mod.DO_PRIVATEMC = 0
    mod.FASTSIM = 0
    mod.SLIM = 1
    mod.EVTCNT = "ec.root"
    mod.FILTEREFF = "fe.root"
    mod.JSON = "cert.json"
    mod.PUFOLD = "pu"
    mod.BTAGFOLD = "btag"
    mod.LEPFOLD = "lep"
    mod.JMEFOLD = "jme"
    mod.JECFILE = "jec.json"
    mod.JVMFILE = "jvm.json"
    mod.METFILE = "met.json"
    mod.PREFIREFILE = "prefire.root"
    mod.XSJSONFILE = "xs.json"
    mod.XSCSVFILE = "xs.csv"
    mod.TARGET = "/tmp/target/"

    with tempfile.TemporaryDirectory() as tmp:
        cases = [
            # (DO_DATA, SYS, JES_REDUCED, JES_FULL, expect_present, expect_absent)
            (0, 1, 1, 0, ["--sys ", "--JESreduced "], ["--JESfull "]),
            (0, 1, 0, 1, ["--sys ", "--JESfull "],    ["--JESreduced "]),
            (1, 1, 1, 0, ["--data "],                 ["--sys ", "--JESreduced ", "--JESfull "]),
            (1, 1, 0, 1, ["--data "],                 ["--sys ", "--JESreduced ", "--JESfull "]),
        ]
        for idx, (do_data, sys_f, jes_red, jes_full, present, absent) in enumerate(cases):
            mod.DO_DATA = do_data
            mod.SYS = sys_f
            mod.JES_REDUCED = jes_red
            mod.JES_FULL = jes_full

            f_multi = os.path.join(tmp, f"multi_{idx}.sub")
            f_single = os.path.join(tmp, f"single_{idx}.sub")
            mod.write_sh(f_multi, "in.list", "/tmp/out.root", "l", "o", "e", "DS", "FT", "N")
            mod.write_sh_single(f_single, "in.list", "/tmp/out.root", "l", "o", "e", "DS", "FT", 1, "N")

            for fn in (f_multi, f_single):
                with open(fn) as _fh:
                    content = _fh.read()
                arg_line = [ln for ln in content.splitlines() if ln.startswith("Arguments = ")][0]
                for tok in present:
                    assert tok in arg_line, f"Case {idx} ({fn}): expected {tok!r} in {arg_line!r}"
                for tok in absent:
                    assert tok not in arg_line, f"Case {idx} ({fn}): unexpected {tok!r} in {arg_line!r}"


if __name__ == "__main__":
    test_shell_wrappers_and_lists()
    test_help_cli()
    test_hadd_dryrun()
    test_hadd_glob_deduplication()
    test_hist_checkfiles()
    test_dryrun_preserves_existing_target()
    test_hadd_return_code_checks()
    test_a2_jes_submitter_flags()
    print("test_preprocessing_submitters: PASS (all 8 test groups)")
