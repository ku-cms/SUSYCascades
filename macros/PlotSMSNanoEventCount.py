#!/usr/bin/env python3
"""Check NanoAOD GenModel_* branches and plot 2D EventCounts for SMS samples.

Matches the binning, formatting, and output style of macros/PlotSMSNtupleEventCount.C,
reading NanoAOD Events/Runs trees over XRootD via uproot before plotting with PyROOT.

Run from the repository root after cmsenv:
  python3 macros/PlotSMSNanoEventCount.py
  python3 macros/PlotSMSNanoEventCount.py --output-dir plots/SMS_TChiWW --workers 12
  python3 macros/PlotSMSNanoEventCount.py --sample TChiWW_Summer20UL18_NANO=samples/NANO/Summer20UL18_106X_SMS/SMS-TChiWW_genHT-50_genMET-80_TuneCP5_13TeV-madgraphMLM-pythia8.txt
"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
import re
import sys
import time

import uproot


DEFAULT_SAMPLES = [
    (
        "TChiWW_Summer20UL17_NANO",
        "samples/NANO/Summer20UL17_106X_SMS/SMS-TChiWW_genHT-50_genMET-80_TuneCP5_13TeV-madgraphMLM-pythia8.txt",
    ),
    (
        "TChiWW_Summer24_NANO",
        "samples/NANO/Summer24_130X_SMS/SMS-TChiWW_Bin-genHT-50-genMET-80_TuneCP5_13p6TeV_madgraphMLM-pythia8.txt",
    ),
]

RE_HIGGSINO = re.compile(
    r"^GenModel_.*_mN2_?([0-9]+(?:p[0-9]+)?)(?:_mC1_?[0-9]+(?:p[0-9]+)?)?_mN1_?([0-9]+(?:p[0-9]+)?)(?:_ctau_?[0-9]+(?:p[0-9]+)?)?$",
    re.IGNORECASE,
)
RE_TAGGED = re.compile(
    r"^GenModel_.*_(?:mN2|mC1|mNLSP|mStop|mSbottom|mGluino|mSquark|mSlep)_?([0-9]+(?:p[0-9]+)?)_(?:mN1|mLSP)_?([0-9]+(?:p[0-9]+)?)(?:_ctau_?[0-9]+(?:p[0-9]+)?)?$",
    re.IGNORECASE,
)
RE_PAIR = re.compile(r"^GenModel_.+_([0-9]+(?:p[0-9]+)?)_([0-9]+(?:p[0-9]+)?)$")


def parse_genmodel_branch_name(name):
    """Parse (MP, MC) in GeV from a GenModel_* branch name, matching SMSGenModelReader."""
    if not name.startswith("GenModel_"):
        return None
    match = RE_HIGGSINO.match(name) or RE_TAGGED.match(name) or RE_PAIR.match(name)
    if not match:
        return None
    mp = float(match.group(1).replace("p", "."))
    mc = float(match.group(2).replace("p", "."))
    if mp <= 0.0 or mc < 0.0 or mc > mp:
        return None
    return mp, mc


def read_sample_list(list_path):
    """Read non-empty, non-comment file paths from a sample list."""
    urls = []
    with open(list_path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.split("#", 1)[0].strip()
            if line:
                urls.append(line)
    return urls


def inspect_nano_file(url):
    """Inspect one NanoAOD file via uproot and return per-GenModel event counts."""
    last_err = None
    for attempt in range(1, 4):
        try:
            with uproot.open(url, timeout=90) as handle:
                ev = handle["Events"]
                n_events = int(ev.num_entries)
                gm_branches = [k for k in ev.keys() if k.startswith("GenModel_")]
                if not gm_branches:
                    return {
                        "url": url,
                        "ok": True,
                        "n_events": n_events,
                        "counts": {},
                        "no_genmodel": True,
                        "used_fallback": False,
                        "mismatch": n_events,
                        "error": None,
                    }

                counts = {}
                used_fallback = False
                need_events_fallback = True

                if "Runs" in handle:
                    runs = handle["Runs"]
                    runs_keys = set(runs.keys())
                    rc_names = {
                        br: "genEventCount_" + br[len("GenModel_") :]
                        for br in gm_branches
                    }
                    if all(rc in runs_keys for rc in rc_names.values()):
                        runs_arr = runs.arrays(
                            filter_name="genEventCount_*", library="np"
                        )
                        for br, rc in rc_names.items():
                            counts[br] = int(runs_arr[rc].sum())
                        if sum(counts.values()) == n_events:
                            need_events_fallback = False

                if need_events_fallback:
                    used_fallback = True
                    counts = {}
                    ev_arr = ev.arrays(gm_branches, library="np")
                    for br in gm_branches:
                        counts[br] = int(ev_arr[br].sum())

                mismatch = n_events - sum(counts.values())
                return {
                    "url": url,
                    "ok": True,
                    "n_events": n_events,
                    "counts": counts,
                    "no_genmodel": False,
                    "used_fallback": used_fallback,
                    "mismatch": mismatch,
                    "error": None,
                }
        except Exception as exc:  # noqa: BLE001
            last_err = f"{type(exc).__name__}: {exc}"
            if attempt < 3:
                time.sleep(2 * attempt)

    return {
        "url": url,
        "ok": False,
        "n_events": 0,
        "counts": {},
        "no_genmodel": False,
        "used_fallback": False,
        "mismatch": 0,
        "error": last_err,
    }


def collect_sample_counts(label, list_path, workers):
    """Scan all NanoAOD files in list_path and aggregate GenModel_* counts."""
    urls = read_sample_list(list_path)
    if not urls:
        raise RuntimeError(f"No URLs found in {list_path}")

    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(inspect_nano_file, url): url for url in urls}
        for fut in as_completed(futures):
            results.append(fut.result())
    elapsed = time.time() - t0

    n_ok = sum(1 for r in results if r["ok"])
    failed = [r for r in results if not r["ok"]]
    no_gm_files = [r["url"] for r in results if r["ok"] and r["no_genmodel"]]
    fallback_files = [r["url"] for r in results if r["ok"] and r["used_fallback"]]
    mismatch_files = [
        (r["url"], r["n_events"], r["mismatch"])
        for r in results
        if r["ok"] and r["mismatch"] != 0
    ]

    total_events = sum(r["n_events"] for r in results if r["ok"])
    branch_counts = defaultdict(int)
    for r in results:
        if not r["ok"]:
            continue
        for br, cnt in r["counts"].items():
            branch_counts[br] += cnt

    total_gm_counts = sum(branch_counts.values())
    pair_counts = defaultdict(int)
    unparsed_branches = []
    for br, cnt in sorted(branch_counts.items()):
        parsed = parse_genmodel_branch_name(br)
        if parsed is None:
            unparsed_branches.append((br, cnt))
        else:
            pair_counts[parsed] += cnt

    dm_counts = defaultdict(int)
    dm_branch_counts = defaultdict(int)
    for (mp, mc), cnt in pair_counts.items():
        dm = round(mp - mc, 4)
        dm_counts[dm] += cnt
        dm_branch_counts[dm] += 1

    lt_12p5_branches = sum(n for dm, n in dm_branch_counts.items() if dm < 12.5)
    lt_12p5_events = sum(c for dm, c in dm_counts.items() if dm < 12.5)
    le_10_branches = sum(n for dm, n in dm_branch_counts.items() if dm <= 10.0)
    le_10_events = sum(c for dm, c in dm_counts.items() if dm <= 10.0)

    print(f"\n=== {label} ({list_path}) ===")
    print(
        f"Files: total={len(urls)}, ok={n_ok}, failed={len(failed)}, "
        f"no_GenModel={len(no_gm_files)}, used_Events_fallback={len(fallback_files)}, "
        f"mismatch_files={len(mismatch_files)} (dt={elapsed:.1f}s)"
    )
    if failed:
        for r in failed[:10]:
            print(f"  FAILED: {r['url']} -> {r['error']}")
    if no_gm_files:
        for u in no_gm_files[:10]:
            print(f"  NO_GENMODEL: {u}")
    if mismatch_files:
        for u, nev, mm in mismatch_files[:10]:
            print(f"  MISMATCH: {u} (Events={nev}, unflagged={mm})")

    print(
        f"Events total={total_events}, sum(GenModel_*)={total_gm_counts}, "
        f"exact_match={total_events == total_gm_counts}"
    )
    print(
        f"Unique GenModel branches={len(branch_counts)}, "
        f"unique (MP, MC) pairs={len(pair_counts)}, "
        f"unparsed={len(unparsed_branches)}"
    )
    if unparsed_branches:
        for br, cnt in unparsed_branches[:10]:
            print(f"  UNPARSED: {br} (count={cnt})")

    dm_summary = ", ".join(
        f"{dm:g}:{dm_counts[dm]}" for dm in sorted(dm_counts.keys())
    )
    print(f"Unique dM (MP - MC) [GeV]: events -> {dm_summary}")
    print(
        f"dM < 12.5 GeV: {lt_12p5_branches} mass points, {lt_12p5_events} events "
        f"(note: integer-truncated 12.5 appears as dM=13; true <12.5 / dM <= 10: "
        f"{le_10_branches} mass points, {le_10_events} events)"
    )

    return {
        "label": label,
        "pair_counts": dict(pair_counts),
        "total_events": total_events,
        "total_gm_counts": total_gm_counts,
        "n_failed": len(failed),
        "n_unparsed": len(unparsed_branches),
        "n_mismatch": len(mismatch_files),
    }


def format_sms_histogram(hist, y_title):
    """Apply the exact formatting of FormatSMSHistogram from PlotSMSNtupleEventCount.C."""
    hist.GetXaxis().SetTitle("M_{NLSP} [GeV]")
    hist.GetYaxis().SetTitle(y_title)
    hist.GetZaxis().SetTitle("N_{events}")
    hist.GetXaxis().CenterTitle()
    hist.GetYaxis().CenterTitle()
    hist.GetZaxis().CenterTitle()
    hist.GetXaxis().SetTitleSize(0.06)
    hist.GetYaxis().SetTitleSize(0.06)
    hist.GetZaxis().SetTitleSize(0.05)
    hist.GetXaxis().SetTitleOffset(1.06)
    hist.GetYaxis().SetTitleOffset(1.12)
    hist.GetZaxis().SetTitleOffset(1.15)
    if hist.GetMaximum() > 0:
        hist.GetZaxis().SetRangeUser(
            0.9 * hist.GetMinimum(0.0), 1.1 * hist.GetMaximum()
        )


def draw_sms_histogram(hist, label, out_dir, output_file, ROOT):
    """Draw and save a 2D SMS histogram, matching DrawSMSHistogram."""
    canvas_name = f"{hist.GetName()}_canvas"
    canvas = ROOT.TCanvas(canvas_name, canvas_name, 700, 600)
    canvas.SetLeftMargin(0.15)
    canvas.SetRightMargin(0.18)
    canvas.SetBottomMargin(0.15)
    canvas.SetGridx()
    canvas.SetGridy()
    canvas.SetLogz()
    hist.Draw("COLZ")

    text = ROOT.TLatex()
    text.SetNDC()
    text.SetTextFont(42)
    text.SetTextSize(0.04)
    text.DrawLatex(0.01, 0.943, "#bf{CMS} Simulation Preliminary")
    text.SetTextAlign(31)
    text.SetTextSize(0.035)
    text.DrawLatex(0.98, 0.943, label)

    canvas.SaveAs(os.path.join(out_dir, f"{hist.GetName()}.pdf"))
    output_file.cd()
    hist.Write()
    canvas.Write()


def make_plots(summaries, out_dir):
    """Build and save ROOT histograms and PDF plots using PyROOT."""
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetOptStat(0)

    os.makedirs(out_dir, exist_ok=True)
    root_path = os.path.join(out_dir, "SMSNanoEventCount.root")
    output_file = ROOT.TFile(root_path, "RECREATE")
    if not output_file or output_file.IsZombie():
        raise RuntimeError(f"Cannot create output ROOT file: {root_path}")

    for summary in summaries:
        label = summary["label"]
        pair_counts = summary["pair_counts"]
        hist = ROOT.TH2D(f"{label}_EventCount", "", 60, 100.0, 500.0, 40, 0.0, 500.0)
        hist_dm = ROOT.TH2D(
            f"{label}_dm_EventCount", "", 60, 100.0, 500.0, 40, 0.0, 150.0
        )
        hist.SetDirectory(0)
        hist_dm.SetDirectory(0)

        for (mp, mc), count in pair_counts.items():
            if count > 0:
                hist.Fill(mp, mc, count)
                hist_dm.Fill(mp, mp - mc, count)

        print(
            f"{label}: {len(pair_counts)} (MP, MC) points, "
            f"{summary['total_gm_counts']} entries "
            f"(in plot ranges: {hist.Integral():.0f}, {hist_dm.Integral():.0f})"
        )

        format_sms_histogram(hist, "M_{LSP} [GeV]")
        format_sms_histogram(hist_dm, "M_{NLSP} - M_{LSP} [GeV]")
        draw_sms_histogram(hist, label, out_dir, output_file, ROOT)
        draw_sms_histogram(hist_dm, label, out_dir, output_file, ROOT)

    output_file.Close()
    print(f"\nWrote ROOT file and PDFs to {out_dir}/")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Check NanoAOD GenModel_* branches and plot 2D EventCounts."
    )
    parser.add_argument(
        "--output-dir",
        default="plots/SMS_TChiWW",
        help="Output directory for PDFs and SMSNanoEventCount.root (default: plots/SMS_TChiWW)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=12,
        help="Parallel worker processes for XRootD uproot inspection (default: 12)",
    )
    parser.add_argument(
        "--sample",
        action="append",
        default=[],
        help="Optional LABEL=PATH sample list pair (repeatable). Defaults to 2017 and 2024 TChiWW.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    if args.sample:
        samples = []
        for item in args.sample:
            if "=" not in item:
                raise ValueError(f"Expected LABEL=PATH for --sample, got: {item}")
            label, path = item.split("=", 1)
            samples.append((label.strip(), path.strip()))
    else:
        samples = DEFAULT_SAMPLES

    summaries = [
        collect_sample_counts(label, path, args.workers) for label, path in samples
    ]
    make_plots(summaries, args.output_dir)

    if any(s["n_failed"] > 0 or s["n_unparsed"] > 0 for s in summaries):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
