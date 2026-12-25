#!/usr/bin/env python3
"""DO_hadd.py for EventCount files (called by scripts/HADD_EventCount.py).

Same server-safe engine as DO_hadd.py (python/SafeHadd.py). In addition, each input file's
`meta` directory is stripped before merging (hadd cannot merge the TNamed git hashes), and
the union of the input git hashes is written as meta/GitHash_<first 8 chars> into EVERY
merged dataset file. (Previously only the last dataset of each era got them.)

ROOT is imported lazily, so --help and --dry-run work without cmsenv.
"""
import os
import sys

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "python")))
import SafeHadd  # noqa: E402

SKIP_LIST = [
    # "SMS-T2tt_mStop-400to1200_TuneCP2_13TeV-madgraphMLM-pythia8",
]
REDO_LIST = [
    # "TTTT_TuneCP5_13TeV-amcatnlo-pythia8_Fall17_102X",
]

_ROOT = None


def _root():
    global _ROOT
    if _ROOT is None:
        import ROOT
        ROOT.PyConfig.IgnoreCommandLineOptions = True
        ROOT.gROOT.SetBatch(True)
        ROOT.TH1.AddDirectory(False)
        _ROOT = ROOT
    return _ROOT


def _hashes_in_meta(meta_dir):
    hashes = set()
    if not meta_dir:
        return hashes
    tag = meta_dir.Get("GitCommitHash")
    if tag:
        hashes.add(tag.GetTitle())
    for key in meta_dir.GetListOfKeys():
        if key.GetName().startswith("GitHash_"):
            obj = key.ReadObj()
            if obj:
                hashes.add(obj.GetTitle())
    return hashes


def strip_meta(src, dst):
    """Copy every key except `meta` from src to dst; return the git hashes found in src/meta."""
    ROOT = _root()
    fin = ROOT.TFile.Open(src, "READ")
    if not fin or fin.IsZombie():
        raise RuntimeError("cannot open input ROOT file %s" % src)
    hashes = set()
    fout = None
    try:
        fout = ROOT.TFile.Open(dst, "RECREATE")
        if not fout or fout.IsZombie():
            raise RuntimeError("cannot create staging ROOT file %s" % dst)
        seen = set()
        for key in fin.GetListOfKeys():
            name = key.GetName()
            if name in seen:
                continue
            seen.add(name)
            if name == "meta":
                hashes.update(_hashes_in_meta(fin.GetDirectory("meta")))
                continue
            obj = fin.Get(name)
            if not obj:
                continue
            fout.cd()
            if obj.InheritsFrom("TTree"):
                obj.CloneTree(-1).Write(name)
            else:
                obj.Write(name)
    finally:
        if fout:
            fout.Close()
        fin.Close()
    return hashes


def hashes_from_inputs(input_files):
    """Used with --skip-copy/--skip-small, when strip_meta is not run."""
    ROOT = _root()
    hashes = set()
    for path in input_files:
        tf = ROOT.TFile.Open(path, "READ")
        if not tf or tf.IsZombie():
            continue
        try:
            hashes.update(_hashes_in_meta(tf.GetDirectory("meta")))
        finally:
            tf.Close()
    return hashes


def finalize_output(staged_output, hashes):
    if hashes:
        _root()
        from GitHelpers import write_git_hashes_to_output
        write_git_hashes_to_output(staged_output, hashes)


def main():
    opts = SafeHadd.build_parser(
        "Merge EventCount ROOT files per dataset, stripping and re-attaching git-hash metadata."
    ).parse_args()
    if not opts.dry_run:
        # Initialise ROOT (and its own signal handlers) BEFORE SafeHadd installs its
        # SIGTERM/SIGHUP handlers, so ours win. Also fails fast without cmsenv.
        _root()
    return SafeHadd.run(opts, "DO_hadd_Meta.py", SKIP_LIST, REDO_LIST, stage_file=strip_meta,
                        hashes_from_inputs=hashes_from_inputs, finalize_output=finalize_output)


if __name__ == "__main__":
    sys.exit(main())
