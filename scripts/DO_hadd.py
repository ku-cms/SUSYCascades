#!/usr/bin/env python3
"""Merge a directory of per-job ROOT outputs into one ROOT file per dataset subdirectory.

Server-safe implementation, see python/SafeHadd.py: no process-table scanning, no pipes,
one global concurrency cap (-j, default 2), watchdog, and signal-safe cleanup.

Example submission on the shared login node (stop it with: kill -TERM <pid>):
   nohup nice -n 19 ionice -c2 -n7 python3 -u scripts/DO_hadd.py -idir /ospool/cms-user/zflowers/NTUPLES/Processing/Summer23BPix_130X/ -odir /local-scratch/zflowers/NTUPLES/HADD/Summer23BPix_130X/ > HADD_logs/HADD_Summer23BPix_130X.debug 2>&1 &

After hadd finishes and ready to copy to LPC example command:
   nohup xrdcp --parallel 4 -f /local-scratch/zflowers/NTUPLES/HADD/Summer23BPix_130X/*.root root://cmseos.fnal.gov//store/user/lpcsusylep/NTUPLES_Cascades_v0/Summer23BPix_130X/ > xrdcp_Summer23BPix_130X.debug 2>&1 &
"""
import os
import shutil
import sys

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "python")))
import SafeHadd  # noqa: E402

SKIP_LIST = [
    # "SMS-T2tt_mStop-400to1200_TuneCP2_13TeV-madgraphMLM-pythia8",
]
REDO_LIST = [
    # "TTTT_TuneCP5_13TeV-amcatnlo-pythia8_Fall17_102X",
]


def stage_file(src, dst):
    """Hard-link when on the same filesystem (no extra disk, no copy I/O); otherwise copy.

    Resolves symlinks first so broken symlinks fail during staging rather than hard-linking
    the dangling symlink inode. hadd only reads its inputs, and deleting the staging dir
    only removes the links.
    """
    real_src = os.path.realpath(src)
    if not os.path.isfile(real_src):
        raise FileNotFoundError("input file missing or broken symlink: %s" % src)
    try:
        os.link(real_src, dst)
    except OSError:
        shutil.copy2(real_src, dst)
    return ()


def main():
    opts = SafeHadd.build_parser("Merge per-job ROOT files into one file per dataset.").parse_args()
    return SafeHadd.run(opts, "DO_hadd.py", SKIP_LIST, REDO_LIST, stage_file=stage_file)


if __name__ == "__main__":
    sys.exit(main())
