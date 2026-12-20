import glob
import os
import subprocess
import sys


_SMS_SPLIT_SUFFIXES = (
    "_SMS_FastSim",
    "_SMS_FullSim",
    "_SMS_LLP",
    "_SMS_private",
)


def _dir_priority(dir_name, filetag, do_sms=False, do_cascades=False, suffix=""):
    stem = dir_name[:-len(suffix)] if (suffix and dir_name.endswith(suffix)) else dir_name
    if do_sms:
        for split_suffix in _SMS_SPLIT_SUFFIXES:
            if stem == f"{filetag}{split_suffix}":
                return (0, dir_name)
        if stem == f"{filetag}_SMS":
            return (1, dir_name)
        return (2, dir_name)
    if do_cascades:
        if stem == f"{filetag}_Cascades":
            return (0, dir_name)
        return (1, dir_name)
    if stem == filetag:
        return (0, dir_name)
    return (1, dir_name)


def resolve_hadd_root_files(base_dir, filetag, do_sms=False, do_cascades=False, suffix="", warn=True):
    """Resolve matching .root files for hadd, deduplicating deterministically by basename.

    When multiple directories match (for example split *_SMS_FastSim / *_SMS_FullSim
    alongside legacy *_SMS or ad-hoc test directories), canonical split directories
    take precedence over legacy *_SMS, which takes precedence over ad-hoc directories.
    Duplicate dataset basenames are never returned twice.
    """
    extra = ""
    if do_sms:
        extra = "*SMS*"
    elif do_cascades:
        extra = "*Cascade*"

    pattern = os.path.join(base_dir, f"*{filetag}{extra}{suffix}", "*.root")
    candidates = sorted(glob.glob(pattern))
    candidates.sort(
        key=lambda p: (
            _dir_priority(
                os.path.basename(os.path.dirname(p)),
                filetag,
                do_sms=do_sms,
                do_cascades=do_cascades,
                suffix=suffix,
            ),
            p,
        )
    )

    chosen = {}
    for path in candidates:
        bname = os.path.basename(path)
        if bname in chosen:
            if warn:
                print(
                    f"[HaddHelpers] WARNING: skipping duplicate {bname}: {path} "
                    f"(keeping {chosen[bname]})",
                    file=sys.stderr,
                )
            continue
        chosen[bname] = path

    return sorted(chosen.values())


def run_hadd(output_file, input_files):
    """Run hadd on input_files -> output_file, raising RuntimeError on failure."""
    if not input_files:
        raise RuntimeError(f"No input ROOT files found for hadd target {output_file}")
    cmd = ["hadd", "-f", output_file] + list(input_files)
    result = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"hadd failed (rc={result.returncode}) for {output_file}: {result.stderr.strip()}"
        )
