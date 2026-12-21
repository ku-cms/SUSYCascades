#!/usr/bin/env python3
import os, argparse, subprocess, time


def run_command(command, dryrun):
    if not dryrun:
        print(f"Executing: {command}")
        subprocess.run(["bash", "-o", "pipefail", "-c", command], check=True)
    else:
        print(f"Command to be executed: {command}")


def process_hist_dirs(input_dir, output_dir, dryrun):
    if dryrun:
        print("Doing dryrun")
    else:
        # Ensure output and log directories exist
        os.makedirs(output_dir, exist_ok=True)
        os.makedirs("HADD_logs", exist_ok=True)

    excluded_dirs = []  # ["102X"] # preUL
    # List all subdirectories in input_dir
    # Excluding directories that we want to skip
    subdirs = [
        d for d in sorted(os.listdir(input_dir))
        if os.path.isdir(os.path.join(input_dir, d))
        and not any(excluded in d for excluded in excluded_dirs)
    ]
    print("Subdirs to process", subdirs, flush=True)

    for subdir in subdirs:
        input_path = os.path.join(input_dir, subdir)
        out_subdir = subdir if subdir.endswith("_HISTS") else f"{subdir}_HISTS"
        output_path = os.path.join(output_dir, out_subdir)
        command = (
            f"python3 scripts/DO_hadd.py "
            f"-idir {input_path} "
            f"-odir {output_path} "
            f"| tee HADD_logs/HADD_{subdir}.debug"
        )
        run_command(command, dryrun)


def default_output_dir():
    cmssw_base = os.getenv("CMSSW_BASE")
    if cmssw_base:
        return os.path.join(cmssw_base, "src", "SUSYCascades", "root", "BtagSF")
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    return os.path.join(repo_root, "root", "BtagSF")


if __name__ == "__main__":
    start_time = time.time()
    parser = argparse.ArgumentParser(description="Process HISTS directories and merge ROOT files.")
    parser.add_argument("-i", "--input", default=f"/ospool/cms-user/{os.getenv('USER', 'user')}/HISTS/Processing/", help="Input directory")
    parser.add_argument("-o", "--output", default=default_output_dir(), help="Output directory")
    parser.add_argument("--dryrun", action='store_true', help="Do not run commands, just print to terminal")
    args = parser.parse_args()

    process_hist_dirs(args.input, args.output, args.dryrun)

    print("Finished Merging All Files")
    print("------------------------------")
    end_time = time.time()

    total_time_seconds = end_time - start_time
    total_time_minutes = total_time_seconds / 60
    total_time_hours = total_time_minutes / 60

    print("Total for all files time: {0:.2f} seconds = {1:.2f} minutes = {2:.2f} hours".format(total_time_seconds, total_time_minutes, total_time_hours))
