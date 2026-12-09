import os, argparse, subprocess, time, sys, shlex

def process_DASCheck_hists(input_dir, working_dir, output_dir, dryrun, file, directory, threshold, check_all):
    processes = []
    if dryrun:
        print("Doing dryrun")
    if file:
        files = [d for d in os.listdir(input_dir) if d.endswith('.root') and d != 'BtagEff.root']
        for hist_file in files:
            tag = hist_file.replace(".root", "")
            command = f"python3 python/new_countEvents.py --hists --filetag {tag}"
            os.makedirs("DASCheck_logs/",exist_ok=True)
            output_file = f"DASCheck_logs/DASCheck_{tag}.txt"
            if not dryrun:
                print(f"Executing: {command}")
                with open(output_file, "w") as out:
                    p = subprocess.Popen(command, shell=True, stdout=out, stderr=subprocess.STDOUT)
                    processes.append(p)
            else:
                print(f"Command that would be executed: {command}")
    
    elif directory:
        dirs = os.listdir(working_dir)
        for Hists_dir in dirs:
            if Hists_dir.endswith('_HISTS'):
                hist_path = os.path.join(working_dir, Hists_dir)
                src_dir = os.path.join(hist_path, 'src')
                try:
                    src_files = os.listdir(src_dir)
                except (FileNotFoundError, NotADirectoryError):
                    print(f"Skipping {Hists_dir}: missing submission directory {src_dir}", file=sys.stderr, flush=True)
                    continue
                output_path = os.path.join(output_dir, Hists_dir.removesuffix('_HISTS'))
                command = f"python3 python/CheckFiles.py -d {shlex.quote(hist_path)} -o {shlex.quote(output_path)} -t {threshold}"
                if check_all: command += " -a"
                submitFiles = [f for f in src_files if f.endswith('.submit') and os.path.isfile(os.path.join(src_dir, f))]
                firstsubmitFile = sorted(submitFiles)[0] if submitFiles else None
                if firstsubmitFile:
                    with open(os.path.join(src_dir, firstsubmitFile)) as f:
                        for line in f:
                            if '--private' in line or '--llp' in line:
                                command += " -w -c"
                                break
                os.makedirs("DASCheck_logs/",exist_ok=True)
                output_file = f"DASCheck_logs/DASCheck_{Hists_dir}.txt"
                if not dryrun:
                    print(f"Executing: {command}")
                    with open(output_file, "w") as out:
                        p = subprocess.Popen(command, shell=True, stdout=out, stderr=subprocess.STDOUT)
                        processes.append(p)
                else:
                    print(f"Command that would be executed: {command}")
    
    # Wait for all processes to finish
    for p in processes:
        p.wait()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="DAS Check Hists root files.")
    parser.add_argument("-i", "--input", default=f"{os.getenv('CMSSW_BASE')}/src/SUSYCascades/root/BtagSF/",
                        help="Input directory for final hadded Hists files.")
    parser.add_argument("-w", "--working", default=f"{os.getenv('PWD')}",
                        help="Working directory containing Hists subdirectories.")
    parser.add_argument("-o", "--output", default=f"/ospool/cms-user/{os.getenv('USER')}/HISTS/Processing/",
                        help="Output directory for condor jobs.")
    parser.add_argument("--dryrun", action='store_true', help="Do not run hists check")
    parser.add_argument("-d", action='store_true', help="Check directory of output root files from condor jobs")
    parser.add_argument("-f", action='store_true', help="Check final hadded root files")
    parser.add_argument("-a", "--check_all", action='store_true', help="Check all condor job datasets (passes -a to CheckFiles.py)")
    parser.add_argument("--threshold", "-t", default=95000, help="min number of jobs running before starting checker")
    parser.add_argument("--sleep", "-p", default=1, help="time to sleep before starting checker")
    
    args = parser.parse_args()
    
    time.sleep(int(args.sleep))
    if not args.d and not args.f:
        print("NEED TO SPECIFY WHETHER RUNNING OVER FILES OR DIRECTORY OF FILES")
    else:
        process_DASCheck_hists(args.input, args.working, args.output, args.dryrun, args.f, args.d, args.threshold, args.check_all)


