# SUSYCascades
**SUSYCascades** code package implementing the KU Cascades Analysis

---------------------
CMSSW-dependent build 
---------------------

In order for the SUSYCascades package to build the `BuildFit.x` executable,
the user must make sure that **CMSSW** is available and include the **SUSYCascades** package
in the correct location in the **CMSSW** directory structure.
<!--- You will also need the **CombineHarvester** and **HiggsAnalysis** **CMSSW** packages.
These packages must be included in the **CMSSW** directory structure as:
```
- CMSSW_Z_Y_X
  - src
    - CombineHarvester
    - HiggsAnalysis
    - SUSYCascades
 ```
--->
You can setup a **CMSSW** area and checkout the required packages by performing the terminal commands below. 
These instructions are for bash users.
Bash is recommended, as framework scripts for other shells are not created/supported.
You can check what shell you are using by running `echo $0` or `echo $SHELL`.

### Setup environmental variables for CMSSW
Put these commands in either `~/.bash_profile` or `~/.bashrc` (but not both)
so that they are run at the beginning of every new terminal session:
```
source /cvmfs/cms.cern.ch/cmsset_default.sh
source /cvmfs/cms.cern.ch/crab3/crab.sh
```    
Once these commands are added to `~/.bash_profile` or `~/.bashrc` for the first time,
you can then source whichever file was modified to apply these changes.
```
source ~/.bash_profile
source ~/.bashrc
```

### Setup CMSSW area
Checkout CMSSW_13_3_1.
```
cmsrel CMSSW_13_3_1
cd CMSSW_13_3_1/src
cmsenv
```
    
### Checkout required packages
Download this repos in the `CMSSW_13_3_1/src` directory.
<!--- Use the KU branch of HiggsAnalysis, the connect branch of CombineHarvester, and the master branch of SUSYCascades.
```
 git clone -b KU https://github.com/zflowers/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
 git clone -b connect https://github.com/zflowers/CombineHarvester.git CombineHarvester
 git clone -b master https://github.com/ku-cms/SUSYCascades.git SUSYCascades
```
--->
```
 git clone -b master https://github.com/ku-cms/SUSYCascades.git SUSYCascades
```

### FNAL CMS LPC
If running on FNAL cmslpc, then the command to copy the tar ball is:
```
cp /uscms/home/z374f439/nobackup/RestFrames_vNewest.tar ./
```

### CMS Connect
If running on CMS connect, then the command to copy the tar ball is:
```
cp /ospool/cms-user/zflowers/public/RestFrames_vNewest.tar ./
```

### LXPLUS
If running on lxplus, then the command to copy the tar ball is:
```
cp /afs/cern.ch/user/z/zflowers/storage/public/RestFrames_vNewest.tar ./
```

### Setup RestFrames
Setup the RestFrames framework in the `CMSSW_13_3_1/src` directory.
You'll copy the tar ball from the area below and unpack it
```
tar -xvf RestFrames_vNewest.tar
cd RestFrames
./configure --prefix=$CMSSW_BASE/src/restframe_build
make -j8
make install
cd ..
```

### Build/compile
Build the CMSSW packages from the `CMSSW_13_3_1/src` directory.
```
scram b -j8
```
Then build **SUSYCascades** (with the `BuildFit.x` executable).
Note that you will need to run the RestFrames setup script
(in this case the one specific to CMS connect) before compiling.
Also note that we compile using CMSSW, which is required.
Compile and run issues have been observed when compiling without CMSSW.
```
cd SUSYCascades
source scripts/setup_RestFrames_connect.sh
make clean && make cmssw -j8
```
### To submit ntuples:
Choose appropriate list from samples/NANO/Lists/
If there are datasets that you do not want to process, you can comment out with '#'
To submit use scripts/condor_submit_nano_connect_ntuples.py
```
python3 scripts/condor_submit_nano_connect_ntuples.py -split 20 -list samples/NANO/Lists/NAME_OF_YOUR_LIST.list
```
If running on data or signal, add --sms or --data
-split N defines how many jobs to split each input file into.
--count can be useful before launching jobs to check how many jobs you will be submitting.
NOTE: max number of jobs per batch (dataset) is ~15k, max number of jobs per user is 100k.
The submission script will protect against going over the second limit (user total).
--csv will add a csv into the submission working directory will job info (not needed but useful).

### After NTUPLE jobs finish
Important to check for job failures after jobs finish.
Note that you do not have to wait until EVERY job finishes before starting to run checks.
At the end of the submit script there is a print statement that tells you how to run the checker (also posted below)
```
nohup python3 python/CheckFiles.py -d f{filetag}/ -o {OUT_DIR} -e > CheckFiles_{filetag}.debug 2>&1 &
```
Recommended to run in background with nohup and direct output to a log file.
For ~100 datasets can take up to 8 hours the first time if all checks are run.
Use python3 python/CheckFiles.py to see breakdown of args.
-e is recommended because it is a) slow and b) can return false negatives.

### After NTUPLE jobs pass checks
After ntuple jobs are finished, use `scripts/DO_hadd.py` (backed by the server-safe engine in `python/SafeHadd.py`) to combine per-job output files into one ROOT file per dataset.
Run from the repository root (`$CMSSW_BASE/src/SUSYCascades`) after `cmsenv`:
```bash
mkdir -p HADD_logs
nohup nice -n 19 ionice -c2 -n7 python3 -u scripts/DO_hadd.py -idir /ospool/cms-user/$USER/NTUPLES/Processing/{filetag}/ -odir /local-scratch/$USER/NTUPLES/HADD/{filetag}/ -j 2 > HADD_logs/HADD_{filetag}.debug 2>&1 &
```
Key behavior and login-node guardrails:
- Uses `nice -n 19 ionice -c2 -n7` and a global cap of `-j 2` concurrent `hadd` processes (default `2`) so shared login nodes stay responsive; avoid running multiple heavy ntuple merges concurrently on the login node (for very large eras, consider offloading to HTCondor).
- Takes an exclusive lock (`.hadd.lock`) on `-odir`, confines child `TMPDIR` to `-odir/.tmp_hadd` (never `/tmp`), stages via zero-copy hard links on the same filesystem, writes atomically via `_merged_tmp.root`, and kills stalled `hadd` processes with no I/O progress (`--stall-timeout-min`, default `120`).
- Use `--only-target <dataset>` to re-merge individual datasets, or `--dry-run` to preview commands without modifying anything.
- Stop cleanly with `kill -TERM <pid>` (stops and reaps all child `hadd` processes). Monitor politely using numeric UID: `ps -u $(id -u) -o pid,ppid,stat,etime,pcpu,args | grep -E 'hadd|DO_hadd' | grep -v grep`.
- Always check the log for `End... all done!` and confirm there are no `FAILED datasets` before copying outputs with `xrdcp` (a failed dataset leaves any previous output file untouched).

### Making EventCount files
EventCount files (ECs) store the total number of events and sum of weights for each event in every sample.
They are needed in order to properly calculate weights in reduced ntuples.
There are a few python scripts intended for batch updating all samples from the main lists (needed for both bkg and signal).
Run this to batch submit EC jobs
```bash
nohup ./scripts/submit_event_count.sh > submit_EC.debug 2>&1 &
```
After EC jobs finish. Need to check for failed jobs.
```bash
nohup python3 python/DASCheck_EventCount.py -d > /dev/null 2>&1 &
```
Final check for EC jobs:
```bash
nohup python3 python/DASCheck_EventCount.py -d -a > /dev/null 2>&1 &
```
Run the EventCount HADD wrapper (from the repository root after `cmsenv`) to merge into `root/EventCount/<era>/<dataset>.root` via `scripts/DO_hadd_Meta.py` (which strips `meta` before merging and writes `meta/GitHash_*` onto every merged dataset file):
```bash
nohup nice -n 19 ionice -c2 -n7 python3 -u scripts/HADD_EventCount.py -j 2 > HADD_EventCount.debug 2>&1 &
```
Useful options: `--only <era ...>` (e.g. `--only Summer22EE_130X`), `--skip <substr ...>` (e.g. `--skip Summer20UL16 Summer20UL17 Summer20UL18`), `--keep-going` (continue across eras if one has a failed dataset; still exits `1`), `--min-free-gb N`, and `--dryrun`. Stop cleanly with `kill -TERM <pid>` (stops the entire running era process group).

Check that all ECs pass DAS check.
```bash
nohup python3 python/CheckFiles.py -o root/EventCount/ > final_NTUPLE_check_EC.debug 2>&1 &
```
### Making btag histograms
Launch all jobs:
```bash
nohup ./scripts/hist_submitter.sh > submit_hists.debug 2>&1 &
```
Helper to check jobs:
```bash
nohup python3 python/DASCheck_Hists.py -d > /dev/null 2>&1 &
```
Final check for hist jobs:
```bash
nohup python3 python/DASCheck_Hists.py -d -a > /dev/null 2>&1 &
```
Helper to HADD Hist outputs (from the repository root after `cmsenv`; supports `--only`, `--skip`, `--keep-going`, `-j`, `--min-free-gb`, `--dryrun`, and clean `kill -TERM <pid>` shutdown):
```bash
nohup nice -n 19 ionice -c2 -n7 python3 -u scripts/HADD_Hists.py -j 2 > HADD_Hists.debug 2>&1 &
```
#### User quotas
Connect:

/home/ = 100GB

/ospool/ = 1TB

/local-scratch/ = 1TB

### Updating Lists
If needed to update lists or update cross-sections use this repo: https://github.com/ku-cms/ListMaker
Only use if dataset is not already in samples/NANO/, otherwise can modify an existing list
