#! /usr/bin/env python
import os, sys, time, subprocess, re, glob, math, shutil, tarfile
from colorama import Fore, Back, Style
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'python')))
from CondorJobCountMonitor import CondorJobCountMonitor
from GitHelpers import *
from new_countEvents import EventCount as EventCount
event_count = EventCount()

# Example submission: 
# nohup python3 scripts/condor_submit_nano_connect_histograms.py -split 25 -list samples/NANO/Lists/Summer23BPix_130X.list --verbose > submit_bkg.debug 2>&1 &

# ----------------------------------------------------------- #
# Parameters
# ----------------------------------------------------------- #
# current working directory
pwd          = os.environ['PWD']
RUN_DIR      = pwd
jobEXE       = "execute_script_Hists.sh"
EXE          = "MakeHistograms.x"
RESTFRAMES   = './scripts/setup_RestFrames_connect.sh'
CMSSW_SETUP  = './scripts/cmssw_setup_connect_el9.sh'
TREE         = "Events"
USER         = os.environ['USER']
OUT_BASE     = "/ospool/cms-user/"+USER+"/HISTS/Processing"
LIST         = "default.list"
QUEUE        = ""
SPLIT        = 20
THRESHOLD    = 30000
MAX_JOBS_SUB = 3000 # Max jobs/submission (Connect max is 20000)
MIN_JOBS_SUB = 100 # Min jobs/submission
MAX_MATERIALIZE = MAX_JOBS_SUB+1 # (MAX_JOBS_SUB - MIN_JOBS_SUB) / 2 # Max jobs to show up in scheduler
# ----------------------------------------------------------- #

def get_auto_THRESHOLD():
    result = subprocess.run(
        ["condor_config_val", "-dump"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=True
    )
    for line in result.stdout.splitlines():
        if line.startswith("MAX_JOBS_PER_OWNER"):
            _, value = line.split("=")
            return int(value.strip())
            break
    return MAX_JOBS_SUB

def new_listfile(rootlist, listfile):
    mylist = open(listfile,'w')
    for f in rootlist:
        mylist.write(f+" \n")
    mylist.close()

def create_filelist(rootlist, dataset, filetag):
    listlist = []
    listcount = 0
    
    sublist = []
    for f in rootlist:
        sublist.append(f)
        if len(sublist) >= 1:
            listfile = "%s/%s_%s_%d.list" % (listdir_sam, dataset, filetag, listcount)
            new_listfile(sublist, listfile)
            listlist.append(listfile)
            sublist = []
            listcount += 1

    if len(sublist) > 0:
        listfile = "%s/%s_%s_%d.list" % (listdir_sam, dataset, filetag, listcount)
        new_listfile(sublist, listfile)
        listlist.append(listfile)

    return listlist

def write_sh_single(srcfile,ifile,ofile,logfile,outfile,errfile,dataset,filetag,n,NAME):
    srcfile = srcfile.replace('.submit','_single.submit')
    ofile = ofile.replace('_$(listIndex)_$(SplitStep)','_0_0')
    outfile = outfile.replace('_$(listIndex)_$(SplitStep)','_0_0')
    errfile = errfile.replace('_$(listIndex)_$(SplitStep)','_0_0')
    logfile = logfile.replace('_$(listIndex)_$(SplitStep)','_0_0')
    list_name = os.path.basename(ifile).replace('_list', '_0')
    ifile = os.path.join('./config/list', dataset+'_'+filetag, list_name)

    fsrc = open(srcfile,'w')
    fsrc.write('# Note: For only submitting 1 job! \n')
    fsrc.write('# output (x_y), list and split args need to be updated \n')
    fsrc.write('# Split should be the second number +1 \n')
    fsrc.write('#       Example: file_1_15 would have a split value of 16,'+str(n)+'\n')
    fsrc.write('universe = vanilla \n')
    fsrc.write('executable = '+jobEXE+" \n")
    fsrc.write('use_x509userproxy = true \n')
    fsrc.write('Arguments = ');
    fsrc.write('-ilist='+ifile+' ')
    fsrc.write('-ofile='+ofile.split('/')[-1]+" ")
    fsrc.write('-tree='+TREE+" ")
    if DO_SMS == 1:
        fsrc.write('--sms ')
    if DO_LLP == 1:
        fsrc.write('--llp ')
    if FASTSIM == 1:
        fsrc.write('--fastsim ')
    if DO_CASCADES == 1:
        fsrc.write('--cascades ')
    if DO_PRIVATEMC == 1:
        fsrc.write('--privateMC ')
    fsrc.write('-dataset='+dataset+" ")
    fsrc.write('-filetag='+filetag+" ")
    fsrc.write('-jme='+JMEFOLD+" ")
    fsrc.write('-jec='+JECFILE+" ")
    fsrc.write('-jvm='+JVMFILE+" ")
    fsrc.write('-split=1,'+str(n)+'\n')

    outlog = outfile+".out"
    errlog = errfile+".err"
    loglog = logfile+".log"
    fsrc.write('output = '+outlog+" \n")
    fsrc.write('error = '+errlog+" \n")
    fsrc.write('log = '+loglog+" \n")
    fsrc.write('request_memory = 1 GB \n')
    fsrc.write('+RequiresCVMFS = True \n')
    transfer_input = 'transfer_input_files = '+TARGET+'config.tgz\n'
    fsrc.write(transfer_input)

    fsrc.write('should_transfer_files = YES\n')
    fsrc.write('when_to_transfer_output = ON_EXIT\n')

    transfer_out_files = 'transfer_output_files = '+ofile.split('/')[-1]+'\n'
    fsrc.write(transfer_out_files)

    transfer_out_remap = 'transfer_output_remaps = "'+ofile.split('/')[-1]+'='+ofile
    transfer_out_remap += '"\n'
    fsrc.write(transfer_out_remap)
    fsrc.write('RequestCpus = 1\n')
    fsrc.write('periodic_hold_subcode = 42\n')
    fsrc.write('periodic_hold = (CpusUsage > RequestCpus) && (JobStatus == 2) && (CurrentTime - EnteredCurrentStatus > 60)\n')
    fsrc.write('+JobTransforms = "if HoldReasonSubCode == 42 set RequestCpus = MIN(RequestCpus + 1, 32)"\n')
    fsrc.write('periodic_release = (HoldReasonCode == 12 && HoldReasonSubCode == 256 || HoldReasonCode == 13 && HoldReasonSubCode == 2 || HoldReasonCode == 12 && HoldReasonSubCode == 2 || HoldReasonCode == 26 && HoldReasonSubCode == 120 || HoldReasonCode == 3 && HoldReasonSubCode == 0 || HoldReasonSubCode == 42)\n')
    fsrc.write('priority = 10\n')
    fsrc.write('+REQUIRED_OS="rhel9"\n')
    fsrc.write('job_lease_duration = 3600\n')
    fsrc.write('+ProjectName="cms.org.ku"\n')
    fsrc.write('Requirements = HAS_SINGULARITY == True\n')
    fsrc.write('MY.SingularityImage = "/cvmfs/singularity.opensciencegrid.org/cmssw/cms:rhel9"\n')
    fsrc.write('queue\n')
    fsrc.close()

def write_sh(srcfile,ifile,ofile,logfile,outfile,errfile,dataset,filetag,NAME):
    fsrc = open(srcfile,'w')
    fsrc.write('universe = vanilla \n')
    fsrc.write('executable = '+jobEXE+" \n")
    fsrc.write('use_x509userproxy = true \n')
    fsrc.write('Arguments = ');
    fsrc.write('-ilist=$(ilist) ')
    fsrc.write('-ofile='+ofile.split('/')[-1]+" ")
    fsrc.write('-tree='+TREE+" ")
    if DO_SMS == 1:
        fsrc.write('--sms ')
    if DO_LLP == 1:
        fsrc.write('--llp ')
    if FASTSIM == 1:
        fsrc.write('--fastsim ')
    if DO_CASCADES == 1:
        fsrc.write('--cascades ')
    if DO_PRIVATEMC == 1:
        fsrc.write('--privateMC ')
    fsrc.write('-dataset='+dataset+" ")
    fsrc.write('-filetag='+filetag+" ")
    fsrc.write('-jme='+JMEFOLD+" ")
    fsrc.write('-jec='+JECFILE+" ")
    fsrc.write('-jvm='+JVMFILE+" ")
    splitstring = '-split=$$([$(SplitStep)+1]),$(SplitTotal)\n'
    fsrc.write(splitstring)

    outlog = outfile+".out"
    errlog = errfile+".err"
    loglog = logfile+".log"
    fsrc.write('output = '+outlog+" \n")
    fsrc.write('error = '+errlog+" \n")
    fsrc.write('log = '+loglog+" \n")
    fsrc.write('request_memory = 1 GB \n')
    fsrc.write('max_materialize = '+str(int(MAX_MATERIALIZE))+'\n')
    transfer_input = 'transfer_input_files = '+TARGET+'config.tgz\n'
    fsrc.write(transfer_input)

    fsrc.write('should_transfer_files = YES\n')
    fsrc.write('when_to_transfer_output = ON_EXIT\n')

    transfer_out_files = 'transfer_output_files = '+ofile.split('/')[-1]+'\n'
    fsrc.write(transfer_out_files)

    transfer_out_remap = 'transfer_output_remaps = "'+ofile.split('/')[-1]+'='+ofile
    transfer_out_remap += '"\n'
    fsrc.write(transfer_out_remap)
    
    fsrc.write('+ProjectName="cms.org.ku"\n')
    fsrc.write('+REQUIRED_OS="rhel9"\n')
    fsrc.write('job_lease_duration = 3600\n')
    fsrc.write('RequestCpus = 1\n')
    fsrc.write('periodic_hold_subcode = 42\n')
    fsrc.write('periodic_hold = (CpusUsage > RequestCpus) && (JobStatus == 2) && (CurrentTime - EnteredCurrentStatus > 60)\n')
    fsrc.write('+JobTransforms = "if HoldReasonSubCode == 42 set RequestCpus = MIN(RequestCpus + 1, 32)"\n')
    fsrc.write('periodic_release = (HoldReasonCode == 12 && HoldReasonSubCode == 256 || HoldReasonCode == 13 && HoldReasonSubCode == 2 || HoldReasonCode == 12 && HoldReasonSubCode == 2 || HoldReasonCode == 26 && HoldReasonSubCode == 120 || HoldReasonCode == 3 && HoldReasonSubCode == 0 || HoldReasonSubCode == 42)\n')
    fsrc.write('priority = 1\n')
    fsrc.write('+RequiresCVMFS = True \n')
    fsrc.write('Requirements = HAS_SINGULARITY == True\n')
    fsrc.write('MY.SingularityImage = "/cvmfs/singularity.opensciencegrid.org/cmssw/cms:rhel9"\n')
    queuestr = 'queue ilist, listIndex, SplitStep, SplitTotal from ' + ifile + '\n'
    fsrc.write(queuestr)
    fsrc.close()

if __name__ == "__main__":
    if not len(sys.argv) > 1 or '-h' in sys.argv or '--help' in sys.argv:
        print (f"Usage: {sys.argv[0]} [-q queue] [-tree treename] [-list listfile.list] [-split S] [--sms] [--llp] [--fastsim] [--cascades] [--private|--privateMC] [--dry-run] [--verbose] [--count] [--csv] [--force] [--single]")
        sys.exit(0 if ('-h' in sys.argv or '--help' in sys.argv) else 1)

    argv_pos     = 1
    DO_SMS       = 0
    DO_LLP       = 0
    FASTSIM      = 0
    DO_CASCADES  = 0
    DO_PRIVATEMC = 0
    DRY_RUN      = 0
    COUNT        = 0
    VERBOSE      = 0
    CSV          = 0
    FORCE_SUB    = 0
    DO_SINGLE    = 0
  
    if '-q' in sys.argv:
        p = sys.argv.index('-q')
        QUEUE = sys.argv[p+1]
        argv_pos += 2
    if '-list' in sys.argv:
        p = sys.argv.index('-list')
        LIST = sys.argv[p+1]
        argv_pos += 2
    if '-tree' in sys.argv:
        p = sys.argv.index('-tree')
        TREE = sys.argv[p+1]
        argv_pos += 2
    if '-split' in sys.argv:
        p = sys.argv.index('-split')
        SPLIT = int(sys.argv[p+1])
        argv_pos += 2
    if '--sms' in sys.argv:
        DO_SMS = 1
        argv_pos += 1
    if '--llp' in sys.argv:
        DO_LLP = 1
        argv_pos += 1
    if '--fastsim' in sys.argv:
        FASTSIM = 1
        argv_pos += 1
    if '--cascades' in sys.argv:
        DO_CASCADES = 1
        argv_pos += 1
    if '--private' in sys.argv:
        DO_PRIVATEMC = 1
        argv_pos += 1
    if '--privateMC' in sys.argv:
        DO_PRIVATEMC = 1
        argv_pos += 1
    if '--dry-run' in sys.argv or '--dryrun' in sys.argv or '--dry_run' in sys.argv:
        DRY_RUN = 1
        argv_pos += 1
    if '--count' in sys.argv:
        COUNT = 1
        argv_pos += 1
    if '--verbose' in sys.argv:
        VERBOSE = 1
        argv_pos += 1
    if '--csv' in sys.argv:
        VERBOSE = 1
        CSV = 1
        argv_pos += 1
    if '--force' in sys.argv:
        FORCE_SUB = 1
        argv_pos += 1
    if '--single' in sys.argv:
        DO_SINGLE = 1
        argv_pos += 1
        
    if SPLIT <= 1:
        SPLIT = 1

    if MAX_JOBS_SUB < MIN_JOBS_SUB:
        MIN_JOBS_SUB = 1000
        MAX_JOBS_SUB = 10000
        MAX_MATERIALIZE = (MAX_JOBS_SUB - MIN_JOBS_SUB) / 2 # Max jobs to show up in scheduler

    THRESHOLD = 0.99*get_auto_THRESHOLD()
    
    print (" --- Preparing condor submission to create histograms.", flush=True)

    if DO_SMS:
        print (" --- Processing SMS", flush=True)

    if DO_LLP:
        print (" --- Processing LLP", flush=True)

    if FASTSIM:
        print (" --- Processing FastSim", flush=True)

    if DO_CASCADES:
        print (" --- Processing Cascades", flush=True)

    if DO_PRIVATEMC:
        print (" --- Processing PrivateMC", flush=True)
    
    if DO_SINGLE:
        print (" --- Submitting Single Test Jobs", flush=True)

    if COUNT:
        print (" --- Only Counting (No Processing)", flush=True)

    # input sample list
    listfile = LIST
    listname = listfile.split("/")
    listname = listname[-1]

    NAME = listname.replace(".list",'')

    # tags need to follow the format of CAMPAIGN_CMSSWX and CMSSWX must be 5 chars for later DAS checks to work
    knowntags = ["Autumn18_102X","Fall17_102X","Summer16_102X","Summer20UL16_106X","Summer20UL16APV_106X","Summer20UL17_106X","Summer20UL18_106X","Summer22_130X","Summer22EE_130X","Summer23_130X","Summer23BPix_130X","Summer24_130X","Summer25_130X","Summer26_130X"]
    filetag = ""
    for ktag in knowntags:
        if ktag in NAME:
            filetag = ktag
    
    # create and organize output folders
    TARGET = RUN_DIR+"/"+NAME+"_HISTS/"
    if DRY_RUN and os.path.exists(TARGET):
        TARGET = RUN_DIR+"/"+NAME+"_HISTS_dryrun/"
        print(f"[DRY_RUN] Existing target preserved; writing dry-run files to {TARGET}")
    if not COUNT and not DRY_RUN:
        os.system("rm -rf "+TARGET)
        os.system("mkdir -p "+TARGET)
    elif not COUNT and DRY_RUN:
        os.system("mkdir -p "+TARGET)
    listdir = TARGET+"list/"
    srcdir  = TARGET+"src/"
    logdir  = TARGET+"log/"
    outdir  = TARGET+"out/"
    errdir  = TARGET+"err/"
    if not COUNT:
        os.system("mkdir -p "+listdir)
        os.system("mkdir -p "+logdir)
        os.system("mkdir -p "+outdir)
        os.system("mkdir -p "+errdir)
        os.system("mkdir -p "+srcdir)

    # make config directory
    config = TARGET+"config/"
    if not COUNT:
        os.system("mkdir -p "+config)

    # NOTE: there is a bug for setting the hadd verbosity level, "hadd -v 0".
    # The hadd verbosity option only works in ROOT 6.18/00 and later.
    # https://github.com/root-project/root/issues/11372
    # https://github.com/root-project/root/pull/3914

    if not COUNT:
        if has_uncommitted_changes(sub_dir="src/") or has_uncommitted_changes(sub_dir="include/"):
            if not FORCE_SUB:
                print("You have uncommitted changes you may want to commit!")
                print("If you do not want to commit your changes, please rerun with --force")
                sys.exit()
        
        os.system("cp "+EXE+" "+config+".")
        os.system("cp "+RESTFRAMES+" "+config+".")
        os.system("cp "+CMSSW_SETUP+" "+config+".")
        if "102X" in listname:
            shutil.copytree("data/JME", os.path.join(config, "JME"))
            JMEFOLD = "./config/JME/"
        else:
            JMEFOLD = "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/"
        for filename in ("JecConfigAK4.json", "JvmConfig.json"):
            shutil.copy2(os.path.join("data/JME", filename), config)
        JECFILE = "./config/JecConfigAK4.json"
        shutil.copy2(os.path.join("data/JME", "jer_smear.json.gz"), config)
        for fs_dir in ("Summer20FastSimUL16_V1_MC", "Summer20FastSimUL17_V1_MC", "Summer20FastSimUL18_V1_MC"):
            shutil.copytree(os.path.join("data/JME", fs_dir), os.path.join(config, fs_dir), dirs_exist_ok=True)
        JVMFILE = "./config/JvmConfig.json"

    # output root files
    OUT_DIR = OUT_BASE+"/"+NAME+"/"
    if OUT_DIR == TARGET:
        OUT_DIR = OUT_DIR+"root/"

    total_root_files = 0

    datasetlist     = []
    clean_inputlist = []
    input_info      = {}
    
    n_samples = 0
    total_jobs  = 0
    dataset_split = {}
    with open(listfile,'r') as mylist:
        inputlist = mylist.readlines()

        for flist in inputlist:
            # skip commented lines (skip if # is anywhere in line)
            if '#' in flist:
                continue

            flist = flist.strip('\n\r')

            listfile = LIST
            listname = listfile.split("/")
            listname = listname[-1]

            n_samples = n_samples+1

            dataset = flist.split("/")
            dataset = dataset[-1]
            dataset = dataset.replace(".txt",'')

            # get list of ROOT files
            rootlist = []
            with open(flist,'r') as myflist:
                inputfilelist = myflist.readlines()
                for afile in inputfilelist:
                    rootlist.append(afile.strip())
            
            n_root_files = len(rootlist)
            total_root_files += n_root_files
            
            # initialize input info
            input_info[dataset+'_'+filetag] = {}
            input_info[dataset+'_'+filetag]["n_root_files"] = n_root_files
            input_info[dataset+'_'+filetag]["n_jobs"] = 0
            clean_inputlist.append(dataset+'_'+filetag)
            
            # assign tentative splits per file
            file_splits = []
            dataset_jobs = 0
            
            # --- get all DAS events for this dataset at once ---
            file_events_map = {}
            non_eos_files = [f for f in rootlist if "cmseos.fnal.gov" not in f]
            
            if non_eos_files:
                try:
                    # resolve full dataset
                    full_datasets = event_count.GetDatasetFromFile(non_eos_files[0])
                    if full_datasets:
                        dataset_name_for_das = full_datasets[0]  # usually only one DAS dataset
                        try:
                            file_events_map = event_count.EventsInDASDatasetFiles(dataset_name_for_das)
                        except Exception:
                            # fallback if DAS fails
                            file_events_map = {f: 0 for f in non_eos_files}
                    else:
                        file_events_map = {f: 0 for f in non_eos_files}
                except Exception:
                    file_events_map = {f: 0 for f in non_eos_files}  # fallback if DAS fails
            
            for root_index, root_file in enumerate(rootlist):
                events = 0
                file_SPLIT = SPLIT
                # normalize the file path to match the keys in file_events_map
                pos = root_file.find("/store/")
                norm_file = root_file[pos:] if pos != -1 else root_file
                # skip EOS files for DAS query
                if "cmseos.fnal.gov" not in root_file:
                    events = file_events_map.get(norm_file, 0)
                max_split_by_events = max(1, events // 10) if events != 0 else 200
                if file_SPLIT > max_split_by_events and events != 0:
                    file_SPLIT = max_split_by_events
                dataset_split[f"{dataset}_{filetag}_{root_index}"] = file_SPLIT
                file_splits.append((root_index, file_SPLIT, max_split_by_events))
                dataset_jobs += file_SPLIT
            
            # scale down if dataset_jobs exceeds MAX_JOBS_SUB
            if dataset_jobs > MAX_JOBS_SUB:
                scale = MAX_JOBS_SUB / dataset_jobs
                dataset_jobs = 0
                for root_index, split, max_split in file_splits:
                    new_split = max(1, int(split * scale))
                    dataset_split[dataset+"_"+filetag+"_"+str(root_index)] = new_split
                    dataset_jobs += new_split
            
            # scale up if dataset_jobs is below MIN_JOBS_SUB
            if 0 < dataset_jobs < MIN_JOBS_SUB:
                factor = math.ceil(MIN_JOBS_SUB / dataset_jobs)
                dataset_jobs = 0
                for root_index, split, max_split in file_splits:
                    new_split = min(max_split, max(1, split * factor), 200)
                    dataset_split[f"{dataset}_{filetag}_{root_index}"] = new_split
                    dataset_jobs += new_split
            
            input_info[dataset+'_'+filetag]["n_jobs"] = dataset_jobs
            total_jobs += dataset_jobs

            if len(datasetlist) == 0:
                datasetlist.append((dataset,filetag,rootlist))
                if not COUNT and not DRY_RUN:
                    os.system("rm -rf "+OUT_DIR+dataset+"_"+filetag+"/")
                    os.system("mkdir -p "+OUT_DIR+dataset+"_"+filetag+"/")
                continue
            
            tagtuple = [item for item in datasetlist if item[0] == dataset]
            if len(tagtuple) == 0:
                datasetlist.append((dataset,filetag,rootlist))
                if not COUNT and not DRY_RUN:
                    os.system("rm -rf "+OUT_DIR+dataset+"_"+filetag+"/")
                    os.system("mkdir -p "+OUT_DIR+dataset+"_"+filetag+"/")
                continue

            p = datasetlist.index(tagtuple[0])
            datasetlist[p][2].extend(rootlist)

    if VERBOSE and not COUNT:
        print("Created area for output root files", flush=True)

    for (dataset,filetag,rootlist) in datasetlist:
        if not COUNT:
            os.system("mkdir -p "+os.path.join(listdir, dataset+'_'+filetag))
            listdir_sam = os.path.join(listdir, dataset+'_'+filetag)
            listlist = create_filelist(rootlist, dataset, filetag)
            overlist_name = os.path.join(listdir_sam, f'{dataset}_{filetag}_list.list')
            with open(overlist_name, 'w') as overlist:
                for root_index, l in enumerate(listlist):
                    split_total = dataset_split[f"{dataset}_{filetag}_{root_index}"]
                    for split_step in range(split_total):
                        overlist.write(f"config/{'/'.join(l.split('/')[-3:])} {root_index} {split_step} {split_total}\n")

        if not COUNT:
            os.system("mkdir -p "+os.path.join(logdir, dataset+'_'+filetag))
            os.system("mkdir -p "+os.path.join(outdir, dataset+'_'+filetag))
            os.system("mkdir -p "+os.path.join(errdir, dataset+'_'+filetag))

            file_name = os.path.join(OUT_DIR, dataset+'_'+filetag, overlist_name.split('/')[-1].replace('_list.list', '_$(listIndex)_$(SplitStep)'))

            logfile = os.path.join(logdir, dataset+'_'+filetag, file_name.split('/')[-1])
            outfile = os.path.join(outdir, dataset+'_'+filetag, file_name.split('/')[-1])
            errfile = os.path.join(errdir, dataset+'_'+filetag, file_name.split('/')[-1])

            script_name = srcdir+'_'.join([dataset, filetag])+'.submit'
            write_sh(script_name, overlist_name, file_name+'.root', logfile, outfile, errfile, dataset, filetag, NAME)
            write_sh_single(script_name, overlist_name, file_name+'.root', logfile, outfile, errfile, dataset, filetag, dataset_split[dataset+"_"+filetag+"_0"], NAME)
    
    if VERBOSE and not COUNT:
        print("Created area for log files", flush=True)

    if not COUNT:
        os.system("cp -r "+listdir+" "+config)
        os.system("sleep 10") # sleep so copy command(s) can catch up...
        subprocess.run(["tar", "-C", TARGET, "-czf", TARGET+"config.tgz", "config"], check=True)
        required_config_files = {
            "config/JecConfigAK4.json",
            "config/JvmConfig.json",
            "config/jer_smear.json.gz",
            "config/Summer20FastSimUL16_V1_MC/Summer20FastSimUL16_V1_MC_L1FastJet_AK4PFchs.txt",
            "config/Summer20FastSimUL16_V1_MC/Summer20FastSimUL16_V1_MC_L2Relative_AK4PFchs.txt",
            "config/Summer20FastSimUL17_V1_MC/Summer20FastSimUL17_V1_MC_L1FastJet_AK4PFchs.txt",
            "config/Summer20FastSimUL17_V1_MC/Summer20FastSimUL17_V1_MC_L2Relative_AK4PFchs.txt",
            "config/Summer20FastSimUL18_V1_MC/Summer20FastSimUL18_V1_MC_L1FastJet_AK4PFchs.txt",
            "config/Summer20FastSimUL18_V1_MC/Summer20FastSimUL18_V1_MC_L2Relative_AK4PFchs.txt",
        }
        with tarfile.open(os.path.join(TARGET, "config.tgz"), "r:gz") as archive:
            missing_config_files = required_config_files - set(archive.getnames())
        if missing_config_files:
            raise RuntimeError(
                "Refusing to submit jobs; config.tgz is missing required files: "
                + ", ".join(sorted(missing_config_files))
            )
        if VERBOSE:
            print("Created tar ball", flush=True)

    submit_dir  = srcdir 
    filter_condition = lambda f: os.path.isfile(os.path.join(submit_dir, f)) and '.submit' in f
    submit_list = [
        os.path.join(submit_dir, f)
        for f in os.listdir(submit_dir)
        if filter_condition(f) and ('_single' in f if DO_SINGLE else '_single' not in f)
    ]
    submit_templates = [
        os.path.join(submit_dir, f)
        for f in os.listdir(submit_dir)
        if f.endswith(".submit") and os.path.isfile(os.path.join(submit_dir, f))
    ]
    required_jme_args = ("-jme=", "-jec=", "-jvm=")
    for submit_file in submit_templates:
        with open(submit_file) as f:
            arguments = next(
                (line for line in f if line.startswith("Arguments = ")),
                ""
            )
        missing_jme_args = [arg for arg in required_jme_args if arg not in arguments]
        if missing_jme_args:
            raise RuntimeError(
                f"Refusing to submit {submit_file}; missing required arguments: "
                + ", ".join(missing_jme_args)
            )

    # Prep csv file
    if CSV:
        csv_name = LIST.split("/")[-1].split(".")[0]
        f_csv = open(TARGET+"/"+csv_name+".csv",'w')
        f_csv.write('sample,clusterid,totaljobs')
        f_csv.write('\n')

    # don't submit jobs if --dry-run or --count are used
    if not DRY_RUN and not COUNT:
        condor_monitor = CondorJobCountMonitor(threshold=THRESHOLD,verbose=False)
        for f in submit_list:
            sample_handle = f.split("/")
            sample_handle = sample_handle[-1]
            sample_handle = sample_handle.replace(".submit",'')
            if DO_SINGLE:
                sample_handle = sample_handle.replace("_single",'')
            print (f"submitting: {f}", flush=True)
            submit_jobs = input_info[sample_handle]["n_jobs"]
            condor_monitor.set_threshold(THRESHOLD-submit_jobs)
            if CSV:
                condor_monitor.wait_until_jobs_below()
                os.system('condor_submit '+f+' | tee '+sample_handle+'.txt')
                with open(sample_handle+'.txt','r') as sample_submit_file:
                    lines = sample_submit_file.read()
                    clusterid_index = lines.find('cluster ')
                    if clusterid_index != -1:
                        clusterid = lines[clusterid_index+len('cluster '):]
                        input_info[sample_handle]["clusterid"] = clusterid
                os.system('rm '+sample_handle+'.txt')
            else:
                condor_monitor.wait_until_jobs_below()
                os.system('condor_submit ' + f)
            
    # Number of ROOT files and jobs per sample 
    if VERBOSE:
        for f in clean_inputlist:
            n_root_files    = input_info[f]["n_root_files"] 
            n_jobs          = input_info[f]["n_jobs"] 
            print(f"sample: {f}", flush=True)
            print(f" - number of root files  = {n_root_files}", flush=True)
            print(f" - number of jobs        = {n_jobs}", flush=True)
            # make sure that "clusterid" has been filled to avoid key error
            if not DRY_RUN and not COUNT and CSV:
                cluster_id = input_info[f]["clusterid"].strip().rstrip('.')
                f_csv.write(f"{f},{cluster_id},{n_jobs}\n")

    # Close csv file
    if CSV:
         f_csv.close()
    
    # Summary Info
    print ("-------------------------------", flush=True)
    print ("Condor Submission Info")
    print ("-------------------------------", flush=True)
    print (f"sample list:             {LIST}", flush=True)
    print (f"working directory:       {TARGET}", flush=True)
    print (f"output directory:        {OUT_DIR}", flush=True)
    print (f"number of samples:       {n_samples}", flush=True)
    print (f"total input root files:  {total_root_files}", flush=True)
    print (f"total condor jobs:       {total_jobs}", flush=True)
    print ("-------------------------------", flush=True)

    if DRY_RUN or COUNT:
        print("No jobs were submitted.")
    else:
        # os.system(f'nohup python3 python/CheckFiles.py -d {TARGET}/ -o {OUT_DIR} -e > /dev/null 2>&1 &')
        print(Fore.GREEN + "Congrats... your jobs were submitted!" + Fore.RESET, flush=True)
        print('Run this after jobs have finished to check for failed jobs (and resubmit them):', flush=True)
        check_files_helper = f'nohup python3 python/CheckFiles.py -d {TARGET} -o {OUT_DIR}'
        if DO_PRIVATEMC:
            check_files_helper += ' -w -c'
        check_files_helper += f' > CheckFiles_{os.path.basename(OUT_DIR.rstrip("/"))}_0.debug 2>&1 &'
        print(check_files_helper, flush=True)

