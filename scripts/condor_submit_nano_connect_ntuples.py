#! /usr/bin/env python
import os, sys, time, subprocess, re, glob, math, shutil, json
from colorama import Fore, Back, Style
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'python')))
from CondorJobCountMonitor import CondorJobCountMonitor
from GitHelpers import *
from HaddHelpers import resolve_hadd_root_files, run_hadd
from new_countEvents import EventCount as EventCount
event_count = EventCount()

# Example submission: 
# nohup python3 scripts/condor_submit_nano_connect_ntuples.py -list samples/NANO/Lists/Summer23BPix_130X.list --verbose > submit_bkg.debug 2>&1 &

# ----------------------------------------------------------- #
# Parameters
# ----------------------------------------------------------- #
# current working directory
pwd          = os.environ['PWD']
RUN_DIR      = pwd
jobEXE       = "execute_script.sh"
EXE          = "MakeReducedNtuple_NANO.x"
RESTFRAMES   = './scripts/setup_RestFrames_connect.sh'
CMSSW_SETUP  = './scripts/cmssw_setup_connect_el9.sh'
TREE         = "Events"
USER         = os.environ['USER']
OUT_BASE     = "/ospool/cms-user/"+USER+"/NTUPLES/Processing"
#OUT_BASE     = "/stash/user/"+USER+"/NTUPLES/Processing"
LIST         = "default.list"
QUEUE        = ""
SPLIT        = 100
MAX_JOBS_SUB = 6000 # Max jobs/submission (Connect max is 20000)
MIN_JOBS_SUB = SPLIT*2 # Min jobs/submission
MAX_MATERIALIZE = MAX_JOBS_SUB+1 # Max jobs to show up in scheduler
THRESHOLD    = 99000 - MAX_JOBS_SUB
SMSFLAG_DIR  = ""
# ----------------------------------------------------------- #

def resolve_smsflag_file(smsflag_dir, dataset, filetag):
    if not smsflag_dir or not os.path.isdir(smsflag_dir):
        return ""
    candidates = [
        f"{dataset}_{filetag}_lumi_flags.txt",
        f"{dataset}_{filetag}.txt",
        f"{dataset}_lumi_flags.txt",
        f"{dataset}.txt",
    ]
    for name in candidates:
        path = os.path.join(smsflag_dir, name)
        if os.path.isfile(path):
            return path
    return ""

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

def write_sh_single(srcfile,ifile,ofile,logfile,outfile,errfile,dataset,filetag,n,NAME,smsflag_arg=""):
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
    if DO_DATA == 1:
        fsrc.write('--data ')
    if SYS == 1 and DO_DATA != 1:
        fsrc.write('--sys ')
    if JES_REDUCED == 1 and DO_DATA != 1:
        fsrc.write('--JESreduced ')
    if JES_FULL == 1 and DO_DATA != 1:
        fsrc.write('--JESfull ')
    if FASTSIM == 1 and DO_DATA != 1: # note that technically FS should only be needed for SMS but not requiring it here
        fsrc.write('--fastsim ')
    if SLIM == 1:
        fsrc.write('--slim ')
    if DO_CASCADES == 1:
        fsrc.write('--cascades ')
    if DO_PRIVATEMC == 1:
        fsrc.write('--privateMC ')
    fsrc.write('-dataset='+dataset+" ")
    fsrc.write('-filetag='+filetag+" ")
    fsrc.write('-eventcount='+EVTCNT+" ")
    fsrc.write('-filtereff='+FILTEREFF+" ")
    fsrc.write('-json='+JSON+" ")
    fsrc.write('-pu='+PUFOLD+" ")
    fsrc.write('-btag='+BTAGFOLD+" ")
    fsrc.write('-lep='+LEPFOLD+" ")
    fsrc.write('-jme='+JMEFOLD+" ")
    fsrc.write('-jec='+JECFILE+" ")
    fsrc.write('-jvm='+JVMFILE+" ")
    fsrc.write('-metfile='+METFILE+" ")
    fsrc.write('-prefirefile='+PREFIREFILE+" ")
    fsrc.write('-xsjsonfile='+XSJSONFILE+" ")
    fsrc.write('-xscsvfile='+XSCSVFILE+" ")
    if smsflag_arg:
        fsrc.write('-smsflag='+smsflag_arg+" ")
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
    fsrc.write('periodic_hold = (CpusUsage > RequestCpus + 0.35) && (JobStatus == 2) && (CurrentTime - EnteredCurrentStatus > 60)\n')
    fsrc.write('+JobTransforms = "if HoldReasonSubCode == 42 set RequestCpus = MIN(RequestCpus + 1, 32)"\n')
    fsrc.write('periodic_release = (HoldReasonCode == 12 && HoldReasonSubCode == 256 || HoldReasonCode == 13 && HoldReasonSubCode == 2 || HoldReasonCode == 12 && HoldReasonSubCode == 2 || HoldReasonCode == 26 && HoldReasonSubCode == 120 || HoldReasonCode == 3 && HoldReasonSubCode == 0 || HoldReasonSubCode == 42)\n')
    fsrc.write('priority = 10\n')
    fsrc.write('+REQUIRED_OS="rhel9"\n')
    fsrc.write('job_lease_duration = 3600\n')
    fsrc.write('+ProjectName="cms.org.ku"\n')
    fsrc.write('Requirements = (HAS_SINGULARITY == True) && !regexp("hw\\.accre\\.vu", Machine) && !regexp("mh-7763", Machine)\n')
    fsrc.write('MY.SingularityImage = "/cvmfs/singularity.opensciencegrid.org/cmssw/cms:rhel9"\n')
    fsrc.write('queue\n')
    fsrc.close()

def write_sh(srcfile,ifile,ofile,logfile,outfile,errfile,dataset,filetag,NAME,smsflag_arg=""):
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
    if DO_DATA == 1:
        fsrc.write('--data ')
    if SYS == 1 and DO_DATA != 1:
        fsrc.write('--sys ')
    if JES_REDUCED == 1 and DO_DATA != 1:
        fsrc.write('--JESreduced ')
    if JES_FULL == 1 and DO_DATA != 1:
        fsrc.write('--JESfull ')
    if FASTSIM == 1 and DO_DATA != 1: # note that technically FS should only be needed for SMS but not requiring it here
        fsrc.write('--fastsim ')
    if SLIM == 1:
        fsrc.write('--slim ')
    if DO_CASCADES == 1:
        fsrc.write('--cascades ')
    if DO_PRIVATEMC == 1:
        fsrc.write('--privateMC ')
    fsrc.write('-dataset='+dataset+" ")
    fsrc.write('-filetag='+filetag+" ")
    fsrc.write('-eventcount='+EVTCNT+" ")
    fsrc.write('-filtereff='+FILTEREFF+" ")
    fsrc.write('-json='+JSON+" ")
    fsrc.write('-pu='+PUFOLD+" ")
    fsrc.write('-btag='+BTAGFOLD+" ")
    fsrc.write('-lep='+LEPFOLD+" ")
    fsrc.write('-jme='+JMEFOLD+" ")
    fsrc.write('-jec='+JECFILE+" ")
    fsrc.write('-jvm='+JVMFILE+" ")
    fsrc.write('-metfile='+METFILE+" ")
    fsrc.write('-prefirefile='+PREFIREFILE+" ")
    fsrc.write('-xsjsonfile='+XSJSONFILE+" ")
    fsrc.write('-xscsvfile='+XSCSVFILE+" ")
    if smsflag_arg:
        fsrc.write('-smsflag='+smsflag_arg+" ")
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
    fsrc.write('periodic_hold = (CpusUsage > RequestCpus + 0.35) && (JobStatus == 2) && (CurrentTime - EnteredCurrentStatus > 60)\n')
    fsrc.write('+JobTransforms = "if HoldReasonSubCode == 42 set RequestCpus = MIN(RequestCpus + 1, 32)"\n')
    fsrc.write('periodic_release = (HoldReasonCode == 12 && HoldReasonSubCode == 256 || HoldReasonCode == 13 && HoldReasonSubCode == 2 || HoldReasonCode == 12 && HoldReasonSubCode == 2 || HoldReasonCode == 26 && HoldReasonSubCode == 120 || HoldReasonCode == 3 && HoldReasonSubCode == 0 || HoldReasonSubCode == 42)\n')
    fsrc.write('priority = 1\n')
    fsrc.write('+RequiresCVMFS = True \n')
    fsrc.write('Requirements = (HAS_SINGULARITY == True) && !regexp("hw\\.accre\\.vu", Machine) && !regexp("mh-7763", Machine)\n')
    fsrc.write('MY.SingularityImage = "/cvmfs/singularity.opensciencegrid.org/cmssw/cms:rhel9"\n')
    queuestr = 'queue ilist, listIndex, SplitStep, SplitTotal from ' + ifile + '\n'
    fsrc.write(queuestr)
    fsrc.close()

if __name__ == "__main__":
    if not len(sys.argv) > 1 or '-h' in sys.argv or '--help' in sys.argv:
        print (f"Usage: {sys.argv[0]} [-q queue] [-tree treename] [-list listfile.list] [-split S] [--sms] [--data] [--sys [--JESreduced|--JESfull]] [--fastsim] [--slim] [--dry-run] [--verbose] [--count] [--csv]")
        sys.exit(1)

    argv_pos     = 1
    DO_SMS       = 0
    DO_LLP       = 0
    DO_CASCADES  = 0
    DO_PRIVATEMC = 0
    DO_DATA      = 0
    DRY_RUN      = 0
    COUNT        = 0
    VERBOSE      = 0
    CSV          = 0
    SYS          = 0
    JES_REDUCED  = 0
    JES_FULL     = 0
    FASTSIM      = 0
    SLIM         = 0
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
    if '--cascades' in sys.argv:
        DO_CASCADES = 1
        argv_pos += 1
    if '--private' in sys.argv:
        DO_PRIVATEMC = 1
        argv_pos += 1
    if '--privateMC' in sys.argv:
        DO_PRIVATEMC = 1
        argv_pos += 1
    if '--data' in sys.argv:
        DO_DATA = 1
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
    if '--sys' in sys.argv:
        SYS = 1
        argv_pos += 1
    if '--JESreduced' in sys.argv:
        JES_REDUCED = 1
        argv_pos += 1
    if '--JESfull' in sys.argv:
        JES_FULL = 1
        argv_pos += 1
    if '--fastsim' in sys.argv:
        FASTSIM = 1
        argv_pos += 1
    if '--slim' in sys.argv:
        SLIM = 1
        argv_pos += 1
    if '--force' in sys.argv:
        FORCE_SUB = 1
        argv_pos += 1
    if '--single' in sys.argv:
        DO_SINGLE = 1
        argv_pos += 1
    if '-smsflagdir' in sys.argv:
        p = sys.argv.index('-smsflagdir')
        SMSFLAG_DIR = sys.argv[p+1]
        argv_pos += 2
    elif os.path.isdir('data/SMSFlags'):
        SMSFLAG_DIR = 'data/SMSFlags'
        
    if JES_REDUCED == 1 and JES_FULL == 1:
        print("ERROR: --JESreduced and --JESfull are mutually exclusive; specify at most one.", file=sys.stderr)
        sys.exit(1)
    if (JES_REDUCED == 1 or JES_FULL == 1) and SYS != 1:
        print("ERROR: --JESreduced and --JESfull require --sys to be specified.", file=sys.stderr)
        sys.exit(1)

    if SPLIT <= 1:
        SPLIT = 1

    if DO_SMS:
        MAX_JOBS_SUB = MAX_JOBS_SUB * 2

    if MAX_JOBS_SUB < MIN_JOBS_SUB:
        MIN_JOBS_SUB = 1000
        MAX_JOBS_SUB = 10000
        MAX_MATERIALIZE = (MAX_JOBS_SUB - MIN_JOBS_SUB) / 2 # Max jobs to show up in scheduler

    THRESHOLD = 0.99*get_auto_THRESHOLD()
    
    print (" --- Preparing condor submission to create ntuples.", flush=True)
    if DO_DATA:
        print (" --- Processing Data", flush=True)

    if DO_SMS:
        print (" --- Processing SMS", flush=True)

    if DO_LLP:
        print (" --- Processing LLP", flush=True)

    if DO_CASCADES:
        print (" --- Processing Cascades", flush=True)

    if DO_PRIVATEMC:
        print (" --- Processing PrivateMC", flush=True)
    
    if SYS:
        print (" --- Processing SYS", flush=True)

    if FASTSIM:
        print (" --- Processing FastSim", flush=True)

    if SLIM:
        print (" --- Processing Slim", flush=True)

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
    TARGET = RUN_DIR+"/"+NAME+"/"
    if DRY_RUN and os.path.exists(TARGET):
        TARGET = RUN_DIR+"/"+NAME+"_dryrun/"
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

    if not COUNT:
        if has_uncommitted_changes(sub_dir="src/") or has_uncommitted_changes(sub_dir="include/"):
            if not FORCE_SUB:
                print("You have uncommitted changes you may want to commit!")
                print("If you do not want to commit your changes, please rerun with --force")
                sys.exit()

        # make EventCount file
        if VERBOSE:
            print("making EventCount file", flush=True)
        ec_files = resolve_hadd_root_files(
            "root/EventCount",
            filetag,
            do_sms=bool(DO_SMS),
            do_cascades=bool(DO_CASCADES),
        )
        if ec_files or not DO_DATA:
            run_hadd(config + "EventCount.root", ec_files)
            unique_hashes = collect_unique_hashes(ec_files)
            write_git_hashes_to_output(config+"EventCount.root", unique_hashes)
        else:
            print(f"WARNING: no EventCount ROOT files found for data filetag '{filetag}'; skipping EventCount.root hadd", flush=True)
        EVTCNT = "./config/EventCount.root"

        # make FilterEff file 
        if VERBOSE:
            print("making FilterEff file", flush=True)
        fe_files = sorted(glob.glob("root/FilterEff/*" + filetag + "*.root"))
        if fe_files or DO_SMS:
            run_hadd(config + "FilterEff.root", fe_files)
        else:
            print(f"WARNING: no FilterEff ROOT files found for filetag '{filetag}'; skipping FilterEff.root hadd", flush=True)
        FILTEREFF = "./config/FilterEff.root"

        # make lumi json file
        if VERBOSE:
            print("making lumi json file", flush=True)
        grl_merged = {}
        grl_run_sources = {}
        for grl_path in sorted(glob.glob("json/GoodRunList/*.txt") + glob.glob("json/GoodRunList/*.json")):
            with open(grl_path, "r") as grl_f:
                grl_data = json.load(grl_f)
            for run_str, ranges in grl_data.items():
                if run_str in grl_merged:
                    raise ValueError(
                        f"Duplicate run {run_str} across GRL files: "
                        f"{grl_run_sources[run_str]} and {grl_path}"
                    )
                grl_merged[run_str] = list(ranges)
                grl_run_sources[run_str] = grl_path
        with open(config + "GRL_JSON.json", "w") as grl_out:
            json.dump(grl_merged, grl_out)
        JSON = "./config/GRL_JSON.json"

        # copy xs json file
        XSJSONFILENAME = 'info_XSDB_2025-03-30_14-22.json'
        command = ["xrdfs", "root://cmseos.fnal.gov/", "ls", "/store/user/z374f439/XSectionJSONs/"]
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        pattern = re.compile(r"/store/user/z374f439/XSectionJSONs/info_XSDB_(\d{4}-\d{2}-\d{2}_\d{2}-\d{2})\.json")
        files = pattern.findall(result.stdout)
        if files:
            newest_timestamp = max(files)
            XSJSONFILENAME = f"info_XSDB_{newest_timestamp}.json"
        if VERBOSE:
            print("making xs json file", flush=True)
        os.system(f"xrdcp -s root://cmseos.fnal.gov//store/user/z374f439/XSectionJSONs/{XSJSONFILENAME} {config}/XS_jsonfile.json")
        XSJSONFILE = f"./config/XS_jsonfile.json"

        # copy xs csv file (for higgsinos)
        XSCSVFILENAME = 'csv/Higgsino_XSec/results.csv'
        if VERBOSE:
            print("copying xs csv file")
        os.system("cp -r "+XSCSVFILENAME+" "+config+".")
        XSCSVFILE = f"./config/results.csv"

        # copy PU root files
        if VERBOSE:
            print("making Pileup file", flush=True)
        if "102X" in listname:
            os.system("cp -r root/PU "+config+".")
            PUFOLD = "./config/PU/"
        else:
            PUFOLD = '/cvmfs/cms-griddata.cern.ch/cat/metadata/LUM/'

        # copy BTAG SF files
        if VERBOSE:
            print("making BTAG file", flush=True)
        if "102X" in listname:
            os.system("cp -r root/BtagSF "+config+".")
            os.system("cp -r csv/BtagSF/* "+config+"BtagSF/.")
        else:
            os.makedirs(os.path.join(config, "BtagSF"), exist_ok=True)
            btag_files = resolve_hadd_root_files(
                "root/BtagSF",
                filetag,
                do_sms=bool(DO_SMS),
                do_cascades=bool(DO_CASCADES),
                suffix="_HISTS",
            )
            if btag_files or not DO_DATA:
                run_hadd(os.path.join(config, "BtagSF", "BtagEff.root"), btag_files)
            else:
                print(f"WARNING: no BtagSF ROOT files found for data filetag '{filetag}'; skipping BtagEff.root hadd", flush=True)
        BTAGFOLD = "./config/BtagSF/"

        # copy LEP SF files
        if VERBOSE:
            print("making LEP file", flush=True)
        if "102X" in listname:
            os.system("cp -r root/LepSF/ "+config+".")
        os.system("mkdir -p "+config+"LepSF/")
        os.system("cp -r root/LepSF/*.json "+config+"LepSF/")
        LEPFOLD = "./config/LepSF/"

        # copy JME files
        if VERBOSE:
            print("making JME file", flush=True)
        if "102X" in listname:
            os.system("cp -r data/JME "+config+".")
            JMEFOLD = "./config/JME/"
        else:
            JMEFOLD = '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/'

        # copy JEC file
        if VERBOSE:
            print("making JEC file", flush=True)
        os.system("cp data/JME/JecConfigAK4.json "+config+".")
        os.system("cp data/JME/jer_smear.json.gz "+config+".")
        for fs_dir in ("Summer20FastSimUL16_V1_MC", "Summer20FastSimUL17_V1_MC", "Summer20FastSimUL18_V1_MC"):
            os.system("cp -r data/JME/"+fs_dir+" "+config+".")
        JECFILE = './config/JecConfigAK4.json'

        # copy JVM file
        if VERBOSE:
            print("making JVM file", flush=True)
        os.system("cp data/JME/JvmConfig.json "+config+".")
        JVMFILE = './config/JvmConfig.json'

        # copy MET trigger files
        if VERBOSE:
            print("making Trigger file", flush=True)
        if "102X" in listname:
            os.system("cp -r csv/METTrigger "+config+".")
            METFILE = "./config/METTrigger/Parameters.csv"
        else:
            os.system("cp -r csv/METTrigger "+config+".")
            METFILE = "./config/METTrigger/Fit_Parameters.json"

        # copy Prefire files
        if VERBOSE:
            print("making Prefire file", flush=True)
        os.system("cp -r root/Prefire "+config+".")
        PREFIREFILE = "./config/Prefire/Prefire.root"

        if VERBOSE:
            print("Setting up working area...", flush=True)
        
        os.system("cp "+EXE+" "+config+".")
        os.system("cp "+RESTFRAMES+" "+config+".")
        os.system("cp "+CMSSW_SETUP+" "+config+".")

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
                max_split_by_events = max(1, events // 10)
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
            if dataset_jobs < MIN_JOBS_SUB:
                base_jobs = max(1, sum(max(1, s) for _, s, _ in file_splits))
                factor = math.ceil(MIN_JOBS_SUB / base_jobs)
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
            smsflag_src = resolve_smsflag_file(SMSFLAG_DIR, dataset, filetag)
            smsflag_arg = ""
            if smsflag_src:
                os.makedirs(os.path.join(config, "SMSFlags"), exist_ok=True)
                smsflag_dst = os.path.join(config, "SMSFlags", os.path.basename(smsflag_src))
                shutil.copy2(smsflag_src, smsflag_dst)
                smsflag_arg = "./config/SMSFlags/" + os.path.basename(smsflag_src)
                print(f"  [SMSFlag] {dataset}_{filetag} -> {smsflag_arg}", flush=True)
            write_sh(script_name, overlist_name, file_name+'.root', logfile, outfile, errfile, dataset, filetag, NAME, smsflag_arg)
            write_sh_single(script_name, overlist_name, file_name+'.root', logfile, outfile, errfile, dataset, filetag, dataset_split[dataset+"_"+filetag+"_0"], NAME, smsflag_arg)
    
    if VERBOSE and not COUNT:
        print("Created area for log files", flush=True)

    if not COUNT:
        os.system("cp -r "+listdir+" "+config)
        os.system("sleep 10") # sleep so copy command(s) can catch up...
        os.system("tar -C "+config+"/../ -czf "+TARGET+"/config.tgz config")
        if VERBOSE:
            print("Created tar ball", flush=True)

    submit_dir  = srcdir 
    filter_condition = lambda f: os.path.isfile(os.path.join(submit_dir, f)) and '.submit' in f
    submit_list = [
        os.path.join(submit_dir, f)
        for f in os.listdir(submit_dir)
        if filter_condition(f) and ('_single' in f if DO_SINGLE else '_single' not in f)
    ]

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
                f_csv.write(f+","+input_info[f]["clusterid"].replace('.\n','')+","+str(n_jobs)+'\n')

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

