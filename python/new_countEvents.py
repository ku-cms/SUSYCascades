import os
import glob
import ROOT
import argparse
from colorama import Fore, Back, Style
import tools
import subprocess
import json

# Count the number of "total" and "saved" events for all ROOT files in a directory.
#
# Example for DAS check on connect:
#
# python3 python/new_countEvents.py -d /ospool/cms-user/zflowers/NTUPLES/Processing/Summer23BPix_130X/ -w
#
# Check event count file:
#
# python3 python/new_countEvents.py --eventCount --filetag Summer23_130X
# 
# This script is intended for checking counts after the fact and only does "internal" DAS counts
# For running on newly processed jobs, recommend using python/CheckFiles.py
# CheckFiles is more robust and also has option for "offline" DAS checking
# Functions called here only use "online" DAS check which looks at what's saved in the output root file

# Make sure ROOT.TFile.Open(fileURL) does not seg fault when $ is in sys.argv (e.g. $ passed in as argument)
ROOT.PyConfig.IgnoreCommandLineOptions = True
# Make plots faster without displaying them
ROOT.gROOT.SetBatch(ROOT.kTRUE)
# Tell ROOT not to be in charge of memory, fix issue of histograms being deleted when ROOT file is closed:
ROOT.TH1.AddDirectory(False)

class EventCount:
    def __init__(self, event_count_tree="EventCount", analysis_tree="KUAnalysis", base_event_count=""):
        self.event_count_tree   = event_count_tree
        self.analysis_tree      = analysis_tree

        self.base_event_count   = base_event_count
        if base_event_count != "":
            root_file = "root/EventCount/EventCount_NANO_"+self.base_event_count
            root_file += ".root"
            self.base_analysis_tree_map = self.LoadEventCountMap(root_file)

    def LoadEventCountMap(self, root_file):
        try:
            # Can ignore any message like: ReadStreamerInfo, class:string, illegal uid=-2
            # https://root-forum.cern.ch/t/readstreamerinfo-illegal-uid-with-newer-root-versions/41073
            root_file_test = ROOT.TFile.Open(root_file);
            if root_file_test.IsOpen():
                root_file_test.Close()
            if not root_file_test or root_file_test.IsZombie():
                return None
        except:
            return None
        analysis_tree_map = {}
        tree = self.GetEventCountTree()
        chain = ROOT.TChain(tree)
        chain.Add(root_file)
        n_entries = chain.GetEntries()
        for i in range(n_entries):
            chain.GetEntry(i)
            keyList = []
            keyList.append(chain.dataset)
            keyList.append(str(chain.MP))
            keyList.append(str(chain.MC))
            key = ''.join(k+"_" for k in keyList)
            key = key[:-1] 
            if key in analysis_tree_map.keys():
                analysis_tree_map[key] += chain.Nevent
            else:
                analysis_tree_map[key] = chain.Nevent
        return analysis_tree_map

    def GetEventCountTree(self):
        return self.event_count_tree
    
    def SetEventCountTree(self, event_count_tree):
        self.event_count_tree = event_count_tree
    
    def GetAnalysisTree(self):
        return self.analysis_tree
    
    def SetAnalysisTree(self, analysis_tree):
        self.analysis_tree = analysis_tree

    def GetPara_NDAS(self, root_file):
        file = ROOT.TFile.Open(root_file)
        param = file.Get("NDAS")
        val = param.GetVal()
        file.Close()
        return val
    
    # Gets "on-the-fly" DAS count from root file
    def GetDASCount(self, root_file):
        DAS_count = 0
        f = ROOT.TFile.Open(root_file, "READ")
        if not f or f.IsZombie():
            return 0
        tree_name = self.GetEventCountTree()
        tree = f.Get(tree_name)
        if tree and tree.InheritsFrom("TTree"):
            n_entries = tree.GetEntries()
            for i in range(n_entries):
                tree.GetEntry(i)
                try:
                    DAS_count += tree.NDAS
                except AttributeError:
                    # If NDAS branch is missing, fallback
                    f.Close()
                    return self.GetPara_NDAS(root_file)
            f.Close()
            return int(DAS_count)
        f.Close()
        return self.GetPara_NDAS(root_file)

    def checkInternalDASCount(self, file):
        NDAS = self.GetDASCount(file)
        Nevent = self.countTotalEvents(file)
        is_private = ("PrivateMC" in file) or ("private" in os.path.basename(file).lower())
        if not is_private:
            try:
                rf = ROOT.TFile.Open(file, "READ")
                if rf and not rf.IsZombie():
                    p = rf.Get("IsPrivateMC")
                    if p and hasattr(p, "GetVal") and bool(p.GetVal()):
                        is_private = True
                    rf.Close()
            except Exception:
                pass
        if NDAS == 0 and is_private:
            return Nevent > 0
        is_llp = ("Higgsino" in file) or ("ctau" in file) or ("LLP" in file)
        if is_llp:
            return 0 < Nevent <= NDAS
        return NDAS == Nevent and Nevent > 0

    def getDASDatasetsHelper(self, u_file):
        dataset_dict = {}
        resolved_cache = {}
        try:
            file = ROOT.TFile.Open(u_file, "READ")
            if not file or file.IsZombie():
                return dataset_dict
        except Exception as e:
            return dataset_dict
        tree = file.Get("EventCount")
        if not tree:
            return dataset_dict
        for entry in tree:
            key = f"{str(entry.dataset)}_{str(entry.filetag)}"
            das_name = str(entry.DAS_datasetname).strip()
            if not das_name:
                try:
                    das_filename = str(entry.DAS_filename).strip()
                except AttributeError:
                    das_filename = ""
                if das_filename:
                    if das_filename not in resolved_cache:
                        resolved_cache[das_filename] = self.GetDatasetFromFile(das_filename)
                    for name in resolved_cache[das_filename]:
                        if name:
                            if key not in dataset_dict:
                                dataset_dict[key] = set()
                            dataset_dict[key].add(name)
                continue
            if key not in dataset_dict:
                dataset_dict[key] = set()
            dataset_dict[key].add(das_name)
        file.Close()
        return dataset_dict

    def getFullDASDatasetNames(self, u_file):
        dataset_dict = self.getDASDatasetsHelper(u_file)
        reverse_map = {}
        for key, das_set in dataset_dict.items():
            for das in das_set:
                if das not in reverse_map:
                    reverse_map[das] = []
                reverse_map[das].append(key)
        return reverse_map

    def getDASDatasetNames(self, u_file):
        dataset_dict = self.getDASDatasetsHelper(u_file)
        return {k: sorted(v) for k, v in dataset_dict.items()}

    def getEventsFromDASDatasetNames(self, u_file):
        events = 0
        dataset_dict = self.getDASDatasetNames(u_file)
        for key, das_list in dataset_dict.items():
            for das_name in das_list:
                n = self.EventsInDASDataset(das_name)
                events += n
        return events

    # Gets events directly from DAS
    def EventsInDASFile(self, u_file):
        """Get the number of events in DAS for the given file."""
        events = 0
        pos = u_file.find("/store/")
        if pos != -1:
            filename = u_file[pos:]  # Remove everything before "/store/"
        else:
            filename = u_file
        try:
            das_output = subprocess.check_output(
                ["dasgoclient", "-query", f'file={filename}', "-json"],
                text=True
            )
            das_data = json.loads(das_output)
            # Extract number of events from JSON
            if "nevents" in das_output:
                events = int(das_output.split('"nevents":', 1)[1].split(',', 1)[0])
        except (subprocess.CalledProcessError, ValueError, json.JSONDecodeError) as e:
            print(f"Error querying DAS: {e}")
        return events

    # Gets events directly from DAS
    def EventsInDASDataset(self, u_dataset):
        events = 0
        try:
            query = f'dataset={u_dataset}'
            das_output = subprocess.check_output(
                ["dasgoclient", "-query", query, "-json"],
                text=True
            )
            das_data = json.loads(das_output)
            for block in das_data:
                for dataset_info in block.get("dataset", []):
                    nevents = dataset_info.get("nevents", 0)
                    if nevents:
                        events += nevents
        except (subprocess.CalledProcessError, ValueError, json.JSONDecodeError) as e:
            print(f"Error querying DAS: {e}")
        return events

    def EventsInDASDatasets(self, u_datasets):
        """Get the number of events in DAS for the given datasets."""
        events = 0
        datasets = u_datasets
        if type(datasets) is not list:
            datasets = [datasets]
        for dataset in datasets:
            events += self.EventsInDASDataset(dataset)
        return events

    def EventsInDASDatasetFiles(self, u_dataset):
        """
        Return a dict {filename: nevents} for all files in the dataset.
        """
        def _query(q):
            try:
                das_output = subprocess.check_output(
                    ["dasgoclient", "-query", q, "-json"],
                    text=True
                )
                return json.loads(das_output)
            except (subprocess.CalledProcessError, ValueError, json.JSONDecodeError) as e:
                print(f"Error querying DAS: {e}")
                return []
        file_events = {}
        query = f"file dataset={u_dataset}"
        das_data = _query(query)
        # fallback if no files to check status
        if not das_data:
            query = f"status=* file dataset={u_dataset}"
            das_data = _query(query)
        for block in das_data:
            for file_info in block.get("file", []):
                fname = file_info.get("name")
                nevents = file_info.get("nevents", 0)
                if fname:
                    file_events[fname] = nevents
        return file_events

    def check_histograms_in_file(self, filename, folder="Histograms"):
        f = ROOT.TFile.Open(filename, "READ")
        if not f or f.IsZombie():
            print(f"Failed to open: {filename}")
            return False
        hist_dir = f.Get(folder)
        if not hist_dir:
            f.Close()
            return True
        for key in hist_dir.GetListOfKeys():
            name = key.GetName()
            try:
                obj = hist_dir.Get(name)
            except Exception as e:
                return False
            if not obj:
                return False
            if not obj.InheritsFrom("TH1"):
                continue
            # Attempt to force data unpacking by accessing integral
            try:
                _ = obj.Integral()
            except Exception as e:
                return False
        f.Close()
        return True

    def CleanDASDatasetOutputParsing(self, das_output):
        das_output = das_output.split('\n')
        das_output = [dataset for dataset in das_output if 'JME' not in dataset and 'PUFor' not in dataset and 'PU35ForTRK' not in dataset and 'LowPU' not in dataset and 'PUMu4' not in dataset and 'BTV' not in dataset]
        is_fs_only = all("FS" in dataset for dataset in das_output)
        if not is_fs_only:
            das_output = [dataset for dataset in das_output if "FS" not in dataset]
        return das_output

    def GetDatasetFromFile(self, u_file):
        """Get dataset name from file"""
        pos = u_file.find("/store/")
        if pos != -1:
            filename = u_file[pos:]
        else:
            filename = u_file
    
        def query_dataset(dataset_name, campaign_tags, aod_version):
            """Try dataset query, falling back to status=* if needed."""
            for prefix in ["", "status=* "]:
                query = f'{prefix}dataset=/{dataset_name}/{campaign_tags}/{aod_version}'
                try:
                    result = subprocess.check_output(
                        ["dasgoclient", "-query", query],
                        text=True,
                        stderr=subprocess.STDOUT
                    ).strip()
                    result = self.CleanDASDatasetOutputParsing(result)
                    if result and result != ['']:
                        return result
                except subprocess.CalledProcessError:
                    continue
            return []
    
        try:
            das_output = subprocess.check_output(
                ["dasgoclient", "-query", f'file={filename}', "-json"],
                text=True,
                stderr=subprocess.STDOUT
            ).strip()
            das_data = json.loads(das_output)
            for block in das_data:
                for file_info in block.get("file", []):
                    dataset = file_info.get("dataset")
                    if dataset:
                        parts = dataset.split('/')
                        if len(parts) >= 4:
                            dataset_name  = parts[1]
                            campaign_tags = parts[2]
                            aod_version   = parts[3]
                            if "SIM" in aod_version:
                                campaign_tags = campaign_tags.split('-')[0]+'*'
                            result = query_dataset(dataset_name, campaign_tags, aod_version)
                            if result:
                                return result
                        # Last resort: return the single dataset name from JSON as-is
                        return self.CleanDASDatasetOutputParsing(dataset)
        except subprocess.CalledProcessError as e:
            print(f"Error querying DAS: {e.output.strip()}")
        except (ValueError, json.JSONDecodeError) as e:
            print(f"Error parsing DAS JSON: {e}")
        return []

    # Assume user is passing file, user can override to check for entire dataset
    def EventsInDAS(self, u_input, file=True):
        """Calls needed helper function based on file bool"""
        if file:
            return self.EventsInDASFile(u_input)
        else:
            return self.EventsInDASDatasets(u_input)    

    # count total events in a ROOT file
    # iterate over entries in the event count tree
    def countTotalEvents(self, root_file):
        result = 0
        f = ROOT.TFile.Open(root_file, "READ")
        if not f or f.IsZombie():
            return 0
        tree_name = self.GetEventCountTree()
        tree = f.Get(tree_name)
        if tree and tree.InheritsFrom("TTree"):
            n_entries = tree.GetEntries()
            for i in range(n_entries):
                tree.GetEntry(i)
                try:
                    result += tree.Nevent
                except AttributeError:
                    # If Nevent branch is missing, fallback
                    f.Close()
                    return self.GetPara_NDAS(root_file)
            f.Close()
            return int(result)
        f.Close()
        return self.GetPara_NDAS(root_file)

    # count saved events in a ROOT file
    # use the number of entries in the analysis tree
    def countSavedEvents(self, root_file):
        tree = self.GetAnalysisTree()
        chain = ROOT.TChain(tree)
        chain.Add(root_file)
        n_events = chain.GetEntries()
        return int(n_events)

    def checkEventCountFile(self, filetag):
        root_file = f"root/EventCount/EventCount_NANO_{filetag}.root"
        if not os.path.isfile(root_file):
            print(f"file: {root_file} does not exist!")
            return
        tree = self.GetEventCountTree()
        chain = ROOT.TChain(tree)
        chain.Add(root_file)
        n_entries = chain.GetEntries()
        dataset_counts = {}
        DAS_counts = {}
        for i in range(n_entries):
            chain.GetEntry(i)
            dataset = str(chain.dataset)
            Nevent = int(chain.Nevent)
            try:
                NDAS = int(chain.NDAS)
            except:
                print(f'input root file does not have DAS values saved!') 
                return
            if dataset in dataset_counts:
                dataset_counts[dataset] += Nevent
                DAS_counts[dataset] += NDAS
            else:
                dataset_counts[dataset] = Nevent
                DAS_counts[dataset] = NDAS
        for dataset in DAS_counts:
            if DAS_counts[dataset] != dataset_counts[dataset]:
                if DAS_counts[dataset] > 0:
                    print(Fore.RED + f"dataset: {dataset} has failed the check!" + Fore.RESET)
                    perc = round(100.*dataset_counts[dataset]/DAS_counts[dataset],2)
                    print(f"dataset: {dataset} is at {perc}%")
                else:
                    print(f"Got {DAS_counts[dataset]} events from the DAS check for {dataset}")
                    print(Fore.RED + f"dataset: {dataset} has failed the check!" + Fore.RESET)
            else:
                print(Fore.GREEN + f"dataset: {dataset} passes the DAS check" + Fore.RESET)

    # process directory containing ROOT files
    def processDir(self, directory, pattern, csv, sms, eos, verbose, das):
        if verbose:
            print(Fore.GREEN + "Counting events." + Fore.RESET)
            print("----------------------------")
            print("directory: {0}".format(directory))
            print("pattern: {0}".format(pattern))
            print("csv: {0}".format(csv))
            print("sms: {0}".format(sms))
            print("eos: {0}".format(eos))
            print("verbose: {0}".format(verbose))
            print("das: {0}".format(das))
            print("----------------------------")
        
        root_files = []
        base_file_names = []
        output_data = []
        n_events_map = {}
        sum_total_events = 0
        sum_saved_events = 0
        sum_das_events   = 0
        das_events       = 0
        
        # get ROOT files
        # - if pattern is set, then require file name to contain pattern
        if eos:
            root_files = tools.get_eos_file_list(directory, pattern)
        else:
            if pattern:
                root_files = glob.glob("{0}/*{1}*.root".format(directory, pattern))
            else:
                root_files = glob.glob("{0}/*.root".format(directory))

        # sort ROOT files alphabetically    
        root_files.sort()
        n_root_files = len(root_files)

        if verbose:
            #print("ROOT files: {0}".format(root_files))
            print(Fore.GREEN + "Found {0} ROOT files with these base names:".format(n_root_files) + Fore.RESET)

        # count events
        ntuple_analysis_tree_map = {}
        first_rt_file = root_files[0]
        for root_file in root_files:
            file_analysis_tree_map = self.LoadEventCountMap(root_file)
            if file_analysis_tree_map is None:
                continue
            for key,value in file_analysis_tree_map.items():
                if key in ntuple_analysis_tree_map:
                    ntuple_analysis_tree_map[key] += value
                else:
                    ntuple_analysis_tree_map[key] = value
            base_name = os.path.basename(root_file)
            base_name = base_name.replace(".root", "")
            base_file_names.append(base_name)
            n_saved_events = 0
            n_total_events = 0
            if sms:
                for key in file_analysis_tree_map:
                    tree = key.split("_")
                    tree = tree[-2:] # just mass points
                    tree = "".join(t+"_" for t in tree)
                    tree = "SMS_"+tree
                    tree = tree[:-1]
                    self.SetAnalysisTree(tree)
                    n_file_saved_events = self.countSavedEvents(root_file)        
                    n_saved_events += n_file_saved_events
            else:
                n_saved_events = self.countSavedEvents(root_file)
            # Get DAS Count
            if(das):
                das_events += self.GetDASCount(root_file)
            n_total_events = self.countTotalEvents(root_file)
            n_events_map[base_name] = {}
            n_events_map[base_name]["n_total_events"] = n_total_events
            n_events_map[base_name]["n_saved_events"] = n_saved_events
            if sms:
                n_events_map[base_name]["analysis_tree"] = self.analysis_tree
            sum_total_events += n_total_events
            sum_saved_events += n_saved_events
            if verbose:
                print(" - {0}".format(base_name))

        for key in ntuple_analysis_tree_map:
            if self.base_event_count == "":
                root_file = first_rt_file
                try:
                    # Can ignore any message like: ReadStreamerInfo, class:string, illegal uid=-2
                    # https://root-forum.cern.ch/t/readstreamerinfo-illegal-uid-with-newer-root-versions/41073
                    root_file_test = ROOT.TFile.Open(root_file);
                    if root_file_test.IsOpen():
                        root_file_test.Close()
                    if not root_file_test or root_file_test.IsZombie():
                        print("can't open first root_file {root_file} to get filetag!")
                except:
                    print("can't open first root_file {root_file} to get filetag!")
                tree = "EventCount"
                chain = ROOT.TChain(tree)
                chain.Add(root_file)
                chain.GetEntry(0)
                self.base_event_count = str(chain.filetag)
                ec_root_file = "root/EventCount/EventCount_NANO_"+self.base_event_count
                if sms:
                    ec_root_file += "_SMS"
                ec_root_file += ".root"
                self.base_analysis_tree_map = self.LoadEventCountMap(ec_root_file)
            if key in self.base_analysis_tree_map:
                row = [self.base_event_count,key]
                base_events = self.base_analysis_tree_map[key]
                ntuple_saved_events = ntuple_analysis_tree_map[key]
                row.append(round(ntuple_saved_events/base_events,4))
                if base_events != ntuple_saved_events and verbose:
                    print(f"{key} missing {ntuple_saved_events/base_events} events")
                output_data.append(row)
        
        # print results
        for base_name in base_file_names:
            analysis_tree   = ""
            n_total_events = n_events_map[base_name]["n_total_events"]
            n_saved_events = n_events_map[base_name]["n_saved_events"]
            if verbose:
                if sms:
                    analysis_tree = n_events_map[base_name]["analysis_tree"]
                if sms:
                    print("{0}: {1}, DAS: {2}, {3}: {4}".format(base_name, n_total_events, das_events, analysis_tree, n_saved_events))
                else:
                    print("{0}: {1}, DAS: {2}, Saved: {3}".format(base_name, n_total_events, das_events, n_saved_events))
        if(das):
            base_name = base_file_names[0]
            das_percent = 100.*sum_total_events/das_events
            dataset = base_name
            if(das_events == sum_total_events):
                print(f"{dataset} passed the DAS check")
            else:
                print(f"{dataset} failed the DAS check and only processed {das_percent}% of the total dataset!")
        print("Sum of total events from all samples: {0}".format(sum_total_events))
        print("Sum of saved events from all samples: {0}".format(sum_saved_events))
        
        # if csv file name is set, then save data to csv file
        if csv:
            tools.writeCSV(csv, output_data)

def run():
    # options
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--directory",  "-d", default="",                               help="directory containing ROOT files")
    parser.add_argument("--pattern",    "-p", default="",                               help="pattern for root file names (optional)")
    parser.add_argument("--csv",        "-c", default="",                               help="output csv file name (optional)")
    parser.add_argument("--sms",        "-s", default = False,  action = "store_true",  help="run over signal sample (optional)")
    parser.add_argument("--eos",        "-e", default = False,  action = "store_true",  help="run over ROOT files on EOS")
    parser.add_argument("--verbose",    "-v", default = False,  action = "store_true",  help="verbose flag to print more things")
    parser.add_argument("--das",        "-w", default = False,  action = "store_true",  help="get DAS count")
    parser.add_argument("--eventCount", "-t", default = False,  action = "store_true",  help="check event count file")
    parser.add_argument("--filetag",    "-f", default = "",                             help="filetag for event count checking (required for --eventCount check)")

    options     = parser.parse_args()
    directory   = options.directory
    pattern     = options.pattern
    csv         = options.csv
    sms         = options.sms
    eos         = options.eos
    verbose     = options.verbose
    das         = options.das
    eventCount  = options.eventCount
    filetag     = options.filetag

    if eventCount:
        event_count = EventCount()
        if directory: # option to pass directory to check intermediate event count root files
            for dirpath, _, files in os.walk(directory):
                for file in files:
                    if file.endswith('.root'):
                        if not event_count.checkInternalDASCount(os.path.join(dirpath, file)): print(os.path.join(dirpath, file),"fails the DAS check!")
        # Check that the filetag is set.
        elif not filetag:
            print("You asked to check event count (--eventCount) but did not provide the required option filetag (--filetag FILETAG).")
            print("Please provide a filetag, for example: --filetag Summer23_130X")
            return
        else:
            event_count.checkEventCountFile(filetag)

    else:
        # Check that the directory is set.
        if not directory:
            print(Fore.RED + "ERROR: 'directory' is not set. Please provide a directory using the -d option." + Fore.RESET)
            return
        
        if sms:
            event_count = EventCount(event_count_tree="EventCount", analysis_tree="", base_event_count=filetag)
        else:
            event_count = EventCount(base_event_count=filetag)
        # Check if directory has root files. If no root files, walk down to root files and loop over subdirs
        # Need to have this just stop at top level directory with root files (no need to check staged hadded files (*_0.root, *_1.root, etc.)
        for dirpath, _, files in os.walk(directory):
            if any(f.endswith('.root') for f in files):
                event_count.processDir(dirpath, pattern, csv, sms, eos, verbose, das)
                break # Stop walking down once founded last stage of hadd files(?)

if __name__ == "__main__":
    run()

