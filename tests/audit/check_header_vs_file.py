#!/usr/bin/env python3
"""Compare a MakeClass header with a real NanoAOD file. Reads only the file's metadata.

    tests/audit/check_header_vs_file.py include/NANORun3.hh root://.../file.root [more files]

For each file it reports
  - TYPE:    branches the header declares with a type different from the file's. Such a branch
             is copied byte by byte into the wrong type: the values are wrong, and if the
             file's type is wider the copy runs past the member.
  - COUNT:   counters whose largest value in the file exceeds the array capacity.
  - ABSENT:  how many declared branches the file does not have (their members are never
             filled). With -v the names are listed.
Exit status 1 if any TYPE or COUNT line was printed. Needs uproot (and XRootD for root:// URLs).
Run it on one file of every NanoAOD version before a production.
"""
import re
import sys

import uproot

ROOT_TO_FILE = {
    "Float_t": "float", "Double_t": "double", "Int_t": "int32_t", "UInt_t": "uint32_t",
    "Short_t": "int16_t", "UShort_t": "uint16_t", "UChar_t": "uint8_t", "Char_t": "int8_t",
    "Bool_t": "bool", "Long64_t": "int64_t", "ULong64_t": "uint64_t",
}


def read_header(path, capacity_header):
    text = open(path).read()
    cap = int(re.search(r"kNanoArrayCapacity\s*=\s*(\d+)", open(capacity_header).read()).group(1))
    bound = set(re.findall(r'SetBranchAddress\("([^"]+)"', text))
    decl, counters = {}, {}
    for m in re.finditer(r"^\s+(\w+)\s+(\w+)(?:\[(\w+)\])?;(?:\s*//\[(\w+)\])?", text, re.M):
        typ, name, size, counter = m.groups()
        if name not in bound or typ not in ROOT_TO_FILE:
            continue
        decl[name] = typ
        if counter:
            counters[counter] = cap if size == "kNanoArrayCapacity" else int(size)
    return decl, counters


def main(argv):
    verbose = "-v" in argv
    args = [a for a in argv if a != "-v"]
    if len(args) < 2:
        print(__doc__)
        return 2
    header = args[0]
    decl, counters = read_header(header, header.rsplit("/", 1)[0] + "/NanoArrayGuard.hh")
    bad = 0
    for url in args[1:]:
        tree = uproot.open(url)["Events"]
        keys = set(tree.keys())
        print(f"{url}\n  {len(decl)} declared branches, {len(keys)} in file")
        for name, typ in sorted(decl.items()):
            if name in keys:
                found = tree[name].typename.replace("[]", "")
                if ROOT_TO_FILE[typ] != found:
                    print(f"  TYPE   {name}: header {typ}, file {found}")
                    bad += 1
        for counter, cap in sorted(counters.items()):
            if counter in keys:
                largest = tree[counter].member("fLeaves")[0].member("fMaximum")
                if largest > cap:
                    print(f"  COUNT  {counter}: up to {largest} in file, capacity {cap}")
                    bad += 1
        absent = sorted(n for n in decl if n not in keys)
        print(f"  ABSENT {len(absent)} declared branches are not in the file")
        if verbose:
            for name in absent:
                print(f"         {name}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
