#ifndef NanoArrayGuard_h
#define NanoArrayGuard_h

// Capacity of the fixed arrays that receive variable-length NanoAOD branches, and the check
// that a file fits into them.
//
// NANORun3.hh and NANOULBase.hh were generated with TTree::MakeClass, which sizes every array
// to the largest count found in the one file it was run on (Jet[17], LHEPart[11], ...).
// TTree::GetEntry copies as many elements as the event has; an event with more objects than
// that writes past the end of the array into the members declared after it. All these arrays
// now have kNanoArrayCapacity elements.
//
// A file records the largest value each counter takes (TLeaf::GetMaximum of the count leaf).
// CheckNanoArrayCapacity stops the job if any counter of the file can exceed the capacity,
// so an overflow cannot happen silently. It reads no events.
//
// If a header is regenerated with MakeClass, its arrays go back to per-file sizes and the
// replacement has to be redone (see PATCH_CHANGELOG.md, entry 8).

#include <iostream>
#include <stdexcept>
#include <string>

#include <TCollection.h>
#include <TLeaf.h>
#include <TObjArray.h>
#include <TTree.h>

static const int kNanoArrayCapacity = 4096;

inline void CheckNanoArrayCapacity(TTree* tree, int capacity = kNanoArrayCapacity){
  if(tree == nullptr)
    return;
  TIter next(tree->GetListOfLeaves());
  while(TLeaf* leaf = static_cast<TLeaf*>(next())){
    if(!leaf->IsRange()) // only leaves that count the elements of other branches (nJet, ...)
      continue;
    if(leaf->GetMaximum() > capacity){
      const std::string msg = std::string("NanoAOD counter '") + leaf->GetName() + "' reaches " +
        std::to_string(leaf->GetMaximum()) + " in this file, above the array capacity " +
        std::to_string(capacity) + " (kNanoArrayCapacity in NanoArrayGuard.hh)";
      std::cerr << "FATAL: " << msg << std::endl;
      throw std::runtime_error(msg);
    }
  }
}

#endif
