// SOURCES: src/JSONTool.cc
// Audit harness (A14/F1): block::SetRight must release the child it replaces,
// not the left child.
#include "JSONTool.hh"
#include <cstdio>

int main(){
  int fail = 0;
  block* root = new block(100, 10, 20);
  root->SetLeft (new block(100,  1,  5));
  root->SetRight(new block(100, 30, 40));
  root->SetRight(new block(100, 50, 60));   // replaces the right child
  // Left child must still be alive and reachable.
  if(!root->IsGood(100, 3)){  std::printf("FAIL left child lost after replacing right child\n"); fail++; }
  if(!root->IsGood(100, 55)){ std::printf("FAIL new right child not installed\n"); fail++; }
  if( root->IsGood(100, 35)){ std::printf("FAIL old right child still reachable\n"); fail++; }
  delete root;                               // ASan: no double free, no leak
  std::printf(fail ? "test_jsontool_block: %d FAILURES\n" : "test_jsontool_block: PASS\n", fail);
  return fail ? 1 : 0;
}
