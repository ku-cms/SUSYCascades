#include "SMSFlagTool.hh"

#include <fstream>
#include <iostream>
#include <sstream>

void SMSFlagTool::BuildMap(const std::string& flagfile) {
  m_flags.clear();
  if (flagfile.empty()) return;

  std::ifstream infile(flagfile);
  if (!infile.is_open()) {
    std::cerr << "[SMSFlagTool] WARNING: Unable to open flag file: " << flagfile << std::endl;
    return;
  }

  std::string line;
  while (std::getline(infile, line)) {
    // Strip leading whitespace
    size_t first = line.find_first_not_of(" \t\r\n");
    if (first == std::string::npos || line[first] == '#') continue;

    std::istringstream iss(line.substr(first));
    int run = 0;
    int lumi = 0;
    int flag = 0;
    if (iss >> run >> lumi >> flag) {
      if (flag != SMSFlagBits::OK) {
        m_flags[MakeKey(run, lumi)] = flag;
      }
    }
  }
}

int SMSFlagTool::GetFlag(int run, int lumi) const {
  if (m_flags.empty()) return SMSFlagBits::OK;
  auto it = m_flags.find(MakeKey(run, lumi));
  return (it != m_flags.end()) ? it->second : SMSFlagBits::OK;
}
