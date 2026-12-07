#include "CCDB/BasicCCDBManager.h"
#include "CCDB/CcdbApi.h"
#include "DataFormatsParameters/GRPMagField.h"

#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

const std::string CCDB_PATH = "http://alice-ccdb.cern.ch";

int inspectRunsFromCCDB(const std::string& runListFile, const std::vector<int>& runList, const std::string& outputFile) {
    if (runListFile.empty() && runList.empty()) {
        std::cerr << "Error: No run list file or run numbers provided." << std::endl;
        return -1;
    }

    // Create a CCDB API instance
    o2::ccdb::CcdbApi api;
    api.init(CCDB_PATH);
    o2::ccdb::BasicCCDBManager& ccdbManager = o2::ccdb::BasicCCDBManager::instance();
    std::map<std::string, std::string> empty;

    std::vector<int> runNumbers;
    if (!runListFile.empty()) {
        std::ifstream runFile(runListFile);
        if (!runFile.is_open()) {
            std::cerr << "Error: Could not open run list file: " << runListFile << std::endl;
            return -1;
        }

        std::string line;
        while (std::getline(runFile, line)) {
            const auto first = line.find_first_not_of(" \t\r\n");
            if (first == std::string::npos) {
                continue;
            }
            const auto last = line.find_last_not_of(" \t\r\n");
            const std::string trimmed = line.substr(first, last - first + 1);
            if (trimmed.empty() || trimmed[0] == '#') {
                continue;
            }
            runNumbers.push_back(std::stoi(trimmed));
        }
        runFile.close();
    } else {
        runNumbers = runList;
    }

    if (runNumbers.empty()) {
        std::cerr << "Error: Run list is empty." << std::endl;
        return -1;
    }

    std::ofstream outFile(outputFile);
    if (!outFile.is_open()) {
        std::cerr << "Error: Could not open output file: " << outputFile << std::endl;
        return -1;
    }

    int nMissing = 0;
    outFile << "RUN\tSOR_ms\t\tEOR_ms\t\tL3_A\tB_kG\tPOL\n";
    for (const int& runNumber : runNumbers) {
        auto [sor, eor] = ccdbManager.getRunDuration(api, runNumber, false);
        if (sor <= 0 || eor < sor) {
            std::cerr << "Error: Missing or invalid RCT duration for run " << runNumber
                      << " (SOR=" << sor << ", EOR=" << eor << ")" << std::endl;
            ++nMissing;
            continue;
        }

        const int64_t mid = sor + (eor - sor) / 2;
        std::unique_ptr<o2::parameters::GRPMagField> grp(
            api.retrieveFromTFileAny<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", empty, mid));
        if (!grp) {
            std::cerr << "Error: Missing GLO/Config/GRPMagField for run " << runNumber
                      << " (SOR=" << sor << ", EOR=" << eor << ")" << std::endl;
            ++nMissing;
            continue;
        }
        const float l3 = grp->getL3Current();
        const int bNom = static_cast<int>(grp->getNominalL3Field());
        const char* pol = (l3 > 0) ? "+B" : (l3 < 0 ? "-B" : "0B");
        outFile << runNumber << "\t" << sor << "\t" << eor << "\t" << l3 << "\t" << bNom << "\t" << pol << "\n";
    }

    outFile.close();
    return nMissing;
}