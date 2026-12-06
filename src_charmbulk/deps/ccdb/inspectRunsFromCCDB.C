#include "CCDB/BasicCCDBManager.h"
#include "CCDB/CcdbApi.h"
#include "DataFormatsParameters/GRPMagField.h"

#include <iostream>
#include <fstream>
#include <memory>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

const std::string CCDB_PATH = "http://alice-ccdb.cern.ch";

void inspectRunsFromCCDB(const std::string& runListFile, const std::vector<int>& runList, const std::string& outputFile) {
    if (runListFile.empty() && runList.empty()) {
        std::cerr << "Error: No run list file or run numbers provided." << std::endl;
        return;
    }

    // Create a CCDB API instance
    o2::ccdb::CcdbApi api;
    api.init(CCDB_PATH);
    // Create CCDB manager instance
    o2::ccdb::BasicCCDBManager& ccdbManager = o2::ccdb::BasicCCDBManager::instance();
    std::map<std::string, std::string> empty; // Empty metadata map for retrieval

    std::vector<int> runNumbers;

    // Read the list of runs from the file
    if (!runListFile.empty()) {
        std::ifstream runFile(runListFile);
        if (!runFile.is_open()) {
            std::cerr << "Error: Could not open run list file: " << runListFile << std::endl;
            return;
        }

        std::string line;
        while (std::getline(runFile, line)) {
            int runNumber = std::stoi(line);
            runNumbers.push_back(runNumber);
        }
        runFile.close();
    } else {
        runNumbers = runList; // Use provided run numbers
    }

    // Make the output file for writing
    std::ofstream outFile(outputFile);
    if (!outFile.is_open()) {
        std::cerr << "Error: Could not open output file: " << outputFile << std::endl;
        return;
    }

    std::string line;
    outFile << "RUN\tSOR_ms\t\tEOR_ms\t\tL3_A\tB_kG\tPOL\n";
    for (const int& runNumber : runNumbers) {
        auto [sor, eor] = ccdbManager.getRunDuration(api, runNumber, false);
        if (sor <= 0 || eor < sor) {
            std::cout << runNumber << "\tMISSING_RCT\n";
            continue;
        }

        const int64_t mid = sor + (eor - sor) / 2;
        std::unique_ptr<o2::parameters::GRPMagField> grp(api.retrieveFromTFileAny<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", empty, mid));
        if (!grp) {
            std::cout << runNumber << "\t" << sor << "\t" << eor << "\tMISSING_GRP\n";
            continue;
        }
        const float l3 = grp->getL3Current();
        const int bNom = static_cast<int>(grp->getNominalL3Field());
        const char* pol = (l3 > 0) ? "+B" : (l3 < 0 ? "-B" : "0B");
        // std::cout << runNumber << "\t" << sor << "\t" << eor << "\t" << l3 << "\t" << bNom << "\t" << pol << "\n";
        outFile << runNumber << "\t" << sor << "\t" << eor << "\t" << l3 << "\t" << bNom << "\t" << pol << "\n";
    }

    outFile.close();
}