#include "CCDB/CcdbApi.h"

#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <string>

#include "TFile.h"
#include "TH2F.h"

const std::string CCDB_PROD_URL = "http://alice-ccdb.cern.ch";
const std::string CCDB_TEST_URL = "http://ccdb-test.cern.ch:8080";

namespace {

o2::ccdb::CcdbApi& getCcdbApi(bool testMode) {
    static std::unique_ptr<o2::ccdb::CcdbApi> testApi, prodApi;
    auto& slot = testMode ? testApi : prodApi;
    if (!slot) {
        slot = std::make_unique<o2::ccdb::CcdbApi>();
        slot->init(testMode ? CCDB_TEST_URL : CCDB_PROD_URL);
    }
    return *slot;
}

} // namespace

int uploadTrackWeightsToCCDB(
    const std::string& inputFile,
    const std::string& objectName,
    const std::string& ccdbPath,
    int64_t sor,
    int64_t eor,
    int firstRun,
    int lastRun,
    const std::string& dataset,
    const std::string& sourceHist,
    bool testMode = true,
    int64_t marginMs = 10000)
{
    std::unique_ptr<TFile> file(TFile::Open(inputFile.c_str(), "READ"));
    if (!file || file->IsZombie()) {
        std::cerr << "Error: Could not open input file: " << inputFile << std::endl;
        return 1;
    }

    TH2F* raw = file->Get<TH2F>(objectName.c_str());
    if (!raw) {
        std::cerr << "Error: Missing TH2F '" << objectName << "' in " << inputFile << std::endl;
        return 1;
    }
    raw->SetDirectory(nullptr);
    std::unique_ptr<TH2F> hWeights(raw);

    const int64_t validFrom = sor - marginMs;
    const int64_t validUntil = eor + marginMs;
    const std::string runRange = std::to_string(firstRun) + "-" + std::to_string(lastRun);
    std::map<std::string, std::string> metadata{
        {"runRange", runRange},
        {"dataset", dataset},
        {"sourceHist", sourceHist},
        {"weightsDef", "inv_eff"}
    };
    if (firstRun == lastRun) {
        metadata["runNumber"] = std::to_string(firstRun);
    }

    o2::ccdb::CcdbApi& api = getCcdbApi(testMode);
    const int rc = api.storeAsTFileAny(
        hWeights.get(),
        ccdbPath,
        metadata,
        static_cast<long>(validFrom),
        static_cast<long>(validUntil));
    if (rc != 0) {
        std::cerr << "Error: Failed to upload '" << ccdbPath << "' ("
                  << (testMode ? "TEST" : "PROD") << ", rc=" << rc << ")" << std::endl;
        return rc;
    }

    const int64_t midTs = validFrom + (validUntil - validFrom) / 2;
    std::map<std::string, std::string> empty;
    TH2F* rawCheck = api.retrieveFromTFileAny<TH2F>(ccdbPath, empty, static_cast<long>(midTs));
    if (!rawCheck) {
        std::cerr << "Error: Read-back verification failed for '" << ccdbPath
                  << "' at ts=" << midTs << std::endl;
        return 1;
    }
    rawCheck->SetDirectory(nullptr);
    std::unique_ptr<TH2F> hCheck(rawCheck);

    const int bx = hCheck->GetXaxis()->FindFixBin(1.0);
    const int by = hCheck->GetYaxis()->FindFixBin(0.0);
    std::cout << "Verified [" << (testMode ? "TEST" : "PROD") << "] '" << ccdbPath
              << "' (" << hCheck->GetNbinsX() << "x" << hCheck->GetNbinsY()
              << ", runRange=" << runRange << ") | w(pT=1.0, eta=0.0) = "
              << hCheck->GetBinContent(bx, by) << " +/- " << hCheck->GetBinError(bx, by)
              << std::endl;
    return 0;
}
