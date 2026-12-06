#include "CCDB/BasicCCDBManager.h"
#include "CCDB/CcdbApi.h"

#include <string>
#include <map>

#include "TFile.h"
#include "TH2F.h"

const std::string CCDB_PATH = "http://alice-ccdb.cern.ch";
const std::string CCDB_TEST_PATH = "http://ccdb-test.cern.ch:8080";

int uploadToCCDBAndVerify(
    const std::string& inputFile, const std::string& objectPath, 
    const std::string Url, const std::string& ccdbPath, int64_t SOR, int64_t EOR, 
    const std::map<std::string, std::string>& metadata, int64_t marginMs = 10000)
{
    // Create a CCDB API instance
    o2::ccdb::CcdbApi api;
    api.init(Url);

    // Create CCDB manager instance
    o2::ccdb::BasicCCDBManager& ccdbManager = o2::ccdb::BasicCCDBManager::instance();

    // Load the object from the input file
    std::unique_ptr<TFile> file(TFile::Open(inputFile.c_str(), "READ"));
    if (!file || file->IsZombie()) {
        std::cerr << "Error: Could not open input file: " << inputFile << std::endl;
        return 1; // Return an error code
    }
    std::unique_ptr<TH2F> hWeights(file->Get<TH2F>(objectPath.c_str()));
    if (!hWeights) {
        std::cerr << "Error: Could not find object '" << objectPath << "' in file: " << inputFile << std::endl;
        return 1; // Return an error code
    }

    // Upload the object to CCDB
    int64_t validFrom = SOR - marginMs;
    int64_t validUntil = EOR + marginMs;

    const int isUploaded = api.storeAsTFileAny(hWeights.get(), objectPath, metadata, validFrom, validUntil);
    if (isUploaded != 0) {
        std::cerr << "Error: Failed to upload object to CCDB. Error code: " << isUploaded << std::endl;
        return isUploaded; // Return an error code
    }
    std::cout << "Successfully uploaded object '" << objectPath << "' to CCDB with validity [" << validFrom << ", " << validUntil << "]" << std::endl;

    // Verify the upload by retrieving the object from CCDB
    const int64_t midTs = validFrom + (validUntil - validFrom) / 2;
    std::map<std::string, std::string> emptyMetadata; // Empty metadata for retrieval
    std::unique_ptr<TH2F> hCheck(api.retrieveFromTFileAny<TH2F>(ccdbPath, emptyMetadata, midTs));
    if (!hCheck) {
        std::cerr << "Error: Verification of uploaded object failed. Could not retrieve object from CCDB." << std::endl;
        return 1; // Return an error code
    }

    // Do what was done in the task to verify the object
    const int nx = hCheck->GetXaxis()->FindFixBin(1.0);
    const int ny = hCheck->GetYaxis()->FindFixBin(0.0);
    std::cout << "Verification: Retrieved object " << hCheck->GetName() 
              << " (" << hCheck->GetNbinsX() << "x" << hCheck->GetNbinsY() << ")"
              << " | sample w(pT=1.0, eta=0.0) = " << hCheck->GetBinContent(nx, ny) 
              << " ± " << hCheck->GetBinError(nx, ny) << std::endl;

    return 0; // Success
}

int uploadTrackWeightsToCCDB(
    const std::string& inputFile, const std::string& objectPath,
    const std::string& ccdbPath, int64_t SOR, int64_t EOR, 
    const int runNumber, const std::string& dataset, 
    const std::string& sourceHist,
    const bool testMode = true)
{
    // Create a map for the metadata
    std::map<std::string, std::string> metadata{
        {"runNumber", std::to_string(runNumber)},
        {"dataset", dataset},
        {"sourceHist", sourceHist},
        {"weightsDef", "inv_eff"}
    };

    return uploadToCCDBAndVerify(
        inputFile, objectPath, 
        testMode ? CCDB_TEST_PATH : CCDB_PATH, ccdbPath, 
        SOR, EOR, metadata);
}

int uploadPeriodWeightsToCCDB(
    const std::string& inputFile, const std::string& objectPath,
    const std::string& ccdbPath, int64_t SOR, int64_t EOR, 
    const int firstRun, const int lastRun,
    const std::string& dataset, const std::string& sourceHist,
    const bool testMode = true)
{
    // Create a map for the metadata
    std::map<std::string, std::string> metadata{
        {"runRange", std::to_string(firstRun) + "-" + std::to_string(lastRun)},
        {"dataset", dataset},
        {"sourceHist", sourceHist},
        {"weightsDef", "inv_eff"}
    };

    return uploadToCCDBAndVerify(
        inputFile, objectPath, 
        testMode ? CCDB_TEST_PATH : CCDB_PATH, ccdbPath, 
        SOR, EOR, metadata);
}