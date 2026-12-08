#pragma cling add_library_path("build")
#pragma cling load("lib/libTPCPIDSN")

#include "../macros/constants.h"
#include "../../Public/HistogramStyle.h"
#include "../src/HistogramManagerTPC.h"
#include "../src/TPCPIDSN.h"

void runAliPIDSN() {
    auto* tpcPIDSN = new TPCPIDSN("output/PIDSN_results.root");

    tpcPIDSN->setInputData(constants::input_data_file());
    //tpcPIDSN->setInputData(constants::input_data_file_test());
    tpcPIDSN->initialize();
    tpcPIDSN->InitHist();
    tpcPIDSN->DefineOutputFile();
    TIter   next(tpcPIDSN->mKeyList);
    TKey* key;
    while ((key = (TKey*) next())) {
        tpcPIDSN->FillPtNclsForRejection(key);
    }
    next.Reset();
    tpcPIDSN->FindMinEntries();
    while ((key = (TKey*) next())) {
      //tpcPIDSN->FillHist(key);
      tpcPIDSN->FillHist_Reject(key);
    }
    tpcPIDSN->DrawdEdxVSPinTotal();
    tpcPIDSN->Rebin();
    tpcPIDSN->DrawdEdxSlice();
    //tpcPIDSN->ComparOldVsNewNSigma();
    tpcPIDSN->NsigmaDistribution();
    tpcPIDSN->ComputeElecPiSeparationPower();
    tpcPIDSN->SaveTree();
    tpcPIDSN->PrintRunAndEnding();

  delete tpcPIDSN;
}
