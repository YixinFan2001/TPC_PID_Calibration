#pragma cling add_library_path("build")
#pragma cling load("lib/libTPCPIDBBFIT")

#include "../macros/constants.h"
#include "../../Public/HistogramStyle.h"
#include "../src/HistogramManagerTPC.h"
#include "../src/TPCPIDBBFIT.h"

void runAliPIDBBFit() {
    //std::vector<TString> histogramNames = {"Mass_Pt", "Eta_Pt"};
    auto* tpcPIDBBFIT = new TPCPIDBBFIT("output/PIDQC_results.root");
    // Set input files
    tpcPIDBBFIT->setInputData(constants::input_data_file());
    //tpcPIDBBFIT->setInputData(constants::input_data_file_test());
    tpcPIDBBFIT->initialize();
    tpcPIDBBFIT->InitHist();

    TIter next(tpcPIDBBFIT->mKeyList);
    TKey* mKey;
    while ((mKey = (TKey*) next())) {
        tpcPIDBBFIT->FillHist(mKey);
      }

    tpcPIDBBFIT->SliceFitting();
    tpcPIDBBFIT->Renormalize();
    tpcPIDBBFIT->FancyRenormalize();
    tpcPIDBBFIT->BBfitandDraw();
    tpcPIDBBFIT->GetScoreandRatio();
    tpcPIDBBFIT->GetParamTXT();
    tpcPIDBBFIT->PrintRunAndEnding();

  delete tpcPIDBBFIT;

}

