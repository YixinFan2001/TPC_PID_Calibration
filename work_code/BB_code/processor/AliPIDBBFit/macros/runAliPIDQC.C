#pragma cling add_library_path("build")
#pragma cling load("lib/libTPCPIDQC")

#include "../macros/constants.h"
#include "../../Public/HistogramStyle.h"
#include "../src/HistogramManagerTPC.h"
#include "../src/TPCPIDQC.h"

void runAliPIDQC() {
    //std::vector<TString> histogramNames = {"Mass_Pt", "Eta_Pt"};
    auto* tpcPIDQC = new TPCPIDQC("output/PIDQC_results.root");
    int i = 0;
    int a = 0;
    // Set input files
    tpcPIDQC->setInputData(constants::input_data_file());
    //tpcPIDQC->setInputData(constants::input_data_file_test());

   tpcPIDQC->initialize();
   std::cout << "Number of keys: " << tpcPIDQC->mKeyList->GetSize() << std::endl;
   TIter   next(tpcPIDQC->mKeyList);
   TKey* key;
    while ((key = (TKey*) next())) {
        //std::cout << "Start process runnumbers "<< std::endl;
        tpcPIDQC->processRunNumbers(key);
        //std::cout << "End process runnumbers "<< std::endl;
      }
    tpcPIDQC->PrintRunNumbers();
    tpcPIDQC->InitHist();
    next.Reset();
    while ((key = (TKey*) next()))
    {
      tpcPIDQC->SetTreeFillHist(key);
    }
    tpcPIDQC->PlotdEdxVsTotalRuns();
    tpcPIDQC->PlotdEdxByRunFit();
    tpcPIDQC->PlotdEdxVsPinEtaNclTotal();
    tpcPIDQC->PlotRebindEdxVsPinBGaEtaNclTotal();
    tpcPIDQC->ComputeElecPiSeparationPower();
    tpcPIDQC->PlotdEdxVsPinEtaNclByRun();
    tpcPIDQC->PlotdEdxVsPinEtaNclBinfitTotal();
    tpcPIDQC->PrintRunAndEnding();

  delete tpcPIDQC;

}
