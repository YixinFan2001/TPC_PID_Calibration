/*
 *
 * Main contributors:
 * - Meiyi Chen (meiyi.chen@cern.mCh)
 * - Yiping Wang (yiping.wang@cern.mCh)
 * - Xiaozhi Bai (xiaozhi.bai@cern.mCh)
 *
 * Date: Tue Feb 18 14:57:12 CET 2025
 */

#ifndef TPC_PID_QC_H
#define TPC_PID_QC_H

#include "HistogramManagerTPC.h"  // Corrected header file
#include <TList.h>
#include <THashList.h>
#include <TH2F.h>
#include <set>
#include <TTree.h>



class TPCPIDQC : public HistogramManagerTPC {  // Use HistogramManagerTPC instead
public:
  // Constructor
  TPCPIDQC(const TString& fileName);
  void DrawComparison_mean_sigma(TH2 *hPos1, TH2 *hNeg1, TString name, TString passName , Bool_t printFlag);
  void DrawComparison_mean(TH2 *h1, TH2 *h2, TH2 *h3, TString name, TString Intervalname, TString passName, Bool_t printFlag);
  void Draw_1_Gaussfit(TH1* h1, TString name, TString Intervalname, TString Intervalsavingname,TString passName, Bool_t printFlag);
  void Draw_2_Gaussfit(TH1* h1, TString name, TString Intervalname,TString Intervalsavingname,TString passName, Bool_t printFlag);
  void initialize();
  void processRunNumbers(TKey* key);
  void PrintRunNumbers();
  void InitdEdxVsRunHist();
  void InitdEdxbyRunHist();
  void InitdEdxVsPinHist();
  void InitdEdxVsBGaHist();
  void InitdEdxVsPinByRunHist();
  void InitdEdxVsEtaHist();
  void InitdEdxVsEtaByRunHist();
  void InitdEdxVsNclsHist();
  void InitdEdxVsNclsByRunHist();
  void InitHist();
  int getBinForPin(Float_t fTPCInnerMom);
  int getBinForKaon(Float_t fTPCInnerMom);
  int getBinForPion(Float_t fTPCInnerMom);
  int getBinForProt(Float_t fTPCInnerMom);
  int getBinForBGa(Float_t fBetaGamma,int N);
  int getBGaBinForKaon(Float_t fBetaGamma);
  int getBinForEta(Float_t fEta);
  int getBinForNcls(Float_t ncls);
  void fillTPCHist(Float_t ncls, int binX, int binx_Pin, int binx_Pin_Kaon, int binx_Eta, int binx_Ncls);
  void fillV0Hist(Float_t ncls, int binX, int binx_Pin, int binx_Eta, int binx_Ncls);
  void SetTreeFillHist(TKey* key);
  void PlotdEdxVsTotalRuns();
  void PlotdEdxByRunFit();
  void PlotdEdxVsPinEtaNclTotal();
  void PlotRebindEdxVsPinBGaEtaNclTotal();
  void ComputeElecPiSeparationPower();
  void PlotdEdxVsPinEtaNclByRun();
  void PlotdEdxVsPinEtaNclBinfitTotal();
  void PrintRunAndEnding();

    TString mDataSet="LHC25am_apass1";

    Int_t mPrint;
    const Int_t icNbinX = 45;
    Double_t mBinEdge, mWidth;
    Double_t mProfBins[50] = {0,};

    Int_t mCh;
    UInt_t mIpid;// 0=elec 2=pion 3=kaon 4=prot
    Int_t mTotTrk;
    Int_t mV0Trk;
    Int_t mOldRun, mThisRun;
    Int_t  mXpos, mYpos;  //Default Canvas starting Position. Shifted with mXpos += <val>; (see later in macro)
    Int_t  mCansizeX;      //Default Canvas Size X pixels
    Int_t  mCansizeY;
    TList  *mKeyList;
    //TIter next(TList* mKeyList);
    //TKey    *key;
    TTree   *fTreeChain;
    TBranch *b_fEta;
    TBranch *b_fNSigTPC;
    TBranch *b_fNSigTOF;
    TBranch *b_fPidIndex;
    TBranch *b_fBetaGamma;
    TBranch *b_fRunNumber;
    TBranch *b_fTPCSignal;
    TBranch *b_fSigned1Pt;
    TBranch *b_fTPCInnerParam;
    TBranch *b_fInvDeDxExpTPC;
    TBranch *b_fNormNClustersTPC;
    TBranch *b_fisV0;
    UChar_t fPidIndex;
    Int_t   fRunNumber;
    Float_t fNSigTPC;
    Float_t fNSigTOF;
    Float_t fTPCSignal;
    Float_t fBetaGamma;
    Float_t fSigned1Pt;
    Float_t fTPCInnerMom;
    Float_t fInvDeDxExpTPC;
    Float_t fEta;
    Float_t fNormNClustersTPC;
    Int_t   fisV0;

  std::set<Int_t> mSkippedRuns;
  std::set<Int_t> mAcceptedRuns;
  std::set<Int_t> mRunnumberSet;
  std::vector<Int_t> mRunlist;  // Use vector to store run numbers
  int mRunsize;  // Store the size of mRunlist
  TH2F* hdEdxvsrun[12];
  std::map<Int_t, TH1F*> hmapdEdxPionTPCPos_run;
  std::map<Int_t, TH1F*> hmapdEdxPionTPCNeg_run;
  std::map<Int_t, TH1F*> hmapdEdxKaonTPCPos_run;
  std::map<Int_t, TH1F*> hmapdEdxKaonTPCNeg_run;
  std::map<Int_t, TH1F*> hmapdEdxProtTPCPos_run;
  std::map<Int_t, TH1F*> hmapdEdxProtTPCNeg_run;
  std::map<Int_t, TH1F*> hmapdEdxElecV0Pos_run;
  std::map<Int_t, TH1F*> hmapdEdxElecV0Neg_run;
  std::map<Int_t, TH1F*> hmapdEdxPionV0Pos_run;
  std::map<Int_t, TH1F*> hmapdEdxPionV0Neg_run;
  std::map<Int_t, TH1F*> hmapdEdxProtV0Pos_run;
  std::map<Int_t, TH1F*> hmapdEdxProtV0Neg_run;

  std::map<Int_t, TH2F*> hmapdEdxVsPinPionTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsPinPionV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsPinProtTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsPinProtV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsPinElecV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsPinKaonTPC_run;

  std::map<Int_t, TH2F*> hmapdEdxVsEtaPionTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsEtaPionV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsEtaProtTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsEtaProtV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsEtaElecV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsEtaKaonTPC_run;

  std::map<Int_t, TH2F*> hmapdEdxVsNclsPionTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsNclsPionV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsNclsProtTPC_run;
  std::map<Int_t, TH2F*> hmapdEdxVsNclsProtV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsNclsElecV0_run;
  std::map<Int_t, TH2F*> hmapdEdxVsNclsKaonTPC_run;

  TH2F *hdEdxVsPin[6];
  TH1F *hdEdxtotal_Pin[6][Npbin];

  TH2F *hdEdxVsBGa[6];
  TH1F *hdEdxtotal_BGa[6][Npbin];
  Double_t bg_binning[6][Npbin + 1];
  Double_t mass[6] = {0.140, 0.495, 0.938, 0.000511, 0.140, 0.938};
  TString bg_Title[6][Npbin];
  TString bg_Title_saving[6][Npbin];

  Double_t bg_binning_Kaon[Npbin_Kaon + 1] = {0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6};
  const TString bg_Title_Kaon[Npbin_Kaon] = {
    "0.6<bg<0.8",
    "0.8<bg<1.0",
    "1.0<bg<1.2",
    "1.2<bg<1.4",
    "1.4<bg<1.6",
    "1.6<bg<1.8",
    "1.8<bg<2.0",
    "2.0<bg<2.2",
    "2.2<bg<2.4",
    "2.4<bg<2.6"
};
const TString bg_Title_saving_Kaon[Npbin_Kaon] = {
  "bg_0.6_0.8",
  "bg_0.8_1.0",
  "bg_1.0_1.2",
  "bg_1.2_1.4",
  "bg_1.4_1.6",
  "bg_1.6_1.8",
  "bg_1.8_2.0",
  "bg_2.0_2.2",
  "bg_2.2_2.4",
  "bg_2.4_2.6"
};
  TH2F *hdEdxVsEta[6];
  TH1F *hdEdxtotal_Eta[6][Netabin];
  TH2F *hdEdxVsNcls[6];
TH2* hdEdxVsPin_rebinned[6] = {nullptr};
TH2* hdEdxVsBGa_rebinned[6] = {nullptr};
TH2* hdEdxVsEta_rebinned[6] = {nullptr};
TH2* hdEdxVsNcls_rebinned[6] = {nullptr};
TH1* hdEdxVsPin_mean[6] = {nullptr};
TH1* hdEdxVsPin_sigma[6] = {nullptr};
TH1* hdEdxVsBGa_mean[6] = {nullptr};
TH1* hdEdxVsBGa_sigma[6] = {nullptr};
TH1* hdEdxVsEta_mean[6] = {nullptr};
TH1* hdEdxVsEta_sigma[6] = {nullptr};
TH1* hdEdxVsNcls_mean[6] = {nullptr};
TH1* hdEdxVsNcls_sigma[6] = {nullptr};

private:

  TH1F *hdEdxtotal_Ncls[6][Nnclsbin];

  TH2F* cloneHistogram(TList* list, const std::string& histName, const std::string& cloneName) const;
};

#endif // TPC_PID_QC_H
