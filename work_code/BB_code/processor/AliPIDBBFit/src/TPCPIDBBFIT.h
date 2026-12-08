/*
 *
 * Main contributors:
 * - Meiyi Chen (meiyi.chen@cern.mCh)
 * - Yiping Wang (yiping.wang@cern.mCh)
 * - Xiaozhi Bai (xiaozhi.bai@cern.mCh)
 *
 * Date: Tue Feb 18 14:57:12 CET 2025
 */

#ifndef TPC_PID_BBFIT_H
#define TPC_PID_BBFIT_H

#include "HistogramManagerTPC.h"  // Corrected header file
#include <TList.h>
#include <THashList.h>
#include <TH2F.h>
#include <set>
#include <TTree.h>
#include <TProfile.h>
#include <Math/MinimizerOptions.h>



class TPCPIDBBFIT : public HistogramManagerTPC {  // Use HistogramManagerTPC instead
public:
  // Constructor
  TPCPIDBBFIT(const TString& fileName);

  static int aval;
  void SetupAndDrawText(TLatex* mTex);
  void DrawLineAndTicks(Float_t fMass);
  void InitPlotPID2D(TString name);
  void DrawTopPadWithHistogram(TString name, TH2 *hdEdx2Ddata, Float_t ySLow, Float_t ySHigh);
  void DrawFunc(TF1 *funcPass3, TF1* funcPass2);
  void SetLegendTrilogy(TLegend *mLegend);
  void DrawBottPad(TString name);
  void plotPID2D(TH2 *hdEdx2Ddata=nullptr, TH1 *hdEdxMeanData=nullptr, TH1 *hdEdxMeanDataNeg=nullptr, TString name="", Float_t fMass=1.0, int iMarker=24, int ci=1, TString passName="", TF1 *funcPass3=nullptr, TF1* funcPass2=nullptr, Double_t *scores=nullptr, Float_t ySLow=0.1, Float_t ySHigh=1E4,Bool_t printFlag=kFALSE);
  void plotPID2DMerged(TH2 *hdEdx2Ddata=nullptr, TH1 *hdEdxMeanData=nullptr, TH1 *hdEdxMeanDataNeg=nullptr, TH1 *hdEdxMeanDataV0=nullptr, TH1 *hdEdxMeanDataV0Neg=nullptr, TString name="", Float_t fMass=1.0, int iMarker=24, int ci=1, TString passName="", TF1 *funcPass3=nullptr, TF1* funcPass2=nullptr, Double_t *scores=nullptr, Float_t ySLow=0.1, Float_t ySHigh=1E4,Bool_t printFlag=kFALSE);
  void RenormHistogram(TH1 *hInput=nullptr, TF1 *funcBB=nullptr);
  void fillMyGraphReNorm(TGraphErrors *g1=nullptr, TH1* hInput=nullptr, TF1* funcBB=nullptr, double xLow=0.2, double xHigh=2E4, int &count=aval);
  void fillMyGraphReNorm(TGraphErrors  *g1=nullptr, TH1* hInput=nullptr, TH1* hError=nullptr,TF1* funcBB=nullptr, double xLow=0.2, double xHigh=2E4, int &count=aval);
  Double_t GetScoreRatio(TH1* hInput=nullptr);
  void plotPID2DElec(TH2 *hdEdx2Ddata, TH1 *hdEdxMeanData, TH1 *hdEdxMeanData1, TH1 *hdEdxMeanData2, TH1 *hdEdxMeanDataNeg, TH1 *hdEdxMeanDataNeg2, TString name, Float_t fMass, int iMarker, int ci, TString passName, TF1 *funcPass3, TF1* funcPass2, Double_t *scores, Float_t ySLow, Float_t ySHigh, Bool_t printFlag);
  void fillMyGraphReNormElec(TGraphErrors *g1, TH1* hInput, TH1* hInput1, TF1* funcBB, double xLow, double xHigh, int &count, int binstart, int binend);
  void FitAndDrawSlicesY(TH2* h2,double fitMin,double fitMax,const char* outPdfName,int plotsPerPage,const char* particleName);
  static Double_t doublegauss(Double_t *x, Double_t *par);
  void initialize();
  void InitHist();
  void fillTPCHist();
  void fillV0Hist();
  void SetTree();
  bool FillSelection();
  void FillHist(TKey* mKey);
  void SliceFitting();
  void RemoveOutlierBands();
  void WriteHistograms();
  void PlotReNormGraphWithReference(TGraphErrors* g1, TH1* hInput, TF1* funcBB, const char* outPdfName, const char* particleName);
  void Renormalize();
  void FancyRenormalize();
  void BBfitandDraw();
  void AllRatioInOnePlot();
  void GetScoreandRatio();
  void GetParamTXT();
  void PrintRunAndEnding();

  TString mDataSet="LHC25am_apass1";

  TKey    *mKey;
  TTree   *fChain;
  UChar_t fPidIndex;
  Int_t   fRunNumber;
  Float_t fNSigTPC;
  Float_t fNSigTOF;
  Float_t fTPCSignal;
  Float_t fBetaGamma;
  Float_t fSigned1Pt;
  Float_t fTPCInnerMom;
  Float_t fInvDeDxExpTPC;
  Int_t   fisV0;

  TBranch *b_fNSigTPC;
  TBranch *b_fNSigTOF;
  TBranch *b_fPidIndex;
  TBranch *b_fBetaGamma;
  TBranch *b_fRunNumber;
  TBranch *b_fTPCSignal;
  TBranch *b_fSigned1Pt;
  TBranch *b_fTPCInnerParam;
  TBranch *b_fInvDeDxExpTPC;
  TBranch *b_fisV0;

  TList  *mKeyList;

  std::set<Int_t> mSkippedRuns;
  std::set<Int_t> mAcceptedRuns;
  Int_t  mXpos, mYpos;
  Int_t  mCansizeX;
  Int_t  mCansizeY;
  Float_t mXLabelPos;
  Int_t mPrint;
  int StartbinDgaussElec;
  int EndbinDgaussElec;
  Bool_t mLimEntryFit;
  TLatex  *mTex;
  TLegend *mLegend;
  Int_t mRunToSkip;
  TString mRunFill;
  Double_t mYLblPos, mXLblPos;
  Double_t mXSlow, mXShigh;

  Double_t mOptParOld[6] = {0.318573, 2.97668, 0.0370075, 2.27807, 0.69548};
  Double_t mOptParInit[6] = {0.318573, 2.97668, 0.0370075, 2.27807, 0.69548}; // default for LHC23 period.
  TF1 *mFuncBBvsBGDefault;
  TF1 *mFuncBBvsBGReference;
  TF1 *mFuncBBvsBGThisPass;

  Double_t mBinEdge;
  Double_t mWidth; //0.001
  const Int_t icNbinX = 140;
  Double_t mProfBins[141] = {0,};//icNbinX+1
  Int_t mCh;
  UInt_t mIpid;
  Int_t mTotTrk;
  Int_t mV0Trk;
  Int_t mNtrkPion,mNtrkKaon,mNtrkProt,mNtrkDeut;
  Int_t ntrkPionV0,ntrkElecV0,ntrkProtV0;
  Int_t mOldRun, mThisRun;
  Double_t mDbbTheo;
  Long64_t mNtrk;

TH2F *hdEdxVsMomDataPion;
TH2F *hdEdxVsMomDataKaon;
TH2F *hdEdxVsMomDataProt;
TH2F *hdEdxVsMomDataPionNeg;
TH2F *hdEdxVsMomDataKaonNeg;
TH2F *hdEdxVsMomDataProtNeg;
TH2F *hdEdxVsMomDataV0Elec;
TH2F *hdEdxVsMomDataV0Pion;
TH2F *hdEdxVsMomDataV0Prot;
TH2F *hdEdxVsMomDataV0ElecNeg;
TH2F *hdEdxVsMomDataV0PionNeg;
TH2F *hdEdxVsMomDataV0ProtNeg;
TH2F *hNormdEdxVsMomDataPion;
TH2F *hNormdEdxVsMomDataKaon;
TH2F *hNormdEdxVsMomDataProt;
TH2F *hNormdEdxVsMomDataPionNeg;
TH2F *hNormdEdxVsMomDataKaonNeg;
TH2F *hNormdEdxVsMomDataProtNeg;
TH2F *hNormdEdxVsMomDataV0Elec;
TH2F *hNormdEdxVsMomDataV0Pion;
TH2F *hNormdEdxVsMomDataV0Prot;
TH2F *hNormdEdxVsMomDataV0ElecNeg;
TH2F *hNormdEdxVsMomDataV0PionNeg;
TH2F *hNormdEdxVsMomDataV0ProtNeg;
TH2F *hdEdxDataPionPosMerged;
TH2F *hdEdxDataPionNegMerged;
TH2F *hdEdxDataProtPosMerged;
TH2F *hdEdxDataProtNegMerged;
TProfile *hdEdxVsBetaGammaTheo;

TH1D* hTotalMeandEdxVsMom;
TH1D *hMeandEdxVsMomDataPion;
TH1D *hSigmadEdxVsMomDataPion;
TH1D *hMeandEdxVsMomDataKaon;
TH1D *hSigmadEdxVsMomDataKaon;
TH1D *hMeandEdxVsMomDataProt;
TH1D *hSigmadEdxVsMomDataProt;
TH1D *hMeandEdxVsMomDataPionNeg;
TH1D *hSigmadEdxVsMomDataPionNeg;
TH1D *hMeandEdxVsMomDataKaonNeg;
TH1D *hSigmadEdxVsMomDataKaonNeg;
TH1D *hMeandEdxVsMomDataProtNeg ;
TH1D *hSigmadEdxVsMomDataProtNeg;
TH1D *hMeandEdxVsMomDataV0Elec;
TH1D *hSigmadEdxVsMomDataV0Elec;
TH1D *hMeandEdxVsMomDataV0Pion;
TH1D *hSigmadEdxVsMomDataV0Pion;
TH1D *hMeandEdxVsMomDataV0Prot ;
TH1D *hSigmadEdxVsMomDataV0Prot;
TH1D *hMeandEdxVsMomDataV0ElecNeg;
TH1D *hSigmadEdxVsMomDataV0ElecNeg;
TH1D *hMeandEdxVsMomDataV0PionNeg;
TH1D *hSigmadEdxVsMomDataV0PionNeg;
TH1D *hMeandEdxVsMomDataV0ProtNeg;
TH1D *hSigmadEdxVsMomDataV0ProtNeg;
TH2F *hNormdEdxVsMomDataV0Eleccopy;
TH2F *hNormdEdxVsMomDataV0ElecNegcopy;
TH1D *hMeandEdxVsMomDataV0ElecMod1;
TH1D *hMeandEdxVsMomDataV0ElecMod2;
TH1D *hMeandEdxVsMomDataV0ElecNegMod1;
TH1D *hMeandEdxVsMomDataV0ElecNegMod2;

TGraphErrors *graphdEdxMeanVsBG;
TGraphErrors *graphdEdxMeanVsBGV0PionPos;
TGraphErrors *graphdEdxMeanVsBGV0ElecPos;
TGraphErrors *graphdEdxMeanVsBGV0ProtPos;
TGraphErrors *graphdEdxMeanVsBGV0PionNeg;
TGraphErrors *graphdEdxMeanVsBGV0ElecNeg;
TGraphErrors *graphdEdxMeanVsBGV0ProtNeg;
TGraphErrors *graphdEdxMeanVsBGPionPos;
TGraphErrors *graphdEdxMeanVsBGKaonPos;
TGraphErrors *graphdEdxMeanVsBGProtPos;
TGraphErrors *graphdEdxMeanVsBGPionNeg;
TGraphErrors *graphdEdxMeanVsBGKaonNeg;
TGraphErrors *graphdEdxMeanVsBGProtNeg;

private:


};

#endif // TPC_PID_BBFIT_H
