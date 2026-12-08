/*
 *
 * Main contributors:
 * - Meiyi Chen (meiyi.chen@cern.mCh)
 * - Yiping Wang (yiping.wang@cern.mCh)
 * - Xiaozhi Bai (xiaozhi.bai@cern.mCh)
 *
 * Date: Tue Feb 18 14:57:12 CET 2025
 */

#ifndef TPC_PID_SN_H
#define TPC_PID_SN_H

#include "HistogramManagerTPC.h"  // Corrected header file
#include <TList.h>
#include <THashList.h>
#include <TH2F.h>
#include <set>
#include <TTree.h>
#include <fstream>



class TPCPIDSN : public HistogramManagerTPC {  // Use HistogramManagerTPC instead
public:
  // Constructor
  TPCPIDSN(const TString& fileName);
  void DrawComparison(TH2 *hNSigTPCPos=nullptr, TH2 *hNSigTPCNeg=nullptr, TH2 *hNSigTOFPos=nullptr, TH2 *hNSigTOFNeg=nullptr, TString name="", Float_t fMass=1.0, TString passName="",Float_t ySLow=0.1, Float_t ySHigh=1E4, Bool_t printFlag=0);
  void DrawComparison(TH2F *hOld,TH2F *hNew,Int_t xPosArg,Int_t yPosArg,TString figLabel,TString extn,Bool_t printFlag);
  //void DrawMeanSigma(TH2F *hNew,TH1F *hNewMean,TH1F *hNewSigma,TString extn,Bool_t mPrint);
  Double_t BetheBloch_dEdx_vs_p(Double_t *x, Double_t *par, Double_t mass);
  void initialize();
  void InitHist();
  void DefineOutputFile();
  void SetTree();
  void FillPtNclsForRejection(TKey* key);
  void FindMinEntries();
  void FillHist_Reject(TKey* key);
  void FillHist(TKey* key);
  void fillV0Hist();
  void fillTPCHist();
  void DrawdEdxVSPinTotal();
  void Rebin();
  void FitAndDrawSlicesY(TH2* h2,double fitMin,double fitMax,const char* outPdfName,int plotsPerPage,const char* particleName,const char* TglBin);
  void DrawAllTH2ToPDF(const std::vector<TH2F*>& hists, const std::vector<TString>& titles, const TString& outPdfName);
  void DrawdEdxSlice();
  void ComparOldVsNewNSigma();
  void NsigmaDistribution();
  void ComputeElecPiSeparationPower();
  void SaveTree();
  void PrintRunAndEnding();

TString mDataSet="LHC25am_apass1";
Int_t  mXpos, mYpos;  //Default Canvas starting Position. Shifted with mXpos += <val>; (see later in macro)
Int_t  mCansizeX;      //Default Canvas Size X pixels
Int_t  mCansizeY;      //Default Canvas Size Y pixels
std::set<Int_t> mSkippedRuns;
std::set<Int_t> mAcceptedRuns;
std::set<int> allKeptIndices;
std::vector<int> keptIndices_Elec;
std::map<int, int> binCountPt_Elec;  // bin index -> how many kept
std::vector<int> keptIndices_Pion;
std::map<int, int> binCountPt_Pion;
std::vector<int> keptIndices_Prot;
std::map<int, int> binCountPt_Prot;
std::vector<int> keptIndices_Kaon;
std::map<int, int> binCountPt_Kaon;

std::map<int, int> binCountNcls_Elec;
std::map<int, int> binCountNcls_Pion;
std::map<int, int> binCountNcls_Prot;
std::map<int, int> binCountNcls_Kaon;
int minBinEntr_Elec_pt;
int minBinEntr_Pion_pt;
int minBinEntr_Prot_pt;
int minBinEntr_Kaon_pt;
int minBinEntr_Elec_ncls;
int minBinEntr_Pion_ncls;
int minBinEntr_Prot_ncls;
int minBinEntr_Kaon_ncls;
Int_t mPrint;
Int_t mRunStart, mRunStop;
TString mFileExtn;
Double_t mOptPar[5]={0.318573, 2.97668, 0.0370075, 2.27807, 0.69548}; // default for LHC23 period.
TF1 *mFuncBBvsBGNew;
TF1* fBB_Pion;
TF1* fBB_Kaon;
TF1* fBB_Proton;
TF1* fBB_Electron;
const Int_t icNbinX = 45;
Double_t mBinEdge, mWidth; //0.001
Double_t mProfBins[46];//icNbinX+1
Int_t mCh;
Int_t mIpid;
Int_t mTotTrk;
Int_t mV0Trk;
Int_t mOldRun, mThisRun;
Int_t mNbin,mNEntry;
Double_t mPtVal;
TString mPath2file;
ifstream mIntxt;
Double_t mCorrFactor, mBbExpNew;
//Long64_t countPionPosV0,countPionNegV0,countProtPosV0,countProtNegV0; // Not scaling separately
Long64_t countPionV0,countProtV0,countPionTPC,countProtTPC;
Long64_t mNtrk;

TList  *mKeyList;
TTree   *fChain;
Float_t         fTPCSignal;
Float_t         fInvDeDxExpTPC;
Float_t         fTPCInnerParam;
Float_t         fTgl;
Float_t         fSigned1Pt;
Float_t         fEta;
Float_t         fPhi;
Float_t         fY;
Float_t         fMass;
Float_t         fBetaGamma;
Float_t         fNormMultTPC;
Float_t         fNormNClustersTPC;
UChar_t         fPidIndex;
Float_t         fNSigTPC;
Float_t         fNSigTOF;
Int_t           fRunNumber;
Int_t           fisV0;

// List of branches
TBranch        *b_fTPCSignal;   //!
TBranch        *b_fInvDeDxExpTPC;   //!
TBranch        *b_fTPCInnerParam;   //!
TBranch        *b_fTgl;   //!
TBranch        *b_fSigned1Pt;   //!
TBranch        *b_fEta;   //!
TBranch        *b_fPhi;   //!
TBranch        *b_fY;   //!
TBranch        *b_fMass;   //!
TBranch        *b_fBetaGamma;   //!
TBranch        *b_fNormMultTPC;   //!
TBranch        *b_fNormNClustersTPC;   //!
TBranch        *b_fPidIndex;   //!
TBranch        *b_fNSigTPC;   //!
//TBranch      *b_fNSigTPCDirect;   //!
TBranch        *b_fNSigTOF;   //!
TBranch        *b_fRunNumber;   //!
///New Destination branches
Float_t         fsY;
Float_t         fsEta;
Float_t         fsPhi;
Float_t         fsTgl;
Float_t         fsMass;
Float_t         fsNSigTPC;
Float_t         fsOriNSigTPC;
Float_t         fNSigTPCDirect;
Float_t         fsNSigTOF;
Float_t         fsTPCSignal;
Float_t         fsSigned1Pt;
Float_t         fsBetaGamma;
Float_t         fsNormMultTPC;
Float_t         fsInvDeDxExpTPC;
Float_t         fsOriInvDeDxExpTPC;
Float_t         fsTPCInnerParam;
Float_t         fsNormNClustersTPC;
Int_t           fsPidIndex;
Int_t           fsRunNumber;
Int_t           fsisV0;

TH2F *hNsigOldVsMomV0Prot ;
TH2F *hNsigOldVsMomV0Pion ;
TH2F *hNsigOldVsMomV0Elec ;
TH2F *hNsigNewVsMomV0Prot ;
TH2F *hNsigNewVsMomV0Pion ;
TH2F *hNsigNewVsMomV0Elec ;
TH2F *hNsigOldVsMomTPCProt;
TH2F *hNsigOldVsMomTPCPion;
TH2F *hNsigOldVsMomTPCKaon;
TH2F *hNsigNewVsMomTPCProt;
TH2F *hNsigNewVsMomTPCPion;
TH2F *hNsigNewVsMomTPCKaon;
TH2F *hNsigOldVsEtaV0Prot ;
TH2F *hNsigOldVsEtaV0Pion ;
TH2F *hNsigOldVsEtaV0Elec ;
TH2F *hNsigNewVsEtaV0Prot ;
TH2F *hNsigNewVsEtaV0Pion ;
TH2F *hNsigNewVsEtaV0Elec ;
TH2F *hNsigOldVsEtaTPCProt;
TH2F *hNsigOldVsEtaTPCPion;
TH2F *hNsigOldVsEtaTPCKaon;
TH2F *hNsigNewVsEtaTPCProt;
TH2F *hNsigNewVsEtaTPCPion;
TH2F *hNsigNewVsEtaTPCKaon;

TH2F *hNsigOldVsTglProt;
TH2F *hNsigOldVsTglPion;
TH2F *hNsigOldVsTglElec;
TH2F *hNsigNewVsTglProt;
TH2F *hNsigNewVsTglPion;
TH2F *hNsigNewVsTglElec;
TH2F *hNsigOldVsTglKaon;
TH2F *hNsigNewVsTglKaon;

TH2F *hdEdxNewVsMomProtLowTgl ;
TH2F *hdEdxNewVsMomPionLowTgl ;
TH2F *hdEdxNewVsMomElecLowTgl ;
TH2F *hdEdxNewVsMomKaonLowTgl ;
TH2F *hdEdxNewVsMomProtHighTgl;
TH2F *hdEdxNewVsMomPionHighTgl;
TH2F *hdEdxNewVsMomElecHighTgl;
TH2F *hdEdxNewVsMomKaonHighTgl;
TH2F *hdEdxVsMomTotal;

TH2F *hNsigOldVsNclsV0Prot ;
TH2F *hNsigOldVsNclsV0Pion ;
TH2F *hNsigOldVsNclsV0Elec ;
TH2F *hNsigNewVsNclsV0Prot ;
TH2F *hNsigNewVsNclsV0Pion ;
TH2F *hNsigNewVsNclsV0Elec ;
TH2F *hNsigOldVsNclsTPCProt;
TH2F *hNsigOldVsNclsTPCPion;
TH2F *hNsigOldVsNclsTPCKaon;
TH2F *hNsigNewVsNclsTPCProt;
TH2F *hNsigNewVsNclsTPCPion;
TH2F *hNsigNewVsNclsTPCKaon;
TH1F *hPtDistPionTPC;
TH1F *hPtDistPionV0 ;
TH1F *hPtDistProtTPC;
TH1F *hPtDistProtV0 ;

TH1F *hPtDist_Pro;
TH1F *hPtDist_Pi;
TH1F *hPtDist_Elec;
TH1F *hPtDist_Kaon;
TH1F *hPtDist_Pro_aft ;
TH1F *hPtDist_Pi_aft  ;
TH1F *hPtDist_Elec_aft;
TH1F *hPtDist_Kaon_aft;

TH1F *hNclsDist_Pro;
TH1F *hNclsDist_Pi ;
TH1F *hNclsDist_Elec;
TH1F *hNclsDist_Kaon;
TH1F *hNclsDist_Pro_aft ;
TH1F *hNclsDist_Pi_aft  ;
TH1F *hNclsDist_Elec_aft;
TH1F *hNclsDist_Kaon_aft;

TH1F* NsigmaVsPin_mean_Pion;
TH1F* NsigmaVsPin_sigma_Pion;
TH1F* NsigmaVsPin_mean_Elec;
TH1F* NsigmaVsPin_sigma_Elec;

TFile *fout;
TTree *gTree;
private:

};

#endif // TPC_PID_SN_H
