/*
 *
 * Main contributors:
 * - Meiyi Chen (meiyi.chen@cern.ch)
 * - Yiping Wang (yiping.wang@cern.ch)
 * - Xiaozhi Bai (xiaozhi.bai@cern.ch)
 *
 * Date: Tue Feb 18 14:57:12 CET 2025
 */

#include "../macros/constants.h"
#include "../../Public/HistogramStyle.h"
using namespace HistogramStyle;

#ifndef HISTOGRAM_EXTRACTOR_H
#define HISTOGRAM_EXTRACTOR_H


class HistogramManagerTPC {

public:
  // Constructor
  HistogramManagerTPC(const TString& fileName);

  // Destructor
  virtual ~HistogramManagerTPC();

  // File input setters
  void setInputData(const TString& fileName);
  void setInputDataForCompare(const TString& fileName);
  void SetPtRanges(const float pTMin, const float pTMax);
  void SetCentralityRanges(const float centMin, const float centMax);

  void Project2DTo1D(const TString& fileName);

  // Extract histograms
  void extractDataHistograms(const TString& hashListName, const TString& cutName, const std::vector<TString>& histogramNames);

  // Access histograms
  TH2F* getHistogram(const std::string& name) const;

  // Utility: Save histograms to output file
  void saveHistograms() const;

protected:

  TFile* mOutputFile = nullptr;
  TFile* mInputData = nullptr;
  TFile* mInputDataCompare = nullptr;

  float mPtMin;  // Minimum value for pT range
  float mPtMax;  // Maximum value for pT range
  float mCentralityMin;  // Minimum value for centrality range
  float mCentralityMax;  // Maximum value for centrality range

  std::map<std::string, TH2F*> mh2histograms; // Store histograms by name
  std::map<std::string, TH1F*> mh1histograms; // Store histograms by name

  // Helper to safely open a ROOT file
  TFile* openFile(const TString& fileName, const char* mode);
  // Helper to retrieve a list from a ROOT file
  THashList* getHashList(const TString& hashListName);
  // Clone histogram from a TList
  TH2F* cloneHistogram(TList* list, const TString& histName, const TString& cloneName);
  void PerformProject2DTo1D(const TH2F* hist2D, TH1F*& hist1D, const TString& title, const TString& title_X, const TString& title_Y);

  void Gauss_FitSlicesY(TH2* hist2d, TH1*& mean_hist, TH1*& sigma_hist/*, TString passname, TString savingname, Bool_t Print*/);
  void Gauss_FitSlicesY(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits);
  void Gauss_FitSlicesY_Kaon(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits);
  void Gauss_FitSlicesY_Prot(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits);
  void Gauss_FitSlicesY(TH2* hist2d_1, TH2* hist2d_2, TH1*& mean_hist_1, TH1*& sigma_hist_1, TH1*& mean_hist_2, TH1*& sigma_hist_2, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits);

};

#endif // HISTOGRAM_EXTRACTOR_H
