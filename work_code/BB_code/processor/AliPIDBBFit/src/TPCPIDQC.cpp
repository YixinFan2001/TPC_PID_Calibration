#include "TPCPIDQC.h"
#include <iostream>
#include <TStyle.h>
#include <TROOT.h>
#include <TFile.h>
#include <TKey.h>
#include <TH1F.h>



// Constructor
TPCPIDQC::TPCPIDQC(const TString& fileName) : HistogramManagerTPC(fileName) {}  // Corrected base class name

// Clone a histogram
TH2F* TPCPIDQC::cloneHistogram(TList* list, const std::string& histName, const std::string& cloneName) const {
    if (!list) {
        std::cerr << "Error: Null TList passed for histogram cloning." << std::endl;
        return nullptr;
    }
    TH2F* hist = dynamic_cast<TH2F*>(list->FindObject(histName.c_str()));
    if (!hist) {
        std::cerr << "Error: Histogram " << histName << " not found in the list." << std::endl;
        return nullptr;
    }
    return dynamic_cast<TH2F*>(hist->Clone(cloneName.c_str()));
}

void TPCPIDQC::initialize() {
    gStyle->SetOptStat(0000);
    gStyle->SetImageScaling(50.);

    mPrint = 1;
    mBinEdge = 0.0;
    mWidth = 0.1;
    mProfBins[50] = {0,};
    mProfBins[0] = 0.09;
    cout << "\n ::::INFO:::: \n Momentum bins e,pi,k,p: \n";
    for (int i = 0; i < icNbinX; i++) {
        mWidth = mWidth * exp(0.10445532);
        cout << mBinEdge + mWidth << ", ";
        mProfBins[i + 1] = mBinEdge + mWidth;
    }
    for (int i = 0; i < 6; ++i) {
      const Double_t* pBinning = p_binning;
      if (i == 0)      pBinning = p_binning_Pion;
      else if (i == 2) pBinning = p_binning_Prot;
      for (int j = 0; j <= Npbin; ++j) {
          bg_binning[i][j] = pBinning[j] / mass[i];
      }
    }
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < Npbin; ++j) {
          double low  = bg_binning[i][j];
          double high = bg_binning[i][j + 1];
          bg_Title[i][j] = Form("%.2f<#beta#gamma<%.2f", low, high);
      }
    }
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < Npbin; ++j) {
          double low  = bg_binning[i][j];
          double high = bg_binning[i][j + 1];
          bg_Title_saving[i][j] = Form("bg_%.2f_%.2f", low, high);
      }
    }
    mCh = 0;
     mIpid;// 0=elec 2=pion 3=kaon 4=prot
    mTotTrk = 0;
    mV0Trk = 0;
    mOldRun = 0, mThisRun;
     mXpos=20, mYpos=20;  //Default Canvas starting Position. Shifted with mXpos += <val>; (see later in macro)
     mCansizeX=500;      //Default Canvas Size X pixels
     mCansizeY=580;
     mKeyList = mInputData->GetListOfKeys();
}

void TPCPIDQC::DrawComparison_mean_sigma(TH2 *hPos1, TH2 *hNeg1, TString name, TString passName , Bool_t printFlag) {
    TLatex  *tex;
  TLegend *legend;
  Double_t yLblPos = 0.825, xLblPos = 0.85;
  Double_t xSLow = 0, xSHigh = 2E4;
  Double_t ySLow = 10, ySHigh = 210;

  // Initialize labels and axis ranges
  TString ParType1 = name(0, 4);
  TString TreeType = name(5, 3);
  TString Compartype = name(9, 3);
  TString xlable;
  std::map<TString, std::pair<TString, std::pair<Double_t, Double_t>>> typeMap = {
      {"Run", {"fRunNumber", {0, 0}}},
      {"Pin", {"P_{in} (GeV/c)", {0, 11}}},
      {"Eta", {"#eta", {-1, 1}}},
      {"Ncl", {"TPCNcls", {50, 160}}}
  };

  if (typeMap.find(Compartype) != typeMap.end()) {
    xlable = typeMap[Compartype].first;
    xSLow = typeMap[Compartype].second.first;
    xSHigh = typeMap[Compartype].second.second;
  }

  // Perform Gaussian slice fits
  TH1 *hMeansHistPos = nullptr;
  TH1 *hSigmaHistPos = nullptr;
  TH1 *hMeansHistNeg = nullptr;
  TH1 *hSigmaHistNeg = nullptr;
  Int_t PrintDetailfits = 1;
  Gauss_FitSlicesY(hPos1, hNeg1, hMeansHistPos, hSigmaHistPos, hMeansHistNeg, hSigmaHistNeg, passName.Data(), name.Data(), printFlag, PrintDetailfits);

  const char *histNamePos = hPos1->GetName();
  /*//hPos1->GetYaxis()->SetRangeUser(-3.0,3.0);
  hPos1->FitSlicesY();
  TH1D *hMeansHistPos = (TH1D*) gDirectory->Get(Form("%s_1",histNamePos));
  TH1D *hSigmaHistPos = (TH1D*) gDirectory->Get(Form("%s_2",histNamePos));
  */
  const char *histNameNeg = hNeg1->GetName();
  /*//hNeg1->GetYaxis()->SetRangeUser(-3.0,3.0);
  hNeg1->FitSlicesY();
  TH1D *hMeansHistNeg = (TH1D*) gDirectory->Get(Form("%s_1",histNameNeg));
  TH1D *hSigmaHistNeg = (TH1D*) gDirectory->Get(Form("%s_2",histNameNeg));
  */
  // Create graphs for means
  TGraphErrors *graphMeanTPCPos = new TGraphErrors();
  TGraphErrors *graphMeanTPCNeg = new TGraphErrors();
  cout<<"\n Done the Slice fits for "<<histNamePos<<" and "<<histNameNeg<<endl;

  graphMeanTPCPos->SetName(histNamePos);
  graphMeanTPCPos->SetTitle(histNamePos);

  graphMeanTPCNeg->SetName(histNameNeg);
  graphMeanTPCNeg->SetTitle(histNameNeg);

  int nbinx = hMeansHistPos->GetNbinsX();
  int ipos = 0, ineg = 0;

  for (int i = 1; i <= nbinx; i++) {
    // Fill TPC means
    double mean = hMeansHistPos->GetBinContent(i);
    double xcent = hMeansHistPos->GetBinCenter(i);
    if (fabs(mean) != 0) {
      graphMeanTPCPos->SetPoint(ipos++, xcent, mean);
    }

    mean = hMeansHistNeg->GetBinContent(i);
    xcent = hMeansHistNeg->GetBinCenter(i);
    if (fabs(mean) != 0) {
      graphMeanTPCNeg->SetPoint(ineg++, xcent, mean);
    }
  }

  // Create canvas and pads
  TCanvas *Canvas = GetCanvas(Form("Compare_Mean_Sigma:%s", name.Data()), mXpos, mYpos, mCansizeX, mCansizeY, 1, 1, 0.02, 0.02, 0.14, 0.01);
  Canvas->cd();

  // Top pad for Sigma plot
  TPad *padTop = GetPad(Form("padTop%s",name.Data()),0.0,0.771,1.0,1.0, 0.02,0.0,0.14,0.10);
  padTop->Draw();
  padTop->cd();
  padTop->SetTicks();
  padTop->SetGrid();
  padTop->SetLogz();
  padTop->SetGridy();
  SetMarkerTH1(hSigmaHistPos,"",25,0.5,2,2);
  SetTitleTH1(hSigmaHistPos,"Fit Sigma",0.08,0.5,xlable,0.1,xLblPos);
  hSigmaHistPos->GetYaxis()->SetLabelFont(42);
  hSigmaHistPos->GetYaxis()->SetLabelSize(0.08);
  hSigmaHistPos->Draw("P");
  SetMarkerTH1(hSigmaHistNeg,"",24,0.5,4,4);
  SetTitleTH1(hSigmaHistNeg,"Fit Sigma",0.08,0.5,xlable,0.1,xLblPos);
  hSigmaHistNeg->GetYaxis()->SetLabelFont(42);
  hSigmaHistNeg->GetYaxis()->SetLabelSize(0.08);
  hSigmaHistNeg->Draw("PSAME");

  // Legend
  legend = new TLegend(0.65, 0.75, 0.875, 0.95);
  legend->SetBorderSize(0);
  legend->SetFillColor(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.10);
  legend->AddEntry(hPos1, Form("%s,", passName.Data()), "");
  legend->AddEntry(hPos1, Form("%s", name.Data()), "");
  legend->Draw();

  // Second pad for the negative histogram
  Canvas->cd();
  TPad *pad2nd = GetPad(Form("pad2nd%s",name.Data()),0.0,0.521,1.0,0.771, 0.02,0.00,0.14,0.10);
  pad2nd->Draw();
  pad2nd->cd();
  pad2nd->SetTicks();
  pad2nd->SetGrid();
  //pad2nd->SetLogx();
  pad2nd->SetLogz();
  pad2nd->SetGridy();
  hSigmaHistNeg->Draw("P");

  // Third pad for positive histogram
  Canvas->cd();
  TPad *pad3rd = GetPad(Form("pad3rd%s",name.Data()),0.0,0.276,1.0,0.521, 0.02,0.0,0.14,0.10);
  pad3rd->Draw();
  pad3rd->cd();
  pad3rd->SetTicks();
  pad3rd->SetGrid();
  //pad3rd->SetLogx();
  pad3rd->SetLogz();
  pad3rd->SetGridy();
  hPos1->SetTitle("");
  SetTitleTH1(hPos1,Form("dE/dx %sPos %s",ParType1.Data(),TreeType.Data()),0.08,0.5,xlable,0.1,xLblPos);
  SetAxisTH1(hPos1,ySLow,ySHigh,xSLow,xSHigh,0.08,0.08,0.085,-0.01);
  hPos1->Draw("COLZ");
  SetMarkerTH1(graphMeanTPCPos,"",25,0.5,2,2);
  graphMeanTPCPos->Draw("PSAME");
  SetMarkerTH1(graphMeanTPCNeg,"",24,0.5,4,4);
  graphMeanTPCNeg->Draw("PSAME");

  // Fourth pad for negative histogram
  Canvas->cd();
  TPad *pad4th = GetPad(Form("pad4th%s",name.Data()),0.0,0.0,1.0,0.276, 0.02,0.20,0.14,0.10);
  pad4th->Draw();
  pad4th->cd();
  pad4th->SetTicks();
  pad4th->SetGrid();
  //pad4th->SetLogx();
  pad4th->SetLogz();
  pad4th->SetGridy();
  hNeg1->SetTitle("");
  SetTitleTH1(hNeg1,Form("dE/dx %sNeg %s",ParType1.Data(),TreeType.Data()),0.08,0.5,xlable,0.1,xLblPos);
  SetAxisTH1(hNeg1,ySLow,ySHigh,xSLow,xSHigh,0.08,0.08,0.085,-0.01);
  hNeg1->Draw("COLZ");
  SetMarkerTH1(graphMeanTPCNeg,"",24,0.5,4,4);
  graphMeanTPCNeg->Draw("PSAME");

  Canvas->Update();

  // Save the canvas if required
  if (printFlag) {
    TString saving_path = Form("./figurePlots/%s/puritycheck/", passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxvs%s%s%s.pdf", Compartype.Data(), name.Data(), passName.Data());
    Canvas->SaveAs(Form("%s%s", saving_path.Data(), saving_name.Data()));
  }
}

void TPCPIDQC::DrawComparison_mean(TH2 *h1, TH2 *h2, TH2 *h3, TString name, TString Intervalname, TString passName, Bool_t printFlag) {
    Double_t yLblPos = 0.825, xLblPos = 0.85;
    Double_t xSLow = 0, xSHigh = 2E4;
    Double_t ySLow = 10, ySHigh = 210;

    TString ParTypes[3] = { name(0,4), name(5,4), name(10,4) };
    TString TreeType = name(15,3);
    TString Compartype = name(19,3);
    TString xlable;

    std::map<TString, std::pair<TString, std::pair<Double_t, Double_t>>> typeMap = {
      {"Pin", {"P_{in} (GeV/c)", {0, 11}}},
      {"Eta", {"#eta", {-1, 1}}},
      {"Ncl", {"TPCNcls", {50, 160}}}
  };

  if (typeMap.find(Compartype) != typeMap.end()) {
    xlable = typeMap[Compartype].first;
    xSLow = typeMap[Compartype].second.first;
    xSHigh = typeMap[Compartype].second.second;
  }

    TString runInfo = Intervalname(4, Intervalname.Length() - 4);

    TH1 *hMeans[3] = {nullptr, nullptr, nullptr};
    TH1 *hSigma[3] = {nullptr, nullptr, nullptr};
    TH2* histograms[3] = {h1, h2, h3};

    for (int i = 0; i < 3; ++i) {
        Gauss_FitSlicesY(histograms[i], hMeans[i], hSigma[i]);
        cout << "\nDone the Slice Gauss fit for " << histograms[i]->GetName() << endl;
    }

    // Create graphs for means
    TGraphErrors *graphs[3] = { new TGraphErrors(), new TGraphErrors(), new TGraphErrors() };
    for (int i = 0; i < 3; ++i) {
        graphs[i]->SetName(histograms[i]->GetName());
        graphs[i]->SetTitle(histograms[i]->GetName());
    }

    int nbinx = hMeans[0]->GetNbinsX();
    for (int i = 1; i <= nbinx; i++) {
        for (int j = 0; j < 3; ++j) {
            double mean = hMeans[j]->GetBinContent(i);
            double xcent = hMeans[j]->GetBinCenter(i);
            if (fabs(mean) != 0) {
                graphs[j]->SetPoint(i - 1, xcent, mean);
            }
        }
    }

    TCanvas *Canvas = GetCanvas(Form("Compare_Mean:%s_%s", name.Data(), Intervalname.Data()), mXpos, mYpos, mCansizeX, mCansizeY, 1, 1, 0.02, 0.08, 0.12, 0.01);

    TLegend *legend = new TLegend(0.35, 0.75, 0.575, 0.95);
    legend->SetBorderSize(0);
    legend->SetFillColor(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.10);
    legend->AddEntry(h1, Form("%s_%s,", passName.Data(), Intervalname.Data()), "");
    legend->AddEntry(h1, Form("%s", name(0, 15).Data()), "");

    const char* padNames[3] = { "Top", "Middle", "Bottom" };
    const char* labels[3] = { ParTypes[0].Data(), ParTypes[1].Data(), ParTypes[2].Data() };
    TPad *pad[3];
    for (int i = 0; i < 3; ++i) {
        Canvas->cd();
        TPad *pad;
        if(i== 0) pad = GetPad(Form("pad%s%s_%s", padNames[i], name.Data(), Intervalname.Data()), 0.0,0.67,1.0,1.0, 0.02, 0.0, 0.14, 0.10);
        if(i== 1) pad = GetPad(Form("pad%s%s_%s", padNames[i], name.Data(), Intervalname.Data()), 0.0,0.34,1.0,0.67, 0.02, 0.0, 0.14, 0.10);
        if(i== 2) pad = GetPad(Form("pad%s%s_%s", padNames[i], name.Data(), Intervalname.Data()), 0.0,0.0,1.0,0.34, 0.02, 0.0, 0.14, 0.10);
        if(i == 2) pad->SetBottomMargin(0.18);
        pad->Draw();
        pad->cd();
        pad->SetTicks();
        pad->SetGrid();
        pad->SetLogz();
        pad->SetGridy();

        histograms[i]->SetTitle("");
        SetTitleTH1(histograms[i], Form("dE/dx %s_%s", labels[i], TreeType.Data()), 0.08, 0.5, xlable, 0.1, xLblPos);
        SetAxisTH1(histograms[i], ySLow, ySHigh, xSLow, xSHigh, 0.08, 0.08, 0.085, -0.01);
        histograms[i]->Draw("COLZ");
        SetMarkerTH1(graphs[i], "", 24, 0.5, 2, 2);
        graphs[i]->Draw("PSAME");

        if(i == 0) legend->Draw();

    }

    Canvas->Update();
    if (printFlag) {
        TString saving_path = (runInfo == "total") ?
            Form("./figurePlots/%s/puritycheck/", passName.Data()) :
            Form("./figurePlots/%s/detailPlots/runfigures/%s/", passName.Data(), runInfo.Data());
        saving_path = create_folder(saving_path);
        TString saving_name = Form("dEdxvs%s%s%s%s.pdf", Compartype.Data(), name(0, 15).Data(), Intervalname.Data(), passName.Data());
        Canvas->SaveAs(Form("%s%s", saving_path.Data(), saving_name.Data()));
    }
}

void TPCPIDQC::Draw_1_Gaussfit(TH1* h1, TString name, TString Intervalname, TString Intervalsavingname,TString passName, Bool_t printFlag ) {
  Double_t xSlow = 10, xSHigh = 150;
  //Fit function seting
  TF1 *total=new TF1(TString("total"),"[0]*TMath::Gaus(x,[1],[2],1)",10,210);
  //total->SetParameter(1,h1->GetBinCenter(h1->GetMaximumBin()));
  total->SetParLimits(1,h1->GetBinCenter(h1->GetMaximumBin())-20,h1->GetBinCenter(h1->GetMaximumBin())+20);
  total->SetParameter(2,1);
  total->SetParLimits(2,0.5,20);
  total->SetLineWidth(3);

  TCanvas *CanvasFit = GetCanvas(Form("dEdxFit_1_Gauss:%s_%s",name.Data(),Intervalname.Data()),mXpos,mYpos,mCansizeX,mCansizeY,1,1,0.02,0.1,0.1,0.01);
  CanvasFit->cd();
  CanvasFit->SetTicks();
  CanvasFit->SetGrid();
  CanvasFit->SetGridy();
  h1->RebinX(3);
  h1->SetTitle("");
  SetTitleTH1(h1,Form("Counts(%s)",name.Data()),0.04,0.9,"dEdx",0.04,0.9);
  SetAxisTH1(h1,0,0,xSlow,xSHigh,0.04,0.04);
  SetMarkerTH1(h1,"",24,1,2,2);
  h1->Draw("PE0");

  Double_t min_fit=h1->GetBinCenter(h1->GetMaximumBin())-2*h1->GetRMS();
  Double_t max_fit=h1->GetBinCenter(h1->GetMaximumBin())+2*h1->GetRMS();

  h1->Fit(total,"R","",min_fit,max_fit);

  TLegend *legend = new TLegend(0.18,0.77,0.35,0.87);
  legend->AddEntry(h1,Form("Data %s",passName.Data()),"P");
  legend->AddEntry(total,"Total fit ","l");

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.04);
  legend ->SetTextFont(22);
  legend->Draw("SAME");

  drawMyTextNDC(0.13,0.4,0.03,Form("Species: %s",name.Data()),kRed);
  drawMyTextNDC(0.13,0.35,0.03,Form("Interval: %s",Intervalname.Data()),kRed);
  drawMyTextNDC(0.13,0.3,0.03,Form("Fit Mean: %2.2f #pm %2.3f",total->GetParameter(1),total->GetParError(1)),kBlue);
  drawMyTextNDC(0.13,0.25,0.03,Form("Fit Sigma: %2.2f #pm %2.3f",total->GetParameter(2),total->GetParError(2)),kBlue);
  Double_t chi2 = total->GetChisquare();
  Int_t ndf = total->GetNDF();
  double chi2_ndf = (ndf > 0) ? chi2 / ndf : -1;
  drawMyTextNDC(0.13, 0.2, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2, ndf, chi2_ndf), kBlue);
  CanvasFit->Update();
  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/run_by_runcheck/Fitgrafs/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxFit_1_Gauss_%s_%s_%s.pdf",name.Data(),Intervalsavingname.Data(),passName.Data());
    CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
  delete CanvasFit;
}

void TPCPIDQC::Draw_2_Gaussfit(TH1* h1, TString name, TString Intervalname,TString Intervalsavingname,TString passName, Bool_t printFlag) {
  Double_t xSlow = 10, xSHigh = 150;
  //Fit function seting
  ///===========================================modefying===============================================================
  ///===========================================be careful==============================================================
  TF1 * total_2 =new TF1(TString("total_2"),"[0]*TMath::Gaus(x,[1],[2],1) + [3]*TMath::Gaus(x,[4],[5],1)",-10,10);
  total_2->SetParameter(1,h1->GetBinCenter(h1->GetMaximumBin()));
  total_2->SetParLimits(1,h1->GetBinCenter(h1->GetMaximumBin())-10,h1->GetBinCenter(h1->GetMaximumBin())+10);
  total_2->SetParameter(2,1);
  total_2->SetParLimits(2,0.5,5);
  total_2->SetLineWidth(3);

  TCanvas *CanvasFit = GetCanvas(Form("dEdxFit_2_Gauss:%s_%s",name.Data(),Intervalname.Data()),mXpos,mYpos,mCansizeX,mCansizeY,1,1,0.02,0.2,0.1,0.01);
  CanvasFit->cd();
  CanvasFit->SetTicks();
  CanvasFit->SetGrid();
  CanvasFit->SetGridy();
  h1->RebinX(3);
  h1->SetTitle("");
  SetTitleTH1(h1,Form("Counts(%s)",name.Data()),0.04,0.9,"dEdx",0.04,0.9);
  SetAxisTH1(h1,0,0,xSlow,xSHigh,0.04,0.04);
  SetMarkerTH1(h1,"",24,1,2,2);
  h1->Draw("PE0");

  Double_t min_fit=h1->GetBinCenter(h1->GetMaximumBin())-2*h1->GetRMS();
  Double_t max_fit=h1->GetBinCenter(h1->GetMaximumBin())+2*h1->GetRMS();

  h1->Fit(total_2,"R","",min_fit,max_fit);

  TLegend *legend = new TLegend(0.18,0.77,0.35,0.87);
  legend->AddEntry(h1,Form("Data %s",passName.Data()),"P");
  legend->AddEntry(total_2,"Total fit ","l");

  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.04);
  legend ->SetTextFont(22);
  legend->Draw("SAME");

  drawMyTextNDC(0.13,0.4,0.03,Form("Species: %s",name.Data()),kRed);
  drawMyTextNDC(0.13,0.35,0.03,Form("Interval: %s",Intervalname.Data()),kRed);
  drawMyTextNDC(0.13,0.3,0.03,Form("Fit Mean: %2.2f #pm %2.3f",total_2->GetParameter(1),total_2->GetParError(1)),kBlue);
  drawMyTextNDC(0.13,0.25,0.03,Form("Fit Sigma: %2.2f #pm %2.3f",total_2->GetParameter(2),total_2->GetParError(2)),kBlue);
  Double_t chi2 = total_2->GetChisquare();
  Int_t ndf = total_2->GetNDF();
  double chi2_ndf = (ndf > 0) ? chi2 / ndf : -1;
  drawMyTextNDC(0.13, 0.2, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2, ndf, chi2_ndf), kBlue);
  CanvasFit->Update();
  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/run_by_runcheck/Fitgrafs/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxFit_2_Gauss_%s_%s_%s.pdf",name.Data(),Intervalsavingname.Data(),passName.Data());
    CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
  delete CanvasFit;
}

void TPCPIDQC::processRunNumbers(TKey* key) {

        //std::cerr << "Enter processRunNumbers" << std::endl;
        /*
        TClass *cl = gROOT->GetClass(key->GetClassName());
        if (!cl->InheritsFrom("TDirectoryFile")) {
          std::cerr << "Unknown class: " << key->GetClassName() << " for key " << key->GetName() << std::endl;
          return;
        }
        std::cerr << "No return" << std::endl;
        TString dirName = (TString)key->GetName();
        std::cerr << "dirName is:" << dirName << std::endl;
        */
        TTree *treeTPC = nullptr;
        /*
        TDirectory *dir = (TDirectory*)mInputData->Get(dirName);
        if (!dir) {
          std::cout << "Directory not found: " << dirName << std::endl;
          return;
        }
        dir->GetObject("O2tpctofv0Tree", treeTPC);
        */
        treeTPC = (TTree*)mInputData->Get(key->GetName());
        if (!treeTPC) {
            std::cerr << "Tree " << key->GetName() << " not found in file" << std::endl;
            return;
        }
        if (treeTPC) {
            fTreeChain = treeTPC;
            fTreeChain->SetBranchAddress("fRunNumber", &fRunNumber, &b_fRunNumber);
            Long64_t mNtrk = fTreeChain->GetEntries();

            for (Long64_t i = 0; i < mNtrk; ++i) {
                fTreeChain->GetEntry(i);
                if (!(target_runlist.size() == 0)) {
                    auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
                    if (it == target_runlist.end()) {
                        mSkippedRuns.insert(fRunNumber);
                        continue;
                    } else {
                        mAcceptedRuns.insert(fRunNumber);
                    }
                }
                mRunnumberSet.insert(fRunNumber);
            }
        }
}

void TPCPIDQC::PrintRunNumbers(){
  mRunlist.assign(mRunnumberSet.begin(), mRunnumberSet.end());
  cout<<"\n runlist: "<<endl;
    for (Int_t i = 0; i < mRunlist.size(); i++) {
        cout << mRunlist[i] << ", ";
    }
    cout << endl;
    mRunsize = mRunlist.size();
}

void TPCPIDQC::InitdEdxVsRunHist() {
    for (Int_t i = 0; i < 12; i++) {
        TString histtitle;
        if (i == 0) histtitle = "dE/dx vs run TPC_TOF #pi^{+}";
        if (i == 1) histtitle = "dE/dx vs run TPC_TOF #pi^{-}";
        if (i == 2) histtitle = "dE/dx vs run TPC_TOF k^{+}";
        if (i == 3) histtitle = "dE/dx vs run TPC_TOF k^{-}";
        if (i == 4) histtitle = "dE/dx vs run TPC_TOF p";
        if (i == 5) histtitle = "dE/dx vs run TPC_TOF #bar{p}";
        if (i == 6) histtitle = "dE/dx vs run V0 e^{+}";
        if (i == 7) histtitle = "dE/dx vs run V0 e^{-}";
        if (i == 8) histtitle = "dE/dx vs run V0 #pi^{+}";
        if (i == 9) histtitle = "dE/dx vs run V0 #pi^{-}";
        if (i == 10) histtitle = "dE/dx vs run V0 p";
        if (i == 11) histtitle = "dE/dx vs run V0 #bar{p}";

        hdEdxvsrun[i] = new TH2F(Form("hdEdxvsrun%d", i), histtitle, mRunsize, 0, mRunsize, 200, 10, 210);
        hdEdxvsrun[i]->Sumw2();

        for (Int_t j = 0; j < mRunsize; j++) {
            hdEdxvsrun[i]->GetXaxis()->SetBinLabel(j + 1, Form("%d", mRunlist[j]));
        }
    }
}

void TPCPIDQC::InitdEdxbyRunHist() {
  for(Int_t run_value : mRunlist)
  {
    hmapdEdxPionTPCPos_run[run_value] = new TH1F(Form("hmapdEdxPionTPCPos_%d" , run_value),Form("dE/dx TPC_TOF #pi^{+} run:%d",run_value),200,10,210);hmapdEdxPionTPCPos_run[run_value]->Sumw2();
    hmapdEdxPionTPCNeg_run[run_value] = new TH1F(Form("hmapdEdxPionTPCNeg_%d" , run_value),Form("dE/dx TPC_TOF #pi^{-} run:%d",run_value),200,10,210);hmapdEdxPionTPCNeg_run[run_value]->Sumw2();
    hmapdEdxKaonTPCPos_run[run_value] = new TH1F(Form("hmapdEdxKaonTPCPos_%d" , run_value),Form("dE/dx TPC_TOF k^{+} run:%d",run_value),200,10,210);  hmapdEdxKaonTPCPos_run[run_value]->Sumw2();
    hmapdEdxKaonTPCNeg_run[run_value] = new TH1F(Form("hmapdEdxKaonTPCNeg_%d" , run_value),Form("dE/dx TPC_TOF k^{-} run:%d",run_value),200,10,210);  hmapdEdxKaonTPCNeg_run[run_value]->Sumw2();
    hmapdEdxProtTPCPos_run[run_value] = new TH1F(Form("hmapdEdxProtTPCPos_%d" , run_value),Form("dE/dx TPC_TOF p run:%d",run_value),200,10,210);      hmapdEdxProtTPCPos_run[run_value]->Sumw2();
    hmapdEdxProtTPCNeg_run[run_value] = new TH1F(Form("hmapdEdxProtTPCNeg_%d" , run_value),Form("dE/dx TPC_TOF #bar{p} run:%d",run_value),200,10,210);hmapdEdxProtTPCNeg_run[run_value]->Sumw2();
    hmapdEdxElecV0Pos_run[run_value] =  new TH1F(Form("hmapdEdxElecV0Pos_%d"  , run_value),Form("dE/dx V0 e^{+} run:%d",run_value),200,10,210);       hmapdEdxElecV0Pos_run[run_value] ->Sumw2();
    hmapdEdxElecV0Neg_run[run_value] =  new TH1F(Form("hmapdEdxElecV0Neg_%d"  , run_value),Form("dE/dx V0 e^{-} run:%d",run_value),200,10,210);       hmapdEdxElecV0Neg_run[run_value] ->Sumw2();
    hmapdEdxPionV0Pos_run[run_value] =  new TH1F(Form("hmapdEdxPionV0Pos_%d"  , run_value),Form("dE/dx V0 #pi^{+} run:%d",run_value),200,10,210);     hmapdEdxPionV0Pos_run[run_value] ->Sumw2();
    hmapdEdxPionV0Neg_run[run_value] =  new TH1F(Form("hmapdEdxPionV0Neg_%d"  , run_value),Form("dE/dx V0 #pi^{-} run:%d",run_value),200,10,210);     hmapdEdxPionV0Neg_run[run_value] ->Sumw2();
    hmapdEdxProtV0Pos_run[run_value] =  new TH1F(Form("hmapdEdxProtV0Pos_%d"  , run_value),Form("dE/dx V0 p run:%d",run_value),200,10,210);           hmapdEdxProtV0Pos_run[run_value] ->Sumw2();
    hmapdEdxProtV0Neg_run[run_value] =  new TH1F(Form("hmapdEdxProtV0Neg_%d"  , run_value),Form("dE/dx V0 #bar{p} run:%d",run_value),200,10,210);     hmapdEdxProtV0Neg_run[run_value] ->Sumw2();
  }
}

void TPCPIDQC::InitdEdxVsPinHist() {
  for(Int_t i =0; i < 6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx vs Pin TPC_TOF #pi^{+,-}";
    if(i==1) histtitle = "dE/dx vs pin TPC_TOF k^{+,-}";
    if(i==2) histtitle = "dE/dx vs pin TPC_TOF p,#bar{p}";
    if(i==3) histtitle = "dE/dx vs pin V0 e^{+,-}";
    if(i==4) histtitle = "dE/dx vs pin V0 #pi^{+,-}";
    if(i==5) histtitle = "dE/dx vs pin V0 p,#bar{p}";
    hdEdxVsPin[i] = new TH2F(Form("hdEdxvsPin%d",i),histtitle,icNbinX,mProfBins,200,10,210);
    hdEdxVsPin[i]->Sumw2();
  }

  for(Int_t i=0; i<6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx TPC_TOF #pi^{+,-} Pin:";
    if(i==1) histtitle = "dE/dx TPC_TOF k^{+,-} Pin:";
    if(i==2) histtitle = "dE/dx TPC_TOF p,#bar{p} Pin:";
    if(i==3) histtitle = "dE/dx V0 e^{+,-} Pin:";
    if(i==4) histtitle = "dE/dx V0 #pi^{+,-} Pin:";
    if(i==5) histtitle = "dE/dx V0 p,#bar{p} Pin:";
    if(i==1)
    {
      for(Int_t k=0; k<Npbin_Kaon ;k++)
      {
        hdEdxtotal_Pin[i][k] = new TH1F(Form("hdEdxtotal_Pin%d%d",i,k),Form("%s%s",histtitle.Data(),p_Title_Kaon[k].Data()),200,10,210);
        hdEdxtotal_Pin[i][k]->Sumw2();
      }
    }else if(i==0)
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        hdEdxtotal_Pin[i][j] = new TH1F(Form("hdEdxtotal_Pin%d%d",i,j),Form("%s%s",histtitle.Data(),p_Title_Pion[j].Data()),200,10,210);
        hdEdxtotal_Pin[i][j]->Sumw2();
      }
    }else if(i==2)
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        hdEdxtotal_Pin[i][j] = new TH1F(Form("hdEdxtotal_Pin%d%d",i,j),Form("%s%s",histtitle.Data(),p_Title_Prot[j].Data()),200,10,210);
        hdEdxtotal_Pin[i][j]->Sumw2();
      }
    }else{
      for(Int_t j=0; j<Npbin ;j++)
      {
        hdEdxtotal_Pin[i][j] = new TH1F(Form("hdEdxtotal_Pin%d%d",i,j),Form("%s%s",histtitle.Data(),p_Title[j].Data()),200,10,210);
        hdEdxtotal_Pin[i][j]->Sumw2();
      }
    }
  }
}

void TPCPIDQC::InitdEdxVsBGaHist() {
  for(Int_t i =0; i < 6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx vs BGa TPC_TOF #pi^{+,-}";
    if(i==1) histtitle = "dE/dx vs BGa TPC_TOF k^{+,-}";
    if(i==2) histtitle = "dE/dx vs BGa TPC_TOF p,#bar{p}";
    if(i==3) histtitle = "dE/dx vs BGa V0 e^{+,-}";
    if(i==4) histtitle = "dE/dx vs BGa V0 #pi^{+,-}";
    if(i==5) histtitle = "dE/dx vs BGa V0 p,#bar{p}";
    if(i==1)
    {
    hdEdxVsBGa[i] = new TH2F(Form("hdEdxvsBGa%d",i),histtitle,30,0,3,1110,0,1110);
    hdEdxVsBGa[i]->Sumw2();
    }else{
    hdEdxVsBGa[i] = new TH2F(Form("hdEdxvsBGa%d", i), histtitle, 100, bg_binning[i][0], bg_binning[i][Npbin], 1110, 0, 1110);
    hdEdxVsBGa[i]->Sumw2();
    }
  }

  for(Int_t i=0; i<6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx TPC_TOF #pi^{+,-} betagamma:";
    if(i==1) histtitle = "dE/dx TPC_TOF k^{+,-} betagamma:";
    if(i==2) histtitle = "dE/dx TPC_TOF p,#bar{p} betagamma:";
    if(i==3) histtitle = "dE/dx V0 e^{+,-} betagamma:";
    if(i==4) histtitle = "dE/dx V0 #pi^{+,-} betagamma:";
    if(i==5) histtitle = "dE/dx V0 p,#bar{p} betagamma:";
    if(i==1)
    {
      for(Int_t k=0; k<Npbin_Kaon ;k++)
      {
        hdEdxtotal_BGa[i][k] = new TH1F(Form("hdEdxtotal_BGa%d%d",i,k),Form("%s%s",histtitle.Data(),bg_Title_Kaon[k].Data()),200,10,210);
        hdEdxtotal_BGa[i][k]->Sumw2();
      }
    }else if(i==2)
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        hdEdxtotal_BGa[i][j] = new TH1F(Form("hdEdxtotal_BGa%d%d",i,j),Form("%s%s",histtitle.Data(),bg_Title[i][j].Data()),200,10,210);
        hdEdxtotal_BGa[i][j]->Sumw2();
      }
    }else{
      for(Int_t j=0; j<Npbin ;j++)
      {
        hdEdxtotal_BGa[i][j] = new TH1F(Form("hdEdxtotal_BGa%d%d",i,j),Form("%s%s",histtitle.Data(),bg_Title[i][j].Data()),200,10,210);
        hdEdxtotal_BGa[i][j]->Sumw2();
      }
    }
  }
}

void TPCPIDQC::InitdEdxVsPinByRunHist() {
  for(Int_t run_value : mRunlist)
  {
    hmapdEdxVsPinPionTPC_run[run_value] = new TH2F(Form("hmapdEdxvsPinPionTPC_%d" , run_value),Form("dE/dx vs Pin TPC #pi^{+,-} run:%d",run_value),icNbinX,mProfBins,200,10,210);hmapdEdxVsPinPionTPC_run[run_value]->Sumw2();
    hmapdEdxVsPinPionV0_run[run_value] =  new TH2F(Form("hmapdEdxvsPinPionV0_%d" , run_value),Form("dE/dx vs Pin V0 #pi^{+,-} run:%d",run_value),icNbinX,mProfBins,200,10,210);  hmapdEdxVsPinPionV0_run[run_value] ->Sumw2();
    hmapdEdxVsPinProtTPC_run[run_value] = new TH2F(Form("hmapdEdxvsPinProtTPC_%d" , run_value),Form("dE/dx vs Pin TPC p,#bar{p} run:%d",run_value),icNbinX,mProfBins,200,10,210);hmapdEdxVsPinProtTPC_run[run_value]->Sumw2();
    hmapdEdxVsPinProtV0_run[run_value] =  new TH2F(Form("hmapdEdxvsPinProtV0_%d" , run_value),Form("dE/dx vs Pin V0 p,#bar{p} run:%d",run_value),icNbinX,mProfBins,200,10,210);  hmapdEdxVsPinProtV0_run[run_value] ->Sumw2();
    hmapdEdxVsPinElecV0_run[run_value] =  new TH2F(Form("hmapdEdxvsPinElecV0_%d" , run_value),Form("dE/dx vs Pin V0 e^{+,-} run:%d",run_value),icNbinX,mProfBins,200,10,210);    hmapdEdxVsPinElecV0_run[run_value] ->Sumw2();
    hmapdEdxVsPinKaonTPC_run[run_value] = new TH2F(Form("hmapdEdxvsPinKaonTPC_%d" , run_value),Form("dE/dx vs Pin TPC e^{+,-} run:%d",run_value),icNbinX,mProfBins,200,10,210);  hmapdEdxVsPinKaonTPC_run[run_value]->Sumw2();
  }
}

void TPCPIDQC::InitdEdxVsEtaHist() {
  for(Int_t i =0; i < 6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx vs Eta TPC_TOF #pi^{+,-}";
    if(i==1) histtitle = "dE/dx vs Eta TPC_TOF k^{+,-}";
    if(i==2) histtitle = "dE/dx vs Eta TPC_TOF p,#bar{p}";
    if(i==3) histtitle = "dE/dx vs Eta V0 e^{+,-}";
    if(i==4) histtitle = "dE/dx vs Eta V0 #pi^{+,-}";
    if(i==5) histtitle = "dE/dx vs Eta V0 p,#bar{p}";
    hdEdxVsEta[i] = new TH2F(Form("hdEdxvsEta%d",i),histtitle,50,-1,1,200,10,210);
    hdEdxVsEta[i]->Sumw2();
  }

  for(Int_t i=0; i<6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx TPC_TOF #pi^{+,-} Eta:";
    if(i==1) histtitle = "dE/dx TPC_TOF k^{+,-} Eta:";
    if(i==2) histtitle = "dE/dx TPC_TOF p,#bar{p} Eta:";
    if(i==3) histtitle = "dE/dx V0 e^{+,-} Eta:";
    if(i==4) histtitle = "dE/dx V0 #pi^{+,-} Eta:";
    if(i==5) histtitle = "dE/dx V0 p,#bar{p} Eta:";
    for(Int_t j=0; j<Netabin ;j++)
    {
      hdEdxtotal_Eta[i][j] = new TH1F(Form("hdEdxtotal_Eta%d%d",i,j),Form("%s%s",histtitle.Data(),eta_Title[j].Data()),200,10,210);
      hdEdxtotal_Eta[i][j]->Sumw2();
    }
  }
}

void TPCPIDQC::InitdEdxVsEtaByRunHist() {
  for(Int_t run_value : mRunlist)
  {
    hmapdEdxVsEtaPionTPC_run[run_value] = new TH2F(Form("hmapdEdxvsEtaPionTPC_%d" ,run_value), Form("dE/dx vs Eta TPC #pi^{+,-} run:%d", run_value), 50,-1, 1, 200, 10, 210);hmapdEdxVsEtaPionTPC_run[run_value]->Sumw2();
    hmapdEdxVsEtaPionV0_run[run_value] =  new TH2F(Form("hmapdEdxvsEtaPionV0_%d" ,run_value),Form("dE/dx vs Eta V0 #pi^{+,-} run:%d",run_value),50,-1,1,200,10,210);         hmapdEdxVsEtaPionV0_run[run_value] ->Sumw2();
    hmapdEdxVsEtaProtTPC_run[run_value] = new TH2F(Form("hmapdEdxvsEtaProtTPC_%d" ,run_value),Form("dE/dx vs Eta TPC p,#bar{p} run:%d",run_value),50,-1,1,200,10,210);       hmapdEdxVsEtaProtTPC_run[run_value]->Sumw2();
    hmapdEdxVsEtaProtV0_run[run_value] =  new TH2F(Form("hmapdEdxvsEtaProtV0_%d" ,run_value),Form("dE/dx vs Eta V0 p,#bar{p} run:%d",run_value),50,-1,1,200,10,210);         hmapdEdxVsEtaProtV0_run[run_value] ->Sumw2();
    hmapdEdxVsEtaElecV0_run[run_value] =  new TH2F(Form("hmapdEdxvsEtaElecV0_%d" ,run_value),Form("dE/dx vs Eta V0 e^{+,-} run:%d",run_value),50,-1,1,200,10,210);           hmapdEdxVsEtaElecV0_run[run_value] ->Sumw2();
    hmapdEdxVsEtaKaonTPC_run[run_value] = new TH2F(Form("hmapdEdxvsEtaKaonTPC_%d" ,run_value),Form("dE/dx vs Eta TPC k^{+,-} run:%d",run_value),50,-1,1,200,10,210);         hmapdEdxVsEtaKaonTPC_run[run_value]->Sumw2();

  }
}

void TPCPIDQC::InitdEdxVsNclsHist() {
  for(Int_t i =0; i < 6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx vs Ncls TPC_TOF #pi^{+,-}";
    if(i==1) histtitle = "dE/dx vs Ncls TPC_TOF k^{+,-}";
    if(i==2) histtitle = "dE/dx vs Ncls TPC_TOF p,#bar{p}";
    if(i==3) histtitle = "dE/dx vs Ncls V0 e^{+,-}";
    if(i==4) histtitle = "dE/dx vs Ncls V0 #pi^{+,-}";
    if(i==5) histtitle = "dE/dx vs Ncls V0 p,#bar{p}";
    hdEdxVsNcls[i] = new TH2F(Form("hdEdxvsNcls%d",i),histtitle,80,0,160,200,10,210);
    hdEdxVsNcls[i]->Sumw2();
  }

  for(Int_t i=0; i<6; i++)
  {
    TString histtitle;
    if(i==0) histtitle = "dE/dx TPC_TOF #pi^{+,-} Ncls:";
    if(i==1) histtitle = "dE/dx TPC_TOF k^{+,-} Ncls:";
    if(i==2) histtitle = "dE/dx TPC_TOF p,#bar{p} Ncls:";
    if(i==3) histtitle = "dE/dx V0 e^{+,-} Ncls:";
    if(i==4) histtitle = "dE/dx V0 #pi^{+,-} Ncls:";
    if(i==5) histtitle = "dE/dx V0 p,#bar{p} Ncls:";
    for(Int_t j=0; j<Nnclsbin ;j++)
    {
      hdEdxtotal_Ncls[i][j] = new TH1F(Form("hdEdxtotal_Ncls%d%d",i,j),Form("%s%s",histtitle.Data(),ncls_Title[j].Data()),200,10,210);
      hdEdxtotal_Ncls[i][j]->Sumw2();
    }
  }
}

void TPCPIDQC::InitdEdxVsNclsByRunHist() {
  for(Int_t run_value : mRunlist)
  {
    hmapdEdxVsNclsPionTPC_run[run_value] = new TH2F(Form("hmapdEdxvsNclsPionTPC_%d" ,run_value),Form("dE/dx vs Ncls TPC #pi^{+,-} run:%d",run_value),80,0,160,200,10,210);hmapdEdxVsNclsPionTPC_run[run_value]->Sumw2();
    hmapdEdxVsNclsPionV0_run[run_value] =  new TH2F(Form("hmapdEdxvsNclsPionV0_%d" ,run_value),Form("dE/dx vs Ncls V0 #pi^{+,-} run:%d",run_value),80,0,160,200,10,210);  hmapdEdxVsNclsPionV0_run[run_value] ->Sumw2();
    hmapdEdxVsNclsProtTPC_run[run_value] = new TH2F(Form("hmapdEdxvsNclsProtTPC_%d" ,run_value),Form("dE/dx vs Ncls TPC p,#bar{p} run:%d",run_value),80,0,160,200,10,210);hmapdEdxVsNclsProtTPC_run[run_value]->Sumw2();
    hmapdEdxVsNclsProtV0_run[run_value] =  new TH2F(Form("hmapdEdxvsNclsProtV0_%d" ,run_value),Form("dE/dx vs Ncls V0 p,#bar{p} run:%d",run_value),80,0,160,200,10,210);  hmapdEdxVsNclsProtV0_run[run_value] ->Sumw2();
    hmapdEdxVsNclsElecV0_run[run_value] =  new TH2F(Form("hmapdEdxvsNclsElecV0_%d" ,run_value),Form("dE/dx vs Ncls V0 e^{+,-} run:%d",run_value),80,0,160,200,10,210);    hmapdEdxVsNclsElecV0_run[run_value] ->Sumw2();
    hmapdEdxVsNclsKaonTPC_run[run_value] = new TH2F(Form("hmapdEdxvsNclsKaonTPC_%d" ,run_value),Form("dE/dx vs Ncls TPC k^{+,-} run:%d",run_value),80,0,160,200,10,210);  hmapdEdxVsNclsKaonTPC_run[run_value]->Sumw2();
  }
}

void TPCPIDQC::InitHist() {
    InitdEdxVsRunHist();
    InitdEdxbyRunHist();
    InitdEdxVsPinHist();
    InitdEdxVsBGaHist();
    InitdEdxVsPinByRunHist();
    InitdEdxVsEtaHist();
    InitdEdxVsEtaByRunHist();
    InitdEdxVsNclsHist();
    InitdEdxVsNclsByRunHist();
}

int TPCPIDQC::getBinForPin(Float_t fTPCInnerMom) {
    if (fTPCInnerMom < p_binning[0] || fTPCInnerMom >= p_binning[Npbin]) return -1;
    for (int i = 0; i < Npbin; i++) {
        if (fTPCInnerMom >= p_binning[i] && fTPCInnerMom < p_binning[i + 1]) {
            return i;
        }
    }
    return -1;
}

int TPCPIDQC::getBinForKaon(Float_t fTPCInnerMom) {
    if (fTPCInnerMom < p_binning_Kaon[0] || fTPCInnerMom >= p_binning_Kaon[Npbin_Kaon]) return -1;
    for (int i = 0; i < Npbin_Kaon; i++) {
        if (fTPCInnerMom >= p_binning_Kaon[i] && fTPCInnerMom < p_binning_Kaon[i + 1]) {
            return i;
        }
    }
    return -1;
}

int TPCPIDQC::getBinForPion(Float_t fTPCInnerMom) {
    if (fTPCInnerMom < p_binning_Pion[0] || fTPCInnerMom >= p_binning_Pion[Npbin]) return -1;
    for (int i = 0; i < Npbin; i++) {
        if (fTPCInnerMom >= p_binning_Pion[i] && fTPCInnerMom < p_binning_Pion[i + 1]) {
            return i;
        }
    }
    return -1;
}

int TPCPIDQC::getBinForProt(Float_t fTPCInnerMom) {
    if (fTPCInnerMom < p_binning_Prot[0] || fTPCInnerMom >= p_binning_Prot[Npbin]) return -1;
    for (int i = 0; i < Npbin; i++) {
        if (fTPCInnerMom >= p_binning_Prot[i] && fTPCInnerMom < p_binning_Prot[i + 1]) {
            return i;
        }
    }
    return -1;
}

int TPCPIDQC::getBinForBGa(Float_t fBetaGamma, int N) {
  if (fBetaGamma < bg_binning[N][0] || fBetaGamma >= bg_binning[N][Npbin]) return -1;
  for (int i = 0; i < Npbin; i++) {
      if (fBetaGamma >= bg_binning[N][i] && fBetaGamma < bg_binning[N][i + 1]) {
          return i;
      }
  }
  return -1;
}

int TPCPIDQC::getBGaBinForKaon(Float_t fBetaGamma) {
  if (fBetaGamma < bg_binning_Kaon[0] || fBetaGamma >= bg_binning_Kaon[Npbin_Kaon]) return -1;
  for (int i = 0; i < Npbin_Kaon; i++) {
      if (fBetaGamma >= bg_binning_Kaon[i] && fBetaGamma < bg_binning_Kaon[i + 1]) {
          return i;
      }
  }
  return -1;
}

int TPCPIDQC::getBinForEta(Float_t fEta) {
    if (fEta < eta_binning[0] || fEta >= eta_binning[Netabin]) return -1;
    for (int i = 0; i < Netabin; i++) {
        if (fEta >= eta_binning[i] && fEta < eta_binning[i + 1]) {
            return i;
        }
    }
    return -1;
}

int TPCPIDQC::getBinForNcls(Float_t ncls) {
    if (ncls < ncls_binning[0] || ncls >= ncls_binning[Nnclsbin]) return -1;
    for (int i = 0; i < Nnclsbin; i++) {
        if (ncls >= ncls_binning[i] && ncls < ncls_binning[i + 1]) {
            return i;
        }
    }
    return -1;
}

void TPCPIDQC::fillTPCHist(Float_t ncls, int binX, int binx_Pin, int binx_Pin_Kaon, int binx_Eta, int binx_Ncls) {
if (fabs(mIpid) == 2) { // Pion (pid == 2)
    if (mCh > 0) {
        hdEdxvsrun[0]->Fill(binX,fTPCSignal);
        hmapdEdxPionTPCPos_run[fRunNumber]->Fill(fTPCSignal);
        //cout<<"binX"<<binX<<endl;
        //cout<<"fTPCSignal"<<fTPCSignal<<endl;
    } else {
        hdEdxvsrun[1]->Fill(binX,fTPCSignal);
        hmapdEdxPionTPCNeg_run[fRunNumber]->Fill(fTPCSignal);
    }
    hdEdxVsPin[0]->Fill(fTPCInnerMom, fTPCSignal);
    hdEdxVsBGa[0]->Fill(fBetaGamma, fTPCSignal);
    hdEdxVsEta[0]->Fill(fEta, fTPCSignal);
    hdEdxVsNcls[0]->Fill(ncls, fTPCSignal);
    hmapdEdxVsPinPionTPC_run[fRunNumber]->Fill(fTPCInnerMom, fTPCSignal);
    hmapdEdxVsEtaPionTPC_run[fRunNumber]->Fill(fEta, fTPCSignal);
    hmapdEdxVsNclsPionTPC_run[fRunNumber]->Fill(ncls, fTPCSignal);
    int binx_Pin_Pion = getBinForPion(fTPCInnerMom);
    if (binx_Pin_Pion != -1) hdEdxtotal_Pin[0][binx_Pin_Pion]->Fill(fTPCSignal);
    int binx_BGa = getBinForBGa(fBetaGamma,0);
    if (binx_BGa != -1) hdEdxtotal_BGa[0][binx_BGa]->Fill(fTPCSignal);
    if (binx_Eta != -1) hdEdxtotal_Eta[0][binx_Eta]->Fill(fTPCSignal);
    if (binx_Ncls != -1) hdEdxtotal_Ncls[0][binx_Ncls]->Fill(fTPCSignal);
}
else if (fabs(mIpid) == 3) { // Kaon (pid == 3)
    if (mCh > 0) {
        hdEdxvsrun[2]->Fill(binX,fTPCSignal);
        hmapdEdxKaonTPCPos_run[fRunNumber]->Fill(fTPCSignal);
    } else {
        hdEdxvsrun[3]->Fill(binX,fTPCSignal);
        hmapdEdxKaonTPCNeg_run[fRunNumber]->Fill(fTPCSignal);
    }
    hdEdxVsPin[1]->Fill(fTPCInnerMom, fTPCSignal);
    hdEdxVsBGa[1]->Fill(fBetaGamma, fTPCSignal);
    hdEdxVsEta[1]->Fill(fEta, fTPCSignal);
    hdEdxVsNcls[1]->Fill(ncls, fTPCSignal);
    hmapdEdxVsPinKaonTPC_run[fRunNumber]->Fill(fTPCInnerMom, fTPCSignal);
    hmapdEdxVsEtaKaonTPC_run[fRunNumber]->Fill(fEta, fTPCSignal);
    hmapdEdxVsNclsKaonTPC_run[fRunNumber]->Fill(ncls, fTPCSignal);
    if (binx_Pin_Kaon != -1) hdEdxtotal_Pin[1][binx_Pin_Kaon]->Fill(fTPCSignal);
    int binx_BGa_Kaon = getBGaBinForKaon(fBetaGamma);
    if (binx_BGa_Kaon != -1) hdEdxtotal_BGa[1][binx_BGa_Kaon]->Fill(fTPCSignal);
    if (binx_Eta != -1) hdEdxtotal_Eta[1][binx_Eta]->Fill(fTPCSignal);
    if (binx_Ncls != -1) hdEdxtotal_Ncls[1][binx_Ncls]->Fill(fTPCSignal);
}
else if (fabs(mIpid) == 4) { // Proton (pid == 4)
    if (mCh > 0) {
        hdEdxvsrun[4]->Fill(binX,fTPCSignal);
        hmapdEdxProtTPCPos_run[fRunNumber]->Fill(fTPCSignal);
    } else {
        hdEdxvsrun[5]->Fill(binX,fTPCSignal);
        hmapdEdxProtTPCNeg_run[fRunNumber]->Fill(fTPCSignal);
    }

    hdEdxVsPin[2]->Fill(fTPCInnerMom, fTPCSignal);
    hdEdxVsBGa[2]->Fill(fBetaGamma, fTPCSignal);
    hdEdxVsEta[2]->Fill(fEta, fTPCSignal);
    hdEdxVsNcls[2]->Fill(ncls, fTPCSignal);
    hmapdEdxVsPinProtTPC_run[fRunNumber]->Fill(fTPCInnerMom, fTPCSignal);
    hmapdEdxVsEtaProtTPC_run[fRunNumber]->Fill(fEta, fTPCSignal);
    hmapdEdxVsNclsProtTPC_run[fRunNumber]->Fill(ncls, fTPCSignal);
    int binx_Pin_Prot = getBinForProt(fTPCInnerMom);
    if (binx_Pin_Prot != -1) hdEdxtotal_Pin[2][binx_Pin_Prot]->Fill(fTPCSignal);
    int binx_BGa = getBinForBGa(fBetaGamma,2);
    if (binx_BGa != -1) hdEdxtotal_BGa[2][binx_BGa]->Fill(fTPCSignal);
    if (binx_Eta != -1) hdEdxtotal_Eta[2][binx_Eta]->Fill(fTPCSignal);
    if (binx_Ncls != -1) hdEdxtotal_Ncls[2][binx_Ncls]->Fill(fTPCSignal);
}
}

void TPCPIDQC::fillV0Hist(Float_t ncls, int binX, int binx_Pin, int binx_Eta, int binx_Ncls) {
        if(fabs(mIpid)==0)
        {
        if (mCh > 0) {
           hdEdxvsrun[6]->Fill(binX,fTPCSignal);
           hmapdEdxElecV0Pos_run[fRunNumber]->Fill(fTPCSignal);
        } else {
           hdEdxvsrun[7]->Fill(binX,fTPCSignal);
           hmapdEdxElecV0Neg_run[fRunNumber]->Fill(fTPCSignal);
        }
          hdEdxVsPin[3]->Fill(fTPCInnerMom,fTPCSignal);
          hdEdxVsBGa[3]->Fill(fBetaGamma, fTPCSignal);
          hdEdxVsEta[3]->Fill(fEta,fTPCSignal);
          hdEdxVsNcls[3]->Fill(ncls,fTPCSignal);
          hmapdEdxVsPinElecV0_run[fRunNumber]->Fill(fTPCInnerMom,fTPCSignal);
          hmapdEdxVsEtaElecV0_run[fRunNumber]->Fill(fEta,fTPCSignal);
          hmapdEdxVsNclsElecV0_run[fRunNumber]->Fill(ncls,fTPCSignal);
          if(!(binx_Pin == -1))hdEdxtotal_Pin[3][binx_Pin]->Fill(fTPCSignal);
          int binx_BGa = getBinForBGa(fBetaGamma,3);
          if(!(binx_BGa == -1))hdEdxtotal_BGa[3][binx_BGa]->Fill(fTPCSignal);
          if(!(binx_Eta == -1))hdEdxtotal_Eta[3][binx_Eta]->Fill(fTPCSignal);
          if(!(binx_Ncls == -1))hdEdxtotal_Ncls[3][binx_Ncls]->Fill(fTPCSignal);
        }
        if(fabs(mIpid)==2)
        {
        if (mCh > 0) {
           hdEdxvsrun[8]->Fill(binX,fTPCSignal);
           hmapdEdxPionV0Pos_run[fRunNumber]->Fill(fTPCSignal);
        } else {
           hdEdxvsrun[9]->Fill(binX,fTPCSignal);
           hmapdEdxPionV0Neg_run[fRunNumber]->Fill(fTPCSignal);
        }
          hdEdxVsPin[4]->Fill(fTPCInnerMom,fTPCSignal);
          hdEdxVsBGa[4]->Fill(fBetaGamma, fTPCSignal);
          hdEdxVsEta[4]->Fill(fEta,fTPCSignal);
          hdEdxVsNcls[4]->Fill(ncls,fTPCSignal);
          hmapdEdxVsPinPionV0_run[fRunNumber]->Fill(fTPCInnerMom,fTPCSignal);
          hmapdEdxVsEtaPionV0_run[fRunNumber]->Fill(fEta,fTPCSignal);
          hmapdEdxVsNclsPionV0_run[fRunNumber]->Fill(ncls,fTPCSignal);
          if(!(binx_Pin == -1))hdEdxtotal_Pin[4][binx_Pin]->Fill(fTPCSignal);
          int binx_BGa = getBinForBGa(fBetaGamma,4);
          if(!(binx_BGa == -1))hdEdxtotal_BGa[4][binx_BGa]->Fill(fTPCSignal);
          if(!(binx_Eta == -1))hdEdxtotal_Eta[4][binx_Eta]->Fill(fTPCSignal);
          if(!(binx_Ncls == -1))hdEdxtotal_Ncls[4][binx_Ncls]->Fill(fTPCSignal);
        }
        if(fabs(mIpid)==4)
        {
        if (mCh > 0) {
           hdEdxvsrun[10]->Fill(binX,fTPCSignal);
           hmapdEdxProtV0Pos_run[fRunNumber]->Fill(fTPCSignal);
        } else {
           hdEdxvsrun[11]->Fill(binX,fTPCSignal);
           hmapdEdxProtV0Neg_run[fRunNumber]->Fill(fTPCSignal);
        }
          hdEdxVsPin[5]->Fill(fTPCInnerMom,fTPCSignal);
          hdEdxVsBGa[5]->Fill(fBetaGamma, fTPCSignal);
          hdEdxVsEta[5]->Fill(fEta,fTPCSignal);
          hdEdxVsNcls[5]->Fill(ncls,fTPCSignal);
          hmapdEdxVsPinProtV0_run[fRunNumber]->Fill(fTPCInnerMom,fTPCSignal);
          hmapdEdxVsEtaProtV0_run[fRunNumber]->Fill(fEta,fTPCSignal);
          hmapdEdxVsNclsProtV0_run[fRunNumber]->Fill(ncls,fTPCSignal);
          if(!(binx_Pin == -1))hdEdxtotal_Pin[5][binx_Pin]->Fill(fTPCSignal);
          int binx_BGa = getBinForBGa(fBetaGamma,5);
          if(!(binx_BGa == -1))hdEdxtotal_BGa[5][binx_BGa]->Fill(fTPCSignal);
          if(!(binx_Eta == -1))hdEdxtotal_Eta[5][binx_Eta]->Fill(fTPCSignal);
          if(!(binx_Ncls == -1))hdEdxtotal_Ncls[5][binx_Ncls]->Fill(fTPCSignal);
        }
}

void TPCPIDQC::SetTreeFillHist(TKey* key) {
    /*
    TClass *cl = gROOT->GetClass(key->GetClassName());
    if (!cl->InheritsFrom("TDirectoryFile")) return;
    TString dirName = (TString ) key->GetName();
    cout<<"dirName.Data()"<<dirName.Data()<<endl;
    */
    TTree *treeTPC=NULL;
    TTree *treeV0=NULL;
    /*
    TDirectory *dir = (TDirectory*)mInputData->Get(Form("%s:/%s",mInputData->GetName(),dirName.Data()));
    dir->GetObject("O2tpctofv0Tree",treeTPC);
    */
    treeTPC = (TTree*)mInputData->Get(key->GetName());
    if (treeTPC)
    {
      fTreeChain = treeTPC;
      fTreeChain->SetMakeClass(1);
      fTreeChain->SetBranchAddress("fEta", &fEta, &b_fEta);
      fTreeChain->SetBranchAddress("fOriNSigTPC", &fNSigTPC, &b_fNSigTPC);
      fTreeChain->SetBranchAddress("fNSigTOF", &fNSigTOF, &b_fNSigTOF);
      fTreeChain->SetBranchAddress("fPidIndex", &fPidIndex, &b_fPidIndex);
      fTreeChain->SetBranchAddress("fBetaGamma", &fBetaGamma, &b_fBetaGamma);
      fTreeChain->SetBranchAddress("fTPCSignal", &fTPCSignal, &b_fTPCSignal);
      fTreeChain->SetBranchAddress("fSigned1Pt", &fSigned1Pt, &b_fSigned1Pt);
      fTreeChain->SetBranchAddress("fRunNumber", &fRunNumber, &b_fRunNumber);
      fTreeChain->SetBranchAddress("fTPCInnerParam", &fTPCInnerMom, &b_fTPCInnerParam);
      fTreeChain->SetBranchAddress("fOriInvDeDxExpTPC", &fInvDeDxExpTPC, &b_fInvDeDxExpTPC);
      fTreeChain->SetBranchAddress("fNormNClustersTPC", &fNormNClustersTPC, &b_fNormNClustersTPC);
      fTreeChain->SetBranchAddress("fisV0", &fisV0, &b_fisV0);
      Long64_t mNtrk = fTreeChain->GetEntries();
      //cout<<"Reading directory: "<<dirName.Data()<<" No. of total tracks: "<<mNtrk<<endl;
      cout<<" No. of total tracks: "<<mNtrk<<endl;
      for(Int_t i = 0; i < mNtrk; i++)
      {
        fTreeChain->GetEntry(i);
        if(!(target_runlist.size()==0))
        {
          auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
          if (it == target_runlist.end()) continue;
        }

        //check if TPC
        if(Int_t(fisV0)!=0) continue;

        Float_t ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
        auto it = std::find(mRunlist.begin(),mRunlist.end(),fRunNumber);
        int binX = (it != mRunlist.end()) ? std::distance(mRunlist.begin(), it) : -1;
        int binx_Pin = getBinForPin(fTPCInnerMom);
        int binx_Pin_Kaon = getBinForKaon(fTPCInnerMom);
        int binx_Eta = getBinForEta(fEta);
        int binx_Ncls = getBinForNcls(ncls);
        mIpid = unsigned(fPidIndex);
        mCh = (fSigned1Pt > 0) ? 1 : -1;

        fillTPCHist(ncls, binX, binx_Pin, binx_Pin_Kaon, binx_Eta, binx_Ncls);
        mTotTrk++;
      }
      std::cout << "Integral = " << hdEdxVsPin[1]->Integral() << std::endl;
      int binx = hdEdxVsPin[1]->GetXaxis()->FindBin(0.5);
      int biny = hdEdxVsPin[1]->GetYaxis()->FindBin(60);
      std::cout << "Bin content at (0.5, 60): " << hdEdxVsPin[1]->GetBinContent(binx, biny) << std::endl;
    }
    //dir->GetObject("O2tpctofv0Tree",treeV0);
    treeV0 = (TTree*)mInputData->Get(key->GetName());
    if(treeV0)
    {
      fTreeChain = treeV0;
      fTreeChain->SetMakeClass(1);
      fTreeChain->SetBranchAddress("fEta", &fEta, &b_fEta);
      fTreeChain->SetBranchAddress("fOriNSigTPC", &fNSigTPC, &b_fNSigTPC);
      fTreeChain->SetBranchAddress("fNSigTOF", &fNSigTOF, &b_fNSigTOF);
      fTreeChain->SetBranchAddress("fPidIndex", &fPidIndex, &b_fPidIndex);
      fTreeChain->SetBranchAddress("fBetaGamma", &fBetaGamma, &b_fBetaGamma);
      fTreeChain->SetBranchAddress("fTPCSignal", &fTPCSignal, &b_fTPCSignal);
      fTreeChain->SetBranchAddress("fSigned1Pt", &fSigned1Pt, &b_fSigned1Pt);
      fTreeChain->SetBranchAddress("fRunNumber", &fRunNumber, &b_fRunNumber);
      fTreeChain->SetBranchAddress("fTPCInnerParam", &fTPCInnerMom, &b_fTPCInnerParam);
      fTreeChain->SetBranchAddress("fOriInvDeDxExpTPC", &fInvDeDxExpTPC, &b_fInvDeDxExpTPC);
      fTreeChain->SetBranchAddress("fNormNClustersTPC", &fNormNClustersTPC, &b_fNormNClustersTPC);
      fTreeChain->SetBranchAddress("fisV0", &fisV0, &b_fisV0);
      Long64_t mNtrk = fTreeChain->GetEntries();
      //cout<<"Reading directory: "<<dirName.Data()<<" No. of total tracks: "<<mNtrk<<endl;
      cout<<" No. of total tracks: "<<mNtrk<<endl;
      for(Int_t i = 0; i < mNtrk; i++)
      {
        fTreeChain->GetEntry(i);
        if(!(target_runlist.size()==0))
        {
          auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
          if (it == target_runlist.end()) continue;
        }

        //check if V0
        if(Int_t(fisV0)!=1) continue;

        Float_t ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
        auto it = std::find(mRunlist.begin(),mRunlist.end(),fRunNumber);
        int binX = (it != mRunlist.end()) ? std::distance(mRunlist.begin(), it) : -1;
        int binx_Pin = getBinForPin(fTPCInnerMom);
        int binx_Eta = getBinForEta(fEta);
        int binx_Ncls = getBinForNcls(ncls);
        mIpid = unsigned(fPidIndex);
        mCh = (fSigned1Pt > 0) ? 1 : -1;

        fillV0Hist(ncls, binX, binx_Pin, binx_Eta, binx_Ncls);
        mV0Trk++;
      }
    }
}

void TPCPIDQC::PlotdEdxVsTotalRuns(){
  DrawComparison_mean_sigma(hdEdxvsrun[0],hdEdxvsrun[1],"Pion_TPC_Run",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean_sigma(hdEdxvsrun[2],hdEdxvsrun[3],"Kaon_TPC_Run",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean_sigma(hdEdxvsrun[4],hdEdxvsrun[5],"Prot_TPC_Run",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean_sigma(hdEdxvsrun[6],hdEdxvsrun[7],"Elec_V0 _Run",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean_sigma(hdEdxvsrun[8],hdEdxvsrun[9],"Pion_V0 _Run",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean_sigma(hdEdxvsrun[10],hdEdxvsrun[11],"Prot_V0 _Run",mDataSet.Data(),mPrint);
  mXpos+=100;
}

void TPCPIDQC::PlotdEdxByRunFit(){
/*TCanvas *c1 = new TCanvas("c1", "c1", 800, 600);
c1->cd();
TH1D* proj_hist = hdEdxvsrun[10]->ProjectionY(Form("proj_hist_%d", 1), 1, 1);
std::cout << "Integral = " << proj_hist->Integral() << std::endl;
proj_hist->SetLineColor(kRed);
hmapdEdxProtV0Pos_run[550412]->SetLineColor(kBlue);
hmapdEdxProtV0Pos_run[550412]->SetLineWidth(3);
double max1 = proj_hist->GetMaximum();
double max2 = hmapdEdxProtV0Pos_run[550412]->GetMaximum();
hmapdEdxProtV0Pos_run[550412]->SetMaximum(1.2 * std::max(max1, max2));
hmapdEdxProtV0Pos_run[550412]->Draw("HIST");
proj_hist->Draw("HIST SAME");

TLegend* leg = new TLegend(0.6,0.7,0.88,0.88);
leg->AddEntry(proj_hist, "Projection", "l");
leg->AddEntry(hmapdEdxProtV0Pos_run[550412], "Reference", "l");
leg->Draw();

TString saving_path = Form("./figurePlots/%s/puritycheck/", mDataSet.Data());
saving_path = create_folder(saving_path);
c1->Update();
c1->SaveAs(Form("%s/c1.pdf", saving_path.Data()));

std::cout << "Integral = " << proj_hist->Integral() << ", Mean = " << proj_hist->GetMean() << ", RMS = " << proj_hist->GetRMS() << std::endl;
std::cout << "Integral = " << hmapdEdxProtV0Pos_run[550412]->Integral() << ", Mean = " << hmapdEdxProtV0Pos_run[550412]->GetMean() << ", RMS = " << hmapdEdxProtV0Pos_run[550412]->GetRMS() << std::endl;*/

  mYpos+=100;
  mXpos=50;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxPionTPCPos_run[run_value],"PionTPCPos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=70;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxPionTPCNeg_run[run_value],"PionTPCNeg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=90;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxKaonTPCPos_run[run_value],"KaonTPCPos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=110;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxKaonTPCNeg_run[run_value],"KaonTPCNeg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=130;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxProtTPCPos_run[run_value],"ProtTPCPos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=150;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxProtTPCNeg_run[run_value],"ProtTPCNeg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=170;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxElecV0Pos_run[run_value],"ElecV0Pos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=190;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxElecV0Neg_run[run_value],"ElecV0Neg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=210;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxPionV0Pos_run[run_value],"PionV0Pos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=230;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxPionV0Neg_run[run_value],"PionV0Neg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=250;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxProtV0Pos_run[run_value],"ProtV0Pos",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=20;
  mXpos=270;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run: %d",run_value);
    TString Intervalsavingname = Form("Run_%d",run_value);
    Draw_1_Gaussfit(hmapdEdxProtV0Neg_run[run_value],"ProtV0Neg",Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
}

void TPCPIDQC::PlotdEdxVsPinEtaNclTotal() {
  mYpos+=100;
  mXpos=50;
  DrawComparison_mean(hdEdxVsPin[0],hdEdxVsPin[1],hdEdxVsPin[2],"Pion_Kaon_Prot_TPC_Pin","Run_total",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean(hdEdxVsPin[3],hdEdxVsPin[4],hdEdxVsPin[5],"Elec_Pion_Prot_V0 _Pin","Run_total",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean(hdEdxVsEta[0],hdEdxVsEta[1],hdEdxVsEta[2],"Pion_Kaon_Prot_TPC_Eta","Run_total",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean(hdEdxVsEta[3],hdEdxVsEta[4],hdEdxVsEta[5],"Elec_Pion_Prot_V0 _Eta","Run_total",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean(hdEdxVsNcls[0],hdEdxVsNcls[1],hdEdxVsNcls[2],"Pion_Kaon_Prot_TPC_Ncl","Run_total",mDataSet.Data(),mPrint);
  mXpos+=100;
  DrawComparison_mean(hdEdxVsNcls[3],hdEdxVsNcls[4],hdEdxVsNcls[5],"Elec_Pion_Prot_V0 _Ncl","Run_total",mDataSet.Data(),mPrint);
}

void TPCPIDQC::PlotRebindEdxVsPinBGaEtaNclTotal() {
  for(Int_t i=0; i<6; i++)
  {
    Int_t PrintDetailfits = 1;
    TString savingname;
    if(i==0) savingname = "Pion_TPC_Pin_total";
    if(i==1) savingname = "Kaon_TPC_Pin_total";
    if(i==2) savingname = "Prot_TPC_Pin_total";
    if(i==3) savingname = "Elec_V0 _Pin_total";
    if(i==4) savingname = "Pion_V0 _Pin_total";
    if(i==5) savingname = "Prot_V0 _Pin_total";
    if(i == 1)
    {
    RebinTH2(hdEdxVsPin[i],hdEdxVsPin_rebinned[i],Npbin_Kaon,p_binning_Kaon);
    Gauss_FitSlicesY_Kaon(hdEdxVsPin_rebinned[i],hdEdxVsPin_mean[i],hdEdxVsPin_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else if(i == 0) {
    RebinTH2(hdEdxVsPin[i],hdEdxVsPin_rebinned[i],Npbin,p_binning_Pion);
    Gauss_FitSlicesY(hdEdxVsPin_rebinned[i],hdEdxVsPin_mean[i],hdEdxVsPin_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else if(i == 2) {
    RebinTH2(hdEdxVsPin[i],hdEdxVsPin_rebinned[i],Npbin,p_binning_Prot);
    Gauss_FitSlicesY_Prot(hdEdxVsPin_rebinned[i],hdEdxVsPin_mean[i],hdEdxVsPin_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else {
    //cout<<"no kaon"<<endl;
    RebinTH2(hdEdxVsPin[i],hdEdxVsPin_rebinned[i],Npbin,p_binning);
    Gauss_FitSlicesY(hdEdxVsPin_rebinned[i],hdEdxVsPin_mean[i],hdEdxVsPin_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    }
  }
  TCanvas *c2D = new TCanvas("c2D", "dEdx vs BGa", 1800, 900);
  c2D->Divide(3, 2);
  TCanvas *cRebin2D = new TCanvas("cRebin2D", "Rebinned dEdx vs BGa", 1800, 900);
  cRebin2D->Divide(3, 2);
  for(Int_t i=0; i<6; i++)
  { Int_t PrintDetailfits = 1;
    c2D->cd(i+1);
    TString savingname;
    if(i==0) savingname = "Pion_TPC_BGa_total";
    if(i==1) savingname = "Kaon_TPC_BGa_total";
    if(i==2) savingname = "Prot_TPC_BGa_total";
    if(i==3) savingname = "Elec_V0 _BGa_total";
    if(i==4) savingname = "Pion_V0 _BGa_total";
    if(i==5) savingname = "Prot_V0 _BGa_total";
    hdEdxVsBGa[i]->SetTitle(savingname);
    hdEdxVsBGa[i]->GetXaxis()->SetTitle("#beta#gamma");
    hdEdxVsBGa[i]->GetYaxis()->SetTitle("dEdx");
    hdEdxVsBGa[i]->Draw("COLZ");
    if(i == 1)
    {
    RebinTH2(hdEdxVsBGa[i],hdEdxVsBGa_rebinned[i],Npbin_Kaon,bg_binning_Kaon);
    Gauss_FitSlicesY_Kaon(hdEdxVsBGa_rebinned[i],hdEdxVsBGa_mean[i],hdEdxVsBGa_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else if(i == 2) {
    RebinTH2(hdEdxVsBGa[i],hdEdxVsBGa_rebinned[i],Npbin,bg_binning[i]);
    Gauss_FitSlicesY_Prot(hdEdxVsBGa_rebinned[i],hdEdxVsBGa_mean[i],hdEdxVsBGa_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else {
      //cout<<"no kaon"<<endl;
    RebinTH2(hdEdxVsBGa[i],hdEdxVsBGa_rebinned[i],Npbin,bg_binning[i]);
    Gauss_FitSlicesY(hdEdxVsBGa_rebinned[i],hdEdxVsBGa_mean[i],hdEdxVsBGa_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    }
    cRebin2D->cd(i+1);
    hdEdxVsBGa_rebinned[i]->SetTitle(savingname);
    hdEdxVsBGa_rebinned[i]->GetXaxis()->SetTitle("#beta#gamma");
    hdEdxVsBGa_rebinned[i]->GetYaxis()->SetTitle("dEdx");
    hdEdxVsBGa_rebinned[i]->Draw("COLZ");
    TString saving_path = Form("./figurePlots/%s/puritycheck/", mDataSet.Data());
    saving_path = create_folder(saving_path);
    cRebin2D->SaveAs(Form("%s/hdEdxvsBGa_rebinned.pdf", saving_path.Data()));
    c2D->SaveAs(Form("%s/hdEdxvsBGa.pdf", saving_path.Data()));
  }
  for(Int_t i=0; i<6; i++)
  {
    TString savingname;
    if(i==0) savingname = "Pion_TPC_Eta_total";
    if(i==1) savingname = "Kaon_TPC_Eta_total";
    if(i==2) savingname = "Prot_TPC_Eta_total";
    if(i==3) savingname = "Elec_V0 _Eta_total";
    if(i==4) savingname = "Pion_V0 _Eta_total";
    if(i==5) savingname = "Prot_V0 _Eta_total";
    RebinTH2(hdEdxVsEta[i],hdEdxVsEta_rebinned[i],Netabin,eta_binning);
    Int_t PrintDetailfits = 1;
    if(i == 1){
    Gauss_FitSlicesY_Kaon(hdEdxVsEta_rebinned[i],hdEdxVsEta_mean[i],hdEdxVsEta_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    } else {
      //cout<<"no kaon"<<endl;
      Gauss_FitSlicesY(hdEdxVsEta_rebinned[i],hdEdxVsEta_mean[i],hdEdxVsEta_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    }
  }
  for(Int_t i=0; i<6; i++)
  {
    TString savingname;
    if(i==0) savingname = "Pion_TPC_Ncl_total";
    if(i==1) savingname = "Kaon_TPC_Ncl_total";
    if(i==2) savingname = "Prot_TPC_Ncl_total";
    if(i==3) savingname = "Elec_V0 _Ncl_total";
    if(i==4) savingname = "Pion_V0 _Ncl_total";
    if(i==5) savingname = "Prot_V0 _Ncl_total";
    RebinTH2(hdEdxVsNcls[i],hdEdxVsNcls_rebinned[i],Nnclsbin,ncls_binning);
    Int_t PrintDetailfits = 1;
    if(i == 1){
    Gauss_FitSlicesY_Kaon(hdEdxVsNcls_rebinned[i],hdEdxVsNcls_mean[i],hdEdxVsNcls_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    }else{
      //cout<<"no kaon"<<endl;
      Gauss_FitSlicesY(hdEdxVsNcls_rebinned[i],hdEdxVsNcls_mean[i],hdEdxVsNcls_sigma[i],mDataSet.Data(),savingname.Data(),mPrint,PrintDetailfits);
    }
  }
}

void TPCPIDQC::ComputeElecPiSeparationPower() {
  const char* names[] = {"mean_Elec", "sigma_Elec", "mean_Pion", "sigma_Pion"};
  TH1* hists[] = {hdEdxVsPin_mean[3], hdEdxVsPin_sigma[3], hdEdxVsPin_mean[4], hdEdxVsPin_sigma[4]};

  for (int i = 0; i < 4; i++) {
    TCanvas *c = new TCanvas(names[i], names[i], 800, 600);
    hists[i]->SetMarkerStyle(20);
    hists[i]->SetMarkerSize(1);
    hists[i]->SetMarkerColor(kBlack);
    hists[i]->SetLineColor(kBlack);
    //hists[i]->SetLineWidth(2);
    hists[i]->SetTitle(Form("hdEdxvsPin %s", names[i]));
    hists[i]->Draw("EP");
    TString saving_path1 = Form("./figurePlots/%s/puritycheck/", mDataSet.Data());
    saving_path1 = create_folder(saving_path1);
    c->SaveAs(Form("%s/hdEdxvsPin_%s.pdf", saving_path1.Data(), names[i]));
    delete c;
  }
    int nPin = hdEdxVsPin_mean[3]->GetNbinsX();
    TH1F* hSeperationPower = (TH1F*)hdEdxVsPin_mean[3]->Clone("hSeperationPower");
    hSeperationPower->SetTitle("Elec_Prot_V0 Separation Power; p_{in}; Separation Power");
    hSeperationPower->Reset();
    hSeperationPower->Sumw2();

    for (int i = 0; i < nPin; i++) {
        double muEl = hdEdxVsPin_mean[3]->GetBinContent(i + 1);
        double muElErr = hdEdxVsPin_mean[3]->GetBinError(i + 1);
        double sigmaEl = hdEdxVsPin_sigma[3]->GetBinContent(i + 1);
        double sigmaElErr = hdEdxVsPin_sigma[3]->GetBinError(i + 1);

        double muPi = hdEdxVsPin_mean[4]->GetBinContent(i + 1);
        double muPiErr = hdEdxVsPin_mean[4]->GetBinError(i + 1);
        double sigmaPi = hdEdxVsPin_sigma[4]->GetBinContent(i + 1);
        double sigmaPiErr = hdEdxVsPin_sigma[4]->GetBinError(i + 1);

        double denominator = sqrt(sigmaEl * sigmaEl + sigmaPi * sigmaPi);
        cout<<"denominator"<<denominator<<endl;
        if (denominator == 0) continue;
        double seperationPower = (muEl - muPi) / denominator;
        double seperationPowerErr = 0;
        if (sigmaEl != 0 && sigmaPi != 0) {
            seperationPowerErr = sqrt(pow(muElErr, 2) + pow(muPiErr, 2)) / denominator;
        }
        cout<<"seperationPower"<<seperationPower<<endl;
        hSeperationPower->SetBinContent(i + 1, seperationPower);
        hSeperationPower->SetBinError(i + 1, seperationPowerErr);
    }
    TCanvas *c1 = new TCanvas("c1", "Elec_Prot_V0 Separation Power", 800, 600);
    c1->cd();
    std::cout << "hSeperationPower has " << hSeperationPower->GetEntries() << " entries." << std::endl;
    for (int i = 1; i <= hSeperationPower->GetNbinsX(); i++) {
        std::cout << "Bin " << i << ": " << hSeperationPower->GetBinContent(i) << std::endl;
    }
    hSeperationPower->GetYaxis()->SetRangeUser(0, 10);
    hSeperationPower->SetMarkerStyle(20);
    hSeperationPower->SetMarkerSize(2);
    hSeperationPower->SetMarkerColor(kRed);
    hSeperationPower->SetLineColor(kRed);
    hSeperationPower->SetLineWidth(2);
    hSeperationPower->Draw("EP");
    TLegend* leg = new TLegend(0.60, 0.75, 0.88, 0.88);  // x1, y1, x2, y2
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);

    TString label1 = mDataSet.Data();
    TString label2 = Form("Entries: %.0f", hSeperationPower->GetEntries());

    leg->AddEntry((TObject*)0, label1, "");
    leg->AddEntry(hSeperationPower, label2, "lp");
    leg->Draw();
    TString saving_path = Form("./figurePlots/%s/puritycheck/", mDataSet.Data());
    saving_path = create_folder(saving_path);
    c1->SaveAs(Form("%s/SeparationPower.pdf", saving_path.Data()));
    TFile* fOut = new TFile(Form("%s/SeparationPower%s.root", saving_path.Data(),mDataSet.Data()), "RECREATE");
    hSeperationPower->Write();
    fOut->Close();
    delete fOut;
}

void TPCPIDQC::PlotdEdxVsPinEtaNclByRun() {
  mYpos+=100;
  mXpos=70;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run_%d",run_value);
    DrawComparison_mean(hmapdEdxVsPinPionTPC_run[run_value],hmapdEdxVsPinKaonTPC_run[run_value],hmapdEdxVsPinProtTPC_run[run_value],"Pion_Kaon_Prot_TPC_Pin",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
    DrawComparison_mean(hmapdEdxVsPinElecV0_run[run_value],hmapdEdxVsPinPionV0_run[run_value],hmapdEdxVsPinProtV0_run[run_value],"Elec_Pion_Prot_V0 _Pin",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=100;
  mXpos=100;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run_%d",run_value);
    DrawComparison_mean(hmapdEdxVsEtaPionTPC_run[run_value],hmapdEdxVsEtaKaonTPC_run[run_value],hmapdEdxVsEtaProtTPC_run[run_value],"Pion_Kaon_Prot_TPC_Eta",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
    DrawComparison_mean(hmapdEdxVsEtaElecV0_run[run_value],hmapdEdxVsEtaPionV0_run[run_value],hmapdEdxVsEtaProtV0_run[run_value],"Elec_Pion_Prot_V0 _Eta",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  mYpos+=100;
  mXpos=130;
  for(Int_t run_value : mRunlist)
  {
    TString Intervalname = Form("Run_%d",run_value);
    DrawComparison_mean(hmapdEdxVsNclsPionTPC_run[run_value],hmapdEdxVsNclsKaonTPC_run[run_value],hmapdEdxVsNclsProtTPC_run[run_value],"Pion_Kaon_Prot_TPC_Ncl",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
    DrawComparison_mean(hmapdEdxVsNclsElecV0_run[run_value],hmapdEdxVsNclsPionV0_run[run_value],hmapdEdxVsNclsProtV0_run[run_value],"Elec_Pion_Prot_V0 _Ncl",Intervalname.Data(),mDataSet.Data(),mPrint);
    mXpos+=50;
  }
  std::map<Int_t, TH2*> hmapdEdxVsPinPionTPC_run_rebined,hmapdEdxVsPinKaonTPC_run_rebined,hmapdEdxVsPinProtTPC_run_rebined;
  std::map<Int_t, TH2*> hmapdEdxVsPinElecV0_run_rebined,hmapdEdxVsPinPionV0_run_rebined,hmapdEdxVsPinProtV0_run_rebined;
  std::map<Int_t, TH2*> hmapdEdxVsEtaPionTPC_run_rebined,hmapdEdxVsEtaKaonTPC_run_rebined,hmapdEdxVsEtaProtTPC_run_rebined;
  std::map<Int_t, TH2*> hmapdEdxVsEtaElecV0_run_rebined,hmapdEdxVsEtaPionV0_run_rebined,hmapdEdxVsEtaProtV0_run_rebined;
  std::map<Int_t, TH2*> hmapdEdxVsNclsPionTPC_run_rebined,hmapdEdxVsNclsKaonTPC_run_rebined,hmapdEdxVsNclsProtTPC_run_rebined;
  std::map<Int_t, TH2*> hmapdEdxVsNclsElecV0_run_rebined,hmapdEdxVsNclsPionV0_run_rebined,hmapdEdxVsNclsProtV0_run_rebined;

  std::map<Int_t, TH1*> hmapdEdxVsPinPionTPC_run_mean,hmapdEdxVsPinKaonTPC_run_mean,hmapdEdxVsPinProtTPC_run_mean,hmapdEdxVsPinElecV0_run_mean,hmapdEdxVsPinPionV0_run_mean,hmapdEdxVsPinProtV0_run_mean;
  std::map<Int_t, TH1*> hmapdEdxVsPinPionTPC_run_sigma,hmapdEdxVsPinKaonTPC_run_sigma,hmapdEdxVsPinProtTPC_run_sigma,hmapdEdxVsPinElecV0_run_sigma,hmapdEdxVsPinPionV0_run_sigma,hmapdEdxVsPinProtV0_run_sigma;
  std::map<Int_t, TH1*> hmapdEdxVsEtaPionTPC_run_mean,hmapdEdxVsEtaKaonTPC_run_mean,hmapdEdxVsEtaProtTPC_run_mean,hmapdEdxVsEtaElecV0_run_mean,hmapdEdxVsEtaPionV0_run_mean,hmapdEdxVsEtaProtV0_run_mean;
  std::map<Int_t, TH1*> hmapdEdxVsEtaPionTPC_run_sigma,hmapdEdxVsEtaKaonTPC_run_sigma,hmapdEdxVsEtaProtTPC_run_sigma,hmapdEdxVsEtaElecV0_run_sigma,hmapdEdxVsEtaPionV0_run_sigma,hmapdEdxVsEtaProtV0_run_sigma;
  std::map<Int_t, TH1*> hmapdEdxVsNclsPionTPC_run_mean,hmapdEdxVsNclsKaonTPC_run_mean,hmapdEdxVsNclsProtTPC_run_mean,hmapdEdxVsNclsElecV0_run_mean,hmapdEdxVsNclsPionV0_run_mean,hmapdEdxVsNclsProtV0_run_mean;
  std::map<Int_t, TH1*> hmapdEdxVsNclsPionTPC_run_sigma,hmapdEdxVsNclsKaonTPC_run_sigma,hmapdEdxVsNclsProtTPC_run_sigma,hmapdEdxVsNclsElecV0_run_sigma,hmapdEdxVsNclsPionV0_run_sigma,hmapdEdxVsNclsProtV0_run_sigma;

  for(Int_t run_value : mRunlist)
  {
    hmapdEdxVsPinPionTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsPinKaonTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsPinProtTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsPinElecV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsPinPionV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsPinProtV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaPionTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaKaonTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaProtTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaElecV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaPionV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsEtaProtV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsPionTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsKaonTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsProtTPC_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsElecV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsPionV0_run_rebined[run_value] = nullptr;
    hmapdEdxVsNclsProtV0_run_rebined[run_value] = nullptr;

    hmapdEdxVsPinPionTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsPinKaonTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsPinProtTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsPinElecV0_run_mean[run_value] = nullptr;
    hmapdEdxVsPinPionV0_run_mean[run_value] = nullptr;
    hmapdEdxVsPinProtV0_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaPionTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaKaonTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaProtTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaElecV0_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaPionV0_run_mean[run_value] = nullptr;
    hmapdEdxVsEtaProtV0_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsPionTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsKaonTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsProtTPC_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsElecV0_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsPionV0_run_mean[run_value] = nullptr;
    hmapdEdxVsNclsProtV0_run_mean[run_value] = nullptr;

    hmapdEdxVsPinPionTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsPinKaonTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsPinProtTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsPinElecV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsPinPionV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsPinProtV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaPionTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaKaonTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaProtTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaElecV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaPionV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsEtaProtV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsPionTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsKaonTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsProtTPC_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsElecV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsPionV0_run_sigma[run_value] = nullptr;
    hmapdEdxVsNclsProtV0_run_sigma[run_value] = nullptr;

  }
  Int_t PrintDetailfits = 1;
  for(Int_t run_value : mRunlist)
  {
    RebinTH2(hmapdEdxVsPinPionTPC_run[run_value],hmapdEdxVsPinPionTPC_run_rebined[run_value],Npbin,p_binning_Pion);
    Gauss_FitSlicesY(hmapdEdxVsPinPionTPC_run_rebined[run_value],hmapdEdxVsPinPionTPC_run_mean[run_value],hmapdEdxVsPinPionTPC_run_sigma[run_value],mDataSet.Data(),Form("Pion_TPC_Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsPinKaonTPC_run[run_value],hmapdEdxVsPinKaonTPC_run_rebined[run_value],Npbin_Kaon,p_binning_Kaon);
    Gauss_FitSlicesY(hmapdEdxVsPinKaonTPC_run_rebined[run_value],hmapdEdxVsPinKaonTPC_run_mean[run_value],hmapdEdxVsPinKaonTPC_run_sigma[run_value],mDataSet.Data(),Form("Kaon_TPC_Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsPinProtTPC_run[run_value],hmapdEdxVsPinProtTPC_run_rebined[run_value],Npbin,p_binning_Prot);
    Gauss_FitSlicesY(hmapdEdxVsPinProtTPC_run_rebined[run_value],hmapdEdxVsPinProtTPC_run_mean[run_value],hmapdEdxVsPinProtTPC_run_sigma[run_value],mDataSet.Data(),Form("Prot_TPC_Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsPinElecV0_run[run_value],hmapdEdxVsPinElecV0_run_rebined[run_value],Npbin,p_binning);
    Gauss_FitSlicesY(hmapdEdxVsPinElecV0_run_rebined[run_value],hmapdEdxVsPinElecV0_run_mean[run_value],hmapdEdxVsPinElecV0_run_sigma[run_value],mDataSet.Data(),Form("Elec_V0 _Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsPinPionV0_run[run_value],hmapdEdxVsPinPionV0_run_rebined[run_value],Npbin,p_binning);
    Gauss_FitSlicesY(hmapdEdxVsPinPionV0_run_rebined[run_value],hmapdEdxVsPinPionV0_run_mean[run_value],hmapdEdxVsPinPionV0_run_sigma[run_value],mDataSet.Data(),Form("Pion_V0 _Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsPinProtV0_run[run_value],hmapdEdxVsPinProtV0_run_rebined[run_value],Npbin,p_binning);
    Gauss_FitSlicesY(hmapdEdxVsPinProtV0_run_rebined[run_value],hmapdEdxVsPinProtV0_run_mean[run_value],hmapdEdxVsPinProtV0_run_sigma[run_value],mDataSet.Data(),Form("Prot_V0 _Pin_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaPionTPC_run[run_value],hmapdEdxVsEtaPionTPC_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaPionTPC_run_rebined[run_value],hmapdEdxVsEtaPionTPC_run_mean[run_value],hmapdEdxVsEtaPionTPC_run_sigma[run_value],mDataSet.Data(),Form("Pion_TPC_Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaKaonTPC_run[run_value],hmapdEdxVsEtaKaonTPC_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaKaonTPC_run_rebined[run_value],hmapdEdxVsEtaKaonTPC_run_mean[run_value],hmapdEdxVsEtaKaonTPC_run_sigma[run_value],mDataSet.Data(),Form("Kaon_TPC_Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaProtTPC_run[run_value],hmapdEdxVsEtaProtTPC_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaProtTPC_run_rebined[run_value],hmapdEdxVsEtaProtTPC_run_mean[run_value],hmapdEdxVsEtaProtTPC_run_sigma[run_value],mDataSet.Data(),Form("Prot_TPC_Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaElecV0_run[run_value],hmapdEdxVsEtaElecV0_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaElecV0_run_rebined[run_value],hmapdEdxVsEtaElecV0_run_mean[run_value],hmapdEdxVsEtaElecV0_run_sigma[run_value],mDataSet.Data(),Form("Elec_V0 _Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaPionV0_run[run_value],hmapdEdxVsEtaPionV0_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaPionV0_run_rebined[run_value],hmapdEdxVsEtaPionV0_run_mean[run_value],hmapdEdxVsEtaPionV0_run_sigma[run_value],mDataSet.Data(),Form("Pion_V0 _Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsEtaProtV0_run[run_value],hmapdEdxVsEtaProtV0_run_rebined[run_value],Netabin,eta_binning);
    Gauss_FitSlicesY(hmapdEdxVsEtaProtV0_run_rebined[run_value],hmapdEdxVsEtaProtV0_run_mean[run_value],hmapdEdxVsEtaProtV0_run_sigma[run_value],mDataSet.Data(),Form("Prot_V0 _Eta_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsPionTPC_run[run_value],hmapdEdxVsNclsPionTPC_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsPionTPC_run_rebined[run_value],hmapdEdxVsNclsPionTPC_run_mean[run_value],hmapdEdxVsNclsPionTPC_run_sigma[run_value],mDataSet.Data(),Form("Pion_TPC_Ncl_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsProtTPC_run[run_value],hmapdEdxVsNclsProtTPC_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsProtTPC_run_rebined[run_value],hmapdEdxVsNclsProtTPC_run_mean[run_value],hmapdEdxVsNclsProtTPC_run_sigma[run_value],mDataSet.Data(),Form("Prot_TPC_Ncl_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsKaonTPC_run[run_value],hmapdEdxVsNclsKaonTPC_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsKaonTPC_run_rebined[run_value],hmapdEdxVsNclsKaonTPC_run_mean[run_value],hmapdEdxVsNclsKaonTPC_run_sigma[run_value],mDataSet.Data(),Form("Kaon_TPC_Ncl_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsElecV0_run[run_value],hmapdEdxVsNclsElecV0_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsElecV0_run_rebined[run_value],hmapdEdxVsNclsElecV0_run_mean[run_value],hmapdEdxVsNclsElecV0_run_sigma[run_value],mDataSet.Data(),Form("Elec_V0 _Ncl_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsPionV0_run[run_value],hmapdEdxVsNclsPionV0_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsPionV0_run_rebined[run_value],hmapdEdxVsNclsPionV0_run_mean[run_value],hmapdEdxVsNclsPionV0_run_sigma[run_value],mDataSet.Data(),Form("Pion_V0 _Ncl_%d",run_value),mPrint,PrintDetailfits);
    RebinTH2(hmapdEdxVsNclsProtV0_run[run_value],hmapdEdxVsNclsProtV0_run_rebined[run_value],Nnclsbin,ncls_binning);
    Gauss_FitSlicesY(hmapdEdxVsNclsProtV0_run_rebined[run_value],hmapdEdxVsNclsProtV0_run_mean[run_value],hmapdEdxVsNclsProtV0_run_sigma[run_value],mDataSet.Data(),Form("Prot_V0 _Ncl_%d",run_value),mPrint,PrintDetailfits);
  }
}

void TPCPIDQC::PlotdEdxVsPinEtaNclBinfitTotal() {
  mYpos+=20;
  mXpos=90;
  for(Int_t i=0; i<6; i++)
  {
    TString nameInput;
    if(i==0) nameInput = "PionTPC";
    if(i==1) nameInput = "KaonTPC";
    if(i==2) nameInput = "ProtTPC";
    if(i==3) nameInput = "ElecV0";
    if(i==4) nameInput = "PionV0";
    if(i==5) nameInput = "ProtV0";
    if(i==1)
    {
      for(Int_t k=0; k<Npbin_Kaon ;k++)
      {
        TString Intervalname = p_Title_Kaon[k];
        TString Intervalsavingname = p_Title_saving_Kaon[k];
        Draw_1_Gaussfit(hdEdxtotal_Pin[i][k],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
        TString Intervalnamebg = bg_Title_Kaon[k];
        TString Intervalsavingnamebg = bg_Title_saving_Kaon[k];
        Draw_1_Gaussfit(hdEdxtotal_BGa[i][k],nameInput,Intervalnamebg.Data(),Intervalsavingnamebg.Data(),mDataSet.Data(),mPrint);
        mXpos+=20;
      }
    }
    else if(i==0)
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        TString Intervalname = p_Title_Pion[j];
        TString Intervalsavingname = p_Title_saving_Pion[j];
        Draw_1_Gaussfit(hdEdxtotal_Pin[i][j],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
        TString Intervalnamebg = bg_Title[i][j];
        TString Intervalsavingnamebg = bg_Title_saving[i][j];
        Draw_1_Gaussfit(hdEdxtotal_BGa[i][j],nameInput,Intervalnamebg.Data(),Intervalsavingnamebg.Data(),mDataSet.Data(),mPrint);
        mXpos+=20;
      }
    }
    else if(i==2)
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        TString Intervalname = p_Title_Prot[j];
        TString Intervalsavingname = p_Title_saving_Prot[j];
        Draw_1_Gaussfit(hdEdxtotal_Pin[i][j],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
        TString Intervalnamebg = bg_Title[i][j];
        TString Intervalsavingnamebg = bg_Title_saving[i][j];
        Draw_1_Gaussfit(hdEdxtotal_BGa[i][j],nameInput,Intervalnamebg.Data(),Intervalsavingnamebg.Data(),mDataSet.Data(),mPrint);
        mXpos+=20;
      }
    }
    else
    {
      for(Int_t j=0; j<Npbin ;j++)
      {
        TString Intervalname = p_Title[j];
        TString Intervalsavingname = p_Title_saving[j];
        Draw_1_Gaussfit(hdEdxtotal_Pin[i][j],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
        TString Intervalnamebg = bg_Title[i][j];
        TString Intervalsavingnamebg = bg_Title_saving[i][j];
        Draw_1_Gaussfit(hdEdxtotal_BGa[i][j],nameInput,Intervalnamebg.Data(),Intervalsavingnamebg.Data(),mDataSet.Data(),mPrint);
        mXpos+=20;
      }
    }
    mYpos+=20;
  }
  mXpos=120;
  for(Int_t i=0; i<6; i++)
  {
    TString nameInput;
    if(i==0) nameInput = "PionTPC";
    if(i==1) nameInput = "KaonTPC";
    if(i==2) nameInput = "ProtTPC";
    if(i==3) nameInput = "ElecV0";
    if(i==4) nameInput = "PionV0";
    if(i==5) nameInput = "ProtV0";
    for(Int_t j=0; j<Netabin ;j++)
    {
      TString Intervalname = eta_Title[j];
      TString Intervalsavingname = eta_Title_saving[j];
      Draw_1_Gaussfit(hdEdxtotal_Eta[i][j],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
      mXpos+=20;
    }
    mYpos+=20;
  }
  mXpos=150;
  for(Int_t i=0; i<6; i++)
  {
    TString nameInput;
    if(i==0) nameInput = "PionTPC";
    if(i==1) nameInput = "KaonTPC";
    if(i==2) nameInput = "ProtTPC";
    if(i==3) nameInput = "ElecV0";
    if(i==4) nameInput = "PionV0";
    if(i==5) nameInput = "ProtV0";
    for(Int_t j=0; j<Nnclsbin ;j++)
    {
      TString Intervalname = ncls_Title[j];
      TString Intervalsavingname = ncls_Title_saving[j];
      Draw_1_Gaussfit(hdEdxtotal_Ncls[i][j],nameInput,Intervalname.Data(),Intervalsavingname.Data(),mDataSet.Data(),mPrint);
      mXpos+=20;
    }
    mYpos+=20;
  }
}

void TPCPIDQC::PrintRunAndEnding(){
  std::set<int> run_set(target_runlist.begin(), target_runlist.end());
  std::vector skiped_runs_list(mSkippedRuns.begin(),mSkippedRuns.end());
  std::vector accepted_runs_list(mAcceptedRuns.begin(),mAcceptedRuns.end());
  if(skiped_runs_list.size() == 0)
  {
    cout<< "============Notice! there is no run skiped==============="<<endl;
  }
  else
  {
    cout<<"========Notice! skip runs:";
    for(Int_t i=0; i<skiped_runs_list.size(); i++)
    {
      cout<< skiped_runs_list[i]<<", ";
    }
    cout<<"========"<<endl;
  }
  if(accepted_runs_list.size() == 0)
  {
    cout<< "============Notice! there is no run accepted============="<<endl;
  }
  else
  {
    cout<<"========Notice! accept runs:";
    for(Int_t i=0; i<accepted_runs_list.size(); i++)
    {
      cout<< accepted_runs_list[i]<<", ";
    }
    cout<<"========"<<endl;
    if(accepted_runs_list.size() == target_runlist.size())
    {
      cout<<"================N0 run is missing!=========================" <<endl;
    }
    else
    {
      std::vector<int> missing_runs;
      std::set_difference(run_set.begin(), run_set.end(), mAcceptedRuns.begin(), mAcceptedRuns.end(), std::back_inserter(missing_runs));
      cout << "========Warning!!!! runs:";
      for (const auto &elem : missing_runs)
      {
        cout << elem << ", ";
      }
      cout << "is missing!!!============="<<endl;
    }
  }
  cout << "==================purityCheck Process Ends=====================" << endl;

}
