#include "HistogramManagerTPC.h"


// Constructor
HistogramManagerTPC::HistogramManagerTPC(const TString& outputFile) {
    //mOutputFile = new TFile(outputFile.Data(), "RECREATE");
}

// Destructor
HistogramManagerTPC::~HistogramManagerTPC() {
    if (mOutputFile) {
        mOutputFile->Close();
        delete mOutputFile;
    }

    if (mInputData) {
        mInputData->Close();
        delete mInputData;
    }

    if (mInputDataCompare) {
        mInputDataCompare->Close();
        delete mInputDataCompare;
    }
}

TFile* HistogramManagerTPC::openFile(const TString& fileName, const char* mode) {
    TFile* file = TFile::Open(fileName, mode);
    if (!file || file->IsZombie()) {
        std::cerr << "Error: Failed to open file " << fileName << std::endl;
        return nullptr;
    }
    cout<<" \n Reading File: "<<fileName<<endl;
    return file;
}

// Set input files
void HistogramManagerTPC::setInputData(const TString& fileName) {
    mInputData = openFile(fileName, "READ");
}

void HistogramManagerTPC::setInputDataForCompare(const TString& fileName) {
    mInputDataCompare = openFile(fileName, "READ");
}

// Get a histogram by name
TH2F* HistogramManagerTPC::getHistogram(const std::string& name) const {
    auto it = mh2histograms.find(name);
    if (it != mh2histograms.end()) {
        return it->second;
    }
    std::cerr << "Error: Histogram " << name << " not found." << std::endl;
    return nullptr;
}

// Save histograms to output file
void HistogramManagerTPC::saveHistograms() const {
    if (!mOutputFile) {
        std::cerr << "Error: Output file is not set or open." << std::endl;
        return;
    }
    mOutputFile->cd();

    for (const auto& pair : mh2histograms) {
        pair.second->Write();
    }

    for (const auto& pair : mh1histograms) {
        pair.second->Write();
    }
}

THashList* HistogramManagerTPC::getHashList(const TString& hashListName) {
    if (!mInputData) {
        std::cerr << "Error: Input data file is not set or open." << std::endl;
        return nullptr;
    }

    THashList* hashList = dynamic_cast<THashList*>(mInputData->Get(hashListName + "/output"));
    if (!hashList) {
        std::cerr << "Error: HashList " << hashListName << "/output not found in the file." << std::endl;
    }
    return hashList;
}

void HistogramManagerTPC::SetPtRanges(const float pTMin, const float pTMax) {
    if (pTMin >= pTMax) {
        std::cerr << "Error: pT range minimum (" << pTMin
                  << ") must be less than the maximum (" << pTMax << ")." << std::endl;
        return;
    }
    mPtMin = pTMin;
    mPtMax = pTMax;
    std::cout << "pT range set to: [" << mPtMin << ", " << mPtMax << "]" << std::endl;
}

void HistogramManagerTPC::SetCentralityRanges(const float centMin, const float centMax) {
    if (centMin >= centMax) {
        std::cerr << "Error: Centrality range minimum (" << centMin
                  << ") must be less than the maximum (" << centMax << ")." << std::endl;
        return;
    }
    mCentralityMin = centMin;
    mCentralityMax = centMax;
    std::cout << "Centrality range set to: [" << mCentralityMin << ", " << mCentralityMax << "]" << std::endl;
}

void HistogramManagerTPC::Project2DTo1D(const TString &ProjectionOption) {
    if (ProjectionOption != "PT") {
        std::cerr << "Error: Unsupported projection option.\n";
        return;
    }

    for (const auto& [key, hist2D] : mh2histograms) {
        if (!hist2D) {
            std::cerr << "Error: Null histogram detected in mh2histograms.\n";
            continue;
        }

        std::cout << "Processing histogram: " << key << std::endl;

        TH1F* projHist = nullptr;
        PerformProject2DTo1D(hist2D, projHist, hist2D->GetXaxis()->GetTitle(), "PT (GeV/c)", "Counts");

        if (!projHist) {
            std::cerr << "Error: Failed to create projection for histogram: " << key << std::endl;
            continue;
        }

        std::cout << "Projection completed for: " << projHist->GetName() << std::endl;

        projHist->SetDirectory(0);  // Prevent ROOT from managing deletion

        mh1histograms[key] = projHist;

        std::cout << "Histogram successfully stored: " << key << std::endl;
    }
}

void HistogramManagerTPC::PerformProject2DTo1D(const TH2F* hist2D, TH1F*& hist1D, const TString& title, const TString& title_X, const TString& title_Y) {
    if (!hist2D) {
        std::cerr << "Error: Input 2D histogram is null." << std::endl;
        return;
    }

    if (mPtMin >= mPtMax) {
        std::cerr << "Error: Invalid pT range. Ensure mPtMin < mPtMax." << std::endl;
        return;
    }

    int binMin = hist2D->GetYaxis()->FindBin(mPtMin);
    int binMax = hist2D->GetYaxis()->FindBin(mPtMax);

    hist1D = (TH1F*) hist2D->ProjectionX(Form("%s_projX_pT_%2.2f-%2.2f", hist2D->GetName(), mPtMin, mPtMax), binMin, binMax);

    if (!hist1D) {
        std::cerr << "Error: Failed to create 1D projection." << std::endl;
        return;
    }
    hist1D->SetDirectory(0); // Prevent ROOT from managing deletion

    hist1D->SetTitle(title.Data());
    hist1D->GetXaxis()->SetTitle(title_X.Data());
    hist1D->GetYaxis()->SetTitle(title_Y.Data());

    std::cout << "Projection completed: " << hist1D->GetName() << " with pT cuts [" << mPtMin << ", " << mPtMax << "]." << std::endl;
}

// add from headerfunction.h
void HistogramManagerTPC::Gauss_FitSlicesY(TH2* hist2d, TH1*& mean_hist, TH1*& sigma_hist/*, TString passname, TString savingname, Bool_t Print*/)
{   cout<<"Gauss_FitSlicesY111"<<endl;
    int nBinsX = hist2d->GetNbinsX();
    TAxis* xAxis = hist2d->GetXaxis();
    Double_t xBins[nBinsX+1];
    for (int i = 0; i <= nBinsX; ++i)
    {
      xBins[i] = xAxis->GetBinLowEdge(i + 1);
    }
    xBins[nBinsX] = xAxis->GetBinUpEdge(nBinsX);

    TString mean_hist_name = TString::Format("%s_fitmean", hist2d->GetTitle());
    TString sigma_hist_name = TString::Format("%s_fitsigma", hist2d->GetTitle());

    mean_hist = new TH1F(mean_hist_name, "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist = new TH1F(sigma_hist_name, "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);

    /*std::vector<double> mean_values, sigma_values;
    TCanvas *CanvasFit = GetCanvas(Form("dEdxFit_1_Gauss:%s_run:%svs%s",name.Data(),passName1.Data(),passName2.Data()),xpos,ypos,cansizeX,cansizeY,1,1,0.02,0.1,0.1,0.01);
    int nCols = std::ceil(std::sqrt(nBinsX));
    int nRows = std::ceil((double)nBinsX / nCols);
    CanvasFit->Divide(nCols,nRows);
    CanvasFit->SetTicks();
    CanvasFit->SetGrid();
    CanvasFit->SetGridy();*/

    for (int i = 1; i <= nBinsX; ++i)
    {
      TH1D* proj_hist = hist2d->ProjectionY(Form("proj_hist_%d", i), i, i);
      TF1* gauss_fit = new TF1("gauss_fit", "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      gauss_fit->SetParameter(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin()));
      gauss_fit->SetParLimits(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-20,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+20);
      gauss_fit->SetParameter(2,5);
      gauss_fit->SetParLimits(2,0.5,20);
      gauss_fit->SetLineWidth(3);
      gauss_fit->SetLineColor(kRed);

      Double_t min_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-2*proj_hist->GetRMS();
      Double_t max_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+2*proj_hist->GetRMS();

      proj_hist->Fit(gauss_fit, "MRE", "I",min_fit,max_fit);

      double mean = gauss_fit->GetParameter(1);
      double sigma = gauss_fit->GetParameter(2);

      mean_hist->SetBinContent(i, mean);
      sigma_hist->SetBinContent(i, sigma);

      delete proj_hist;
      delete gauss_fit;
    }
}

void HistogramManagerTPC::Gauss_FitSlicesY_Kaon(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits) {
  cout<<"Gauss_FitSlicesY_Kaon"<<endl;
    Double_t xSLow = 0, xSHigh = 0;
    Double_t xSLow_dEdx = 0, xSHigh_dEdx = 140;
    Double_t ySLow = 40, ySHigh = 80;
    TString runInfo = savingname(13,savingname.Length()-13);
    TString xAxisType = savingname(9,3);
    TString CompareType;

    TString xLabels[] = {"Run", "P_{in} (GeV/c)", "#eta", "N_{cl}", "#beta#gamma"};
    Double_t xRanges[][2] = {{0, 0}, {0, 11}, {-1, 1}, {50, 160}, {0,20000}};
    Double_t yRanges[][2] = {{40, 80}, {40, 130}, {40, 100}, {40, 130},{0,210}};

    if (xAxisType == "Pin") { CompareType = xLabels[1]; xSLow = xRanges[1][0]; xSHigh = xRanges[1][1]; ySLow = yRanges[1][0]; ySHigh = yRanges[1][1]; }
    else if (xAxisType == "Eta") { CompareType = xLabels[2]; xSLow = xRanges[2][0]; xSHigh = xRanges[2][1]; ySLow = yRanges[2][0]; ySHigh = yRanges[2][1]; }
    else if (xAxisType == "Ncl") { CompareType = xLabels[3]; xSLow = xRanges[3][0]; xSHigh = xRanges[3][1]; ySLow = yRanges[3][0]; ySHigh = yRanges[3][1]; }
    else if (xAxisType == "BGa") { CompareType = xLabels[4]; xSLow = xRanges[4][0]; xSHigh = xRanges[4][1]; ySLow = yRanges[4][0]; ySHigh = yRanges[4][1]; }
    else { CompareType = xLabels[0]; }

    TString Species = savingname(0,8);
    int nBinsX = hist2d->GetNbinsX();
    TAxis* xAxis = hist2d->GetXaxis();
    Double_t xBins[nBinsX+1];
    for (int i = 0; i <= nBinsX; ++i) xBins[i] = xAxis->GetBinLowEdge(i + 1);
    xBins[nBinsX] = xAxis->GetBinUpEdge(nBinsX);

    mean_hist_1 = new TH1F(Form("%s_fitmean", hist2d->GetTitle()), "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist_1 = new TH1F(Form("%s_fitsigma", hist2d->GetTitle()), "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);

    TCanvas *CanvasFit = GetCanvas(Form("dEdxFitTotal_%speriod_%s",savingname.Data(),passname.Data()),10,10,500,580,1,1,0.02,0.1,0.1,0.01);
    int nCols = std::ceil(std::sqrt(nBinsX));
    int nRows = std::ceil((double)nBinsX / nCols);
    CanvasFit->Divide(nCols,nRows);
    CanvasFit->SetTicks();
    CanvasFit->SetGrid();
    CanvasFit->SetGridy();

    for (int i = 1; i <= nBinsX; ++i)
    {
      CanvasFit->cd(i);
      TPad* pad = (TPad*)CanvasFit->GetPad(i);
      double xlow = hist2d->GetXaxis()->GetBinLowEdge(i);
      double xup = hist2d->GetXaxis()->GetBinUpEdge(i);
      TH1D* proj_hist = hist2d->ProjectionY(Form("proj_hist_%d", i), i, i);

      Double_t min_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-2*proj_hist->GetRMS();
      Double_t max_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+2*proj_hist->GetRMS();
      TF1* gauss_fit = new TF1("gauss_fit", "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      gauss_fit->SetParameter(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin()));
      if (xAxisType == "Pin" && i == 3) {
        min_fit = 70;
      } else if (xAxisType == "BGa" && i == 3) {
        min_fit = 65;
      } else if (xAxisType == "Ncl") {
        max_fit = 70;
        gauss_fit->SetParLimits(1,0,70);
      } else {
        gauss_fit->SetParLimits(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-20,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+20);
      }
      gauss_fit->SetParameter(2,5);
      gauss_fit->SetParLimits(2,0.5,20);
      gauss_fit->SetLineWidth(3);
      gauss_fit->SetLineColor(kRed);


      if (min_fit < xSLow_dEdx) min_fit = xSLow_dEdx;
      if (max_fit > xSHigh_dEdx) max_fit = xSHigh_dEdx;

      SetTitleTH1(proj_hist,Form("Counts(%s)",Species.Data()),0.04,0.9,"dEdx",0.04,0.9);
      SetAxisTH1(proj_hist,0,0,xSLow_dEdx,xSHigh_dEdx,0.04,0.04);
      SetMarkerTH1(proj_hist,"",24,0.2,2,2);
      proj_hist->Draw("PE");
      proj_hist->Fit(gauss_fit, "MRE", "I",min_fit,max_fit);
      double mean ;
      double sigma;

      mean = gauss_fit->GetParameter(1);
      sigma = gauss_fit->GetParameter(2);
      double mean2 = gauss_fit->GetParameter(4);
      double sigma2 = gauss_fit->GetParameter(5);

      mean_hist_1->SetBinContent(i, mean);
      sigma_hist_1->SetBinContent(i, sigma);

      TLegend *legend = new TLegend(0.15,0.77,0.35,0.87);
      legend->AddEntry(proj_hist,Form("Data %s",passname.Data()),"P");
      legend->AddEntry((TObject*)0,Form("Run_%s",runInfo.Data()),"");
      legend->AddEntry(gauss_fit,"Gauss fit","l");
      legend->SetTextSize(0.03);
      legend->SetBorderSize(0);
      legend->Draw("SAME");

      drawMyTextNDC(0.15,0.3,0.03,Form("Species: %s",Species.Data()),kRed);
      drawMyTextNDC(0.15,0.27,0.03,Form("%s:[%g ~ %g]", CompareType.Data(),xlow,xup),kRed);
      drawMyTextNDC(0.15,0.24,0.03,Form("Mean: %2.2f #pm %2.3f",gauss_fit->GetParameter(1),gauss_fit->GetParError(1)),kBlue);
      drawMyTextNDC(0.15,0.21,0.03,Form("Sigma: %2.2f #pm %2.3f",gauss_fit->GetParameter(2),gauss_fit->GetParError(2)),kBlue);
      //drawMyTextNDC(0.15,0.15,0.03,Form("Mean2: %2.2f #pm %2.3f",(gauss_fit->GetParameter(4)+gauss_fit->GetParameter(1)),gauss_fit->GetParError(4)),kBlue);
      //drawMyTextNDC(0.15,0.18,0.03,Form("Sigma2: %2.2f #pm %2.3f",gauss_fit->GetParameter(5),gauss_fit->GetParError(5)),kBlue);
      Double_t chi2 = gauss_fit->GetChisquare();
      Int_t ndf = gauss_fit->GetNDF();
      double chi2_ndf = (ndf > 0) ? chi2 / ndf : -1;
      drawMyTextNDC(0.15, 0.12, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2, ndf, chi2_ndf), kBlue);
      if(PrintDetailfits)
      {
        TString saving_path;
        if(runInfo == "total"){
          saving_path = Form("./figurePlots/%s/detailPlots/fitgraphs/",passname.Data());
        }else{
          saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/fitgraphs/",passname.Data(),runInfo.Data());
        }
        saving_path = create_folder(saving_path);
        TString savingname = Form("dEdxFit_1_Gauss_%s_%s_%g_%g_run_%s_%s.pdf",Species.Data(),xAxisType.Data(),xlow,xup,runInfo.Data(),passname.Data());
        pad->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
      }
      CanvasFit->cd(i)->Update();
    }

    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString savingname = Form("dEdxFit_1_Gauss_total_%s_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
    }
    delete CanvasFit;

    TCanvas* mean_sigma_canvas = GetCanvas(Form("Mean and Sigma Comparison:%s_%s",Species.Data(),passname.Data()),10,10,580,300,1,1,0.02,0.1,0.1,0.01);
    mean_sigma_canvas->Divide(2,1);
    TGraphErrors *graph_mean_1 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_sigma_1 = new TGraphErrors(nBinsX);
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = mean_hist_1->GetBinCenter(i);
      double y = mean_hist_1->GetBinContent(i);
      double ex = mean_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_mean_1->SetPoint(i-1, x, y);
      graph_mean_1->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = sigma_hist_1->GetBinCenter(i);
      double y = sigma_hist_1->GetBinContent(i);
      double ex = sigma_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_sigma_1->SetPoint(i-1, x, y);
      graph_sigma_1->SetPointError(i-1, ex, ey);
    }
    //Draw mean graph
    mean_sigma_canvas->cd(1);
    mean_hist_1->SetTitle("");
    SetTitleTH1(mean_hist_1,"dEdxFit_Mean",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(mean_hist_1,ySLow,ySHigh,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(mean_hist_1,"",24,1,0,0);
    mean_hist_1->Draw();
    SetMarkerTH1(graph_mean_1,"",20,1,2,2);
    graph_mean_1->Draw("SAMEPE");
    TLegend *legend_1 = new TLegend(0.45,0.57,0.6,0.67);
    legend_1->AddEntry((TObject*)0, Form("dEdxvs%s_Mean:%s",xAxisType.Data(),passname.Data()), "");
    legend_1->AddEntry(graph_mean_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_1->SetBorderSize(0);
    legend_1->SetFillStyle(0);
    legend_1->SetTextSize(0.04);
    legend_1 ->SetTextFont(22);
    legend_1->Draw("SAME");
    //Draw sigma graph
    mean_sigma_canvas->cd(2);
    sigma_hist_1->SetTitle("");
    SetTitleTH1(sigma_hist_1,"dEdxFit_Sigma",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(sigma_hist_1,0,20,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(sigma_hist_1,"",24,1,0,0);
    sigma_hist_1->Draw();
    SetMarkerTH1(graph_sigma_1,"",20,1,2,2);
    graph_sigma_1->Draw("SAMEPE");
    TLegend *legend_2 = new TLegend(0.45,0.57,0.6,0.67);
    legend_2->AddEntry((TObject*)0, Form("dEdxvs%s_Sigma:%s",xAxisType.Data(),passname.Data()), "");
    legend_2->AddEntry(graph_sigma_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_2->SetBorderSize(0);
    legend_2->SetFillStyle(0);
    legend_2->SetTextSize(0.04);
    legend_2 ->SetTextFont(22);
    legend_2->Draw("SAME");
    mean_sigma_canvas->Update();
    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString saving_name = Form("dEdxvs_%s_1_Gauss_Fit_Mean_Sigma_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      mean_sigma_canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
    }
    delete mean_sigma_canvas;
}

void HistogramManagerTPC::Gauss_FitSlicesY_Prot(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits) {
  cout<<"Gauss_FitSlicesY_Prot"<<endl;
    Double_t xSLow = 0, xSHigh = 0;
    Double_t xSLow_dEdx = 0, xSHigh_dEdx = 210;
    Double_t ySLow = 40, ySHigh = 220;
    TString runInfo = savingname(13,savingname.Length()-13);
    TString xAxisType = savingname(9,3);
    TString CompareType;

    TString xLabels[] = {"Run", "P_{in} (GeV/c)", "#eta", "N_{cl}", "#beta#gamma"};
    Double_t xRanges[][2] = {{0, 0}, {0, 11}, {-1, 1}, {50, 160}, {0,20000}};
    Double_t yRanges[][2] = {{40, 220}, {40, 220}, {40, 220}, {40, 220},{40, 220}};

    if (xAxisType == "Pin") { CompareType = xLabels[1]; xSLow = xRanges[1][0]; xSHigh = xRanges[1][1]; ySLow = yRanges[1][0]; ySHigh = yRanges[1][1]; }
    else if (xAxisType == "Eta") { CompareType = xLabels[2]; xSLow = xRanges[2][0]; xSHigh = xRanges[2][1]; ySLow = yRanges[2][0]; ySHigh = yRanges[2][1]; }
    else if (xAxisType == "Ncl") { CompareType = xLabels[3]; xSLow = xRanges[3][0]; xSHigh = xRanges[3][1]; ySLow = yRanges[3][0]; ySHigh = yRanges[3][1]; }
    else if (xAxisType == "BGa") { CompareType = xLabels[4]; xSLow = xRanges[4][0]; xSHigh = xRanges[4][1]; ySLow = yRanges[4][0]; ySHigh = yRanges[4][1]; }
    else { CompareType = xLabels[0]; }

    TString Species = savingname(0,8);
    int nBinsX = hist2d->GetNbinsX();
    TAxis* xAxis = hist2d->GetXaxis();
    Double_t xBins[nBinsX+1];
    for (int i = 0; i <= nBinsX; ++i) xBins[i] = xAxis->GetBinLowEdge(i + 1);
    xBins[nBinsX] = xAxis->GetBinUpEdge(nBinsX);

    mean_hist_1 = new TH1F(Form("%s_fitmean", hist2d->GetTitle()), "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist_1 = new TH1F(Form("%s_fitsigma", hist2d->GetTitle()), "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);

    TCanvas *CanvasFit = GetCanvas(Form("dEdxFitTotal_%speriod_%s",savingname.Data(),passname.Data()),10,10,500,580,1,1,0.02,0.1,0.1,0.01);
    int nCols = std::ceil(std::sqrt(nBinsX));
    int nRows = std::ceil((double)nBinsX / nCols);
    CanvasFit->Divide(nCols,nRows);
    CanvasFit->SetTicks();
    CanvasFit->SetGrid();
    CanvasFit->SetGridy();

    for (int i = 1; i <= nBinsX; ++i)
    {
      CanvasFit->cd(i);
      TPad* pad = (TPad*)CanvasFit->GetPad(i);
      double xlow = hist2d->GetXaxis()->GetBinLowEdge(i);
      double xup = hist2d->GetXaxis()->GetBinUpEdge(i);
      TH1D* proj_hist = hist2d->ProjectionY(Form("proj_hist_%d", i), i, i);

      Double_t min_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-2*proj_hist->GetRMS();
      Double_t max_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+2*proj_hist->GetRMS();
      TF1* gauss_fit = new TF1("gauss_fit", "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      gauss_fit->SetParameter(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin()));
      gauss_fit->SetParLimits(1,10,210);
      gauss_fit->SetParameter(2,8);
      gauss_fit->SetParLimits(2,0.5,80);
      gauss_fit->SetLineWidth(3);
      gauss_fit->SetLineColor(kRed);

      if (min_fit < xSLow_dEdx) min_fit = xSLow_dEdx;
      if (max_fit > xSHigh_dEdx) max_fit = xSHigh_dEdx;

      SetTitleTH1(proj_hist,Form("Counts(%s)",Species.Data()),0.04,0.9,"dEdx",0.04,0.9);
      SetAxisTH1(proj_hist,0,0,xSLow_dEdx,xSHigh_dEdx,0.04,0.04);
      SetMarkerTH1(proj_hist,"",24,0.2,2,2);
      proj_hist->Draw("PE");
      proj_hist->Fit(gauss_fit, "MRE", "I",min_fit,max_fit);

      double mean = gauss_fit->GetParameter(1);
      double sigma = gauss_fit->GetParameter(2);

      mean_hist_1->SetBinContent(i, mean);
      sigma_hist_1->SetBinContent(i, sigma);

      TLegend *legend = new TLegend(0.15,0.77,0.35,0.87);
      legend->AddEntry(proj_hist,Form("Data %s",passname.Data()),"P");
      legend->AddEntry((TObject*)0,Form("Run_%s",runInfo.Data()),"");
      legend->AddEntry(gauss_fit,"Gauss fit","l");
      legend->SetTextSize(0.03);
      legend->SetBorderSize(0);
      legend->Draw("SAME");

      drawMyTextNDC(0.15,0.3,0.03,Form("Species: %s",Species.Data()),kRed);
      drawMyTextNDC(0.15,0.27,0.03,Form("%s:[%g ~ %g]", CompareType.Data(),xlow,xup),kRed);
      drawMyTextNDC(0.15,0.24,0.03,Form("Mean: %2.2f #pm %2.3f",gauss_fit->GetParameter(1),gauss_fit->GetParError(1)),kBlue);
      drawMyTextNDC(0.15,0.21,0.03,Form("Sigma: %2.2f #pm %2.3f",gauss_fit->GetParameter(2),gauss_fit->GetParError(2)),kBlue);
      Double_t chi2 = gauss_fit->GetChisquare();
      Int_t ndf = gauss_fit->GetNDF();
      double chi2_ndf = (ndf > 0) ? chi2 / ndf : -1;
      drawMyTextNDC(0.15, 0.18, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2, ndf, chi2_ndf), kBlue);
      if(PrintDetailfits)
      {
        TString saving_path;
        if(runInfo == "total"){
          saving_path = Form("./figurePlots/%s/detailPlots/fitgraphs/",passname.Data());
        }else{
          saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/fitgraphs/",passname.Data(),runInfo.Data());
        }
        saving_path = create_folder(saving_path);
        TString savingname = Form("dEdxFit_1_Gauss_%s_%s_%g_%g_run_%s_%s.pdf",Species.Data(),xAxisType.Data(),xlow,xup,runInfo.Data(),passname.Data());
        pad->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
      }
      CanvasFit->cd(i)->Update();
    }

    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString savingname = Form("dEdxFit_1_Gauss_total_%s_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
    }
    delete CanvasFit;

    TCanvas* mean_sigma_canvas = GetCanvas(Form("Mean and Sigma Comparison:%s_%s",Species.Data(),passname.Data()),10,10,580,300,1,1,0.02,0.1,0.1,0.01);
    mean_sigma_canvas->Divide(2,1);
    TGraphErrors *graph_mean_1 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_sigma_1 = new TGraphErrors(nBinsX);
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = mean_hist_1->GetBinCenter(i);
      double y = mean_hist_1->GetBinContent(i);
      double ex = mean_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_mean_1->SetPoint(i-1, x, y);
      graph_mean_1->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = sigma_hist_1->GetBinCenter(i);
      double y = sigma_hist_1->GetBinContent(i);
      double ex = sigma_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_sigma_1->SetPoint(i-1, x, y);
      graph_sigma_1->SetPointError(i-1, ex, ey);
    }
    mean_sigma_canvas->cd(1);
    mean_hist_1->SetTitle("");
    SetTitleTH1(mean_hist_1,"dEdxFit_Mean",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(mean_hist_1,ySLow,ySHigh,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(mean_hist_1,"",24,1,0,0);
    mean_hist_1->Draw();
    SetMarkerTH1(graph_mean_1,"",20,1,2,2);
    graph_mean_1->Draw("SAMEPE");
    TLegend *legend_1 = new TLegend(0.45,0.57,0.6,0.67);
    legend_1->AddEntry((TObject*)0, Form("dEdxvs%s_Mean:%s",xAxisType.Data(),passname.Data()), "");
    legend_1->AddEntry(graph_mean_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_1->SetBorderSize(0);
    legend_1->SetFillStyle(0);
    legend_1->SetTextSize(0.04);
    legend_1 ->SetTextFont(22);
    legend_1->Draw("SAME");
    mean_sigma_canvas->cd(2);
    sigma_hist_1->SetTitle("");
    SetTitleTH1(sigma_hist_1,"dEdxFit_Sigma",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(sigma_hist_1,0,80,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(sigma_hist_1,"",24,1,0,0);
    sigma_hist_1->Draw();
    SetMarkerTH1(graph_sigma_1,"",20,1,2,2);
    graph_sigma_1->Draw("SAMEPE");
    TLegend *legend_2 = new TLegend(0.45,0.57,0.6,0.67);
    legend_2->AddEntry((TObject*)0, Form("dEdxvs%s_Sigma:%s",xAxisType.Data(),passname.Data()), "");
    legend_2->AddEntry(graph_sigma_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_2->SetBorderSize(0);
    legend_2->SetFillStyle(0);
    legend_2->SetTextSize(0.04);
    legend_2 ->SetTextFont(22);
    legend_2->Draw("SAME");
    mean_sigma_canvas->Update();
    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString saving_name = Form("dEdxvs_%s_1_Gauss_Fit_Mean_Sigma_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      mean_sigma_canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
    }
    delete mean_sigma_canvas;
}

void HistogramManagerTPC::Gauss_FitSlicesY(TH2* hist2d, TH1*& mean_hist_1, TH1*& sigma_hist_1, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits) {
  cout<<"Gauss_FitSlicesY222"<<endl;
  //savingname example Elec_V0 _Pin_553660 / Prot_TPC_Ncl_total
    Double_t xSLow = 0, xSHigh = 0;
    Double_t xSLow_dEdx = 0, xSHigh_dEdx = 140;
    Double_t ySLow = 40, ySHigh = 80;
    TString runInfo = savingname(13,savingname.Length()-13);
    TString xAxisType = savingname(9,3);
    TString CompareType;

    TString xLabels[] = {"Run", "P_{in} (GeV/c)", "#eta", "N_{cl}", "#beta#gamma"};
    Double_t xRanges[][2] = {{0, 0}, {0, 11}, {-1, 1}, {50, 160}, {0,20000}};
    Double_t yRanges[][2] = {{40, 80}, {40, 120}, {40, 100}, {40, 120},{0,210}};

    if (xAxisType == "Pin") { CompareType = xLabels[1]; xSLow = xRanges[1][0]; xSHigh = xRanges[1][1]; ySLow = yRanges[1][0]; ySHigh = yRanges[1][1]; }
    else if (xAxisType == "Eta") { CompareType = xLabels[2]; xSLow = xRanges[2][0]; xSHigh = xRanges[2][1]; ySLow = yRanges[2][0]; ySHigh = yRanges[2][1]; }
    else if (xAxisType == "Ncl") { CompareType = xLabels[3]; xSLow = xRanges[3][0]; xSHigh = xRanges[3][1]; ySLow = yRanges[3][0]; ySHigh = yRanges[3][1]; }
    else if (xAxisType == "BGa") { CompareType = xLabels[4]; xSLow = xRanges[4][0]; xSHigh = xRanges[4][1]; ySLow = yRanges[4][0]; ySHigh = yRanges[4][1]; }
    else { CompareType = xLabels[0]; }

    TString Species = savingname(0,8);
    int nBinsX = hist2d->GetNbinsX();
    TAxis* xAxis = hist2d->GetXaxis();
    Double_t xBins[nBinsX+1];
    for (int i = 0; i <= nBinsX; ++i) xBins[i] = xAxis->GetBinLowEdge(i + 1);
    xBins[nBinsX] = xAxis->GetBinUpEdge(nBinsX);

    mean_hist_1 = new TH1F(Form("%s_fitmean", hist2d->GetTitle()), "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist_1 = new TH1F(Form("%s_fitsigma", hist2d->GetTitle()), "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);

    TCanvas *CanvasFit = GetCanvas(Form("dEdxFitTotal_%speriod_%s",savingname.Data(),passname.Data()),10,10,500,580,1,1,0.02,0.1,0.1,0.01);
    int nCols = std::ceil(std::sqrt(nBinsX));
    int nRows = std::ceil((double)nBinsX / nCols);
    CanvasFit->Divide(nCols,nRows);
    CanvasFit->SetTicks();
    CanvasFit->SetGrid();
    CanvasFit->SetGridy();

    for (int i = 1; i <= nBinsX; ++i)
    {
      CanvasFit->cd(i);
      TPad* pad = (TPad*)CanvasFit->GetPad(i);
      double xlow = hist2d->GetXaxis()->GetBinLowEdge(i);
      double xup = hist2d->GetXaxis()->GetBinUpEdge(i);
      TH1D* proj_hist = hist2d->ProjectionY(Form("proj_hist_%d", i), i, i);

      TF1* gauss_fit = new TF1("gauss_fit", "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      gauss_fit->SetParameter(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin()));
      gauss_fit->SetParLimits(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-20,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+20);
      gauss_fit->SetParameter(2,5);
      gauss_fit->SetParLimits(2,0.5,20);
      gauss_fit->SetLineWidth(3);
      gauss_fit->SetLineColor(kRed);

      Double_t min_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-2*proj_hist->GetRMS();
      Double_t max_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+2*proj_hist->GetRMS();
      if (min_fit < xSLow_dEdx) min_fit = xSLow_dEdx;
      if (max_fit > xSHigh_dEdx) max_fit = xSHigh_dEdx;

      SetTitleTH1(proj_hist,Form("Counts(%s)",Species.Data()),0.04,0.9,"dEdx",0.04,0.9);
      SetAxisTH1(proj_hist,0,0,xSLow_dEdx,xSHigh_dEdx,0.04,0.04);
      SetMarkerTH1(proj_hist,"",24,0.2,2,2);
      proj_hist->Draw("PE");
      proj_hist->Fit(gauss_fit, "MRE", "I",min_fit,max_fit);

      double mean = gauss_fit->GetParameter(1);
      double sigma = gauss_fit->GetParameter(2);

      mean_hist_1->SetBinContent(i, mean);
      sigma_hist_1->SetBinContent(i, sigma);

      TLegend *legend = new TLegend(0.15,0.77,0.35,0.87);
      legend->AddEntry(proj_hist,Form("Data %s",passname.Data()),"P");
      legend->AddEntry((TObject*)0,Form("Run_%s",runInfo.Data()),"");
      legend->AddEntry(gauss_fit,"Gauss fit","l");
      legend->SetTextSize(0.03);
      legend->SetBorderSize(0);
      legend->Draw("SAME");

      drawMyTextNDC(0.15,0.3,0.03,Form("Species: %s",Species.Data()),kRed);
      drawMyTextNDC(0.15,0.27,0.03,Form("%s:[%g ~ %g]", CompareType.Data(),xlow,xup),kRed);
      drawMyTextNDC(0.15,0.24,0.03,Form("Mean: %2.2f #pm %2.3f",gauss_fit->GetParameter(1),gauss_fit->GetParError(1)),kBlue);
      drawMyTextNDC(0.15,0.21,0.03,Form("Sigma: %2.2f #pm %2.3f",gauss_fit->GetParameter(2),gauss_fit->GetParError(2)),kBlue);
      Double_t chi2 = gauss_fit->GetChisquare();
      Int_t ndf = gauss_fit->GetNDF();
      double chi2_ndf = (ndf > 0) ? chi2 / ndf : -1;
      drawMyTextNDC(0.15, 0.18, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2, ndf, chi2_ndf), kBlue);
      if(PrintDetailfits)
      {
        TString saving_path;
        if(runInfo == "total"){
          saving_path = Form("./figurePlots/%s/detailPlots/fitgraphs/",passname.Data());
        }else{
          saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/fitgraphs/",passname.Data(),runInfo.Data());
        }
        saving_path = create_folder(saving_path);
        TString savingname = Form("dEdxFit_1_Gauss_%s_%s_%g_%g_run_%s_%s.pdf",Species.Data(),xAxisType.Data(),xlow,xup,runInfo.Data(),passname.Data());
        pad->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
      }
      CanvasFit->cd(i)->Update();
    }

    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString savingname = Form("dEdxFit_1_Gauss_total_%s_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
    }
    delete CanvasFit;

    TCanvas* mean_sigma_canvas = GetCanvas(Form("Mean and Sigma Comparison:%s_%s",Species.Data(),passname.Data()),10,10,580,300,1,1,0.02,0.1,0.1,0.01);
    mean_sigma_canvas->Divide(2,1);
    TGraphErrors *graph_mean_1 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_sigma_1 = new TGraphErrors(nBinsX);
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = mean_hist_1->GetBinCenter(i);
      double y = mean_hist_1->GetBinContent(i);
      double ex = mean_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_mean_1->SetPoint(i-1, x, y);
      graph_mean_1->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = sigma_hist_1->GetBinCenter(i);
      double y = sigma_hist_1->GetBinContent(i);
      double ex = sigma_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_sigma_1->SetPoint(i-1, x, y);
      graph_sigma_1->SetPointError(i-1, ex, ey);
    }
    //Draw mean graph
    mean_sigma_canvas->cd(1);
    mean_hist_1->SetTitle("");
    SetTitleTH1(mean_hist_1,"dEdxFit_Mean",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(mean_hist_1,ySLow,ySHigh,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(mean_hist_1,"",24,1,0,0);
    mean_hist_1->Draw();
    SetMarkerTH1(graph_mean_1,"",20,1,2,2);
    graph_mean_1->Draw("SAMEPE");
    TLegend *legend_1 = new TLegend(0.45,0.57,0.6,0.67);
    legend_1->AddEntry((TObject*)0, Form("dEdxvs%s_Mean:%s",xAxisType.Data(),passname.Data()), "");
    legend_1->AddEntry(graph_mean_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_1->SetBorderSize(0);
    legend_1->SetFillStyle(0);
    legend_1->SetTextSize(0.04);
    legend_1 ->SetTextFont(22);
    legend_1->Draw("SAME");
    //Draw sigma graph
    mean_sigma_canvas->cd(2);
    sigma_hist_1->SetTitle("");
    SetTitleTH1(sigma_hist_1,"dEdxFit_Sigma",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(sigma_hist_1,0,20,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(sigma_hist_1,"",24,1,0,0);
    sigma_hist_1->Draw();
    SetMarkerTH1(graph_sigma_1,"",20,1,2,2);
    graph_sigma_1->Draw("SAMEPE");
    TLegend *legend_2 = new TLegend(0.45,0.57,0.6,0.67);
    legend_2->AddEntry((TObject*)0, Form("dEdxvs%s_Sigma:%s",xAxisType.Data(),passname.Data()), "");
    legend_2->AddEntry(graph_sigma_1,Form("Data %s_run_%s",Species.Data(),runInfo.Data()),"P");
    legend_2->SetBorderSize(0);
    legend_2->SetFillStyle(0);
    legend_2->SetTextSize(0.04);
    legend_2 ->SetTextFont(22);
    legend_2->Draw("SAME");
    mean_sigma_canvas->Update();
    if(Print)
    {
      TString saving_path;
      if(runInfo == "total"){
        saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      }else{
        saving_path = Form("./figurePlots/%s/detailPlots/runfigures/%s/",passname.Data(),runInfo.Data());
      }
      saving_path = create_folder(saving_path);
      TString saving_name = Form("dEdxvs_%s_1_Gauss_Fit_Mean_Sigma_%s_run_%s_%s.pdf",xAxisType.Data(),Species.Data(),runInfo.Data(),passname.Data());
      mean_sigma_canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
    }
    delete mean_sigma_canvas;
}

void HistogramManagerTPC::Gauss_FitSlicesY(TH2* hist2d_1, TH2* hist2d_2, TH1*& mean_hist_1, TH1*& sigma_hist_1, TH1*& mean_hist_2, TH1*& sigma_hist_2, TString passname, TString savingname, Bool_t Print, Bool_t PrintDetailfits) {
  cout<<"Gauss_FitSlicesY333"<<endl;
    Double_t xSLow = 0, xSHigh = 0;
    Double_t xSLow_dEdx = 10, xSHigh_dEdx = 150;
    Double_t ySLow = 40, ySHigh = 80;
    TString xAxisType = savingname(9,3);
    TString CompareType;

    if(xAxisType =="Run") CompareType = "Run";
    else if(xAxisType =="Pin") {
      CompareType = "P_{in} (Gev/c)";
      xSLow = 0; xSHigh = 11;
    }else if(xAxisType =="Eta"){
      CompareType = "#eta";
      xSLow = -1; xSHigh = 1;
    }else if(xAxisType =="Ncl"){
      CompareType = "N_{cl}";
      xSLow = 50; xSHigh = 160;
    }


    TString Species = savingname(0,8);
    int nBinsX = hist2d_1->GetNbinsX();
    TAxis* xAxis = hist2d_1->GetXaxis();
    Double_t xBins[nBinsX+1];
    for (int i = 0; i <= nBinsX; ++i)
    {
      xBins[i] = xAxis->GetBinLowEdge(i + 1);
    }
    xBins[nBinsX] = xAxis->GetBinUpEdge(nBinsX);

    mean_hist_1 = new TH1F(Form("%s_fitmean", hist2d_1->GetTitle()), "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist_1 = new TH1F(Form("%s_fitsigma", hist2d_1->GetTitle()), "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);
    mean_hist_2 = new TH1F(Form("%s_fitmean", hist2d_2->GetTitle()), "Mean of Gaussian Fit;X;Mean", nBinsX, xBins);
    sigma_hist_2 = new TH1F(Form("%s_fitsigma", hist2d_2->GetTitle()), "Sigma of Gaussian Fit;X;Sigma", nBinsX, xBins);

    TCanvas *CanvasFit = GetCanvas(Form("dEdxFitTotal_%speriod_%s",savingname.Data(),passname.Data()),10,10,500,580,1,1,0.02,0.1,0.1,0.01);
    int nCols = std::ceil(std::sqrt(nBinsX));
    int nRows = std::ceil((double)nBinsX / nCols);
    CanvasFit->Divide(nCols,nRows);
    CanvasFit->SetTicks();
    CanvasFit->SetGrid();
    CanvasFit->SetGridy();
    for (int i = 1; i <= nBinsX; ++i)
    {
      CanvasFit->cd(i);
      TPad* pad = (TPad*)CanvasFit->GetPad(i);
      double xlow = hist2d_1->GetXaxis()->GetBinLowEdge(i);
      double xup = hist2d_1->GetXaxis()->GetBinUpEdge(i);
      TH1D* proj_hist = hist2d_1->ProjectionY(Form("proj_hist_%d", i), i, i);
      proj_hist->Sumw2();
      TH1D* proj_hist_2 = hist2d_2->ProjectionY(Form("proj_hist_2_%d", i), i, i);
      TF1* gauss_fit = new TF1(Form("total_%d", i), "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      //gauss_fit->SetParameter(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin()));
      gauss_fit->SetParLimits(1,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-20,proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+20);
      gauss_fit->SetParameter(2,1);
      gauss_fit->SetParLimits(2,0.5,20);
      gauss_fit->SetLineWidth(3);
      gauss_fit->SetLineColor(kRed);
      TF1* gauss_fit_2 = new TF1("gauss_fit_2", "[0]*TMath::Gaus(x,[1],[2],1)", 10, 210);
      gauss_fit_2->SetParameter(1,proj_hist_2->GetBinCenter(proj_hist_2->GetMaximumBin()));
      gauss_fit_2->SetParLimits(1,proj_hist_2->GetBinCenter(proj_hist_2->GetMaximumBin())-20,proj_hist_2->GetBinCenter(proj_hist->GetMaximumBin())+20);
      gauss_fit_2->SetParameter(2,1);
      gauss_fit_2->SetParLimits(2,0.5,20);
      gauss_fit_2->SetLineWidth(3);
      gauss_fit_2->SetLineColor(kBlue);

      Double_t min_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())-2*proj_hist->GetRMS();
      Double_t max_fit=proj_hist->GetBinCenter(proj_hist->GetMaximumBin())+2*proj_hist->GetRMS();
      if (min_fit < xSLow_dEdx) min_fit = xSLow_dEdx;
      if (max_fit > xSHigh_dEdx) max_fit = xSHigh_dEdx;

      Double_t min_fit_2=proj_hist_2->GetBinCenter(proj_hist_2->GetMaximumBin())-2*proj_hist_2->GetRMS();
      Double_t max_fit_2=proj_hist_2->GetBinCenter(proj_hist_2->GetMaximumBin())+2*proj_hist_2->GetRMS();
      if (min_fit_2 < xSLow_dEdx) min_fit_2 = xSLow_dEdx;
      if (max_fit_2 > xSHigh_dEdx) max_fit_2 = xSHigh_dEdx;

      SetTitleTH1(proj_hist,Form("Counts(%s)",Species.Data()),0.04,0.9,"dEdx",0.04,0.9);
      SetAxisTH1(proj_hist,0,0,xSLow_dEdx,xSHigh_dEdx,0.04,0.04);
      SetMarkerTH1(proj_hist,"",24,0.2,2,2);
      proj_hist->Draw("PE");
      proj_hist->Fit(gauss_fit, "MRE", "I",min_fit,max_fit);

      SetTitleTH1(proj_hist_2,Form("Counts(%s)",Species.Data()),0.04,0.9,"dEdx",0.04,0.9);
      SetAxisTH1(proj_hist_2,0,0,xSLow_dEdx,xSHigh_dEdx,0.04,0.04);
      SetMarkerTH1(proj_hist_2,"",24,0.2,4,4);
      proj_hist_2->Draw("SAMEPE");
      proj_hist_2->Fit(gauss_fit_2, "MRE", "I",min_fit_2,max_fit_2);

      double mean = gauss_fit->GetParameter(1);
      double sigma = gauss_fit->GetParameter(2);
      double mean_2 = gauss_fit_2->GetParameter(1);
      double sigma_2 = gauss_fit_2->GetParameter(2);

      mean_hist_1->SetBinContent(i, mean);
      sigma_hist_1->SetBinContent(i, sigma);
      mean_hist_2->SetBinContent(i, mean_2);
      sigma_hist_2->SetBinContent(i, sigma_2);
      TString binLabel = xAxis->GetBinLabel(i);
      mean_hist_1->GetXaxis()->SetBinLabel(i, binLabel);
      sigma_hist_1->GetXaxis()->SetBinLabel(i, binLabel);
      mean_hist_2->GetXaxis()->SetBinLabel(i, binLabel);
      sigma_hist_2->GetXaxis()->SetBinLabel(i, binLabel);

      TLegend *legend = new TLegend(0.15,0.77,0.35,0.87);
      if(xAxisType=="Run"){
        legend->AddEntry((TObject*)0,Form("Period: %s",passname.Data()),"");
        legend->AddEntry(proj_hist,Form("Data %s_Pos",Species.Data()),"P");
        legend->AddEntry(proj_hist_2,Form("Data %s_Neg",Species.Data()),"P");
        legend->AddEntry(gauss_fit,"Gauss fit_1","l");
        legend->AddEntry(gauss_fit_2,"Gauss fit_2","l");
        legend->SetTextSize(0.03);
        legend->SetBorderSize(0);
        legend->Draw("SAME");
      }else{
        legend->AddEntry(proj_hist,Form("Data %s",passname.Data()),"P");
        legend->AddEntry(proj_hist_2,Form("Data %s",passname.Data()),"P");
        legend->AddEntry(gauss_fit,"Gauss fit_1","l");
        legend->AddEntry(gauss_fit_2,"Gauss fit_2","l");
        legend->SetTextSize(0.03);
        legend->SetBorderSize(0);
        legend->Draw("SAME");
      }

      double chi2_1 = gauss_fit->GetChisquare();
      double ndf_1 = gauss_fit->GetNDF();
      double chi2_ndf_1 = (ndf_1 > 0) ? chi2_1 / ndf_1 : 0;

      double chi2_2 = gauss_fit_2->GetChisquare();
      double ndf_2 = gauss_fit_2->GetNDF();
      double chi2_ndf_2 = (ndf_2 > 0) ? chi2_2 / ndf_2 : 0;

      if(xAxisType=="Run"){
        drawMyTextNDC(0.15,0.3, 0.03,Form("Run: %s", hist2d_1->GetXaxis()->GetBinLabel(i)),kRed);
        drawMyTextNDC(0.15,0.27,0.03,Form("Mean1: %2.2f #pm %2.3f; Mean2: %2.2f #pm %2.3f",gauss_fit->GetParameter(1),gauss_fit->GetParError(1),gauss_fit_2->GetParameter(1),gauss_fit_2->GetParError(1)),kBlack);
        drawMyTextNDC(0.15,0.24,0.03,Form("Sigma1: %2.2f #pm %2.3f; Sigma2: %2.2f #pm %2.3f",gauss_fit->GetParameter(2),gauss_fit->GetParError(2),gauss_fit_2->GetParameter(2),gauss_fit_2->GetParError(2)),kBlack);
        drawMyTextNDC(0.15,0.21, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2_1, ndf_1, chi2_ndf_1), kBlack);
        drawMyTextNDC(0.15,0.18, 0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2_2, ndf_2, chi2_ndf_2), kBlack);
      }else{
        drawMyTextNDC(0.15,0.3, 0.03,Form("Species: %s",Species.Data()),kRed);
        drawMyTextNDC(0.15,0.27,0.03,Form("%s:[%g - %g]", CompareType.Data(),xlow,xup),kRed);
        drawMyTextNDC(0.15,0.24,0.03,Form("Mean: %2.2f #pm %2.3f",gauss_fit->GetParameter(1),gauss_fit->GetParError(1)),kBlue);
        drawMyTextNDC(0.15,0.21,0.03,Form("Sigma: %2.2f #pm %2.3f",gauss_fit->GetParameter(2),gauss_fit->GetParError(2)),kBlue);
        drawMyTextNDC(0.15,0.18,0.03, Form("Fit #chi^{2}/NDF: %2.2f/%d = %2.2f", chi2_1, ndf_1, chi2_ndf_1), kBlue);
      }

      if(PrintDetailfits){
        TString saving_path = Form("./figurePlots/%s/detailPlots/fitgraphs/",passname.Data());
        saving_path = create_folder(saving_path);
        TString savingname = Form("dEdxFit_1_Gauss_%s_Run_%s_%s.pdf",Species.Data(),hist2d_1->GetXaxis()->GetBinLabel(i),passname.Data());
        pad->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
      }
      CanvasFit->cd(i)->Update();
    }

    if(Print){
      TString saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      saving_path = create_folder(saving_path);
      TString savingname = Form("dEdxFit_1_Gauss_total_%s_%s_%s.pdf",xAxisType.Data(),Species.Data(),passname.Data());
      CanvasFit->SaveAs(Form("%s%s",saving_path.Data(),savingname.Data()));
    }

    delete CanvasFit;

    TCanvas* mean_sigma_canvas = GetCanvas(Form("Mean and Sigma Comparison:%s_%s",Species.Data(),passname.Data()),10,10,580,300,1,1,0.02,0.1,0.1,0.01);
    mean_sigma_canvas->Divide(2,1);
    TGraphErrors *graph_mean_1 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_mean_2 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_sigma_1 = new TGraphErrors(nBinsX);
    TGraphErrors *graph_sigma_2 = new TGraphErrors(nBinsX);
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = mean_hist_1->GetBinCenter(i);
      double y = mean_hist_1->GetBinContent(i);
      double ex = mean_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_mean_1->SetPoint(i-1, x, y);
      graph_mean_1->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = mean_hist_2->GetBinCenter(i);
      double y = mean_hist_2->GetBinContent(i);
      double ex = mean_hist_2->GetBinWidth(i) / 2;
      double ey = 0;
      graph_mean_2->SetPoint(i-1, x, y);
      graph_mean_2->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = sigma_hist_1->GetBinCenter(i);
      double y = sigma_hist_1->GetBinContent(i);
      double ex = sigma_hist_1->GetBinWidth(i) / 2;
      double ey = 0;
      graph_sigma_1->SetPoint(i-1, x, y);
      graph_sigma_1->SetPointError(i-1, ex, ey);
    }
    for (int i = 1; i <= nBinsX; ++i)
    {
      double x = sigma_hist_2->GetBinCenter(i);
      double y = sigma_hist_2->GetBinContent(i);
      double ex = sigma_hist_2->GetBinWidth(i) / 2;
      double ey = 0;
      graph_sigma_2->SetPoint(i-1, x, y);
      graph_sigma_2->SetPointError(i-1, ex, ey);
    }
    //Draw mean graph
    mean_sigma_canvas->cd(1);
    mean_hist_1->SetTitle("");
    SetTitleTH1(mean_hist_1,"dEdxFit_Mean",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(mean_hist_1,ySLow,ySHigh,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(mean_hist_1,"",24,1,0,0);
    mean_hist_1->Draw();
    SetMarkerTH1(graph_mean_1,"",20,1,2,2);
    SetMarkerTH1(graph_mean_2,"",20,1,4,4);
    graph_mean_1->Draw("SAMEPE");
    graph_mean_2->Draw("SAMEPE");
    TLegend *legend_1 = new TLegend(0.45,0.57,0.6,0.67);
    legend_1->AddEntry((TObject*)0, Form("Mean:%s",passname.Data()), "");
    legend_1->AddEntry(graph_mean_1,Form("Data %s_Pos",Species.Data()),"P");
    legend_1->AddEntry(graph_mean_2,Form("Data %s_Neg",Species.Data()),"P");
    legend_1->SetBorderSize(0);
    legend_1->SetFillStyle(0);
    legend_1->SetTextSize(0.04);
    legend_1 ->SetTextFont(22);
    legend_1->Draw("SAME");
    //Draw sigma graph
    mean_sigma_canvas->cd(2);
    sigma_hist_1->SetTitle("");
    SetTitleTH1(sigma_hist_1,"dEdxFit_Sigma",0.04,0.9,CompareType.Data(),0.04,0.9);
    SetAxisTH1(sigma_hist_1,0,20,xSLow,xSHigh,0.04,0.04);
    SetMarkerTH1(sigma_hist_1,"",24,1,0,0);
    sigma_hist_1->Draw();
    SetMarkerTH1(graph_sigma_1,"",20,1,2,2);
    SetMarkerTH1(graph_sigma_2,"",20,1,4,4);
    graph_sigma_1->Draw("SAMEPE");
    graph_sigma_2->Draw("SAMEPE");
    TLegend *legend_2 = new TLegend(0.45,0.57,0.6,0.67);
    legend_2->AddEntry((TObject*)0, Form("Sigma:%s",passname.Data()), "");
    legend_2->AddEntry(graph_sigma_1,Form("Data %s_Pos",Species.Data()),"P");
    legend_2->AddEntry(graph_sigma_2,Form("Data %s_Neg",Species.Data()),"P");
    legend_2->SetBorderSize(0);
    legend_2->SetFillStyle(0);
    legend_2->SetTextSize(0.04);
    legend_2 ->SetTextFont(22);
    legend_2->Draw("SAME");
    mean_sigma_canvas->Update();
    if(Print)
    {
      TString saving_path = Form("./figurePlots/%s/puritycheck/",passname.Data());
      saving_path = create_folder(saving_path);
      TString saving_name = Form("dEdxvs_%s_1_Gauss_Fit_Mean_Sigma_%s_%s.pdf",xAxisType.Data(),Species.Data(),passname.Data());
      mean_sigma_canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
    }
    delete mean_sigma_canvas;
}