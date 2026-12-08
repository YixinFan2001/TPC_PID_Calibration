#include "TPCPIDSN.h"
#include <iostream>
#include <TStyle.h>
#include <TROOT.h>
#include <TFile.h>
#include <TKey.h>
#include <TH1F.h>




// Constructor
TPCPIDSN::TPCPIDSN(const TString& fileName) : HistogramManagerTPC(fileName) {}  // Corrected base class name

void TPCPIDSN::DrawComparison(TH2 *hNSigTPCPos, TH2 *hNSigTPCNeg, TH2 *hNSigTOFPos, TH2 *hNSigTOFNeg, TString name, Float_t fMass, TString passName,Float_t ySLow, Float_t ySHigh, Bool_t printFlag) {

  TLine *line;
  TLatex  *tex;
  TLegend *legend;
  Double_t yLblPos = 0.825, xLblPos = 0.85;
  Double_t xSLow = 0, xSHigh=2E4;
  ///Different Range for Electron:
  TString ParType1 = name(0,4);
  TString ParType2 = name(5,4);
  TString Compartype = name(10,3);
  TString ylable;
  if(Compartype == "Pin")
  {
    ylable = "P_{in} (GeV/c)";
    xSLow = 0, xSHigh = 11;
  }
  if(Compartype == "Eta")
  {
    ylable = "#eta";
    xSLow = -1; xSHigh = 1;
  }
  if(Compartype == "Tgl")
  {
    ylable = "Tgl";
    xSLow = -1; xSHigh = 1;
  }
  if(Compartype == "Ncl")
  {
    ylable = "TPCNcls";
    xSLow = 50; xSHigh = 160;
  }

  /*if(!strncmp(name,"Elec_V0",4)){
    xSLow = 140;
    xSHigh=2E4;
  }
  if(!strncmp(name,"Pion",4)){
    xSLow=0.44;
    xSHigh=105;
  }*/



  //--------- Do the slice fitting ------
  const char *histNamePos = hNSigTPCPos->GetName();
  hNSigTPCPos->GetYaxis()->SetRangeUser(-3.0,3.0);
  hNSigTPCPos->FitSlicesY();
  TH1D *hMeansHistPos = (TH1D*) gDirectory->Get(Form("%s_1",histNamePos));
  TH1D *hSigmaHistPos = (TH1D*) gDirectory->Get(Form("%s_2",histNamePos));

  const char *histNamePosTOF = hNSigTOFPos->GetName();
  hNSigTOFPos->GetYaxis()->SetRangeUser(-3.0,3.0);
  hNSigTOFPos->FitSlicesY();
  TH1D *hMeansHistPosTOF = (TH1D*) gDirectory->Get(Form("%s_1",histNamePosTOF));
  TH1D *hSigmaHistPosTOF = (TH1D*) gDirectory->Get(Form("%s_2",histNamePosTOF));

  const char *histNameNeg = hNSigTPCNeg->GetName();
  hNSigTPCNeg->GetYaxis()->SetRangeUser(-3.0,3.0);
  hNSigTPCNeg->FitSlicesY();
  TH1D *hMeansHistNeg = (TH1D*) gDirectory->Get(Form("%s_1",histNameNeg));
  TH1D *hSigmaHistNeg = (TH1D*) gDirectory->Get(Form("%s_2",histNameNeg));

  const char *histNameNegTOF = hNSigTOFNeg->GetName();
  hNSigTOFNeg->GetYaxis()->SetRangeUser(-3.0,3.0);
  hNSigTOFNeg->FitSlicesY();
  TH1D *hMeansHistNegTOF = (TH1D*) gDirectory->Get(Form("%s_1",histNameNegTOF));
  TH1D *hSigmaHistNegTOF = (TH1D*) gDirectory->Get(Form("%s_2",histNameNegTOF));

  cout<<"\n Done the Slice fits for "<<histNamePos<<" and "<<histNameNeg<<endl;

  //hMeansHist->Draw(); //Debug
  TGraphErrors *graphMeanTPCPos = new TGraphErrors();
  graphMeanTPCPos->SetName(histNamePos);
  graphMeanTPCPos->SetTitle(histNamePos);
  TGraphErrors *graphMeanTPCNeg = new TGraphErrors();
  graphMeanTPCNeg->SetName(histNameNeg);
  graphMeanTPCNeg->SetTitle(histNameNeg);
  TGraphErrors *graphMeanTOFPos = new TGraphErrors();
  graphMeanTOFPos->SetName(histNamePosTOF);
  graphMeanTOFPos->SetTitle(histNamePosTOF);
  TGraphErrors *graphMeanTOFNeg = new TGraphErrors();
  graphMeanTOFNeg->SetName(histNameNegTOF);
  graphMeanTOFNeg->SetTitle(histNameNegTOF);

  int nbinx = hMeansHistPos->GetNbinsX();
  double mean,sigma,xcent;
  int ipos = 0, ineg=0;
  int iTOFpos = 0, iTOFneg=0;

  for(int i=1; i<=nbinx; i++){
    //Fill TPC means:
    mean  = hMeansHistPos->GetBinContent(i);
    xcent = hMeansHistPos->GetBinCenter(i);
    if(fabs(mean)!=0){
      graphMeanTPCPos->SetPoint(ipos,xcent,mean);
      ipos++;
    }
    //cout<<"bin "<<i<<" eta: "<<xcent<<" mean: "<<mean<<endl;
    mean  = hMeansHistNeg->GetBinContent(i);
    xcent = hMeansHistNeg->GetBinCenter(i);
    if(fabs(mean)!=0){
      graphMeanTPCNeg->SetPoint(ineg,xcent,mean);
      ineg++;
    }
  }

  nbinx = hMeansHistPosTOF->GetNbinsX();
  for(int i=1; i<=nbinx; i++){
    ///Fill TOF means:
    mean  = hMeansHistPosTOF->GetBinContent(i);
    xcent = hMeansHistPosTOF->GetBinCenter(i);
    if(fabs(mean)!=0){
      graphMeanTOFPos->SetPoint(iTOFpos,xcent,mean);
      iTOFpos++;
    }
    //cout<<"bin "<<i<<" eta: "<<xcent<<" mean: "<<mean<<endl;
    mean  = hMeansHistNegTOF->GetBinContent(i);
    xcent = hMeansHistNegTOF->GetBinCenter(i);
    if(fabs(mean)!=0){
      graphMeanTOFNeg->SetPoint(iTOFneg,xcent,mean);
      iTOFneg++;
    }
  }
  //-------------------------------------

  TCanvas *Canvas = GetCanvas(Form("CNsimavsBG%s",name.Data()),mXpos,mYpos,mCansizeX,mCansizeY,1,1,0.02,0.02,0.14,0.01);
  Canvas->cd();
  //Func: GetPad(name.Data(), xpos1, ypos1, xpos2, ypos2, topMar, botMar, leftMar, rightMar)
  TPad *padTop = GetPad(Form("padTop%s",name.Data()),0.0,0.771,1.0,1.0, 0.02,0.0,0.14,0.10);
  padTop->Draw();
  padTop->cd();
  padTop->SetTicks();
  padTop->SetGrid();
  //padTop->SetLogx();
  padTop->SetLogz();
  padTop->SetGridy();
  hNSigTPCPos->SetTitle("");
  SetTitleTH1(hNSigTPCPos,Form("N#sigma_{TPC} V0 %s be",ParType1.Data()),0.08,0.5,ylable,0.08,xLblPos);
  SetAxisTH1(hNSigTPCPos,ySLow,ySHigh,xSLow,xSHigh,0.12,0.1,0.085,-0.01);
  hNSigTPCPos->Draw("COLZ");
  hNSigTPCPos->GetYaxis()->SetRangeUser(-1, 1);
  hNSigTPCPos->GetXaxis()->SetNdivisions(512);

  SetMarkerTH1(graphMeanTPCPos,"",25,0.5,2,2);
  graphMeanTPCPos->Draw("PSAME");
  SetMarkerTH1(graphMeanTPCNeg,"",24,0.5,4,4);
  graphMeanTPCNeg->Draw("PSAME");
  //------------------------------------------------------

  legend = new TLegend(0.65,0.75,0.875,0.95);
  legend->SetBorderSize(0);
  legend->SetFillColor(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.10);
  legend->AddEntry(hNSigTPCPos,Form("%s,",passName.Data()),"");
  legend->AddEntry(hNSigTPCPos,Form("%s",name.Data()),"");
  legend->Draw();

  Canvas->cd();
  //Func:  GetPad(name.Data(), xpos1, ypos1, xpos2, ypos2, topMar, botMar, leftMar, rightMar)
  TPad *pad2nd = GetPad(Form("pad2nd%s",name.Data()),0.0,0.521,1.0,0.771, 0.02,0.00,0.14,0.10);
  pad2nd->Draw();
  pad2nd->cd();
  pad2nd->SetTicks();
  pad2nd->SetGrid();
  //pad2nd->SetLogx();
  pad2nd->SetLogz();
  pad2nd->SetGridy();
  hNSigTPCNeg->SetTitle("");
  SetTitleTH1(hNSigTPCNeg,Form("N#sigma_{TPC} V0 %s af",ParType1.Data()),0.08,0.5,ylable,0.08,xLblPos);
  SetAxisTH1(hNSigTPCNeg,ySLow,ySHigh,xSLow,xSHigh,0.12,0.1,0.085,-0.01);
  hNSigTPCNeg->Draw("COLZ");
  hNSigTPCNeg->GetYaxis()->SetRangeUser(-1, 1);
  hNSigTPCNeg->GetXaxis()->SetNdivisions(512);
  SetMarkerTH1(graphMeanTPCNeg,"",24,0.5,4,4);
  graphMeanTPCNeg->Draw("PSAME");


  Canvas->cd();
  TPad *pad3rd = GetPad(Form("pad3rd%s",name.Data()),0.0,0.276,1.0,0.521, 0.02,0.0,0.14,0.10);
  pad3rd->Draw();
  pad3rd->cd();
  pad3rd->SetTicks();
  pad3rd->SetGrid();
  //pad3rd->SetLogx();
  pad3rd->SetLogz();
  pad3rd->SetGridy();
  hNSigTOFPos->SetTitle("");
  SetTitleTH1(hNSigTOFPos,Form("N#sigma_{TPC} tpc_tof %s be",ParType2.Data()),0.08,0.5,ylable,0.06,xLblPos);
  SetAxisTH1(hNSigTOFPos,ySLow,ySHigh,xSLow,xSHigh,0.12,0.1,0.085,-0.01);
  hNSigTOFPos->Draw("COLZ");
  hNSigTOFPos->GetYaxis()->SetRangeUser(-1, 1);
  hNSigTOFPos->GetXaxis()->SetNdivisions(512);

  SetMarkerTH1(graphMeanTOFPos,"",25,0.5,2,2);
  graphMeanTOFPos->Draw("PSAME");
  SetMarkerTH1(graphMeanTOFNeg,"",24,0.5,4,4);
  graphMeanTOFNeg->Draw("PSAME");


  Canvas->cd();
  TPad *pad4th = GetPad(Form("pad4th%s",name.Data()),0.0,0.0,1.0,0.276, 0.02,0.20,0.14,0.10);
  pad4th->Draw();
  pad4th->cd();
  pad4th->SetTicks();
  pad4th->SetGrid();
  //pad4th->SetLogx();
  pad4th->SetLogz();
  pad4th->SetGridy();
  hNSigTOFNeg->SetTitle("");
  SetTitleTH1(hNSigTOFNeg,Form("N#sigma_{TPC} tpc_tof %s af",ParType2.Data()),0.08,0.5,ylable,0.10,xLblPos);
  SetAxisTH1(hNSigTOFNeg,ySLow,ySHigh,xSLow,xSHigh,0.11,0.1,0.085,-0.01);
  hNSigTOFNeg->Draw("COLZ");
  hNSigTOFNeg->GetYaxis()->SetRangeUser(-1, 1);
  hNSigTOFNeg->GetXaxis()->SetNdivisions(512);

  graphMeanTOFNeg->Draw("PSAME");

  Canvas->Update();
  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/Nsigmacompare/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("Nsigmavs%s_beforevsafter%s%s.pdf",Compartype.Data(),name.Data(),passName.Data());
    Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

//void DrawComparison(TH2F *hOld,TH1D *hOldMean,TH2F *hNew,TH1D *hNewMean,Int_t mXpos,Int_t mYpos){
void TPCPIDSN::DrawComparison(TH2F *hOld,TH2F *hNew,Int_t xPosArg,Int_t yPosArg,TString figLabel,TString extn,Bool_t printFlag) {

  hOld->FitSlicesY();  gDirectory->ls();
  cout<<"histName: "<<hOld->GetName()<<endl;
  TH1D *hOldMean  = (TH1D*) gDirectory->Get(Form("%s_1",hOld->GetName()));
  TH1D *hOldWidth = (TH1D*) gDirectory->Get(Form("%s_2",hOld->GetName()));
  hNew->FitSlicesY();
  TH1D *hNewMean  = (TH1D*) gDirectory->Get(Form("%s_1",hNew->GetName()));
  TH1D *hNewWidth = (TH1D*) gDirectory->Get(Form("%s_2",hNew->GetName()));

  ////Functions:
  //SetTitleTH1(TH2 *h1,TString yTitle,float yTileSize,float yOffset,TString xTitle,float xTileSize,float xOffset);
  //SetLabelSize(TH2 *h1,float yLabelsize,float xLabelsize,float zLabelsize,float zLabOffset);
  //void SetMarkerTH1(TH1 *h1,TString hTitle,int markSyle,float markSize,int markColor,int lineColor);


  Int_t canvasSizeX = 500, canvasSizeY = 700;
  TCanvas *canvas = GetCanvas(hOld->GetName(),xPosArg,yPosArg,canvasSizeX,canvasSizeY,1,1,0.02,0.02,0.14,0.01);//1,1,0,0,0,0
  canvas->cd();
  TPad *padOld = GetPad("padOld",0.0,0.5,1.0,1.0,0.02,0.0,0.14,0.10);//0,0.535,1,1,0.008,0.008,0.14,0.105
  padOld->SetGrid(1,1);
  padOld->SetLogz(); padOld->SetLogx();
  SetTitleTH1(hOld,"n#sigma_{TPC}",0.06,0.95,"p (GeV/c)",0.06,0.95);
  SetLabelSize(hOld,0.065,0.065,0.05,-0.01);
  hOld->GetYaxis()->SetRangeUser(-4.1,4.1);
  hOld->GetXaxis()->SetRangeUser(0.01,5.5);
  hOld->Draw("COLZ");
  SetMarkerTH1(hOldMean,"",24,0.8,4,4);
  hOldMean->Draw("PSAME");
  //hOldMean->Draw("PSAME");
  drawMyTextNDC(0.2,0.92,0.065,"Before",kRed+1);
  //drawMyTextNDC(0.4,0.92,0.065,figLabel.Data(),kMagenta+1);
  drawMyTextNDC(0.65,0.92,0.06,extn.Data(),kMagenta+1);
  TLegend *legend = new TLegend(0.4,0.885,0.575,0.95);
  legend->SetBorderSize(0);
  legend->SetFillColor(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.06);
  legend->AddEntry(hOld,Form("%s,",figLabel.Data()),"");
  legend->Draw();

  cout<<"\n done plotting 1"<<endl;

  canvas->cd();
  TPad *padNew = GetPad("padNew",0.0,0.0,1.0,0.5,0.02,0.0,0.14,0.10);//0,0,1,0.535,0.008,0.14,0.14,0.105
  padNew->SetGrid(1,1);
  padNew->SetLogz(); padNew->SetLogx();
  SetTitleTH1(hNew,"n#sigma_{TPC}",0.06,0.95,"p (GeV/c)",0.06,1.05);
  SetLabelSize(hNew,0.055,0.055,0.05,-0.01);
  hNew->GetYaxis()->SetRangeUser(-4.1,4.1);
  hNew->GetXaxis()->SetRangeUser(0.01,5.5);
  hNew->Draw("COLZ");
  SetMarkerTH1(hNewMean,"",24,0.8,2,2);
  hNewMean->Draw("PSAME");
  //hNewMean->Draw("PSAME");
  drawMyTextNDC(0.2,0.92,0.06,"After",kRed);
 if(printFlag)
  {
    TString saving_path = "./figurePlots/Nsigmacompare/";
    saving_path = create_folder(saving_path);
    TString saving_name = Form("%s_%s.pdf",hOld->GetName(),extn.Data());
    canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

Double_t TPCPIDSN::BetheBloch_dEdx_vs_p(Double_t *x, Double_t *par, Double_t mass) {
  Double_t p = x[0];
  Double_t beta = p / sqrt(p*p + mass*mass);
  Double_t bg = p / mass;  // beta * gamma = p / m

  return par[0] * (par[1] - log(par[2] + pow(bg, -par[4])) - pow(beta, par[3])) * 50. / pow(beta, par[3]);
}

void TPCPIDSN::initialize() {
    gStyle->SetOptStat(0000);
    gStyle->SetImageScaling(50.);

    mXpos=20; mYpos=20;  //Default Canvas starting Position. Shifted with mXpos += <val>; (see later in macro)
    mCansizeX=500;      //Default Canvas Size X pixels
    mCansizeY=580;      //Default Canvas Size Y pixels
    mPrint = 1;
    mRunStart=500000; mRunStop=699999;
    mBinEdge = 0.0;
    mWidth = 0.1; //0.001
    mProfBins[46] = {0,};
    mProfBins[0]={0.09};
    mCh = 0;
    mTotTrk = 0;
    mV0Trk = 0;
    mOldRun = 0;
    mPtVal = 0;
    //countPionPosV0=0,countPionNegV0=0,countProtPosV0=0,countProtNegV0=0; // Not scaling separately
    countPionV0=0;countProtV0=0;countPionTPC=0;countProtTPC=0;

    mFileExtn=Form("Single_%s",mDataSet.Data());

    cout<<"\n ::::INFO:::: \n Momentum bins e,pi,k,p: \n";
    for(int i=0;i<icNbinX;i++){
      mWidth = mWidth*exp(0.10445532);
      cout<<mBinEdge+mWidth<<", ";
      mProfBins[i+1] = mBinEdge+mWidth;
    }

    /*
    ifstream inBB;
    inBB.open(Form("outputFits/BBparameters_%s.txt",mDataSet.Data()));
    for(int i=0; i<5; i++){
      inBB>>mOptPar[0]>>mOptPar[1]>>mOptPar[2]>>mOptPar[3]>>mOptPar[4];
    }
    inBB.close();
  */
    cout<<"\n***************************************************************\n";
    cout<<"\n NOTE: The BB Parameters used to Update the 1/ExpdEdx is: \n"; cout<<"\t";
    for(int i=0;i<5;i++) cout<<mOptPar[i]<<", ";
    cout<<"\n*************************************************************\n\n";

    mFuncBBvsBGNew =  new TF1("funcBBvsBGNew","[0]*([1]- log([2]+pow(x,-1.*[4])) - pow((x/sqrt(1+x*x)),[3]))*pow(1.0,2.3)*50./pow((x/sqrt(1+x*x)),[3])",0.5e-3,4.E5);
    mFuncBBvsBGNew->SetParameters(mOptPar); /// This is only used for Drawing.
    /*fBB_Pion = new TF1("fBB_Pion", [](Double_t *x, Double_t *p) {
      return BetheBloch_dEdx_vs_p(x, p, 0.140);  // pion mass
    }, 0.1, 5.0, 5);
    fBB_Kaon = new TF1("fBB_Kaon", [](Double_t *x, Double_t *p) {
      return BetheBloch_dEdx_vs_p(x, p, 0.495);  // kaon mass
    }, 0.1, 5.0, 5);
    fBB_Proton = new TF1("fBB_Proton", [](Double_t *x, Double_t *p) {
      return BetheBloch_dEdx_vs_p(x, p, 0.938);  // proton mass
    }, 0.1, 5.0, 5);
    fBB_Electron = new TF1("fBB_Electron", [](Double_t *x, Double_t *p) {
      return BetheBloch_dEdx_vs_p(x, p, 0.000511);  // electron mass
    }, 0.01, 1.0, 5);
    fBB_Pion->SetParameters(mOptPar);
    fBB_Kaon->SetParameters(mOptPar);
    fBB_Proton->SetParameters(mOptPar);
    fBB_Electron->SetParameters(mOptPar); */

    mKeyList = mInputData->GetListOfKeys();
}

void TPCPIDSN::InitHist() {
  // NsigmaVsPin
  hNsigOldVsMomV0Prot  = new TH2F("hNsigOldVsMomV0Prot","",icNbinX,mProfBins,100,-10,10); hNsigOldVsMomV0Prot  ->Sumw2();
  hNsigOldVsMomV0Pion  = new TH2F("hNsigOldVsMomV0Pion","",icNbinX,mProfBins,100,-10,10); hNsigOldVsMomV0Pion  ->Sumw2();
  hNsigOldVsMomV0Elec  = new TH2F("hNsigOldVsMomV0Elec","",icNbinX,mProfBins,100,-10,10); hNsigOldVsMomV0Elec  ->Sumw2();
  hNsigNewVsMomV0Prot  = new TH2F("hNsigNewVsMomV0Prot","",icNbinX,mProfBins,100,-10,10); hNsigNewVsMomV0Prot  ->Sumw2();
  hNsigNewVsMomV0Pion  = new TH2F("hNsigNewVsMomV0Pion","",icNbinX,mProfBins,100,-10,10); hNsigNewVsMomV0Pion  ->Sumw2();
  hNsigNewVsMomV0Elec  = new TH2F("hNsigNewVsMomV0Elec","",icNbinX,mProfBins,100,-10,10); hNsigNewVsMomV0Elec  ->Sumw2();
  hNsigOldVsMomTPCProt = new TH2F("hNsigOldVsMomTPCProt","",icNbinX,mProfBins,100,-10,10);hNsigOldVsMomTPCProt ->Sumw2();
  hNsigOldVsMomTPCPion = new TH2F("hNsigOldVsMomTPCPion","",icNbinX,mProfBins,100,-10,10);hNsigOldVsMomTPCPion ->Sumw2();
  hNsigOldVsMomTPCKaon = new TH2F("hNsigOldVsMomTPCKaon","",icNbinX,mProfBins,100,-10,10);hNsigOldVsMomTPCKaon ->Sumw2();
  hNsigNewVsMomTPCProt = new TH2F("hNsigNewVsMomTPCProt","",icNbinX,mProfBins,100,-10,10);hNsigNewVsMomTPCProt ->Sumw2();
  hNsigNewVsMomTPCPion = new TH2F("hNsigNewVsMomTPCPion","",icNbinX,mProfBins,100,-10,10);hNsigNewVsMomTPCPion ->Sumw2();
  hNsigNewVsMomTPCKaon = new TH2F("hNsigNewVsMomTPCKaon","",icNbinX,mProfBins,100,-10,10);hNsigNewVsMomTPCKaon ->Sumw2();
  // NewdEdxVsPin
  hdEdxNewVsMomProtLowTgl  = new TH2F("hdEdxNewVsMomProtL","",Npbin,p_binning,100,0,2); hdEdxNewVsMomProtLowTgl  ->Sumw2();
  hdEdxNewVsMomPionLowTgl  = new TH2F("hdEdxNewVsMomPionL","",Npbin,p_binning,100,0,2); hdEdxNewVsMomPionLowTgl  ->Sumw2();
  hdEdxNewVsMomElecLowTgl  = new TH2F("hdEdxNewVsMomElecL","",Npbin,p_binning,100,0,2); hdEdxNewVsMomElecLowTgl  ->Sumw2();
  hdEdxNewVsMomKaonLowTgl = new TH2F("hdEdxNewVsMomKaonL","",Npbin_Kaon,p_binning_Kaon,100,0,2);hdEdxNewVsMomKaonLowTgl ->Sumw2();
  hdEdxNewVsMomProtHighTgl  = new TH2F("hdEdxNewVsMomProtH","",Npbin,p_binning,100,0,2); hdEdxNewVsMomProtHighTgl  ->Sumw2();
  hdEdxNewVsMomPionHighTgl  = new TH2F("hdEdxNewVsMomPionH","",Npbin,p_binning,100,0,2); hdEdxNewVsMomPionHighTgl  ->Sumw2();
  hdEdxNewVsMomElecHighTgl  = new TH2F("hdEdxNewVsMomElecH","",Npbin,p_binning,100,0,2); hdEdxNewVsMomElecHighTgl  ->Sumw2();
  hdEdxNewVsMomKaonHighTgl = new TH2F("hdEdxNewVsMomKaonH","",Npbin_Kaon,p_binning_Kaon,100,0,2);hdEdxNewVsMomKaonHighTgl ->Sumw2();
  // TotaldEdxVsPin
  const Int_t nXbins1 = 100;
  const Int_t nXbins2 = 400;
  const Int_t nXbins = nXbins1 + nXbins2;
  Double_t xbins[nXbins + 1];
  for (int i = 0; i <= nXbins1; ++i) {
      xbins[i] = 0.1 + i * (0.9 / nXbins1);
  }
  for (int i = 1; i <= nXbins2; ++i) {
      xbins[nXbins1 + i] = 1.0 + i * (9.0 / nXbins2);
  }
  std::cout << "xbins[" << nXbins << "] = " << xbins[nXbins] << std::endl;
  hdEdxVsMomTotal  = new TH2F("hdEdxVsMomTotal","",nXbins, xbins,10000,10,6000); hdEdxVsMomTotal->Sumw2();
  // NsigmaVsEta
  hNsigOldVsEtaV0Prot  = new TH2F("hNsigOldVsEtaV0Prot","",100,-1,1,100,-10,10);         hNsigOldVsEtaV0Prot  ->Sumw2();
  hNsigOldVsEtaV0Pion  = new TH2F("hNsigOldVsEtaV0Pion","",100,-1,1,100,-10,10);         hNsigOldVsEtaV0Pion  ->Sumw2();
  hNsigOldVsEtaV0Elec  = new TH2F("hNsigOldVsEtaV0Elec","",100,-1,1,100,-10,10);         hNsigOldVsEtaV0Elec  ->Sumw2();
  hNsigNewVsEtaV0Prot  = new TH2F("hNsigNewVsEtaV0Prot","",100,-1,1,100,-10,10);         hNsigNewVsEtaV0Prot  ->Sumw2();
  hNsigNewVsEtaV0Pion  = new TH2F("hNsigNewVsEtaV0Pion","",100,-1,1,100,-10,10);         hNsigNewVsEtaV0Pion  ->Sumw2();
  hNsigNewVsEtaV0Elec  = new TH2F("hNsigNewVsEtaV0Elec","",100,-1,1,100,-10,10);         hNsigNewVsEtaV0Elec  ->Sumw2();
  hNsigOldVsEtaTPCProt  = new TH2F("hNsigOldVsEtaTPCProt","",100,-1,1,100,-10,10);       hNsigOldVsEtaTPCProt ->Sumw2();
  hNsigOldVsEtaTPCPion  = new TH2F("hNsigOldVsEtaTPCPion","",100,-1,1,100,-10,10);       hNsigOldVsEtaTPCPion ->Sumw2();
  hNsigOldVsEtaTPCKaon  = new TH2F("hNsigOldVsEtaTPCKaon","",100,-1,1,100,-10,10);       hNsigOldVsEtaTPCKaon ->Sumw2();
  hNsigNewVsEtaTPCProt  = new TH2F("hNsigNewVsEtaTPCProt","",100,-1,1,100,-10,10);       hNsigNewVsEtaTPCProt ->Sumw2();
  hNsigNewVsEtaTPCPion  = new TH2F("hNsigNewVsEtaTPCPion","",100,-1,1,100,-10,10);       hNsigNewVsEtaTPCPion ->Sumw2();
  hNsigNewVsEtaTPCKaon  = new TH2F("hNsigNewVsEtaTPCKaon","",100,-1,1,100,-10,10);       hNsigNewVsEtaTPCKaon ->Sumw2();
  //NsigmaVsTgl
  hNsigOldVsTglProt  =  new TH2F("hNsigOldVsTglProt","",25,-1,1,100,-10,10);         hNsigOldVsTglProt  ->Sumw2();
  hNsigOldVsTglPion  =  new TH2F("hNsigOldVsTglPion","",25,-1,1,100,-10,10);         hNsigOldVsTglPion  ->Sumw2();
  hNsigOldVsTglElec  =  new TH2F("hNsigOldVsTglElec","",25,-1,1,100,-10,10);         hNsigOldVsTglElec  ->Sumw2();
  hNsigNewVsTglProt  =  new TH2F("hNsigNewVsTglProt","",25,-1,1,100,-10,10);         hNsigNewVsTglProt  ->Sumw2();
  hNsigNewVsTglPion  =  new TH2F("hNsigNewVsTglPion","",25,-1,1,100,-10,10);         hNsigNewVsTglPion  ->Sumw2();
  hNsigNewVsTglElec  =  new TH2F("hNsigNewVsTglElec","",25,-1,1,100,-10,10);       hNsigNewVsTglElec  ->Sumw2();
  hNsigOldVsTglKaon  = new TH2F("hNsigOldVsTglKaon","",25,-1,1,100,-10,10);       hNsigOldVsTglKaon ->Sumw2();
  hNsigNewVsTglKaon  = new TH2F("hNsigNewVsTglKaon","",25,-1,1,100,-10,10);       hNsigNewVsTglKaon ->Sumw2();
  // NsigmaVsNcls
  hNsigOldVsNclsV0Prot  = new TH2F("hNsigOldVsNclsV0Prot","",80,0,160,100,-10,10);       hNsigOldVsNclsV0Prot ->Sumw2();
  hNsigOldVsNclsV0Pion  = new TH2F("hNsigOldVsNclsV0Pion","",80,0,160,100,-10,10);       hNsigOldVsNclsV0Pion ->Sumw2();
  hNsigOldVsNclsV0Elec  = new TH2F("hNsigOldVsNclsV0Elec","",80,0,160,100,-10,10);       hNsigOldVsNclsV0Elec ->Sumw2();
  hNsigNewVsNclsV0Prot  = new TH2F("hNsigNewVsNclsV0Prot","",80,0,160,100,-10,10);       hNsigNewVsNclsV0Prot ->Sumw2();
  hNsigNewVsNclsV0Pion  = new TH2F("hNsigNewVsNclsV0Pion","",80,0,160,100,-10,10);       hNsigNewVsNclsV0Pion ->Sumw2();
  hNsigNewVsNclsV0Elec  = new TH2F("hNsigNewVsNclsV0Elec","",80,0,160,100,-10,10);       hNsigNewVsNclsV0Elec ->Sumw2();
  hNsigOldVsNclsTPCProt  = new TH2F("hNsigOldVsNclsTPCProt","",80,0,160,100,-10,10);     hNsigOldVsNclsTPCProt->Sumw2();
  hNsigOldVsNclsTPCPion  = new TH2F("hNsigOldVsNclsTPCPion","",80,0,160,100,-10,10);     hNsigOldVsNclsTPCPion->Sumw2();
  hNsigOldVsNclsTPCKaon  = new TH2F("hNsigOldVsNclsTPCKaon","",80,0,160,100,-10,10);     hNsigOldVsNclsTPCKaon->Sumw2();
  hNsigNewVsNclsTPCProt  = new TH2F("hNsigNewVsNclsTPCProt","",80,0,160,100,-10,10);     hNsigNewVsNclsTPCProt->Sumw2();
  hNsigNewVsNclsTPCPion  = new TH2F("hNsigNewVsNclsTPCPion","",80,0,160,100,-10,10);     hNsigNewVsNclsTPCPion->Sumw2();
  hNsigNewVsNclsTPCKaon  = new TH2F("hNsigNewVsNclsTPCKaon","",80,0,160,100,-10,10);     hNsigNewVsNclsTPCKaon->Sumw2();
  //Pt
  hPtDistPionTPC = new TH1F("hPtDistPionTPC","#pi TPC; p_{T} (GeV/c); count;",100,0,10.);      hPtDistPionTPC->Sumw2();
  hPtDistPionV0  = new TH1F("hPtDistPionV0","#pi V0sel; p_{T} (GeV/c); count;",100,0,10.);     hPtDistPionV0 ->Sumw2();
  hPtDistProtTPC = new TH1F("hPtDistProtTPC","p#bar{p} TPC; p_{T} (GeV/c); count;",100,0,10.); hPtDistProtTPC->Sumw2();
  hPtDistProtV0  = new TH1F("hPtDistProtV0","p#bar{p} V0sel; p_{T} (GeV/c); count;",100,0,10.);hPtDistProtV0 ->Sumw2();
  //pT for pT rejection
  hPtDist_Pro = new TH1F("hPtDist_Pro","p; p_{T} (GeV/c); count;",100,0,10.);      hPtDist_Pro->Sumw2();
  hPtDist_Pi = new TH1F("hPtDist_Pi","#pi; p_{T} (GeV/c); count;",100,0,10.);     hPtDist_Pi ->Sumw2();
  hPtDist_Elec = new TH1F("hPtDist_Elec","e; p_{T} (GeV/c); count;",100,0,10.);   hPtDist_Elec->Sumw2();
  hPtDist_Kaon = new TH1F("hPtDist_Kaon","k; p_{T} (GeV/c); count;",100,0,10.);   hPtDist_Kaon ->Sumw2();
  hPtDist_Pro_aft = new TH1F("hPtDist_Pro_aft","p; p_{T} (GeV/c); count;",100,0,10.);     hPtDist_Pro_aft ->Sumw2();
  hPtDist_Pi_aft  = new TH1F("hPtDist_Pi_aft","#pi; p_{T} (GeV/c); count;",100,0,10.);    hPtDist_Pi_aft  ->Sumw2();
  hPtDist_Elec_aft = new TH1F("hPtDist_Elec_aft","e; p_{T} (GeV/c); count;",100,0,10.);   hPtDist_Elec_aft->Sumw2();
  hPtDist_Kaon_aft = new TH1F("hPtDist_Kaon_aft","k; p_{T} (GeV/c); count;",100,0,10.);   hPtDist_Kaon_aft->Sumw2();
  //Ncls for Ncls rejection
  hNclsDist_Pro = new TH1F("hNclsDist_Pro","p; p_{T} (GeV/c); count;",80,0,160);      hNclsDist_Pro->Sumw2();
  hNclsDist_Pi = new TH1F("hNclsDist_Pi","#pi; p_{T} (GeV/c); count;",80,0,160);     hNclsDist_Pi ->Sumw2();
  hNclsDist_Elec = new TH1F("hNclsDist_Elec","e; p_{T} (GeV/c); count;",80,0,160);   hNclsDist_Elec->Sumw2();
  hNclsDist_Kaon = new TH1F("hNclsDist_Kaon","k; p_{T} (GeV/c); count;",80,0,160);   hNclsDist_Kaon ->Sumw2();
  hNclsDist_Pro_aft = new TH1F("hNclsDist_Pro_aft","p; p_{T} (GeV/c); count;",80,0,160);     hNclsDist_Pro_aft ->Sumw2();
  hNclsDist_Pi_aft  = new TH1F("hNclsDist_Pi_aft","#pi; p_{T} (GeV/c); count;",80,0,160);    hNclsDist_Pi_aft  ->Sumw2();
  hNclsDist_Elec_aft = new TH1F("hNclsDist_Elec_aft","e; p_{T} (GeV/c); count;",80,0,160);   hNclsDist_Elec_aft->Sumw2();
  hNclsDist_Kaon_aft = new TH1F("hNclsDist_Kaon_aft","k; p_{T} (GeV/c); count;",80,0,160);   hNclsDist_Kaon_aft->Sumw2();
}

void TPCPIDSN::DefineOutputFile() {
  fout = new TFile(Form("outputFits/SkimmedTree_UpdatednSigmaAndExpdEdx_%s.root",mFileExtn.Data()),"RECREATE");
  gTree = new TTree("O2tpctofv0Tree","Reconst ntuple");
  gTree->Branch("fY",    &fsY,   "fY/F");
  gTree->Branch("fEta",  &fsEta, "fEta/F");
  gTree->Branch("fPhi",  &fsPhi, "fPhi/F");
  gTree->Branch("fTgl",  &fsTgl, "fTgl/F");
  gTree->Branch("fMass", &fsMass,"fMass/F");
  gTree->Branch("fNSigTPC",  &fsNSigTPC,  "fNSigTPC/F");
  gTree->Branch("fOriNSigTPC",  &fsOriNSigTPC,  "fOriNSigTPC/F");
  //gTree->Branch("fNSigTPCDirect",  &fNSigTPCDirect,  "fNSigTPCDirect/F");
  gTree->Branch("fNSigTOF",  &fsNSigTOF,  "fNSigTOF/F");
  gTree->Branch("fPidIndex", &fsPidIndex, "fPidIndex/b");
  gTree->Branch("fTPCSignal",&fsTPCSignal,"fTPCSignal/F");
  gTree->Branch("fSigned1Pt",&fsSigned1Pt,"fSigned1Pt/F");
  gTree->Branch("fBetaGamma",&fsBetaGamma,"fBetaGamma/F");
  gTree->Branch("fRunNumber",&fsRunNumber,"fRunNumber/I");
  gTree->Branch("fNormMultTPC",&fsNormMultTPC,"fNormMultTPC/F");
  gTree->Branch("fInvDeDxExpTPC",   &fsInvDeDxExpTPC, "fInvDeDxExpTPC/F");
  gTree->Branch("fOriInvDeDxExpTPC",   &fsOriInvDeDxExpTPC, "fOriInvDeDxExpTPC/F");
  gTree->Branch("fTPCInnerParam",   &fsTPCInnerParam, "fTPCInnerParam/F");
  gTree->Branch("fNormNClustersTPC",&fsNormNClustersTPC,"fNormNClustersTPC/F");
  gTree->Branch("fisV0", &fsisV0, "fisV0/I");

}

void TPCPIDSN::fillV0Hist() {
   Float_t ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
   fsY    = fY;
   fsEta  = fEta;
   fsPhi  = fPhi;
   fsTgl  = fTgl;
   fsMass = fMass;
   fsNSigTOF   = fNSigTOF;
   fsPidIndex  = mIpid;
   fsisV0 = 1;
   fsRunNumber = Int_t (fRunNumber);
   fsTPCSignal = fTPCSignal;
   fsSigned1Pt = fSigned1Pt;
   fsBetaGamma = fBetaGamma;
   fsNormMultTPC   = fNormMultTPC;
   fsTPCInnerParam = fTPCInnerParam;
   fsNormNClustersTPC = fNormNClustersTPC;

   //original data
   fsOriInvDeDxExpTPC = fInvDeDxExpTPC;

   mBbExpNew = mFuncBBvsBGNew->Eval(fBetaGamma);
   fsInvDeDxExpTPC = 1./mBbExpNew;

   fNSigTPCDirect = (fsTPCSignal - mBbExpNew)/(0.07*mBbExpNew);
   fsNSigTPC = fNSigTPCDirect;

   //original data
   fsOriNSigTPC = fNSigTPC;

   hdEdxVsMomTotal->Fill(fTPCInnerParam,fsTPCSignal);

   if(fabs(mIpid)==0){  ///V0 electron:
   hNsigOldVsMomV0Elec->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomV0Elec->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaV0Elec->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaV0Elec->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglElec->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglElec->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsV0Elec->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsV0Elec->Fill(ncls,fNSigTPCDirect);


     if(fTgl< -0.5 && fTgl > -1){
      hdEdxNewVsMomElecLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      } else if (fTgl< 1 && fTgl > 0.5){
      hdEdxNewVsMomElecHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }
   //cout<<"V0 elec old nSigma: "<<fNSigTPC<<"\t new: "<<fsNSigTPC<<endl;
   }else if(fabs(mIpid)==2){  ///V0 Pions
   hNsigOldVsMomV0Pion->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomV0Pion->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaV0Pion->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaV0Pion->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglPion->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglPion->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsV0Pion->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsV0Pion->Fill(ncls,fNSigTPCDirect);

     if(fTgl< -0.5 && fTgl > -1){
      hdEdxNewVsMomPionLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      } else if (fTgl< 1 && fTgl > 0.5){
      hdEdxNewVsMomPionHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }
   hPtDistPionV0->Fill(mPtVal);
   countPionV0++;
   }else if(fabs(mIpid)==4){ ///V0 Prot
     hNsigOldVsMomV0Prot->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomV0Prot->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaV0Prot->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaV0Prot->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglProt->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglProt->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsV0Prot->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsV0Prot->Fill(ncls,fNSigTPCDirect);

     if(fTgl< -0.5 && fTgl > -1){
      hdEdxNewVsMomProtLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      } else if (fTgl< 1 && fTgl > 0.5){
      hdEdxNewVsMomProtHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }
   //hPtDistProtV0->Fill(mPtVal);
   countProtV0++;
   //cout<<"V0 Prot mom:"<<fsTPCInnerParam<<"\t old nSigma: "<<fNSigTPC<<"\t new: "<<fsNSigTPC<<endl;
   }
   if(mOldRun!=fRunNumber){
     mOldRun = fRunNumber;
     cout<<mOldRun<<", ";
   }
}

void TPCPIDSN::fillTPCHist() {
    Float_t ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
    fsY    = fY;
   fsEta  = fEta;
   fsPhi  = fPhi;
   fsTgl  = fTgl;
   fsMass = fMass;
   fsNSigTOF   = fNSigTOF;
   fsPidIndex  = mIpid;
   fsisV0 = 0;
   fsRunNumber = Int_t (fRunNumber);
   fsTPCSignal = fTPCSignal;
   fsSigned1Pt = fSigned1Pt;
   fsBetaGamma = fBetaGamma;
   fsNormMultTPC   = fNormMultTPC;
   fsTPCInnerParam = fTPCInnerParam;
   fsNormNClustersTPC = fNormNClustersTPC;
   mBbExpNew = mFuncBBvsBGNew->Eval(fBetaGamma);
   fsInvDeDxExpTPC = 1./mBbExpNew;
   //original data
   fsOriInvDeDxExpTPC = fInvDeDxExpTPC;

   fNSigTPCDirect  = (fsTPCSignal - mBbExpNew)/(0.07*mBbExpNew);
   fsNSigTPC = fNSigTPCDirect;
   //original data
   fsOriNSigTPC = fNSigTPC;

   hdEdxVsMomTotal->Fill(fTPCInnerParam,fsTPCSignal);

   if(fabs(mIpid)==3){  ///TPC Kaon:
   hNsigOldVsMomTPCKaon->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomTPCKaon->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaTPCKaon->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaTPCKaon->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglKaon->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglKaon->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsTPCKaon->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsTPCKaon->Fill(ncls,fNSigTPCDirect);

    if(fTgl< -0.5 && fTgl > -1){
    hdEdxNewVsMomKaonLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
    } else if (fTgl< 1 && fTgl > 0.5){
    hdEdxNewVsMomKaonHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
   }
   //cout<<"TPC elec old nSigma: "<<fNSigTPC<<"\t new: "<<fsNSigTPC<<endl;
   }else if(fabs(mIpid)==2){
   hNsigOldVsMomTPCPion->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomTPCPion->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaTPCPion->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaTPCPion->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglPion->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglPion->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsTPCPion->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsTPCPion->Fill(ncls,fNSigTPCDirect);

     if(fTgl< -0.5 && fTgl > -1){
      hdEdxNewVsMomPionLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      } else if (fTgl< 1 && fTgl > 0.5){
      hdEdxNewVsMomPionHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }
   //hPtDistPionTPC->Fill(mPtVal);
   countPionTPC++;
   }else if(fabs(mIpid)==4){
   hNsigOldVsMomTPCProt->Fill(fTPCInnerParam,fNSigTPC);
   hNsigNewVsMomTPCProt->Fill(fTPCInnerParam,fNSigTPCDirect);
     hNsigOldVsEtaTPCProt->Fill(fEta,fNSigTPC);
     hNsigNewVsEtaTPCProt->Fill(fEta,fNSigTPCDirect);
     hNsigOldVsTglProt->Fill(fTgl,fNSigTPC);
     hNsigNewVsTglProt->Fill(fTgl,fNSigTPCDirect);
     hNsigOldVsNclsTPCProt->Fill(ncls,fNSigTPC);
     hNsigNewVsNclsTPCProt->Fill(ncls,fNSigTPCDirect);

     if(fTgl< -0.5 && fTgl > -1){
      hdEdxNewVsMomProtLowTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }else if (fTgl< 1 && fTgl > 0.5){
      hdEdxNewVsMomProtHighTgl->Fill(fTPCInnerParam,fsTPCSignal/mBbExpNew);
      }
   //hPtDistProtTPC->Fill(mPtVal);
   countProtTPC++;
   //cout<<"TPC Prot mom:"<<fsTPCInnerParam<<"\t old nSigma: "<<fNSigTPC<<"\t new: "<<fsNSigTPC<<endl;
   }

   if(mOldRun!=fRunNumber){
    mOldRun = fRunNumber;
    cout<<mOldRun<<", ";
   }
}

void TPCPIDSN::SetTree() {
  fChain->SetMakeClass(1);
  fChain->SetBranchAddress("fTPCSignal", &fTPCSignal, &b_fTPCSignal);
  fChain->SetBranchAddress("fInvDeDxExpTPC", &fInvDeDxExpTPC, &b_fInvDeDxExpTPC);
  fChain->SetBranchAddress("fTPCInnerParam", &fTPCInnerParam, &b_fTPCInnerParam);
  fChain->SetBranchAddress("fTgl", &fTgl, &b_fTgl);
  fChain->SetBranchAddress("fSigned1Pt", &fSigned1Pt, &b_fSigned1Pt);
  fChain->SetBranchAddress("fEta", &fEta, &b_fEta);
  fChain->SetBranchAddress("fPhi", &fPhi, &b_fPhi);
  fChain->SetBranchAddress("fY", &fY, &b_fY);
  fChain->SetBranchAddress("fMass", &fMass, &b_fMass);
  fChain->SetBranchAddress("fBetaGamma", &fBetaGamma, &b_fBetaGamma);
  fChain->SetBranchAddress("fNormMultTPC", &fNormMultTPC, &b_fNormMultTPC);
  fChain->SetBranchAddress("fNormNClustersTPC", &fNormNClustersTPC, &b_fNormNClustersTPC);
  fChain->SetBranchAddress("fPidIndex", &fPidIndex, &b_fPidIndex);
  fChain->SetBranchAddress("fNSigTPC", &fNSigTPC, &b_fNSigTPC);
  fChain->SetBranchAddress("fNSigTOF", &fNSigTOF, &b_fNSigTOF);
  fChain->SetBranchAddress("fRunNumber", &fRunNumber, &b_fRunNumber);
  mNtrk = fChain->GetEntries();
}

void TPCPIDSN::FillPtNclsForRejection(TKey* key) {
  TClass *cl = gROOT->GetClass(key->GetClassName());
     if (!cl->InheritsFrom("TDirectoryFile")) return;
     TString dirName = (TString ) key->GetName();
     TTree *treeTPC=NULL;
     TTree *treeV0=NULL;
     double pt = 0;
     int pid = 0;
     Float_t ncls = 0;
     TDirectory *dir = (TDirectory*)mInputData->Get(Form("%s:/%s",mInputData->GetName(),dirName.Data()));
     //cout<<"find pt min entries: "<<dirName.Data()<<endl; //dir->ls();

     dir->GetObject("O2tpcskimv0tree",treeV0);
     if(treeV0) {
       fChain = treeV0;
       SetTree();
       //cout<<" name: "<<fChain->GetName()<<" Entries: "<<mNtrk<<endl;
       for (Int_t i = 0; i < mNtrk; i++) {
          fChain->GetEntry(i);
          if(!(target_runlist.size() == 0))
          {
            auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
            if (it == target_runlist.end()) continue;
          }
          if(fRunNumber<mRunStart) continue;
          if(fRunNumber>mRunStop)  continue;
          pid = unsigned(fPidIndex);
          pt = fabs(1./fSigned1Pt);
          ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);

          if(fabs(pid)==0) {  ///V0 electron:
            hPtDist_Elec->Fill(pt);
            hNclsDist_Elec->Fill(ncls);
          }else if(fabs(pid)==2) {  ///V0 Pions
            hPtDist_Pi->Fill(pt);
            hNclsDist_Pi->Fill(ncls);
          }else if(fabs(pid)==4) { ///V0 Prot
            hPtDist_Pro->Fill(pt);
            hNclsDist_Pro->Fill(ncls);
          }

        }//V0 track loop
      }//if V0 Tree exist
     dir->GetObject("O2tpctofskimtree",treeTPC);
     if (treeTPC){
       fChain = treeTPC;
       SetTree();
       //cout<<" name: "<<dirName.Data()<<" Entries: "<<mNtrk<<endl;
       for (Int_t i = 0; i < mNtrk; i++) {
       fChain->GetEntry(i);
       if(!(target_runlist.size()==0)) {
          auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
          if (it == target_runlist.end()) continue;
        }
       if(fRunNumber<mRunStart) continue;
       if(fRunNumber>mRunStop)  continue;
       pid = unsigned(fPidIndex);
       pt = fabs(1./fSigned1Pt);
       ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
      ///Selection based on Pin for TPC Pion and Protons:
      if(fabs(pid)==2 && fTPCInnerParam > 1.8) continue;
      if(fabs(pid)==4 && fTPCInnerParam > 0.8) continue;
      ///This cut is for sanity:   pT should not be > Pin:
      if(fabs(pid)==2 && pt > 1.8) continue;
      if(fabs(pid)==4 && pt > 0.8) continue;

      if(fabs(pid)==3) {  ///TPC Kaon:
         hPtDist_Kaon->Fill(pt);
         hNclsDist_Kaon->Fill(ncls);
       }else if(fabs(pid)==2) {
         hPtDist_Pi->Fill(pt);
         hNclsDist_Pi->Fill(ncls);
       }else if(fabs(pid)==4) {
         hPtDist_Pro->Fill(pt);
         hNclsDist_Pro->Fill(ncls);
       }

      }//TPC track loop
    }//directory loop
  TString path = Form("./figurePlots/%s/Nsigmacompare/", mDataSet.Data());
  path = create_folder(path);
  TCanvas* c = new TCanvas("c", "ptDist", 1200, 800);
  c->Divide(2, 2);
  c->cd(1); hPtDist_Elec->Draw("hist");
  c->cd(2); hPtDist_Pi->Draw("hist");
  c->cd(3); hPtDist_Pro->Draw("hist");
  c->cd(4); hPtDist_Kaon->Draw("hist");
  c->SaveAs(path + "AllPtDists.pdf");
  delete c;
  TCanvas* c1 = new TCanvas("c1", "nclsDist", 1200, 800);
  c1->Divide(2, 2);
  c1->cd(1); hNclsDist_Elec->Draw("hist");
  c1->cd(2); hNclsDist_Pi->Draw("hist");
  c1->cd(3); hNclsDist_Pro->Draw("hist");
  c1->cd(4); hNclsDist_Kaon->Draw("hist");
  c1->SaveAs(path + "AllNclsDists.pdf");
  delete c1;
}

void TPCPIDSN::FindMinEntries() {
  minBinEntr_Elec_pt = hPtDist_Elec->GetMaximum();
  minBinEntr_Pion_pt = hPtDist_Pi->GetMaximum();
  minBinEntr_Prot_pt = hPtDist_Pro->GetMaximum();
  minBinEntr_Kaon_pt = hPtDist_Kaon->GetMaximum();
    for (int i = 1; i <= 100; ++i) {
        int binEntries_Elec = hPtDist_Elec->GetBinContent(i);
        if (binEntries_Elec < minBinEntr_Elec_pt && binEntries_Elec > 5000000) minBinEntr_Elec_pt = binEntries_Elec;
        int binEntries_Pion = hPtDist_Pi->GetBinContent(i);
        if (binEntries_Pion < minBinEntr_Pion_pt && binEntries_Pion > 5000000) minBinEntr_Pion_pt = binEntries_Pion;
        int binEntries_Prot = hPtDist_Pro->GetBinContent(i);
        if (binEntries_Prot < minBinEntr_Prot_pt && binEntries_Prot > 5000000) minBinEntr_Prot_pt = binEntries_Prot;
        int binEntries_Kaon = hPtDist_Kaon->GetBinContent(i);
        if (binEntries_Kaon < minBinEntr_Kaon_pt && binEntries_Kaon > 5000000) minBinEntr_Kaon_pt = binEntries_Kaon;
    }
    std::cout << "Minimum entries per elec pt bin: " << minBinEntr_Elec_pt << std::endl;
    std::cout << "Minimum entries per pion pt bin: " << minBinEntr_Pion_pt << std::endl;
    std::cout << "Minimum entries per prot pt bin: " << minBinEntr_Prot_pt << std::endl;
    std::cout << "Minimum entries per kaon pt bin: " << minBinEntr_Kaon_pt << std::endl;

    minBinEntr_Elec_ncls = hPtDist_Elec->GetMaximum();
    minBinEntr_Pion_ncls = hPtDist_Pi->GetMaximum();
    minBinEntr_Prot_ncls = hPtDist_Pro->GetMaximum();
    minBinEntr_Kaon_ncls = hPtDist_Kaon->GetMaximum();
      for (int i = 1; i <= 80; ++i) {
          int binEntries_Elec = hPtDist_Elec->GetBinContent(i);
          if (binEntries_Elec < minBinEntr_Elec_ncls && binEntries_Elec > 3000000) minBinEntr_Elec_ncls = binEntries_Elec;
          int binEntries_Pion = hPtDist_Pi->GetBinContent(i);
          if (binEntries_Pion < minBinEntr_Pion_ncls && binEntries_Pion > 3000000) minBinEntr_Pion_ncls = binEntries_Pion;
          int binEntries_Prot = hPtDist_Pro->GetBinContent(i);
          if (binEntries_Prot < minBinEntr_Prot_ncls && binEntries_Prot > 3000000) minBinEntr_Prot_ncls = binEntries_Prot;
          int binEntries_Kaon = hPtDist_Kaon->GetBinContent(i);
          if (binEntries_Kaon < minBinEntr_Kaon_ncls && binEntries_Kaon > 3000000) minBinEntr_Kaon_ncls = binEntries_Kaon;
      }
      std::cout << "Minimum entries per elec ncls bin: " << minBinEntr_Elec_ncls << std::endl;
      std::cout << "Minimum entries per pion ncls bin: " << minBinEntr_Pion_ncls << std::endl;
      std::cout << "Minimum entries per prot ncls bin: " << minBinEntr_Prot_ncls << std::endl;
      std::cout << "Minimum entries per kaon ncls bin: " << minBinEntr_Kaon_ncls << std::endl;
}

void TPCPIDSN::FillHist_Reject(TKey* key) {
  Float_t Ncls = 0;
    TClass *cl = gROOT->GetClass(key->GetClassName());
     if (!cl->InheritsFrom("TDirectoryFile")) return;
     TString dirName = (TString ) key->GetName();
     TTree *treeTPC=NULL;
     TTree *treeV0=NULL;
     TDirectory *dir = (TDirectory*)mInputData->Get(Form("%s:/%s",mInputData->GetName(),dirName.Data()));
     cout<<"find pt min entries: "<<dirName.Data()<<endl; //dir->ls();

     dir->GetObject("O2tpcskimv0tree",treeV0);
     if(treeV0) {
       fChain = treeV0;
       SetTree();
       for (Int_t i = 0; i < mNtrk; i++) {
          fChain->GetEntry(i);
          if(!(target_runlist.size() == 0))
          {
            auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
            if (it == target_runlist.end())
            {
              mSkippedRuns.insert(fRunNumber);
              continue;
            }else{
              mAcceptedRuns.insert(fRunNumber);
            }
          }
       if(fRunNumber<mRunStart) continue;
       if(fRunNumber>mRunStop)  continue;
       if(fSigned1Pt>0) mCh=1;
       else mCh=-1;
       mIpid = unsigned(fPidIndex);
       mPtVal = fabs(1./fSigned1Pt);
       Ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);

       if(fabs(mIpid)==0) {  ///V0 electron:
         int bin_Elec_pt = hPtDist_Elec->FindBin(mPtVal);
         int bin_Elec_ncls = hNclsDist_Elec->FindBin(Ncls);
         if (binCountPt_Elec[bin_Elec_pt] < minBinEntr_Elec_pt /*&& binCountNcls_Elec[bin_Elec_ncls] < minBinEntr_Elec_ncls */) {
           //keptIndices_Elec.push_back(i);
           fillV0Hist();
           mV0Trk++;
           gTree->Fill();
           hPtDist_Elec_aft->Fill(mPtVal);
           binCountPt_Elec[bin_Elec_pt]++;
           hNclsDist_Elec_aft->Fill(Ncls);
           binCountNcls_Elec[bin_Elec_ncls]++;
         }
       }else if(fabs(mIpid)==2) {  ///V0 Pions
         int bin_Pion_pt = hPtDist_Pi->FindBin(mPtVal);
         int bin_Pion_ncls = hNclsDist_Pi->FindBin(Ncls);
         if (binCountPt_Pion[bin_Pion_pt] < minBinEntr_Pion_pt /*&& binCountNcls_Pion[bin_Pion_ncls] < minBinEntr_Pion_ncls*/) {
           //keptIndices_Pion.push_back(i);
           fillV0Hist();
           mV0Trk++;
           gTree->Fill();
           hPtDist_Pi_aft->Fill(mPtVal);
           binCountPt_Pion[bin_Pion_pt]++;
           hNclsDist_Pi_aft->Fill(Ncls);
           binCountNcls_Pion[bin_Pion_ncls]++;
         }
       }else if(fabs(mIpid)==4) { ///V0 Prot
         int bin_Prot_pt = hPtDist_Pro->FindBin(mPtVal);
         int bin_Prot_ncls = hNclsDist_Pro->FindBin(Ncls);
         if (binCountPt_Prot[bin_Prot_pt] < minBinEntr_Prot_pt /*&& binCountNcls_Prot[bin_Prot_ncls] < minBinEntr_Prot_ncls*/) {
           //keptIndices_Prot.push_back(i);
           fillV0Hist();
           mV0Trk++;
           gTree->Fill();
           hPtDist_Pro_aft->Fill(mPtVal);
           binCountPt_Prot[bin_Prot_pt]++;
           hNclsDist_Pro_aft->Fill(Ncls);
           binCountNcls_Prot[bin_Prot_ncls]++;
         }
       }

      }//V0 track loop
      }//if V0 Tree exist
     dir->GetObject("O2tpctofskimtree",treeTPC);
     if (treeTPC){
      fChain = treeTPC;
      SetTree();
      cout<<" name: "<<dirName.Data()<<" Entries: "<<mNtrk<<endl;
      for (Int_t i = 0; i < mNtrk; i++) {
      fChain->GetEntry(i);
        if(!(target_runlist.size()==0))
          {
            auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
            if (it == target_runlist.end()) continue;
          }
      if(fRunNumber<mRunStart) continue;
      if(fRunNumber>mRunStop)  continue;
      mIpid = unsigned(fPidIndex);
      mPtVal = fabs(1./fSigned1Pt);
      Ncls = 152/(fNormNClustersTPC*fNormNClustersTPC);
      ///Selection based on Pin for TPC Pion and Protons:
      if(fabs(mIpid)==2 && fTPCInnerParam > 1.8) continue;
      if(fabs(mIpid)==4 && fTPCInnerParam > 0.8) continue;
      //Ensure no. of tracks tpc-tof = V0
      if(fabs(mIpid)==2 && countPionTPC > countPionV0) continue;
      if(fabs(mIpid)==4 && countProtTPC > countProtV0) continue;
      ///This cut is for sanity:   pT should not be > Pin:
      if(fabs(mIpid)==2 && mPtVal > 1.8) continue;
      if(fabs(mIpid)==4 && mPtVal > 0.8) continue;

       if(fabs(mIpid)==3) {  ///TPC Kaon:
        int bin_Kaon_pt = hPtDist_Kaon->FindBin(mPtVal);
        int bin_Kaon_ncls = hNclsDist_Kaon->FindBin(Ncls);
        if (binCountPt_Kaon[bin_Kaon_pt] < minBinEntr_Kaon_pt /*&& binCountNcls_Kaon[bin_Kaon_ncls] < minBinEntr_Kaon_ncls*/) {
          //keptIndices_Kaon.push_back(i);
          fillTPCHist();
          gTree->Fill();
          mTotTrk++;
          hPtDist_Kaon_aft->Fill(mPtVal);
          binCountPt_Kaon[bin_Kaon_pt]++;
          hNclsDist_Kaon_aft->Fill(Ncls);
          binCountNcls_Kaon[bin_Kaon_ncls]++;
        }
       }else if(fabs(mIpid)==2) {
        int bin_Pion_pt = hPtDist_Pi->FindBin(mPtVal);
        int bin_Pion_ncls = hNclsDist_Pi->FindBin(Ncls);
        if (binCountPt_Pion[bin_Pion_pt] < minBinEntr_Pion_pt /*&& binCountNcls_Pion[bin_Pion_ncls] < minBinEntr_Pion_ncls*/) {
          //keptIndices_Pion.push_back(i);
          fillTPCHist();
          gTree->Fill();
          mTotTrk++;
          hPtDist_Pi_aft->Fill(mPtVal);
          binCountPt_Pion[bin_Pion_pt]++;
          hNclsDist_Pi_aft->Fill(Ncls);
          binCountNcls_Pion[bin_Pion_ncls]++;
        }
       }else if(fabs(mIpid)==4) {
        int bin_Prot_pt = hPtDist_Pro->FindBin(mPtVal);
        int bin_Prot_ncls = hNclsDist_Pro->FindBin(Ncls);
        if (binCountPt_Prot[bin_Prot_pt] < minBinEntr_Prot_pt /*&& binCountNcls_Prot[bin_Prot_ncls] < minBinEntr_Prot_ncls*/) {
          //keptIndices_Prot.push_back(i);
          fillTPCHist();
          gTree->Fill();
          mTotTrk++;
          hPtDist_Pro_aft->Fill(mPtVal);
          binCountPt_Prot[bin_Prot_pt]++;
          hNclsDist_Pro_aft->Fill(Ncls);
          binCountNcls_Prot[bin_Prot_ncls]++;
        }
       }
      }
    }
  TString path = Form("./figurePlots/%s/Nsigmacompare/", mDataSet.Data());
  path = create_folder(path);
  TCanvas* c = new TCanvas("c", "ptDist_aft", 1200, 800);
  c->Divide(2, 2);
  c->cd(1); hPtDist_Elec_aft->Draw("hist");
  c->cd(2); hPtDist_Pi_aft->Draw("hist");
  c->cd(3); hPtDist_Pro_aft->Draw("hist");
  c->cd(4); hPtDist_Kaon_aft->Draw("hist");
  c->SaveAs(path + "AllPtDists_after.pdf");
  delete c;
  TCanvas* c1 = new TCanvas("c1", "nclsDist_aft", 1200, 800);
  c1->Divide(2, 2);
  c1->cd(1); hNclsDist_Elec_aft->Draw("hist");
  c1->cd(2); hNclsDist_Pi_aft->Draw("hist");
  c1->cd(3); hNclsDist_Pro_aft->Draw("hist");
  c1->cd(4); hNclsDist_Kaon_aft->Draw("hist");
  c1->SaveAs(path + "AllNclsDists_after.pdf");
  delete c1;
    /*allKeptIndices.insert(keptIndices_Elec.begin(), keptIndices_Elec.end());
    allKeptIndices.insert(keptIndices_Pion.begin(), keptIndices_Pion.end());
    allKeptIndices.insert(keptIndices_Prot.begin(), keptIndices_Prot.end());
    allKeptIndices.insert(keptIndices_Kaon.begin(), keptIndices_Kaon.end());*/
}

void TPCPIDSN::FillHist(TKey* key) {
    TClass *cl = gROOT->GetClass(key->GetClassName());
     if (!cl->InheritsFrom("TDirectoryFile")) return;
     TString dirName = (TString ) key->GetName();

     TTree *treeTPC=NULL;
     TTree *treeV0=NULL;
     TDirectory *dir = (TDirectory*)mInputData->Get(Form("%s:/%s",mInputData->GetName(),dirName.Data()));
     //cout<<" name: "<<dirName.Data()<<endl; //dir->ls();

     dir->GetObject("O2tpcskimv0tree",treeV0);
     if(treeV0) {
       fChain = treeV0;
       SetTree();
       //cout<<" name: "<<fChain->GetName()<<" Entries: "<<mNtrk<<endl;
       for (Int_t i = 0; i < mNtrk; i++) {
        fChain->GetEntry(i);
          if(!(target_runlist.size() == 0))
          {
            auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
            if (it == target_runlist.end())
            {
              mSkippedRuns.insert(fRunNumber);
              continue;
            }else{
              mAcceptedRuns.insert(fRunNumber);
            }
          }
       if(fRunNumber<mRunStart) continue;
       if(fRunNumber>mRunStop)  continue;
       if(fSigned1Pt>0) mCh=1;
       else mCh=-1;
       mIpid = unsigned(fPidIndex);
       //if(fabs(mIpid)!=0) continue; //Special Req. by Christian for LHC23l_pass1
       //cout<<" fPidIndex: "<<fPidIndex<<"\t ipid: "<<mIpid<<endl;
       mPtVal = fabs(1./fSigned1Pt);

       fillV0Hist();
       mV0Trk++;
       gTree->Fill();
        }//V0 track loop
      }//if V0 Tree exist
     mOldRun=0;
     dir->GetObject("O2tpctofskimtree",treeTPC);
     if (treeTPC){
       fChain = treeTPC;
       SetTree();

       //cout<<" name: "<<dirName.Data()<<" Entries: "<<mNtrk<<endl;
       for (Int_t i = 0; i < mNtrk; i++) {
       fChain->GetEntry(i);
         if(!(target_runlist.size()==0))
           {
             auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
             if (it == target_runlist.end()) continue;
           }
       if(fRunNumber<mRunStart) continue;
       if(fRunNumber>mRunStop)  continue;
       mIpid = unsigned(fPidIndex);
       mPtVal = fabs(1./fSigned1Pt);
       ///Selection based on Pin for TPC Pion and Protons:
       if(fabs(mIpid)==2 && fTPCInnerParam > 1.8) continue;
       if(fabs(mIpid)==4 && fTPCInnerParam > 0.8) continue;
       //Ensure no. of tracks tpc-tof = V0
       if(fabs(mIpid)==2 && countPionTPC > countPionV0) continue;
       if(fabs(mIpid)==4 && countProtTPC > countProtV0) continue;
       ///This cut is for sanity:   pT should not be > Pin:
       if(fabs(mIpid)==2 && mPtVal > 1.8) continue;
       if(fabs(mIpid)==4 && mPtVal > 0.8) continue;

       //cout<<" fPidIndex: "<<fPidIndex<<"\t ipid: "<<mIpid<<endl;
       //if(mTotTrk==100) break;

      fillTPCHist();
       gTree->Fill();
       mTotTrk++;
        }//track loop
    }//directory loop
}

void TPCPIDSN::DrawdEdxVSPinTotal() {
  TCanvas* c = new TCanvas("c", " ", 1400, 1000);
  c->SetRightMargin(0.12);
  c->SetTopMargin(0.021);
  c->SetBottomMargin(0.1456522);
  c->cd();
  gStyle->SetOptStat(0);
  c->cd();
  TPad *p3 = new TPad("p3", "p3", 0.0, 0.0, 1, 1);
  //p3->Range(-1.472868, -0.1936152, 10.89922, 1.092635);
  p3->SetLeftMargin(0.1090476);
  p3->SetRightMargin(0.12);
  p3->SetTopMargin(0.04869566);
  p3->SetBottomMargin(0.1413043);
  p3->SetFrameLineWidth(2);
  p3->SetFrameBorderMode(0);
  p3->SetLogx();
  p3->SetLogy();
  p3->Draw();
  p3->cd();

  hdEdxVsMomTotal->GetXaxis()->SetTitle("p/z (GeV/c)");
  hdEdxVsMomTotal->GetYaxis()->SetTitle("dE/dx");
  hdEdxVsMomTotal->GetXaxis()->SetTitleOffset(1.2);
  hdEdxVsMomTotal->GetYaxis()->SetTitleOffset(0.8);
  hdEdxVsMomTotal->GetXaxis()->SetTitleSize(0.042);
  hdEdxVsMomTotal->GetYaxis()->SetTitleSize(0.042);

  hdEdxVsMomTotal->GetYaxis()->SetRangeUser(15,6000);

hdEdxVsMomTotal->GetYaxis()->SetTitleSize(0.05);
hdEdxVsMomTotal->GetXaxis()->SetTitleSize(0.05);
hdEdxVsMomTotal->GetYaxis()->SetLabelSize(0.05);
hdEdxVsMomTotal->GetXaxis()->SetLabelSize(0.05);
  //hdEdxVsMomTotal->GetYaxis()->SetNdivisions(505);
  //hdEdxVsMomTotal->GetXaxis()->SetNdivisions(502);
  hdEdxVsMomTotal->Draw("COLZ");
  Double_t mass[4] = {0.140, 0.000511, 0.495, 0.938};
  std::vector<std::string> names = {"#pi","e", "K", "p"};
  for(int i = 0; i < 4; i++){
  TF1* func_dEdx_vs_p = new TF1("func_dEdx_vs_p", [=](double *x, double *p) {
    return mFuncBBvsBGNew->Eval(x[0] / mass[i]);
  }, 0.1, 10, 0);
  func_dEdx_vs_p->SetLineColor(kBlack);
  //func_dEdx_vs_p->SetLineWidth(2);
  func_dEdx_vs_p->Draw("LSAME");
  TLatex* latex;
  double px = 0.25;
  double py = func_dEdx_vs_p->Eval(px);
  if (i==2) {
  latex = new TLatex(px+i*0.05, py-80, names[i].c_str());
  } else if(i ==3){
    latex = new TLatex(px+i*0.05, py-260, names[i].c_str());
  }else{
  latex = new TLatex(px+i*0.05, py+5, names[i].c_str());
  }
  latex->SetTextColor(kBlack);
  latex->SetTextSize(0.04);
  latex->Draw();

  TLegend*legend = new TLegend(0.45,0.65,0.9,0.9);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetFillColor(0);
  legend->SetTextFont(42);
  legend->SetTextSize(0.05);
  legend->AddEntry((TObject*)0,mDataSet.Data(), "");
  legend->Draw();
}

  TString path = Form("./figurePlots/%s/Nsigmacompare/",mDataSet.Data());
  path = create_folder(path);
  c->SaveAs(Form("%s/dEdxVSPinLines.pdf", path.Data()));
}

void TPCPIDSN::Rebin() {
  hNsigOldVsEtaV0Prot->RebinX(2);
  hNsigOldVsEtaV0Pion->RebinX(2);
  hNsigOldVsEtaV0Elec->RebinX(2);
  hNsigNewVsEtaV0Prot->RebinX(2);
  hNsigNewVsEtaV0Pion->RebinX(2);
  hNsigNewVsEtaV0Elec->RebinX(2);
  hNsigOldVsEtaTPCProt->RebinX(2);
  hNsigOldVsEtaTPCPion->RebinX(2);
  hNsigOldVsEtaTPCKaon->RebinX(2);
  hNsigNewVsEtaTPCProt->RebinX(2);
  hNsigNewVsEtaTPCPion->RebinX(2);
  hNsigNewVsEtaTPCKaon->RebinX(2);
}

void TPCPIDSN::FitAndDrawSlicesY(TH2* h2,double fitMin,double fitMax,const char* outPdfName,int plotsPerPage,const char* particleName,const char* TglBin) {
  if (!h2) {
    std::cerr << "Error: input TH2 is null!" << std::endl;
    return;
  }
  TString savingPath = Form("./figurePlots/%s/Nsigmacompare/", mDataSet.Data());
  savingPath = create_folder(savingPath);
  TString fullPdfPath = savingPath + outPdfName;

  int nBinsX = h2->GetNbinsX();
  cout<<"nBinsX"<<nBinsX<<endl;
  std::cout << "plotsPerPage " << plotsPerPage << std::endl;

  int plotCount = 0;

  TString pdfStart = TString(fullPdfPath) + "[";
  TString pdfEnd   = TString(fullPdfPath) + "]";

  TCanvas* c = new TCanvas("c", "Slice Fits", 1200, 1000);
  c->Divide(3, 3);
  c->Print(pdfStart);

  for (int i = 1; i <= nBinsX; ++i) {
    TH1D* proj = h2->ProjectionY(Form("proj_%d", i), i, i);
    if (!proj || proj->GetEntries() < 20) continue;

    TF1* gaus = new TF1("gaus", "gaus", proj->GetXaxis()->GetXmin(), proj->GetXaxis()->GetXmax());
    proj->Fit(gaus, "RQ0");
    proj->GetXaxis()->SetTitle("dE/dx");
    double xLow  = h2->GetXaxis()->GetBinLowEdge(i);
    double xHigh = h2->GetXaxis()->GetBinUpEdge(i);
    double mean  = gaus->GetParameter(1);
    double sigma = gaus->GetParameter(2);

    c->cd(plotCount % plotsPerPage + 1);
    proj->Draw();
    gaus->SetLineColor(kRed);
    gaus->Draw("same");

    TLatex latex;
    latex.SetNDC();
    latex.SetTextSize(0.05);
    latex.DrawLatex(0.15, 0.69, Form("Pin Range: %.2f - %.2f", xLow, xHigh));
    latex.DrawLatex(0.15, 0.85, Form("Mean = %.4f", mean));
    latex.DrawLatex(0.15, 0.78, Form("#sigma = %.4f", sigma));
    latex.DrawLatex(0.15, 0.60, Form("%s", particleName));
    latex.DrawLatex(0.15, 0.51, Form("%s", TglBin));
    plotCount++;

    if (plotCount % plotsPerPage == 0) {
      c->Print(fullPdfPath);
      c->Clear();
      c->Divide(3, 3);
    }
    std::cout << "Total plots drawn: " << plotCount << std::endl;

  }

  if (plotCount % plotsPerPage != 0) {
    c->Print(fullPdfPath);
  }
  c->Print(pdfEnd);
  std::cout << "All slice fits saved to: " << fullPdfPath << std::endl;
}


void TPCPIDSN::DrawAllTH2ToPDF(const std::vector<TH2F*>& hists, const std::vector<TString>& titles, const TString& outPdfName) {
  if (hists.size() != titles.size()) {
    std::cerr << "Mismatch between number of histograms and titles!" << std::endl;
    return;
  }

  TCanvas* c = new TCanvas("c", "nsig vs p", 800, 600);
  c->Print(outPdfName + "[");  // Start PDF

  for (size_t i = 0; i < hists.size(); ++i) {
    c->Clear();
    hists[i]->SetTitle(titles[i]);
    hists[i]->GetXaxis()->SetTitle("Momentum [GeV/c]");
    hists[i]->GetYaxis()->SetTitle("nsig");
    hists[i]->Draw("COLZ");
    c->Print(outPdfName);
  }

  c->Print(outPdfName + "]");  // End PDF
  std::cout << "PDF saved to: " << outPdfName << std::endl;
}

void TPCPIDSN::DrawdEdxSlice(){
  std::vector<TH2F*> hists = {
    hdEdxNewVsMomProtLowTgl,
    hdEdxNewVsMomPionLowTgl,
    hdEdxNewVsMomElecLowTgl,
    hdEdxNewVsMomKaonLowTgl,
    hdEdxNewVsMomProtHighTgl,
    hdEdxNewVsMomPionHighTgl,
    hdEdxNewVsMomElecHighTgl,
    hdEdxNewVsMomKaonHighTgl
  };

  std::vector<TString> titles = {
    "Nsigma vs p - Proton (LowTgl)",
    "Nsigma vs p - Pion (LowTgl)",
    "Nsigma vs p - Electron (LowTgl)",
    "Nsigma vs p - Kaon (LowTgl)",
    "Nsigma vs p - Proton (HighTgl)",
    "Nsigma vs p - Pion (HighTgl)",
    "Nsigma vs p - Electron (HighTgl)",
    "Nsigma vs p - Kaon (HighTgl)"
  };
  TString savingPath = Form("./figurePlots/%s/Nsigmacompare/", mDataSet.Data());

  savingPath = create_folder(savingPath);
    FitAndDrawSlicesY(hdEdxNewVsMomProtLowTgl, 0.6, 1.4, "LowTglProtdEdxSlices.pdf",9,"p",  "-1<Tgl<-0.5");
    FitAndDrawSlicesY(hdEdxNewVsMomPionLowTgl, 0.6, 1.4, "LowTglPiondEdxSlices.pdf",9,"#pi","-1<Tgl<-0.5");
    FitAndDrawSlicesY(hdEdxNewVsMomElecLowTgl, 0.6, 1.4, "LowTglElecdEdxSlices.pdf",9,"e",  "-1<Tgl<-0.5");
    FitAndDrawSlicesY(hdEdxNewVsMomKaonLowTgl, 0.6, 1.4, "LowTglkaondEdxSlices.pdf",9,"K",  "-1<Tgl<-0.5");

    FitAndDrawSlicesY(hdEdxNewVsMomProtHighTgl, 0.6, 1.4, "HighTglProtdEdxSlices.pdf",9,"p",  "0.5<Tgl<1");
    FitAndDrawSlicesY(hdEdxNewVsMomPionHighTgl, 0.6, 1.4, "HighTglPiondEdxSlices.pdf",9,"#pi","0.5<Tgl<1");
    FitAndDrawSlicesY(hdEdxNewVsMomElecHighTgl, 0.6, 1.4, "HighTglElecdEdxSlices.pdf",9,"e",  "0.5<Tgl<1");
    FitAndDrawSlicesY(hdEdxNewVsMomKaonHighTgl, 0.6, 1.4, "HighTglkaondEdxSlices.pdf",9,"K",  "0.5<Tgl<1");

    DrawAllTH2ToPDF(hists, titles, savingPath + "NsigVsP_AllParticles.pdf");
  }

void TPCPIDSN::ComparOldVsNewNSigma() {
   TString figName;
   ///Comparison of old vs new nSigma: Uncomment Only if Needed (for Debugging)
   figName =  Form("%s",mDataSet.Data());
   DrawComparison(hNsigOldVsMomV0Elec,hNsigNewVsMomV0Elec,mXpos,mYpos,"V0 e^{#pm}",figName,mPrint);
   mXpos +=200;
   DrawComparison(hNsigOldVsMomV0Pion,hNsigNewVsMomV0Pion,mXpos,mYpos,"V0 #pi^{#pm}",figName,mPrint);
   mXpos +=200;
   DrawComparison(hNsigOldVsMomV0Prot,hNsigNewVsMomV0Prot,mXpos,mYpos,"V0 p,#bar{p}",figName,mPrint);
   mYpos += 100;
   mXpos =40;
   DrawComparison(hNsigOldVsMomTPCKaon,hNsigNewVsMomTPCKaon,mXpos,mYpos,"TPC K^{#pm}",figName,mPrint);
   mXpos +=200;
   DrawComparison(hNsigOldVsMomTPCPion,hNsigNewVsMomTPCPion,mXpos,mYpos,"TPC  #pi^{#pm}",figName,mPrint);
   mXpos +=200;
   DrawComparison(hNsigOldVsMomTPCProt,hNsigNewVsMomTPCProt,mXpos,mYpos,"TPC p,#bar{p}",figName,mPrint);
}

void TPCPIDSN::NsigmaDistribution() {
    //Plot Nsigma vs pin
   DrawComparison(hNsigOldVsMomV0Prot,hNsigNewVsMomV0Prot,hNsigOldVsMomTPCProt,hNsigNewVsMomTPCProt,"Prot_Prot_Pin",0.938,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsMomV0Pion,hNsigNewVsMomV0Pion,hNsigOldVsMomTPCPion,hNsigNewVsMomTPCPion,"Pion_Pion_Pin",0.140,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsMomV0Elec,hNsigNewVsMomV0Elec,hNsigOldVsMomTPCKaon,hNsigNewVsMomTPCKaon,"Elec_Kaon_Pin",0.140,mDataSet,-3.6, 3.4, mPrint);
   //Plot Nsigma vs eta
   mYpos+=100;
   mXpos=50;
   DrawComparison(hNsigOldVsEtaV0Prot,hNsigNewVsEtaV0Prot,hNsigOldVsEtaTPCProt,hNsigNewVsEtaTPCProt,"Prot_Prot_Eta",0.938,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsEtaV0Pion,hNsigNewVsEtaV0Pion,hNsigOldVsEtaTPCPion,hNsigNewVsEtaTPCPion,"Pion_Pion_Eta",0.140,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsEtaV0Elec,hNsigNewVsEtaV0Elec,hNsigOldVsEtaTPCKaon,hNsigNewVsEtaTPCKaon,"Elec_Kaon_Eta",0.140,mDataSet,-3.6, 3.4, mPrint);
   //Plot Nsigma vs tgl
   mXpos=50;
   DrawComparison(hNsigOldVsTglProt,hNsigNewVsTglProt,hNsigOldVsTglPion,hNsigNewVsTglPion,"Prot_Pion_Tgl",0.938,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsTglElec,hNsigNewVsTglElec,hNsigOldVsTglKaon,hNsigNewVsTglKaon,"Elec_Kaon_Tgl",0.140,mDataSet,-3.6, 3.4, mPrint);
   //Plot Nsigma vs Ncls
   mYpos+=100;
   mXpos=80;
   DrawComparison(hNsigOldVsNclsV0Prot,hNsigNewVsNclsV0Prot,hNsigOldVsNclsTPCProt,hNsigNewVsNclsTPCProt,"Prot_Prot_Ncl",0.938,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsNclsV0Pion,hNsigNewVsNclsV0Pion,hNsigOldVsNclsTPCPion,hNsigNewVsNclsTPCPion,"Pion_Pion_Ncl",0.140,mDataSet,-3.6, 3.4, mPrint);
   mXpos+=100;
   DrawComparison(hNsigOldVsNclsV0Elec,hNsigNewVsNclsV0Elec,hNsigOldVsNclsTPCKaon,hNsigNewVsNclsTPCKaon,"Elec_Kaon_Ncl",0.140,mDataSet,-3.6, 3.4, mPrint);
}

void TPCPIDSN::ComputeElecPiSeparationPower() {
  hNsigNewVsMomV0Elec->FitSlicesY();
  NsigmaVsPin_mean_Elec  = (TH1F*) gDirectory->Get(Form("%s_1",hNsigNewVsMomV0Elec->GetName()));
  NsigmaVsPin_sigma_Elec = (TH1F*) gDirectory->Get(Form("%s_2",hNsigNewVsMomV0Elec->GetName()));

  hNsigNewVsMomV0Pion->FitSlicesY();
  NsigmaVsPin_mean_Pion  = (TH1F*) gDirectory->Get(Form("%s_1",hNsigNewVsMomV0Pion->GetName()));
  NsigmaVsPin_sigma_Pion = (TH1F*) gDirectory->Get(Form("%s_2",hNsigNewVsMomV0Pion->GetName()));

  const char* names[] = {"mean_Elec", "sigma_Elec", "mean_Pion", "sigma_Pion"};
  TH1* hists[] = {NsigmaVsPin_mean_Elec, NsigmaVsPin_sigma_Elec, NsigmaVsPin_mean_Pion, NsigmaVsPin_sigma_Pion};

  TString saving_path = Form("./figurePlots/%s/Nsigmacompare/", mDataSet.Data());
  saving_path = create_folder(saving_path);

  for (int i = 0; i < 4; i++) {
      TCanvas *c = new TCanvas(names[i], names[i], 800, 600);
      hists[i]->SetMarkerStyle(20);
      hists[i]->SetMarkerSize(1);
      hists[i]->SetMarkerColor(kBlack);
      hists[i]->SetLineColor(kBlack);
      // hists[i]->SetLineWidth(2);

      hists[i]->SetTitle(Form("NsigmavsPin_%s", names[i]));
      hists[i]->Draw("EP");

      TString saving_name = Form("%s_%s.pdf", (i < 2 ? hNsigNewVsMomV0Elec->GetName() : hNsigNewVsMomV0Pion->GetName()), (i % 2 == 0 ? "mean" : "sigma"));
      c->SaveAs(Form("%s%s", saving_path.Data(), saving_name.Data()));

      delete c;
  }

  int nPin = NsigmaVsPin_mean_Elec->GetNbinsX();
    TH1F* hSeperationPower = (TH1F*)NsigmaVsPin_mean_Elec->Clone("hSeperationPower");
    hSeperationPower->SetTitle("Separation Power; p_{in}; Separation Power");
    hSeperationPower->Reset();
    hSeperationPower->Sumw2();

    for (int i = 0; i < nPin; i++) {
        double muEl = NsigmaVsPin_mean_Elec->GetBinContent(i + 1);
        double muElErr = NsigmaVsPin_mean_Elec->GetBinError(i + 1);
        double sigmaEl = NsigmaVsPin_sigma_Elec->GetBinContent(i + 1);
        double sigmaElErr = NsigmaVsPin_sigma_Elec->GetBinError(i + 1);

        double muPi = NsigmaVsPin_mean_Pion->GetBinContent(i + 1);
        double muPiErr = NsigmaVsPin_mean_Pion->GetBinError(i + 1);
        double sigmaPi = NsigmaVsPin_sigma_Pion->GetBinContent(i + 1);
        double sigmaPiErr = NsigmaVsPin_sigma_Pion->GetBinError(i + 1);

        double denominator = sqrt(sigmaEl * sigmaEl + sigmaPi * sigmaPi);
        //cout<<"denominator"<<denominator<<endl;
        if (denominator == 0) continue;
        double seperationPower = (muEl - muPi) / denominator;
        //cout<<"seperationPower"<<seperationPower<<endl;
        double seperationPowerErr = 0;
        if (sigmaEl != 0 && sigmaPi != 0) {
            seperationPowerErr = sqrt(pow(muElErr, 2) + pow(muPiErr, 2)) / denominator;
        }
        hSeperationPower->SetBinContent(i + 1, seperationPower);
        hSeperationPower->SetBinError(i + 1, seperationPowerErr);
    }
    TCanvas *canavas = new TCanvas("canavas", "Separation Power", 800, 600);
    canavas->cd();
    std::cout << "hSeperationPower has " << hSeperationPower->GetEntries() << " entries." << std::endl;
    for (int i = 1; i <= hSeperationPower->GetNbinsX(); i++) {
        std::cout << "Bin " << i << ": " << hSeperationPower->GetBinContent(i) << std::endl;
    }
    hSeperationPower->GetYaxis()->SetRangeUser(-0.5, 0.5);
    hSeperationPower->SetMarkerStyle(20);
    hSeperationPower->SetMarkerSize(1);
    hSeperationPower->SetMarkerColor(kRed);
    hSeperationPower->SetLineColor(kRed);
    hSeperationPower->SetLineWidth(2);
    hSeperationPower->Draw("EP");
    TString path = Form("./figurePlots/%s/Nsigmacompare/",mDataSet.Data());
    path = create_folder(path);
    canavas->SaveAs(Form("%s/SeparationPower.pdf", path.Data()));
    TFile* fOut = new TFile(Form("%s/SeparationPower%s.root", path.Data(),mDataSet.Data()), "RECREATE");
    hSeperationPower->Write();
    fOut->Close();
    delete fOut;
}

void TPCPIDSN::SaveTree() {
    /*TFile *ftemp = new TFile(Form("outputFits/fPtHistV0TPCcomp_%s.root",mFileExtn.Data()),"RECREATE");
   cout<<" Writing QC histograms in file: "<<ftemp->GetName()<<endl;
   ftemp->cd();
   hPtDistPionTPC->Write();
   hPtDistProtTPC->Write();
   hPtDistPionV0->Write();
   hPtDistProtV0->Write();
   ftemp->Close();*/
   int entries = gTree->GetEntries();
    if (entries == 0) {
        std::cout << "The TTree is empty (no entries)." << std::endl;
    } else {
        std::cout << "The TTree has " << entries << " entries." << std::endl;
    }
   fout->cd();
   gTree->Write();
   fout->Close();
   std::cout << "File created: " << Form("outputFits/SkimmedTree_UpdatednSigmaAndExpdEdx_%s.root", mFileExtn.Data()) << std::endl;
}

void TPCPIDSN::PrintRunAndEnding() {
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
   cout << "==================shiftNsigma Process Ends=====================" << endl;
}
