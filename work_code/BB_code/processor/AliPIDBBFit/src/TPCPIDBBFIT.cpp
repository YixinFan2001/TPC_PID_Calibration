#include "TPCPIDBBFIT.h"
#include <iostream>
#include <TStyle.h>
#include <TROOT.h>
#include <TFile.h>
#include <TKey.h>
#include <TH1F.h>
#include <fstream>


// Constructor
TPCPIDBBFIT::TPCPIDBBFIT(const TString& fileName) : HistogramManagerTPC(fileName) {}  // Corrected base class name

int TPCPIDBBFIT::aval = 1;

void TPCPIDBBFIT::SetupAndDrawText(TLatex* mTex) {
  if (!mTex) return;
  mTex->SetTextFont(42);
  mTex->SetTextSize(0.06);
  mTex->SetLineWidth(2);
  mTex->Draw();
}

void TPCPIDBBFIT::DrawLineAndTicks(Float_t fMass) {
  Float_t xBGLow = 0.2/fMass;
  Float_t xBGHigh= 7.0/fMass;
  Float_t yLinePos= 1.12;//10*funcPass2->Eval(1.0/fMass);

  drawMyline(xBGLow,yLinePos,xBGHigh,yLinePos, 1, 2, 1);
  drawMyline(xBGLow,yLinePos,xBGLow,yLinePos-0.02, 1, 2, 1);
  drawMyline(xBGHigh,yLinePos,xBGHigh,yLinePos-0.02, 1, 2, 1);

  mTex = new TLatex(xBGLow*0.9,yLinePos+0.005,"0.2");
  SetupAndDrawText(mTex);
  mTex = new TLatex(xBGLow*1.1,yLinePos-0.045,"p (GeV/c)");
  SetupAndDrawText(mTex);
  mTex = new TLatex(xBGHigh*0.95,yLinePos+0.005,"7");
  SetupAndDrawText(mTex);

  //------Now Middle ticks:
  xBGHigh= 0.5/fMass;
  drawMyline(xBGHigh,yLinePos,xBGHigh,yLinePos-0.02, 1, 2, 1);
  mTex = new TLatex(xBGHigh*0.95,yLinePos+0.005,"0.5");
  SetupAndDrawText(mTex);

  xBGHigh= 1.0/fMass;
  drawMyline(xBGHigh,yLinePos,xBGHigh,yLinePos-0.02, 1, 2, 1);
  mTex = new TLatex(xBGHigh*0.95,yLinePos+0.005,"1");
  SetupAndDrawText(mTex);

  xBGHigh= 2.0/fMass;
  drawMyline(xBGHigh,yLinePos,xBGHigh,yLinePos-0.02, 1, 2, 1);
  mTex = new TLatex(xBGHigh*0.95,yLinePos+0.005,"2");
  SetupAndDrawText(mTex);

  xBGHigh= 4.0/fMass;
  drawMyline(xBGHigh,yLinePos,xBGHigh,yLinePos-0.02, 1, 2, 1);
  mTex = new TLatex(xBGHigh*0.95,yLinePos+0.005,"4");
  SetupAndDrawText(mTex);
}

void TPCPIDBBFIT::InitPlotPID2D(TString name) {
  mYLblPos = 0.825; mXLblPos = 0.85;
  mXSlow = 0.10; mXShigh=110;
  if(name.Contains("elec") || name.Contains("Elec")){
    mXSlow = 90;
    mXShigh=2E4;
  }
  if(name.Contains("Pion")){
    mXSlow=0.31;
    mXShigh=110;
  }
  //if(!strncmp(name,"ppbar",4)){
    //mXSlow = 0.1014, mXShigh=1800;
  //}
  ///0.101176, 0.101383, 0.101626, 0.101913, 0.102249, 0.102645, 0.103111,
  //TH1D *hdEdxMeanData  = hp->ProjectionX(Form("hdEdxMeanData%s",name.Data()),"e");
}

void TPCPIDBBFIT::DrawTopPadWithHistogram(TString name, TH2 *hdEdx2Ddata, Float_t ySLow, Float_t ySHigh) {
  //Func: GetPad(name.Data(), xpos1, ypos1, xpos2, ypos2, topMar, botMar, leftMar, rightMar)
  TPad *padTop = GetPad(Form("padTop%s", name.Data()), 0.0, 0.401, 1.0, 1.0, 0.02, 0.0, 0.14, 0.01);
  padTop->Draw();
  padTop->cd();
  padTop->SetTicks();
  padTop->SetLogx();
  padTop->SetLogy();
  padTop->SetLogz();
  padTop->SetGridy();
  hdEdx2Ddata->SetTitle("");
  SetTitleTH1(hdEdx2Ddata, "  #it{dE/dx} ", 0.08, 0.8, "#beta#gamma", 0.06, mXLblPos);
  SetAxisTH1(hdEdx2Ddata, ySLow, ySHigh, mXSlow, mXShigh, 0.06, 0.06);
  //SetMarkerTH1(hdEdx2Ddata,"",iMarker,0.8,ci,ci);
  if (name == "Kaon(TPC-TOF)") {
    hdEdx2Ddata->GetXaxis()->SetRangeUser(0, 10.0);
  }
  hdEdx2Ddata->Draw("COLZ");
}

void TPCPIDBBFIT::DrawFunc(TF1 *funcPass3, TF1* funcPass2) {
  funcPass2->SetRange(mXSlow,9E4);
  funcPass3->SetRange(mXSlow,9E4);
  funcPass2->SetLineColor(12);
  funcPass2->Draw("LSAME");
  funcPass3->SetLineColor(kRed+1);
  funcPass3->Draw("LSAME");
}

void TPCPIDBBFIT::SetLegendTrilogy(TLegend *mLegend) {
  if (!mLegend) return;
  mLegend->SetBorderSize(0);
  mLegend->SetFillColor(0);
  mLegend->SetTextFont(42);
}

void TPCPIDBBFIT::DrawBottPad(TString name) {
  TPad *padBott = GetPad(Form("padBott%s",name.Data()),0.0,0.0,1.0,0.400, 0.02,0.24,0.14,0.01);
  padBott->Draw();
  padBott->cd();
  padBott->SetLogx();
  padBott->SetTicks();
  padBott->SetGridy();
}

void TPCPIDBBFIT::plotPID2D(TH2 *hdEdx2Ddata, TH1 *hdEdxMeanData, TH1 *hdEdxMeanDataNeg, TString name, Float_t fMass, int iMarker, int ci, TString passName, TF1 *funcPass3, TF1* funcPass2, Double_t *scores, Float_t ySLow, Float_t ySHigh, Bool_t printFlag) {
  InitPlotPID2D(name);

  TCanvas *Canvas = GetCanvas(Form("CdEdxBG%s",name.Data()),mXpos,mYpos,mCansizeX,mCansizeY,0,0,0.02,0.02,0.14,0.01);
  Canvas->cd();
  if (passName == "Kaon(TPC-TOF)") {
    hdEdx2Ddata->GetXaxis()->SetRangeUser(hdEdx2Ddata->GetXaxis()->GetXmin(), 6.0);
    hdEdxMeanData->GetXaxis()->SetRangeUser(hdEdxMeanData->GetXaxis()->GetXmin(), 6.0);
    if (hdEdxMeanDataNeg) hdEdxMeanDataNeg->GetXaxis()->SetRangeUser(hdEdxMeanDataNeg->GetXaxis()->GetXmin(), 6.0);
    if (funcPass3) funcPass3->SetRange(mXSlow, 6.0);
    if (funcPass2) funcPass2->SetRange(mXSlow, 6.0);
  }
  DrawTopPadWithHistogram(name, hdEdx2Ddata, ySLow, ySHigh);
  /*
  SetTitleTH1(hdEdxMeanData,"#LT  #it{dE/dx} #GT",0.08,0.8,"#beta#gamma",0.06,mXLblPos);
  SetAxisTH1(hdEdxMeanData,ySLow,ySHigh,mXSlow,mXShigh,0.07,0.07);
  SetAxisTH1(hdEdxMeanData,ySLow,ySHigh,mXSlow,mXShigh,0.07,0.07);
  */
  SetMarkerTH1(hdEdxMeanData,"",iMarker,0.8,kViolet,kViolet);
  hdEdxMeanData->Draw("PSAME");
  DrawFunc(funcPass3, funcPass2);
  funcPass2->SetRange(mXSlow,9E4);
  funcPass3->SetRange(mXSlow,9E4);
  funcPass2->SetLineColor(12);
  funcPass2->Draw("LSAME");

  mLegend = new TLegend(0.55,0.675,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.0525);
  mLegend->AddEntry(hdEdxMeanData,Form("%s",passName.Data()),"");
  //mLegend->AddEntry(hdEdxMeanData,"pp#sqrt{s} = 13.6 TeV","");
  mLegend->AddEntry(hdEdxMeanData,Form("%s",name.Data()),"P");
  mLegend->AddEntry(funcPass2,"New-Fit,(Norm.)","L");
  mLegend->AddEntry(funcPass3,"Default","L");
  mLegend->AddEntry(funcPass3,"BB Fit","L");
  mLegend->Draw();

  Canvas->Update();
  Canvas->cd();
  DrawBottPad(name);
  ///Ratio w/ pass2
  TH1D *hdEdxMeanRatioPass2 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass2%s",name.Data()));
  hdEdxMeanRatioPass2->Divide(funcPass2,1.);
  TH1D *hdEdxMeanRatioPass2Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass2Neg%s",name.Data()));
  hdEdxMeanRatioPass2Neg->Divide(funcPass2,1.);
  TH1D* hdEdxMeanRatioPass2Merged = (TH1D*) hdEdxMeanRatioPass2->Clone(Form("hdEdxMeanRatioPass2Merged%s", name.Data()));
  hdEdxMeanRatioPass2Merged->Reset();
  hdEdxMeanRatioPass2Merged->Add(hdEdxMeanRatioPass2);
  hdEdxMeanRatioPass2Merged->Add(hdEdxMeanRatioPass2Neg);
  hdEdxMeanRatioPass2Merged->Scale(0.5);

  /*for (int i = 1; i <= hdEdxMeanRatioPass2Merged->GetNbinsX(); ++i) {
    double content = hdEdxMeanRatioPass2Merged->GetBinContent(i);
    double error = hdEdxMeanRatioPass2Merged->GetBinError(i);
    if (content <= 0) {
      hdEdxMeanRatioPass2Merged->SetBinContent(i, 0);
      hdEdxMeanRatioPass2Merged->SetBinError(i, 0);
      continue;
    }
      double relErr = error / content;
    if (relErr > 0.05) {
      hdEdxMeanRatioPass2Merged->SetBinContent(i, 0);
      hdEdxMeanRatioPass2Merged->SetBinError(i, 0);
    }
  }*/

  /// Get the Score for GraphFit:
  Double_t scGrPos=0,scGrNeg=0, scGrTot=0;
  scGrPos = GetScoreRatio(hdEdxMeanRatioPass2);
  scGrNeg = GetScoreRatio(hdEdxMeanRatioPass2Neg);
  scGrTot = sqrt(scGrPos*scGrPos + scGrNeg*scGrNeg);
  cout<<"\n GraphFit Score for "<<name.Data()<<"\t: Pos:"<<scGrPos<<"\t Neg: "<<scGrNeg<<"\t Tot: "<<scGrTot<<endl;
  scores[0] = scGrTot;

  ///Ratio w/ pass3
  TH1D *hdEdxMeanRatioPass3 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass3%s",name.Data()));
  hdEdxMeanRatioPass3->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass3Neg%s",name.Data()));
  hdEdxMeanRatioPass3Neg->Divide(funcPass3,1.);

  /// Get the Score for Hyper Param Optimization:
  Double_t scHPPos=0,scHPNeg=0, scHPTot=0;
  scHPPos = GetScoreRatio(hdEdxMeanRatioPass3);
  scHPNeg = GetScoreRatio(hdEdxMeanRatioPass3Neg);
  scHPTot = sqrt(scHPPos*scHPPos + scHPNeg*scHPNeg);
  cout<<"Hyp.Optim. Score for "<<name.Data()<<"\t: Pos:"<<scHPPos<<"\t Neg: "<<scHPNeg<<"\t Tot: "<<scHPTot<<endl;

  scores[1] = scHPTot;
  //hdEdxMeanRatioPass3->Divide(hdEdxMeanRatioPass3,hdEdxTheoPass2,1.,1.,"B");

  hdEdxMeanRatioPass2->GetYaxis()->SetNdivisions(507);
  SetTitleTH1(hdEdxMeanRatioPass2,"Data / BB ",0.10,0.65,"#beta#gamma",0.10,1.0);
  SetAxisTH1(hdEdxMeanRatioPass2,0.8614,1.1525,mXSlow,mXShigh,0.08,0.08);
  SetMarkerTH1(hdEdxMeanRatioPass2,"",2,0.8,kRed+2,kRed+2);
  hdEdxMeanRatioPass2->Draw("P");
  SetMarkerTH1(hdEdxMeanRatioPass2Neg,"",2,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2Neg->Draw("PSAME");

  /*hdEdxMeanRatioPass2Merged->GetYaxis()->SetNdivisions(507);
  SetTitleTH1(hdEdxMeanRatioPass2Merged,"Data / BB ",0.10,0.65,"#beta#gamma",0.10,1.0);
  SetAxisTH1(hdEdxMeanRatioPass2Merged,0.8614,1.1525,mXSlow,mXShigh,0.08,0.08);
  SetMarkerTH1(hdEdxMeanRatioPass2Merged,"",20,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2Merged->Draw("P");*/


  SetMarkerTH1(hdEdxMeanRatioPass3,"",iMarker,0.75,ci,ci);
  hdEdxMeanRatioPass3->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3Neg,"",iMarker,0.75,kBlue,kBlue);
  hdEdxMeanRatioPass3Neg->Draw("PSAME");

  //drawMyTextNDC(0.1, 0.085,0.07,Form("GRFitScore:  %1.3f",scGrTot));
  //drawMyTextNDC(0.1, 0.025,0.07,Form("HPOptScore: %1.3f",scHPTot));

  mLegend = new TLegend(0.35,0.25,0.575,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass3,"Pos/Deft","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3Neg,"Neg/Deft","P");
  mLegend->Draw();

  mLegend = new TLegend(0.595,0.25,0.75,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass2,"Pos/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2Neg,"Neg/NewFit","P");
  mLegend->Draw();

  ///--------- Marking in momentum --------
  DrawLineAndTicks(fMass);

  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/BBfit/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxvsBetaGamma%s%s.pdf",name.Data(),passName.Data());
    Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

void TPCPIDBBFIT::plotPID2DMerged(TH2 *hdEdx2Ddata, TH1 *hdEdxMeanData, TH1 *hdEdxMeanDataNeg, TH1 *hdEdxMeanDataV0, TH1 *hdEdxMeanDataV0Neg, TString name, Float_t fMass, int iMarker, int ci, TString passName, TF1 *funcPass3, TF1* funcPass2, Double_t *scores, Float_t ySLow, Float_t ySHigh, Bool_t printFlag) {
  InitPlotPID2D(name);

  TCanvas *Canvas = GetCanvas(Form("CdEdxBG%s",name.Data()),mXpos,mYpos,mCansizeX,mCansizeY,0,0,0.02,0.02,0.14,0.01);
  Canvas->cd();
  DrawTopPadWithHistogram(name, hdEdx2Ddata, ySLow, ySHigh);

  SetMarkerTH1(hdEdxMeanData,"",iMarker,0.8,kViolet,kViolet);
  hdEdxMeanData->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanDataV0,"",25,1.0,kMagenta+1,kMagenta+1);
  hdEdxMeanDataV0->Draw("PSAME");

  DrawFunc(funcPass3, funcPass2);

  mLegend = new TLegend(0.55,0.675,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.045);
  mLegend->AddEntry(hdEdxMeanData,Form("%s",passName.Data()),"");
  mLegend->AddEntry(hdEdxMeanData,Form("%s",name.Data()),"");
  mLegend->AddEntry(hdEdxMeanData,"TPC-TOF","P");
  mLegend->AddEntry(hdEdxMeanDataV0,"V0","P");
  mLegend->AddEntry(funcPass2,"New-Fit,(Norm.)","L");
  mLegend->AddEntry(funcPass3,"Default","L");
  //mLegend->AddEntry(funcPass3,"BB Fit","L");
  mLegend->Draw();

  Canvas->Update();
  Canvas->cd();
  DrawBottPad(name);

  ///Ratio w/ pass2
  TH1D *hdEdxMeanRatioPass2 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass2%s",name.Data()));
  hdEdxMeanRatioPass2->Divide(funcPass2,1.);//
  TH1D *hdEdxMeanRatioPass2Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass2Neg%s",name.Data()));
  hdEdxMeanRatioPass2Neg->Divide(funcPass2,1.);
  TH1D* hdEdxMeanRatioPass2Merged = (TH1D*) hdEdxMeanRatioPass2->Clone(Form("hdEdxMeanRatioPass2Merged%s", name.Data()));
  hdEdxMeanRatioPass2Merged->Reset();
  hdEdxMeanRatioPass2Merged->Add(hdEdxMeanRatioPass2);
  hdEdxMeanRatioPass2Merged->Add(hdEdxMeanRatioPass2Neg);
  hdEdxMeanRatioPass2Merged->Scale(0.5);

 /*for (int i = 1; i <= hdEdxMeanRatioPass2Merged->GetNbinsX(); ++i) {
    double content = hdEdxMeanRatioPass2Merged->GetBinContent(i);
    double error = hdEdxMeanRatioPass2Merged->GetBinError(i);
    // Protect non-positive bins (avoid division by zero)
    if (content <= 0) {
      hdEdxMeanRatioPass2Merged->SetBinContent(i, 0);
      hdEdxMeanRatioPass2Merged->SetBinError(i, 0);
      continue;
    }
      double relErr = error / content;
    // Reject bins whose error is too large or whose deviation from 1 is too big
    if (relErr > 0.05 || fabs(content - 1.0) > 0.055) {
      hdEdxMeanRatioPass2Merged->SetBinContent(i, 0);
      hdEdxMeanRatioPass2Merged->SetBinError(i, 0);
    }
  }*/

  TH1D *hdEdxMeanRatioPass2V0 = (TH1D *) hdEdxMeanDataV0->Clone(Form("hdEdxMeanRatioPass2V0%s",name.Data()));
  hdEdxMeanRatioPass2V0->Divide(funcPass2,1.);
  TH1D *hdEdxMeanRatioPass2V0Neg = (TH1D *) hdEdxMeanDataV0Neg->Clone(Form("hdEdxMeanRatioPass2V0Neg%s",name.Data()));
  hdEdxMeanRatioPass2V0Neg->Divide(funcPass2,1.);
  TH1D* hdEdxMeanRatioPass2MergedV0 = (TH1D*) hdEdxMeanRatioPass2V0->Clone(Form("hdEdxMeanRatioPass2MergedV0%s", name.Data()));
  hdEdxMeanRatioPass2MergedV0->Reset();
  hdEdxMeanRatioPass2MergedV0->Add(hdEdxMeanRatioPass2V0);
  hdEdxMeanRatioPass2MergedV0->Add(hdEdxMeanRatioPass2V0Neg);
  hdEdxMeanRatioPass2MergedV0->Scale(0.5);

  /*for (int i = 1; i <= hdEdxMeanRatioPass2MergedV0->GetNbinsX(); ++i) {
    double content = hdEdxMeanRatioPass2MergedV0->GetBinContent(i);
    double error = hdEdxMeanRatioPass2MergedV0->GetBinError(i);
    // Protect non-positive bins (avoid division by zero)
    if (content <= 0) {
      hdEdxMeanRatioPass2MergedV0->SetBinContent(i, 0);
      hdEdxMeanRatioPass2MergedV0->SetBinError(i, 0);
      continue;
    }
      double relErr = error / content;
    // Reject bins whose error is too large or whose deviation from 1 is too big
    if (relErr > 0.05 || fabs(content - 1.0) > 0.055) {
      hdEdxMeanRatioPass2MergedV0->SetBinContent(i, 0);
      hdEdxMeanRatioPass2MergedV0->SetBinError(i, 0);
    }
  }*/

  /// Get the Score for GraphFit:
  Double_t scGrPos=0,scGrNeg=0, scGrTot=0;
  scGrPos = GetScoreRatio(hdEdxMeanRatioPass2) + GetScoreRatio(hdEdxMeanRatioPass2V0);
  scGrNeg = GetScoreRatio(hdEdxMeanRatioPass2Neg)+GetScoreRatio(hdEdxMeanRatioPass2V0Neg);
  scGrTot = sqrt(scGrPos*scGrPos + scGrNeg*scGrNeg);
  cout<<"\n GraphFit Score for "<<name.Data()<<"\t: Pos:"<<scGrPos<<"\t Neg: "<<scGrNeg<<"\t Tot: "<<scGrTot<<endl;
  scores[0] = scGrTot;

  ///Ratio w/ pass3
  TH1D *hdEdxMeanRatioPass3 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass3%s",name.Data()));
  hdEdxMeanRatioPass3->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass3Neg%s",name.Data()));
  hdEdxMeanRatioPass3Neg->Divide(funcPass3,1.);

  TH1D *hdEdxMeanRatioPass3V0 = (TH1D *) hdEdxMeanDataV0->Clone(Form("hdEdxMeanRatioPass3V0%s",name.Data()));
  hdEdxMeanRatioPass3V0->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3V0Neg = (TH1D *) hdEdxMeanDataV0Neg->Clone(Form("hdEdxMeanRatioPass3V0Neg%s",name.Data()));
  hdEdxMeanRatioPass3V0Neg->Divide(funcPass3,1.);


  ///------ Get the Score for Hyper Param Optimization: -------------
  Double_t scHPPos=0,scHPNeg=0, scHPTot=0;
  scHPPos = GetScoreRatio(hdEdxMeanRatioPass3) + GetScoreRatio(hdEdxMeanRatioPass3V0);
  scHPNeg = GetScoreRatio(hdEdxMeanRatioPass3Neg) + GetScoreRatio(hdEdxMeanRatioPass3V0Neg);
  scHPTot = sqrt(scHPPos*scHPPos + scHPNeg*scHPNeg);
  cout<<"Hyp.Optim. Score for "<<name.Data()<<"\t: Pos:"<<scHPPos<<"\t Neg: "<<scHPNeg<<"\t Tot: "<<scHPTot<<endl;
  //-----------------------------------------------------------------

  scores[1] = scHPTot;
  //hdEdxMeanRatioPass3->Divide(hdEdxMeanRatioPass3,hdEdxTheoPass2,1.,1.,"B");

  /*hdEdxMeanRatioPass2Merged->GetYaxis()->SetNdivisions(507);
  SetTitleTH1(hdEdxMeanRatioPass2Merged,"Data / BB ",0.10,0.65,"#beta#gamma",0.10,1.0);
  SetAxisTH1(hdEdxMeanRatioPass2Merged,0.8614,1.1525,mXSlow,mXShigh,0.08,0.08);
  SetMarkerTH1(hdEdxMeanRatioPass2Merged,"",20,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2Merged->Draw("P");
  SetMarkerTH1(hdEdxMeanRatioPass2MergedV0,"",20,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2MergedV0->Draw("PSAME");*/

  hdEdxMeanRatioPass2->GetYaxis()->SetNdivisions(507);
  SetTitleTH1(hdEdxMeanRatioPass2,"Data / BB ",0.10,0.65,"#beta#gamma",0.10,1.0);
  SetAxisTH1(hdEdxMeanRatioPass2,0.8614,1.1525,mXSlow,mXShigh,0.08,0.08);
  SetMarkerTH1(hdEdxMeanRatioPass2,"",2,0.8,kRed,kRed);
  hdEdxMeanRatioPass2->Draw("P");
  SetMarkerTH1(hdEdxMeanRatioPass2Neg,"",2,0.8,kBlue,kBlue);
  hdEdxMeanRatioPass2Neg->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass2V0,"",5,0.8,kRed+2,kRed+2);
  hdEdxMeanRatioPass2V0->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass2V0Neg,"",5,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2V0Neg->Draw("PSAME");

  SetMarkerTH1(hdEdxMeanRatioPass3,"",iMarker,0.75,kRed,kRed);
  hdEdxMeanRatioPass3->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3Neg,"",iMarker,0.75,kBlue,kBlue);
  hdEdxMeanRatioPass3Neg->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3V0,"",25,0.85,kRed+2,kRed+2);
  hdEdxMeanRatioPass3V0->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3V0Neg,"",25,0.85,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass3V0Neg->Draw("PSAME");


  //drawMyTextNDC(0.1, 0.085,0.07,Form("GRFitScore:  %1.3f",scGrTot));
  //drawMyTextNDC(0.1, 0.025,0.07,Form("HPOptScore: %1.3f",scHPTot));

  mLegend = new TLegend(0.35,0.25,0.575,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass2,"PosTPC/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2Neg,"NegTPC/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2V0,"PosV0/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2V0Neg,"NegV0/NewFit","P");
  mLegend->Draw();

  mLegend = new TLegend(0.595,0.25,0.75,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass3,"PosTPC/Default","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3Neg,"NegTPC/Default","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3V0,"PosV0/Default","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3V0Neg,"NegV0/Default","P");
  mLegend->Draw();

  ///--------- Marking in momentum --------
  DrawLineAndTicks(fMass);

  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/BBfit/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxvsBetaGamma%s%s.pdf",name.Data(),passName.Data());
    Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

void TPCPIDBBFIT::RenormHistogram(TH1 *hInput, TF1 *funcBB) {
  if(!hInput || !funcBB){
    cout<<"\n RenormHistogram WARNING::: Either Histogram or TF1 pointer is missing! \n Exit! "<<endl;
  }
  int NbinX = hInput->GetNbinsX();
  double binCent,binCont, binErr, binWidth, refdEdx;

  for(int i=1; i<=NbinX; i++){
    binCont = hInput->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput->GetBinCenter(i);
    binErr  = hInput->GetBinError(i);
    binWidth= hInput->GetBinWidth(i);
    if(binErr/binCont > 0.4) continue;
    refdEdx = funcBB->Eval(binCent);

    hInput->SetBinContent(i,binCont*refdEdx);
    hInput->SetBinError(i,binErr*refdEdx);
    //g1->SetPointError(count,0.1*binWidth/2.0,0.10);
    //g1->SetPointError(count,0.0,binErr);
    //count++;
  }
}

void TPCPIDBBFIT::fillMyGraphReNorm(TGraphErrors *g1, TH1* hInput, TF1* funcBB, double xLow, double xHigh, int &count) {
  if(!g1 || !hInput){
    cout<<"fillMyGraphReNorm w/o error: TGraphError pointer or Input Histogram is missing! \n Exit! "<<endl;
  }
  int NbinX = hInput->GetNbinsX();
  double binCent,binCont, binErr, binWidth, refdEdx, newdEdx;

  for(int i=1; i<=NbinX; i++){
    binCont = hInput->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput->GetBinCenter(i);
    binErr  = hInput->GetBinError(i);
    binWidth= hInput->GetBinWidth(i);
    if(binErr/binCont > 0.4) continue;
    if(binCent < xLow || binCent > xHigh) continue;
    refdEdx = funcBB->Eval(binCent);
    newdEdx = binCont*refdEdx;
    if(binCent>500){
      cout<<"func1 binCent: "<<binCent<<" newdEdx: "<<newdEdx<<" refBB: "<<endl;
      if(newdEdx/refdEdx > 1.1 || newdEdx/refdEdx < 0.90)
  continue;
    }
    else if(binCent<5){
      if(newdEdx/refdEdx > 1.10 || newdEdx/refdEdx < 0.90)
  continue;
    }
    g1->SetPoint(count,binCent,newdEdx);
    g1->SetPointError(count,binWidth/2.0, newdEdx*0.02);
    count++;
  }
}

void TPCPIDBBFIT::fillMyGraphReNorm(TGraphErrors *g1, TH1* hInput, TH1* hError, TF1* funcBB, double xLow, double xHigh, int &count) {
  if(!g1 || !hInput){
    cout<<" fillMyGraphReNorm w.error: TGraphError pointer or Input Histogram is missing! \n Exit! "<<endl;
  }
  int NbinX = hInput->GetNbinsX();
  double binCent,binCont, binErr, binWidth,refdEdx,newdEdx;

  for(int i=1; i<=NbinX; i++){
    binCont = hInput->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput->GetBinCenter(i);
    if(binCent < xLow || binCent > xHigh) continue;
    binErr  = hError->GetBinContent(i);
    binWidth= hInput->GetBinWidth(i);
    if(binErr/binCont > 0.4) continue;
    refdEdx = funcBB->Eval(binCent);
    newdEdx = binCont*refdEdx;
    if(binCent>500){
      cout<<"func2 binCent: "<<binCent<<" newdEdx: "<<newdEdx<<" refBB: "<<refdEdx<<endl;
      if(newdEdx/refdEdx > 1.1 || newdEdx/refdEdx < 0.90)
  continue;
    }
    else if(binCent<5){
      if(newdEdx/refdEdx > 1.10 || newdEdx/refdEdx < 0.90)
  continue;
    }

    g1->SetPoint(count,binCent,newdEdx);
    g1->SetPointError(count,binWidth/2.0,newdEdx);
    count++;
  }
}

Double_t TPCPIDBBFIT::GetScoreRatio(TH1* hInput) {
  Int_t NbinX = hInput->GetNbinsX();
  Double_t binCent,binCont, binErr, binWidth;
  Double_t sumScore=0;
  for(int i=1; i<=NbinX; i++){
    binCont = hInput->GetBinContent(i);
    if(binCont==0) continue;
    binCent = hInput->GetBinCenter(i);
    binErr  = hInput->GetBinError(i);
    if(binErr>0.25) continue;
    sumScore += (1.0-binCont)*(1.0-binCont);
    //cout<<"indx:"<<i<<" binCent: "<<binCent<<"\t binErr: "<<binErr<<endl;
  }
  if(sumScore>0)
    return sqrt(sumScore);
  else
    return -111;
}

void TPCPIDBBFIT::plotPID2DElec(TH2 *hdEdx2Ddata, TH1 *hdEdxMeanData, TH1 *hdEdxMeanData1, TH1 *hdEdxMeanData2, TH1 *hdEdxMeanDataNeg, TH1 *hdEdxMeanDataNeg2, TString name, Float_t fMass, int iMarker, int ci, TString passName, TF1 *funcPass3, TF1* funcPass2, Double_t *scores, Float_t ySLow, Float_t ySHigh, Bool_t printFlag){
  InitPlotPID2D(name);
  TCanvas *Canvas = GetCanvas(Form("CdEdxBGModified%s",name.Data()),mXpos,mYpos,mCansizeX,mCansizeY,0,0,0.02,0.02,0.14,0.01);
  Canvas->cd();
  DrawTopPadWithHistogram(name, hdEdx2Ddata, ySLow, ySHigh);
  /*
  SetTitleTH1(hdEdxMeanData,"#LT  #it{dE/dx} #GT",0.08,0.8,"#beta#gamma",0.06,mXLblPos);
  SetAxisTH1(hdEdxMeanData,ySLow,ySHigh,mXSlow,mXShigh,0.07,0.07);
  SetAxisTH1(hdEdxMeanData,ySLow,ySHigh,mXSlow,mXShigh,0.07,0.07);
  */
  SetMarkerTH1(hdEdxMeanData,"",iMarker,0.8,ci,ci);
  hdEdxMeanData->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanData1,"",iMarker+2,0.8,kBlue,kBlue);
  hdEdxMeanData1->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanData2,"",iMarker+2,0.8,kBlue+2,kBlue+2);
  hdEdxMeanData2->Draw("PSAME");

  DrawFunc(funcPass3, funcPass2);

  mLegend = new TLegend(0.55,0.675,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.0525);
  mLegend->AddEntry(hdEdxMeanData,Form("%s",passName.Data()),"");
  mLegend->AddEntry(hdEdxMeanData,Form("%s",name.Data()),"P");
  mLegend->AddEntry(hdEdxMeanData2,Form("doublegaussfit%s",name.Data()),"P");
  mLegend->AddEntry(funcPass2,"New-Fit,(Norm.)","L");
  mLegend->AddEntry(funcPass3,"Default","L");
  mLegend->Draw();

  Canvas->Update();
  Canvas->cd();
  DrawBottPad(name);

  ///Ratio w/ pass2
  TH1D *hdEdxMeanRatioPass2 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass2%s",name.Data()));
  hdEdxMeanRatioPass2->Divide(funcPass2,1.);
  TH1D *hdEdxMeanRatioPass2Mod = (TH1D *) hdEdxMeanData2->Clone(Form("hdEdxMeanRatioPass2Mod%s",name.Data()));
  hdEdxMeanRatioPass2Mod->Divide(funcPass2,1.);
  TH1D *hdEdxMeanRatioPass2Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass2Neg%s",name.Data()));
  hdEdxMeanRatioPass2Neg->Divide(funcPass2,1.);
  TH1D *hdEdxMeanRatioPass2NegMod = (TH1D *) hdEdxMeanDataNeg2->Clone(Form("hdEdxMeanRatioPass2NegMod%s",name.Data()));
  hdEdxMeanRatioPass2NegMod->Divide(funcPass2,1.);

  /// Get the Score for GraphFit:
  Double_t scGrPos=0,scGrNeg=0, scGrTot=0;
  scGrPos = GetScoreRatio(hdEdxMeanRatioPass2);
  scGrNeg = GetScoreRatio(hdEdxMeanRatioPass2Neg);
  scGrTot = sqrt(scGrPos*scGrPos + scGrNeg*scGrNeg);
  cout<<"\n GraphFit Score for "<<name.Data()<<"\t: Pos:"<<scGrPos<<"\t Neg: "<<scGrNeg<<"\t Tot: "<<scGrTot<<endl;
  scores[0] = scGrTot;

  ///Ratio w/ pass3
  TH1D *hdEdxMeanRatioPass3 = (TH1D *) hdEdxMeanData->Clone(Form("hdEdxMeanRatioPass3%s",name.Data()));
  hdEdxMeanRatioPass3->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3Mod = (TH1D *) hdEdxMeanData2->Clone(Form("hdEdxMeanRatioPass3Mod%s",name.Data()));
  hdEdxMeanRatioPass3Mod->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3Neg = (TH1D *) hdEdxMeanDataNeg->Clone(Form("hdEdxMeanRatioPass3Neg%s",name.Data()));
  hdEdxMeanRatioPass3Neg->Divide(funcPass3,1.);
  TH1D *hdEdxMeanRatioPass3NegMod = (TH1D *) hdEdxMeanDataNeg2->Clone(Form("hdEdxMeanRatioPass3NegMod%s",name.Data()));
  hdEdxMeanRatioPass3NegMod->Divide(funcPass3,1.);

  /// Get the Score for Hyper Param Optimization:
  Double_t scHPPos=0,scHPNeg=0, scHPTot=0;
  scHPPos = GetScoreRatio(hdEdxMeanRatioPass3);
  scHPNeg = GetScoreRatio(hdEdxMeanRatioPass3Neg);
  scHPTot = sqrt(scHPPos*scHPPos + scHPNeg*scHPNeg);
  cout<<"Hyp.Optim. Score for "<<name.Data()<<"\t: Pos:"<<scHPPos<<"\t Neg: "<<scHPNeg<<"\t Tot: "<<scHPTot<<endl;

  scores[1] = scHPTot;
  //hdEdxMeanRatioPass3->Divide(hdEdxMeanRatioPass3,hdEdxTheoPass2,1.,1.,"B");

  hdEdxMeanRatioPass2->GetYaxis()->SetNdivisions(507);
  SetTitleTH1(hdEdxMeanRatioPass2,"Data / BB ",0.10,0.65,"#beta#gamma",0.10,1.0);
  SetAxisTH1(hdEdxMeanRatioPass2,0.8614,1.1525,mXSlow,mXShigh,0.08,0.08);
  SetMarkerTH1(hdEdxMeanRatioPass2,"",2,0.8,kRed+2,kRed+2);
  hdEdxMeanRatioPass2->Draw("P");
  SetMarkerTH1(hdEdxMeanRatioPass2Neg,"",2,0.8,kBlue+2,kBlue+2);
  hdEdxMeanRatioPass2Neg->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass2Mod,"",2,0.8,kGreen+2,kGreen+2);
  hdEdxMeanRatioPass2Mod->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass2NegMod,"",2,0.8,kOrange+2,kOrange+2);
  hdEdxMeanRatioPass2NegMod->Draw("PSAME");

  SetMarkerTH1(hdEdxMeanRatioPass3,"",iMarker,0.75,ci,ci);
  hdEdxMeanRatioPass3->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3Neg,"",iMarker,0.75,kBlue,kBlue);
  hdEdxMeanRatioPass3Neg->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3Mod,"",iMarker,0.75,kGreen,kGreen);
  hdEdxMeanRatioPass3Mod->Draw("PSAME");
  SetMarkerTH1(hdEdxMeanRatioPass3NegMod,"",iMarker,0.75,kOrange-3,kOrange-3);
  hdEdxMeanRatioPass3NegMod->Draw("PSAME");

  //drawMyTextNDC(0.1, 0.085,0.07,Form("GRFitScore:  %1.3f",scGrTot));
  //drawMyTextNDC(0.1, 0.025,0.07,Form("HPOptScore: %1.3f",scHPTot));

  mLegend = new TLegend(0.35,0.25,0.575,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass3,"Pos/Deft","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3Neg,"Neg/Deft","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3Mod,"PosMod/Deft","P");
  mLegend->AddEntry(hdEdxMeanRatioPass3NegMod,"NegMod/Deft","P");
  mLegend->Draw();

  mLegend = new TLegend(0.595,0.25,0.75,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(hdEdxMeanRatioPass2,"Pos/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2Neg,"Neg/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2Mod,"PosMod/NewFit","P");
  mLegend->AddEntry(hdEdxMeanRatioPass2NegMod,"NegMod/NewFit","P");
  mLegend->Draw();

  ///--------- Marking in momentum --------
  DrawLineAndTicks(fMass);

  if(printFlag)
  {
    TString saving_path = Form("./figurePlots/%s/BBfit/",passName.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("dEdxvsBetaGamma%s%s.pdf",name.Data(),passName.Data());
    Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

void TPCPIDBBFIT::fillMyGraphReNormElec(TGraphErrors *g1, TH1* hInput, TH1* hInput1, TF1* funcBB, double xLow, double xHigh, int &count, int binstart, int binend){

  if(!g1 || !hInput){
    cout<<"fillMyGraphReNorm w/o error: TGraphError pointer or Input Histogram is missing! \n Exit! "<<endl;
  }

  int NbinX = hInput->GetNbinsX();
  cout<< "binnumber after fitsliceY "<<NbinX << endl;
  double binCent,binCont, binErr, binWidth, refdEdx, newdEdx;

  for(int i=1; i<binstart; i++){
    binCont = hInput->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput->GetBinCenter(i);
    binErr  = hInput->GetBinError(i);
    binWidth= hInput->GetBinWidth(i);
    if(binErr/binCont > 0.4) continue;
    if(binCent < xLow || binCent > xHigh) continue;
    refdEdx = funcBB->Eval(binCent);
    newdEdx = binCont*refdEdx;
    if(binCent>500){
      cout<<"func1 binCent: "<<binCent<<" newdEdx: "<<newdEdx<<" refBB: "<<endl;
      if(newdEdx/refdEdx > 1.1 || newdEdx/refdEdx < 0.90)
      continue;
    }
    else if(binCent<5){
      if(newdEdx/refdEdx > 1.10 || newdEdx/refdEdx < 0.90)
      continue;
    }

    g1->SetPoint(count,binCent,newdEdx);
    g1->SetPointError(count,binWidth/2.0, newdEdx*0.02);
    //g1->SetPointError(count,0.1*binWidth/2.0,0.10);
    //g1->SetPointError(count,0.0,binErr);
    count++;
  }
  for(int i=binstart; i<=binend; i++)
  {
    binCont = hInput1->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput1->GetBinCenter(i);
    binErr  = hInput1->GetBinError(i);
    binWidth= hInput1->GetBinWidth(i);
    //cout<<"indx:"<<count<<" binCent: "<<binCent<<"\t cont: "<<binCont<<"\tErr:"<<binErr<<endl;
    if(binErr/binCont > 0.4) continue;
    if(binCent < xLow || binCent > xHigh) continue;
    refdEdx = funcBB->Eval(binCent);
    newdEdx = binCont*refdEdx;
    //condition for electrons:
    if(binCent>500){
      cout<<"func1 binCent: "<<binCent<<" newdEdx: "<<newdEdx<<" refBB: "<<endl;
      if(newdEdx/refdEdx > 1.1 || newdEdx/refdEdx < 0.90)
      continue;
    }
    else if(binCent<5){
      if(newdEdx/refdEdx > 1.10 || newdEdx/refdEdx < 0.90)
      continue;
    }
    g1->SetPoint(count,binCent,newdEdx);
    g1->SetPointError(count,binWidth/2.0, newdEdx*0.02);
    //g1->SetPointError(count,0.1*binWidth/2.0,0.10);
    //g1->SetPointError(count,0.0,binErr);
    count++;
  }
  for(int i=binend+1; i<NbinX; i++)
  {
    binCont = hInput->GetBinContent(i);
    if(binCont<0) continue;
    binCent = hInput->GetBinCenter(i);
    binErr  = hInput->GetBinError(i);
    binWidth= hInput->GetBinWidth(i);
    //cout<<"indx:"<<count<<" binCent: "<<binCent<<"\t cont: "<<binCont<<"\tErr:"<<binErr<<endl;
    if(binErr/binCont > 0.4) continue;
    if(binCent < xLow || binCent > xHigh) continue;
    refdEdx = funcBB->Eval(binCent);
    newdEdx = binCont*refdEdx;
    //condition for electrons:
    if(binCent>500){
      cout<<"func1 binCent: "<<binCent<<" newdEdx: "<<newdEdx<<" refBB: "<<endl;
      if(newdEdx/refdEdx > 1.1 || newdEdx/refdEdx < 0.90)
      continue;
    }
    else if(binCent<5){
      if(newdEdx/refdEdx > 1.10 || newdEdx/refdEdx < 0.90)
      continue;
    }

    g1->SetPoint(count,binCent,newdEdx);
    g1->SetPointError(count,binWidth/2.0, newdEdx*0.02);
    //g1->SetPointError(count,0.1*binWidth/2.0,0.10);
    //g1->SetPointError(count,0.0,binErr);
    count++;
  }
}

void TPCPIDBBFIT::FitAndDrawSlicesY(TH2* h2,double fitMin,double fitMax,const char* outPdfName,int plotsPerPage,const char* particleName) {
if (!h2) {
  std::cerr << "Error: input TH2 is null!" << std::endl;
  return;
}
int nBinsX = h2->GetNbinsX();
//cout<<"nBinsX"<<nBinsX<<endl;
//cout << "plotsPerPage " << plotsPerPage <<endl;
TString saving_path = Form("./figurePlots/%s/BBfit/", mDataSet.Data());
saving_path = create_folder(saving_path);
TString fullPdfPath = saving_path + outPdfName;
int plotCount = 0;

TString pdfStart = TString(fullPdfPath) + "[";
TString pdfEnd   = TString(fullPdfPath) + "]";

TCanvas* c = new TCanvas("c", "Slice Fits", 1200, 1000);
c->Divide(5, 5);
c->Print(pdfStart);

for (int i = 1; i <= nBinsX; ++i) {
  TH1D* proj = h2->ProjectionY(Form("proj_%d", i), i, i);
  if (!proj || proj->GetEntries() < 20) continue;

  TF1* gaus = new TF1("gaus", "gaus");
  proj->Fit(gaus, "RQ0");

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
  latex.DrawLatex(0.15, 0.69, Form("#beta#gamma Range: %.2f - %.2f", xLow, xHigh));
  latex.DrawLatex(0.15, 0.85, Form("Mean = %.4f", mean));
  latex.DrawLatex(0.15, 0.78, Form("#sigma = %.4f", sigma));
  latex.DrawLatex(0.15, 0.60, Form("%s", particleName));
  plotCount++;

  if (plotCount % plotsPerPage == 0) {
    c->Print(fullPdfPath);
    c->Clear();
    c->Divide(5, 5);
  }
  std::cout << "Total plots drawn: " << plotCount << std::endl;

}
if (plotCount % plotsPerPage != 0) {
  c->Print(fullPdfPath);
}
c->Print(pdfEnd);
std::cout << "All slice fits saved to: " << fullPdfPath << std::endl;
}

Double_t TPCPIDBBFIT::doublegauss(Double_t *x, Double_t *par) {
    return 0.2 * par[0] * TMath::Gaus(x[0], par[1], par[2]) +  0.8 * par[3] * TMath::Gaus(x[0], par[4], par[5]);
}

void TPCPIDBBFIT::initialize() {
  gStyle->SetOptStat(0000);
  gStyle->SetImageScaling(50.);
  mXpos=30;mYpos=30;
  mCansizeX=550;mCansizeY=700;
  mXLabelPos = 0.5;
  mPrint = 1;        ///0= do not save .pdf figures.
  StartbinDgaussElec = 97;
  EndbinDgaussElec = 105;
  mLimEntryFit = kFALSE; // Read the following:
  // Warning Limit Entries of pi,k,p,e to ~2 Mil per species for the TGraphFit
  // as some trees (without downsampling / improper downsampling may have huge
  //(~50 Mil or more) tracks which may slowdown running this macro.
  mRunToSkip = -1; // 544116;  ///-1 = do not skip any run. <runnumber> =  Skip this particular run.

  mFuncBBvsBGDefault =  new TF1("funcBBvsBGDefault","[0]*([1]- log([2]+pow(x,-1.*[4])) - pow((x/sqrt(1+x*x)),[3]))*pow(1.0,2.3)*50./pow((x/sqrt(1+x*x)),[3])",2.e-3,4.E5);
  mFuncBBvsBGDefault->SetParameters(mOptParOld); /// This is only used for Comparison.
  mFuncBBvsBGReference = new TF1("funcBBvsBGReference","[0]*([1]- log([2]+pow(x,-1.*[4])) - pow((x/sqrt(1+x*x)),[3]))*pow(1.0,2.3)*50./pow((x/sqrt(1+x*x)),[3])",2.e-3,4.E5);
  mFuncBBvsBGReference->SetParameters(mOptParInit); /// This is only used for Normalizing.
  //This function is used for Fit!!
  mFuncBBvsBGThisPass = new TF1("funcBBvsBGThisPass","[0]*([1]- log([2]+pow(x,-1.*[4])) - pow((x/sqrt(1+x*x)),[3]))*pow(1.0,2.3)*50./pow((x/sqrt(1+x*x)),[3])",0.005,2.E5);
  mFuncBBvsBGThisPass->SetParameters(mOptParInit);
  mFuncBBvsBGThisPass->SetParLimits(2,mOptParInit[2]*0.005,mOptParInit[2]*100);  //some wide limits to stop from run-away parameters!
  mFuncBBvsBGThisPass->SetLineColor(4);

  mBinEdge = 0.0;
  mWidth = 0.01; //0.001
  mProfBins[0]={0.005};

  cout<<"bins: ";
  for(int i=0;i<icNbinX;i++){
    //mWidth = mWidth*exp(0.1215);
    mWidth = mWidth*exp(0.105);
    cout<<mBinEdge+mWidth<<", ";
    mProfBins[i+1] = mBinEdge+mWidth;
  }
  cout<<endl;

  mCh = 0;
  mTotTrk = 0;
  mV0Trk = 0;
  mNtrkPion=0;mNtrkKaon=0;mNtrkProt=0;mNtrkDeut=0;
  ntrkPionV0=0;ntrkElecV0=0;ntrkProtV0=0;
  mOldRun = 0;mThisRun;
  mDbbTheo=0;
  cout<<"\n Reading Period: "<<mDataSet.Data();
  mKeyList = mInputData->GetListOfKeys();
}

void TPCPIDBBFIT::InitHist() {
  hdEdxVsMomDataPion     =  new TH2F("hdEdxvsMomDataPionPos","dE/dx vs #beta#gamma #pi^{#pm}(Data)",icNbinX,mProfBins,4000,0,4000);   hdEdxVsMomDataPion     ->Sumw2();
  hdEdxVsMomDataKaon     =  new TH2F("hdEdxvsMomDataKaonPos","dE/dx vs #beta#gamma  K^{#pm} (Data)",icNbinX,mProfBins,4000,0,4000);   hdEdxVsMomDataKaon     ->Sumw2();
  hdEdxVsMomDataProt     =  new TH2F("hdEdxvsMomDataProtPos","dE/dx vs #beta#gamma p#bar{p} (Data)",icNbinX,mProfBins,5000,0,5000);   hdEdxVsMomDataProt     ->Sumw2();
  hdEdxVsMomDataPionNeg  = new TH2F("hdEdxvsMomDataPionNeg","dE/dx vs #beta#gamma #pi^{#pm}(Data)",icNbinX,mProfBins,4000,0,4000);    hdEdxVsMomDataPionNeg  ->Sumw2();
  hdEdxVsMomDataKaonNeg  = new TH2F("hdEdxvsMomDataKaonNeg","dE/dx vs #beta#gamma  K^{#pm} (Data)",icNbinX,mProfBins,4000,0,4000);    hdEdxVsMomDataKaonNeg  ->Sumw2();
  hdEdxVsMomDataProtNeg  = new TH2F("hdEdxvsMomDataProtNeg","dE/dx vs #beta#gamma p#bar{p} (Data)",icNbinX,mProfBins,4000,0,4000);    hdEdxVsMomDataProtNeg  ->Sumw2();
  hdEdxVsMomDataV0Elec   =  new TH2F("hdEdxvsMomDataV0ElecPos","dE/dx vs #beta#gamma  e^{#pm}  (Data)",icNbinX,mProfBins,4000,0,4000);hdEdxVsMomDataV0Elec   ->Sumw2();
  hdEdxVsMomDataV0Pion   =  new TH2F("hdEdxvsMomDataV0PionPos","dE/dx vs #beta#gamma #pi^{#pm} (Data)",icNbinX,mProfBins,4000,0,4000);hdEdxVsMomDataV0Pion   ->Sumw2();
  hdEdxVsMomDataV0Prot   =  new TH2F("hdEdxvsMomDataV0ProtPos","dE/dx vs #beta#gamma  p#bar{p} (Data)",icNbinX,mProfBins,4000,0,4000);hdEdxVsMomDataV0Prot   ->Sumw2();
  hdEdxVsMomDataV0ElecNeg = new TH2F("hdEdxvsMomDataV0ElecNeg","dE/dx vs #beta#gamma  e^{#pm}  (Data)",icNbinX,mProfBins,4000,0,4000);hdEdxVsMomDataV0ElecNeg->Sumw2();
  hdEdxVsMomDataV0PionNeg = new TH2F("hdEdxvsMomDataV0PionNeg","dE/dx vs #beta#gamma #pi^{#pm} (Data)",icNbinX,mProfBins,4000,0,4000);hdEdxVsMomDataV0PionNeg->Sumw2();
  hdEdxVsMomDataV0ProtNeg = new TH2F("hdEdxvsMomDataV0ProtNeg","dE/dx vs #beta#gamma  p#bar{p} (Data)",icNbinX,mProfBins,5000,0,5000);hdEdxVsMomDataV0ProtNeg->Sumw2();
  //Selected with TPC,TOF
  hNormdEdxVsMomDataPion   =  new TH2F("hNormdEdxvsMomDataPionTPCTOFPos","dE/dx vs #beta#gamma #pi^{+}(Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataPion   ->Sumw2();
  hNormdEdxVsMomDataKaon   =  new TH2F("hNormdEdxvsMomDataKaonTPCTOFPos","dE/dx vs #beta#gamma  K^{+} (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataKaon   ->Sumw2();
  hNormdEdxVsMomDataProt   =  new TH2F("hNormdEdxvsMomDataProtTPCTOFPos","dE/dx vs #beta#gamma   prot (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataProt   ->Sumw2();
  hNormdEdxVsMomDataPionNeg = new TH2F("hNormdEdxvsMomDataPionTPCTOFNeg","dE/dx vs #beta#gamma #pi^{-}(Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataPionNeg->Sumw2();
  hNormdEdxVsMomDataKaonNeg = new TH2F("hNormdEdxvsMomDataKaonTPCTOFNeg","dE/dx vs #beta#gamma  K^{-} (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataKaonNeg->Sumw2();
  hNormdEdxVsMomDataProtNeg = new TH2F("hNormdEdxvsMomDataProtTPCTOFNeg","dE/dx vs #beta#gamma #bar{p}(Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataProtNeg->Sumw2();
  //Selected with V0
  hNormdEdxVsMomDataV0Elec   =  new TH2F("hNormdEdxvsMomDataV0ElecPos","dE/dx vs #beta#gamma  e^{+}  (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0Elec   ->Sumw2();
  hNormdEdxVsMomDataV0Pion   =  new TH2F("hNormdEdxvsMomDataV0PionPos","dE/dx vs #beta#gamma #pi^{+} (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0Pion   ->Sumw2();
  hNormdEdxVsMomDataV0Prot   =  new TH2F("hNormdEdxvsMomDataV0ProtPos","dE/dx vs #beta#gamma   prot  (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0Prot   ->Sumw2();
  hNormdEdxVsMomDataV0ElecNeg = new TH2F("hNormdEdxvsMomDataV0ElecNeg","dE/dx vs #beta#gamma  e^{-}  (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0ElecNeg->Sumw2();
  hNormdEdxVsMomDataV0PionNeg = new TH2F("hNormdEdxvsMomDataV0PionNeg","dE/dx vs #beta#gamma #pi^{-} (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0PionNeg->Sumw2();
  hNormdEdxVsMomDataV0ProtNeg = new TH2F("hNormdEdxvsMomDataV0ProtNeg","dE/dx vs #beta#gamma #bar{p} (Data)",icNbinX,mProfBins,200,0.5,1.5);hNormdEdxVsMomDataV0ProtNeg->Sumw2();
  //Merging All Pions:
  hdEdxDataPionPosMerged = new TH2F("hdEdxDataPionPosMerged","dE/dx vs #beta#gamma #pi^{+}(Data)",icNbinX,mProfBins,4000,0,4000);hdEdxDataPionPosMerged->Sumw2();
  hdEdxDataPionNegMerged = new TH2F("hdEdxDataPionNegMerged","dE/dx vs #beta#gamma #pi^{-}(Data)",icNbinX,mProfBins,4000,0,4000);hdEdxDataPionNegMerged->Sumw2();
  //Merging All Protons:
  hdEdxDataProtPosMerged = new TH2F("hdEdxDataProtPosMerged","dE/dx vs #beta#gamma prot (Data)",icNbinX,mProfBins,4000,0,4000);  hdEdxDataProtPosMerged->Sumw2();
  hdEdxDataProtNegMerged = new TH2F("hdEdxDataProtNegMerged","dE/dx vs #beta#gamma pbar (Data)",icNbinX,mProfBins,4000,0,4000);  hdEdxDataProtNegMerged->Sumw2();

  hdEdxVsBetaGammaTheo = new TProfile("hdEdxVsBetaGammaTheo","",icNbinX,mProfBins);
}

void TPCPIDBBFIT::fillTPCHist() {
  mIpid = unsigned(fPidIndex);
  if(fSigned1Pt>0) mCh=1;
  else mCh=-1;

  //check if TPC
  if(Int_t(fisV0)!=0) return;

  mDbbTheo = mFuncBBvsBGReference->Eval(fBetaGamma);//dEdx value in theory with old para
  if(mCh>0){
    if(fabs(mIpid)==2 && fTPCInnerMom < 1.8){
      hdEdxVsMomDataPion->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataPionPosMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataPion->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkPion++;
    }else if(fabs(mIpid)==3){
      hdEdxVsMomDataKaon->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataKaon->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkKaon++;
    }else if(fabs(mIpid)==4 && fTPCInnerMom < 0.8){
      hdEdxVsMomDataProt->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataProtPosMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataProt->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkProt++;
    }
  }else{
    if(fabs(mIpid)==2 && fTPCInnerMom < 1.8){
      hdEdxVsMomDataPionNeg->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataPionNegMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataPionNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkPion++;
    }else if(fabs(mIpid)==3){
      hdEdxVsMomDataKaonNeg->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataKaonNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkKaon++;
    }else if(fabs(mIpid)==4 && fTPCInnerMom < 0.8){
      hdEdxVsMomDataProtNeg->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataProtNegMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataProtNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      mNtrkProt++;
    }
  }
  mTotTrk++;
}

void TPCPIDBBFIT::fillV0Hist() {
  if(fSigned1Pt>0) mCh=1;
  else mCh=-1;
  mIpid = unsigned(fPidIndex);
  //check if V0
  if(Int_t(fisV0)!=1) return;

  mDbbTheo = mFuncBBvsBGReference->Eval(fBetaGamma);
  if(mCh>0){
    if(fabs(mIpid)==0 && fabs(fNSigTPC)<3.0){
      hdEdxVsMomDataV0Elec->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0Elec->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkElecV0++;
    }else if(fabs(mIpid)==2 && fabs(fNSigTPC)<5.0){
      hdEdxVsMomDataV0Pion->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataPionPosMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0Pion->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkPionV0++;
    }else if(fabs(mIpid)==4 && fabs(fNSigTPC)<5.0){
      hdEdxVsMomDataV0Prot->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataProtPosMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0Prot->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkProtV0++;
    }
  }else{
    if(fabs(mIpid)==0 && fabs(fNSigTPC)<3.0){
      hdEdxVsMomDataV0ElecNeg->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataPionNegMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0ElecNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkElecV0++;
    }else if(fabs(mIpid)==2 && fabs(fNSigTPC)<5.0){
      hdEdxVsMomDataV0PionNeg->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0PionNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkPionV0++;
    }else if(fabs(mIpid)==4 && fabs(fNSigTPC)<5.0){
      hdEdxVsMomDataV0ProtNeg->Fill(fBetaGamma,fTPCSignal);
      hdEdxDataProtNegMerged->Fill(fBetaGamma,fTPCSignal);
      hNormdEdxVsMomDataV0ProtNeg->Fill(fBetaGamma,fTPCSignal/mDbbTheo);
      ntrkProtV0++;
    }
  }
  //hdEdxVsBetaGammaTheo->Fill(fBetaGamma,1./fInvDeDxExpTPC);
  mV0Trk++;
}

void TPCPIDBBFIT::SetTree() {
  fChain->SetMakeClass(1);
  fChain->SetBranchAddress("fRunNumber", &fRunNumber, &b_fRunNumber);
  fChain->SetBranchAddress("fOriNSigTPC", &fNSigTPC, &b_fNSigTPC);
  fChain->SetBranchAddress("fNSigTOF", &fNSigTOF, &b_fNSigTOF);
  fChain->SetBranchAddress("fPidIndex", &fPidIndex, &b_fPidIndex);
  fChain->SetBranchAddress("fTPCSignal", &fTPCSignal, &b_fTPCSignal);
  fChain->SetBranchAddress("fBetaGamma", &fBetaGamma, &b_fBetaGamma);
  fChain->SetBranchAddress("fSigned1Pt", &fSigned1Pt, &b_fSigned1Pt);
  fChain->SetBranchAddress("fTPCInnerParam", &fTPCInnerMom, &b_fTPCInnerParam);
  fChain->SetBranchAddress("fOriInvDeDxExpTPC", &fInvDeDxExpTPC, &b_fInvDeDxExpTPC);
  fChain->SetBranchAddress("fisV0", &fisV0, &b_fisV0);
  mNtrk = fChain->GetEntries();
}

bool TPCPIDBBFIT::FillSelection() {
  if (mRunToSkip > 0 && fRunNumber == mRunToSkip) return false;
  if (mLimEntryFit && fabs(mIpid) == 0 && ntrkElecV0 > 4E6) return false;
  if (mLimEntryFit && fabs(mIpid) == 2 && ntrkPionV0 > 4E6) return false;
  if (mLimEntryFit && fabs(mIpid) == 4 && ntrkProtV0 > 4E6) return false;
  if (mLimEntryFit && ntrkPionV0 > 4E6 && ntrkElecV0 > 4E6 && ntrkProtV0 > 4E6) return false;
  return true;
}

void TPCPIDBBFIT::FillHist(TKey* mKey) {
    /*
    TClass *cl = gROOT->GetClass(mKey->GetClassName());
    if (!cl->InheritsFrom("TDirectoryFile")) return;
    TString dirName = (TString ) mKey->GetName();
    */
    TTree *treeTPC=NULL;
    TTree *treeV0=NULL;
    /*
    TDirectory *dir = (TDirectory*)mInputData->Get(Form("%s:/%s",mInputData->GetName(),dirName.Data()));
    dir->GetObject("O2tpctofv0Tree",treeTPC);
    */
    treeTPC = (TTree*)mInputData->Get(mKey->GetName());
    if (treeTPC){
      fChain = treeTPC;
      SetTree();
      cout<<"\n TPCsel entries: "<<mNtrk<<endl;
      cout<<" Reading Runs: \n ";

      for (Int_t i = 0; i < mNtrk; i++) {
        fChain->GetEntry(i);
        if (!FillSelection()) continue;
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
        if(mOldRun!=fRunNumber){
          mOldRun = fRunNumber;
          cout<<mOldRun<<", ";
        }

        fillTPCHist();
        }
    }//directory loop
    ///Now Read the V0 tree:
    //dir->GetObject("O2tpctofv0Tree",treeV0);
    treeV0 = (TTree*)mInputData->Get(mKey->GetName());
    if(treeV0){
      //cout<<" Found the V0 Tree "<<endl;
      fChain = treeV0;
      SetTree();
      //cout<<"name: "<<dirName.Data()<<" Entries: "<<mNtrk<<endl;
      cout<<"\n V0sel entries: "<<mNtrk<<endl;

      for (Int_t i = 0; i < mNtrk; i++) {
        fChain->GetEntry(i);
        if (!FillSelection()) continue;
        if(!(target_runlist.size()==0))
        {
          auto it = std::find(target_runlist.begin(), target_runlist.end(), fRunNumber);
          if (it == target_runlist.end()) continue;
        }

        fillV0Hist();
        }
    }
}

void TPCPIDBBFIT::SliceFitting() {
  ///TPC-TOF selection, +Ve tracks:
  hNormdEdxVsMomDataPion->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataPion, 0.6, 1.4, "TPCPiondEdxSlices.pdf",25,"TPCTOF_#pi^{+}");
  hMeandEdxVsMomDataPion  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataPionTPCTOFPos_1");
  hSigmadEdxVsMomDataPion = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataPionTPCTOFPos_2");
  hNormdEdxVsMomDataKaon->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataKaon, 0.6, 1.4, "KaondEdxSlices.pdf",25,"TPCTOF_K^{+}");
  hMeandEdxVsMomDataKaon  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataKaonTPCTOFPos_1");
  hSigmadEdxVsMomDataKaon = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataKaonTPCTOFPos_2");
  hNormdEdxVsMomDataProt->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataProt, 0.6, 1.4, "TPCProtdEdxSlices.pdf",25,"TPCTOF_p");
  hMeandEdxVsMomDataProt  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataProtTPCTOFPos_1");
  hSigmadEdxVsMomDataProt = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataProtTPCTOFPos_2");
  //TPC-TOF selection, -Ve tracks:
  hNormdEdxVsMomDataPionNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataPionNeg, 0.6, 1.4, "TPCPionNegdEdxSlices.pdf",25,"TPCTOF_#pi^{-}");
  hMeandEdxVsMomDataPionNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataPionTPCTOFNeg_1");
  hSigmadEdxVsMomDataPionNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataPionTPCTOFNeg_2");
  hNormdEdxVsMomDataKaonNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataKaonNeg, 0.6, 1.4, "KaonNegdEdxSlices.pdf",25,"TPCTOF_K^{-}");
  hMeandEdxVsMomDataKaonNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataKaonTPCTOFNeg_1");
  hSigmadEdxVsMomDataKaonNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataKaonTPCTOFNeg_2");
  hNormdEdxVsMomDataProtNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataProtNeg, 0.6, 1.4, "TPCProtNegdEdxSlices.pdf",25,"TPCTOF_#bar{p}");
  hMeandEdxVsMomDataProtNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataProtTPCTOFNeg_1");
  hSigmadEdxVsMomDataProtNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataProtTPCTOFNeg_2");
  ///V0-Selections, +Ve tracks:
  cout<< "elecplus fit begin \n" <<endl;
  hNormdEdxVsMomDataV0Elec->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0Elec, 0.6, 1.4, "V0ElecdEdxSlices.pdf",25,"V0_e^{+}");
  hMeandEdxVsMomDataV0Elec  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecPos_1");
  hSigmadEdxVsMomDataV0Elec = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecPos_2");
  cout<< "elecplus fit end \n" <<endl;
  hNormdEdxVsMomDataV0Pion->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0Pion, 0.6, 1.4, "V0PiondEdxSlices.pdf",25,"V0_#pi^{+}");
  hMeandEdxVsMomDataV0Pion  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0PionPos_1");
  hSigmadEdxVsMomDataV0Pion = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0PionPos_2");
  hNormdEdxVsMomDataV0Prot->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0Prot, 0.6, 1.4, "V0ProtdEdxSlices.pdf",25,"V0_p");
  hMeandEdxVsMomDataV0Prot  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ProtPos_1");
  hSigmadEdxVsMomDataV0Prot = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ProtPos_2");
  //V0-Selections, -Ve tracks:
  cout<< "elecminus fit begin \n" <<endl;
  hNormdEdxVsMomDataV0ElecNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0ElecNeg, 0.6, 1.4, "V0ElecNegdEdxSlices.pdf",25,"V0_e^{-}");
  hMeandEdxVsMomDataV0ElecNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecNeg_1");
  hSigmadEdxVsMomDataV0ElecNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecNeg_2");
  cout<< "elecminus fit end \n" <<endl;
  hNormdEdxVsMomDataV0PionNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0PionNeg, 0.6, 1.4, "V0PionNegdEdxSlices.pdf",25,"V0_#pi^{-}");
  hMeandEdxVsMomDataV0PionNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0PionNeg_1");
  hSigmadEdxVsMomDataV0PionNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0PionNeg_2");
  hNormdEdxVsMomDataV0ProtNeg->FitSlicesY();
  FitAndDrawSlicesY(hNormdEdxVsMomDataV0ProtNeg, 0.6, 1.4, "ProtNegdEdxSlices.pdf",25,"V0_#bar{p}");
  hMeandEdxVsMomDataV0ProtNeg  = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ProtNeg_1");
  hSigmadEdxVsMomDataV0ProtNeg = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ProtNeg_2");
  TF1 *doubleGaussian = new TF1("doubleGaussian", doublegauss,0,500,6);
  doubleGaussian->SetParLimits(1,0.9,0.96);
  doubleGaussian->SetParLimits(4,0.96,1);
  hNormdEdxVsMomDataV0Eleccopy = (TH2F*)hNormdEdxVsMomDataV0Elec->Clone("hNormdEdxvsMomDataV0ElecPoscopy");
  hNormdEdxVsMomDataV0ElecNegcopy = (TH2F*)hNormdEdxVsMomDataV0ElecNeg->Clone("hNormdEdxvsMomDataV0ElecNegcopy");
  // elerefitmean
  hNormdEdxVsMomDataV0Eleccopy->FitSlicesY(doubleGaussian,StartbinDgaussElec,EndbinDgaussElec,0);
  hMeandEdxVsMomDataV0ElecMod1 = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecPoscopy_1");
  hMeandEdxVsMomDataV0ElecMod2 = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecPoscopy_4");
  hNormdEdxVsMomDataV0ElecNegcopy->FitSlicesY(doubleGaussian,StartbinDgaussElec,EndbinDgaussElec,0);
  hMeandEdxVsMomDataV0ElecNegMod1 = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecNegcopy_1");
  hMeandEdxVsMomDataV0ElecNegMod2 = (TH1D*) gDirectory->Get("hNormdEdxvsMomDataV0ElecNegcopy_4");

}

void TPCPIDBBFIT::RemoveOutlierBands() {
/// Now with the V0 and tpc-tof Pin Cuts in Place, these maynot be needed.
  hNormdEdxVsMomDataPion->GetXaxis()->SetRangeUser(0.025,38);
  hNormdEdxVsMomDataV0Pion->GetXaxis()->SetRangeUser(0.025,38);
  hNormdEdxVsMomDataPionNeg->GetXaxis()->SetRangeUser(0.025,38);
  hNormdEdxVsMomDataV0PionNeg->GetXaxis()->SetRangeUser(0.025,38);
  hNormdEdxVsMomDataKaon->GetXaxis()->SetRangeUser(0.025,2.8);
  hNormdEdxVsMomDataKaonNeg->GetXaxis()->SetRangeUser(0.025,2.8);
  hNormdEdxVsMomDataProt->GetXaxis()->SetRangeUser(0.005,7.1);
  hNormdEdxVsMomDataProtNeg->GetXaxis()->SetRangeUser(0.005,7.1);
  hNormdEdxVsMomDataV0Elec->GetXaxis()->SetRangeUser(0.025,3800);
  hNormdEdxVsMomDataV0ElecNeg->GetXaxis()->SetRangeUser(0.025,3800);
}

void TPCPIDBBFIT::WriteHistograms() {
    ///Write histograms into root file for Jens.
  TFile *fout = new TFile(Form("file2DNormdEdxvsBG_%s_NormMIP.root",mDataSet.Data()),"RECREATE");
  fout->cd();
  mFuncBBvsBGReference->Write();
  hNormdEdxVsMomDataPion->Write();
  hNormdEdxVsMomDataKaon->Write();
  hNormdEdxVsMomDataProt->Write();
  hNormdEdxVsMomDataPionNeg->Write();
  hNormdEdxVsMomDataKaonNeg->Write();
  hNormdEdxVsMomDataProtNeg->Write();
  hNormdEdxVsMomDataV0Elec->Write();
  hNormdEdxVsMomDataV0Pion->Write();
  hNormdEdxVsMomDataV0Prot->Write();
  hNormdEdxVsMomDataV0ElecNeg->Write();
  hNormdEdxVsMomDataV0PionNeg->Write();
  hNormdEdxVsMomDataV0ProtNeg->Write();
}

void TPCPIDBBFIT::PlotReNormGraphWithReference(TGraphErrors* g1, TH1* hInput, TF1* funcBB, const char* outPdfName, const char* particleName) {
  if (!g1 || !hInput || !funcBB) {
    std::cerr << "Error: Null pointer passed to function!" << std::endl;
    return;
  }

  TCanvas* c = new TCanvas("c", "ReNorm Check", 800, 600);
  c->cd();
  c->SetLogx();
  //c->SetLogy();

  g1->SetTitle("Re-normalized dE/dx vs #beta#gamma;#beta#gamma;dE/dx");
  g1->SetMarkerStyle(20);
  g1->SetMarkerColor(kBlue);
  g1->SetLineColor(kBlue);

  hInput->SetMarkerStyle(24);
  hInput->SetMarkerColor(kGray+2);
  hInput->SetLineColor(kGray+2);
  funcBB->SetLineColor(kRed);
  funcBB->SetLineWidth(2);

  g1->Draw("AP");
  hInput->Draw("same E1");
  funcBB->Draw("same");

  TLegend* leg = new TLegend(0.15, 0.75, 0.5, 0.88);
  leg->AddEntry(g1, "Re-normalized Points", "lep");
  leg->AddEntry(hInput, "Original Histogram", "lep");
  leg->AddEntry(funcBB, "BB Reference", "l");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();
  latex.SetTextSize(0.05);
  latex.DrawLatex(0.55, 0.40, Form("%s", particleName));

  TString saving_path = Form("./figurePlots/%s/BBfit/",mDataSet.Data());
  saving_path = create_folder(saving_path);
  c->SaveAs(Form("%s%s",saving_path.Data(),outPdfName));
  std::cout << "Saved to: " << outPdfName << std::endl;
}

void TPCPIDBBFIT::Renormalize() {
  graphdEdxMeanVsBG = new TGraphErrors();    /// All particles in one TGraph
  int ig = 0; // index for number of points in the graph. it starts with 0.

  ///Renormalize to get actual dEdx and then fill the graph:
  //V0 Particles:
  fillMyGraphReNormElec(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod2,   mFuncBBvsBGReference, 2E2, 2E4, ig, StartbinDgaussElec, EndbinDgaussElec);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Elec, mFuncBBvsBGReference, "V0ElecGraphdEdxMeanVsBG.pdf","V0Elec");
  fillMyGraphReNormElec(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0ElecNeg, hMeandEdxVsMomDataV0ElecNegMod2, mFuncBBvsBGReference, 2E2, 2E4, ig, StartbinDgaussElec, EndbinDgaussElec);
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Pion,   mFuncBBvsBGReference, 1.4, 15.0,ig);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Pion, mFuncBBvsBGReference, "V0PionGraphdEdxMeanVsBG.pdf","V0Pion");
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0PionNeg,mFuncBBvsBGReference, 1.4, 15.0,ig);
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Prot,   mFuncBBvsBGReference, 0.10, 2.0, ig);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0Prot, mFuncBBvsBGReference, "V0ProtGraphdEdxMeanVsBG.pdf","V0Prot");
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataV0ProtNeg,mFuncBBvsBGReference, 0.10, 2.0, ig);
  ///TPC-TOF Particles:
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataKaon,   mFuncBBvsBGReference, 0.40, 2.00, ig);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataKaon, mFuncBBvsBGReference, "KaonGraphdEdxMeanVsBG.pdf","Kaon");
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataKaonNeg,mFuncBBvsBGReference, 0.40, 2.00, ig);
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataPion,   mFuncBBvsBGReference, 1.4, 15.0,  ig);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataPion, mFuncBBvsBGReference, "PionGraphdEdxMeanVsBG.pdf","Pion");
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataPionNeg,mFuncBBvsBGReference, 1.4, 15.0, ig);
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataProt,   mFuncBBvsBGReference, 0.10, 2.0, ig);
  PlotReNormGraphWithReference(graphdEdxMeanVsBG, hMeandEdxVsMomDataProt, mFuncBBvsBGReference, "ProtGraphdEdxMeanVsBG.pdf","Prot");
  fillMyGraphReNorm(graphdEdxMeanVsBG, hMeandEdxVsMomDataProtNeg,mFuncBBvsBGReference, 0.10, 2.0, ig);
}

void TPCPIDBBFIT::FancyRenormalize() {
  ////---- Following graphs Are only for fancy figure (i.e., separate Graph for each species). ------
  ///V0 Particles:
  graphdEdxMeanVsBGV0PionPos = new TGraphErrors();
  graphdEdxMeanVsBGV0ElecPos = new TGraphErrors();
  graphdEdxMeanVsBGV0ProtPos = new TGraphErrors();
  graphdEdxMeanVsBGV0PionNeg = new TGraphErrors();
  graphdEdxMeanVsBGV0ElecNeg = new TGraphErrors();
  graphdEdxMeanVsBGV0ProtNeg = new TGraphErrors();
  Int_t iV0elp=0,iV0eln=0,iV0pip=0,iV0pin=0,iV0prp=0,iV0prn=0;
  fillMyGraphReNormElec(graphdEdxMeanVsBGV0ElecPos, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod2,   mFuncBBvsBGReference, 2E2, 2E4, iV0elp, StartbinDgaussElec, EndbinDgaussElec);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0ElecPos, hMeandEdxVsMomDataV0Elec, mFuncBBvsBGReference, "V0ElecPosGraphdEdxMeanVsBG.pdf","V0ElecPos");
  fillMyGraphReNormElec(graphdEdxMeanVsBGV0ElecNeg, hMeandEdxVsMomDataV0ElecNeg, hMeandEdxVsMomDataV0ElecNegMod2, mFuncBBvsBGReference, 2E2, 2E4, iV0eln, StartbinDgaussElec, EndbinDgaussElec);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0ElecNeg, hMeandEdxVsMomDataV0ElecNeg, mFuncBBvsBGReference, "V0ElecNegGraphdEdxMeanVsBG.pdf","V0ElecNeg");

  fillMyGraphReNorm(graphdEdxMeanVsBGV0PionPos, hMeandEdxVsMomDataV0Pion,   hSigmadEdxVsMomDataV0Pion,   mFuncBBvsBGReference, 1.4, 15.0, iV0pip);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0PionPos, hMeandEdxVsMomDataV0Pion, mFuncBBvsBGReference, "V0PionPosGraphdEdxMeanVsBG.pdf","V0PionPos");
  fillMyGraphReNorm(graphdEdxMeanVsBGV0PionNeg, hMeandEdxVsMomDataV0PionNeg,hSigmadEdxVsMomDataV0PionNeg,mFuncBBvsBGReference, 1.4, 15.0, iV0pin);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0PionNeg, hMeandEdxVsMomDataV0PionNeg, mFuncBBvsBGReference, "V0PionNegGraphdEdxMeanVsBG.pdf","V0PionNeg");

  fillMyGraphReNorm(graphdEdxMeanVsBGV0ProtPos, hMeandEdxVsMomDataV0Prot,   hSigmadEdxVsMomDataV0Prot,   mFuncBBvsBGReference, 0.10, 2.0, iV0prp);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0ProtPos, hMeandEdxVsMomDataV0Prot, mFuncBBvsBGReference, "V0ProtPosGraphdEdxMeanVsBG.pdf","V0ProtPos");
  fillMyGraphReNorm(graphdEdxMeanVsBGV0ProtNeg, hMeandEdxVsMomDataV0ProtNeg,hSigmadEdxVsMomDataV0ProtNeg,mFuncBBvsBGReference, 0.10, 2.0, iV0prn);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGV0ProtNeg, hMeandEdxVsMomDataV0ProtNeg, mFuncBBvsBGReference, "V0ProtNegGraphdEdxMeanVsBG.pdf","V0ProtNeg");

  //tpc-tof particles:
  graphdEdxMeanVsBGPionPos = new TGraphErrors();
  graphdEdxMeanVsBGKaonPos = new TGraphErrors();
  graphdEdxMeanVsBGProtPos = new TGraphErrors();
  graphdEdxMeanVsBGPionNeg = new TGraphErrors();
  graphdEdxMeanVsBGKaonNeg = new TGraphErrors();
  graphdEdxMeanVsBGProtNeg = new TGraphErrors();
  Int_t iTPCpip=0,iTPCpin=0,iTPCKap=0,iTPCKan=0,iTPCprp=0,iTPCprn=0;
  fillMyGraphReNorm(graphdEdxMeanVsBGPionPos, hMeandEdxVsMomDataPion,   hSigmadEdxVsMomDataPion,   mFuncBBvsBGReference, 1.4,  15.0, iTPCpip);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGPionPos, hMeandEdxVsMomDataPion, mFuncBBvsBGReference, "PionPosGraphdEdxMeanVsBG.pdf","PionPos");
  fillMyGraphReNorm(graphdEdxMeanVsBGPionNeg, hMeandEdxVsMomDataPionNeg,hSigmadEdxVsMomDataPionNeg,mFuncBBvsBGReference, 1.4,  15.0, iTPCpin);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGPionNeg, hMeandEdxVsMomDataPionNeg, mFuncBBvsBGReference, "PionNegGraphdEdxMeanVsBG.pdf","PionNeg");

  fillMyGraphReNorm(graphdEdxMeanVsBGKaonPos, hMeandEdxVsMomDataKaon,   hSigmadEdxVsMomDataKaon,   mFuncBBvsBGReference, 0.40,  2.0, iTPCKap);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGKaonPos, hMeandEdxVsMomDataKaon, mFuncBBvsBGReference, "KaonPosGraphdEdxMeanVsBG.pdf","KaonPos");
  fillMyGraphReNorm(graphdEdxMeanVsBGKaonNeg, hMeandEdxVsMomDataKaonNeg,hSigmadEdxVsMomDataKaonNeg,mFuncBBvsBGReference, 0.40,  2.0, iTPCKan);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGKaonNeg, hMeandEdxVsMomDataKaonNeg, mFuncBBvsBGReference, "KaonNegGraphdEdxMeanVsBG.pdf","KaonNeg");

  fillMyGraphReNorm(graphdEdxMeanVsBGProtPos, hMeandEdxVsMomDataProt,   hSigmadEdxVsMomDataProt,   mFuncBBvsBGReference, 0.10,  2.0, iTPCprp);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGProtPos, hMeandEdxVsMomDataProt, mFuncBBvsBGReference, "ProtPosGraphdEdxMeanVsBG.pdf","ProtPos");
  fillMyGraphReNorm(graphdEdxMeanVsBGProtNeg, hMeandEdxVsMomDataProtNeg,hSigmadEdxVsMomDataProtNeg,mFuncBBvsBGReference, 0.10,  2.0, iTPCprn);
  PlotReNormGraphWithReference(graphdEdxMeanVsBGProtNeg, hMeandEdxVsMomDataProtNeg, mFuncBBvsBGReference, "ProtNegGraphdEdxMeanVsBG.pdf","ProtNge");
}

void TPCPIDBBFIT::BBfitandDraw() {
  ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(60000);
  TH1F *hEmpty = new TH1F("hEmpty","",5000,0.08,2E4);

//// THis is the Canvas which shows actual graph that is fitted.
  TCanvas *Canvas = GetCanvas("cFitTGraph",mXpos,mYpos,600,460,0,0,0.02,0.16,0.12,0.01); // topMgn, botMgn, leftMgn, rightMgn
  Canvas->cd();
  Canvas->SetTicks();
  Canvas->SetLogx();
  Canvas->SetLogy();
  Canvas->SetGridy();
  //hEmpty->SetTitle("");
  SetTitleTH1(hEmpty,"#LT#it{dE/dx}#GT (Normalized)",0.06,0.95,"#beta#gamma",0.065,1.18);
  SetAxisTH1(hEmpty,21,1.2E4,0.21,2.4E4,0.06,0.06);
  hEmpty->Draw("");
  SetMarkerTH1(graphdEdxMeanVsBG,"",24,0.7,2,2);
  graphdEdxMeanVsBG->Draw("PSAME");
  graphdEdxMeanVsBG->Fit("funcBBvsBGThisPass","MREX0","I",0.008,2.1E4);
  //// <====== HERE IS THE FITTING DONE ======

  //mFuncBBvsBGThisPass->SetLineColor(kGreen+2);
  mFuncBBvsBGThisPass->SetLineColor(2);
  double fchi2,fndf;
  fchi2 = mFuncBBvsBGThisPass->GetChisquare();
  fndf  = mFuncBBvsBGThisPass->GetNDF();

  mLegend = new TLegend(0.5,0.70,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.045);
  mLegend->AddEntry(graphdEdxMeanVsBG,Form("%s",mDataSet.Data()),"");
  mLegend->AddEntry(graphdEdxMeanVsBG,"V0-daut: e^{#pm}, #pi^{#pm}, p#bar{p}","P");
  mLegend->AddEntry(graphdEdxMeanVsBG,"TPC-TOF: #pi^{#pm}, K^{#pm}, p#bar{p}","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass,"BB Fit (Norm.Slice)","L");
  mLegend->AddEntry(mFuncBBvsBGThisPass,Form("Runs: %s",mRunFill.Data()),"");
  mLegend->Draw();
  drawMyTextNDC(0.65, 0.455,0.04,Form("#chi^{2}/NDF: %3.1f / %3.0f",fchi2,fndf));

  if(mPrint)
  {
    TString saving_path = Form("./figurePlots/%s/BBfit/",mDataSet.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("RealGraphFitdEdxvsBG%s.pdf",mDataSet.Data());
    Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }

//// THis following Canvas is for the Fancy figure with different species in different color:
  mXpos+=150;
  TCanvas *Canvas2 = GetCanvas("cFitTGraphDiff",mXpos,mYpos,600,460,0,0,0.02,0.16,0.12,0.01); // topMgn, botMgn, leftMgn, rightMgn
  Canvas2->cd();
  Canvas2->SetTicks();
  Canvas2->SetLogx();
  Canvas2->SetLogy();
  Canvas2->SetGridy();
  hEmpty->Draw("");
  ///Only V0 selections:
  SetMarkerTH1(graphdEdxMeanVsBGV0ElecPos,"",30,0.95,1,1);
  graphdEdxMeanVsBGV0ElecPos->Draw("PSAMEX");
  SetMarkerTH1(graphdEdxMeanVsBGV0ElecNeg,"",30,0.8,kYellow-1,kYellow-1);
  graphdEdxMeanVsBGV0ElecNeg->Draw("PSAMEX");
  ///V0 and TPC-TOF selections:
  SetMarkerTH1(graphdEdxMeanVsBGPionPos,"",24,0.75,kBlue+1,kBlue+1);
  graphdEdxMeanVsBGPionPos->Draw("PSAMEX");
  SetMarkerTH1(graphdEdxMeanVsBGPionNeg,"",24,0.6,kBlue-7,kBlue-7);
  graphdEdxMeanVsBGPionNeg->Draw("PSAMEX");
  SetMarkerTH1(graphdEdxMeanVsBGProtPos,"",25,0.65,kGreen+4,kGreen+4);
  graphdEdxMeanVsBGProtPos->Draw("PSAMEX");
  SetMarkerTH1(graphdEdxMeanVsBGProtNeg,"",25,0.5,kGreen-2,kGreen-2);
  graphdEdxMeanVsBGProtNeg->Draw("PSAMEX");
  ///Only TPC-TOF selections:
  SetMarkerTH1(graphdEdxMeanVsBGKaonPos,"",26,0.85,kMagenta+2,kMagenta+2);
  graphdEdxMeanVsBGKaonPos->Draw("PSAMEX");
  SetMarkerTH1(graphdEdxMeanVsBGKaonNeg,"",26,0.7,kMagenta-7,kMagenta-7);
  graphdEdxMeanVsBGKaonNeg->Draw("PSAMEX");

  ///Draw the BB fuction
  /*mFuncBBvsBGThisPass->Draw("LSAME");
  mLegend = new TLegend(0.57,0.655,0.96,0.93);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.036);
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg,"","");
  //mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg,"","");
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg," Electron(V0)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGPionNeg," Pion(V0,TPC-TOF)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGProtNeg," Proton(V0,TPC-TOF)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGKaonNeg," Kaon(TPC-TOF)","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass," BB Fit","");
  mLegend->Draw();
  mLegend = new TLegend(0.63,0.655,0.91,0.93);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.036);
  //mLegend->SetHeader("  #sqrt{s} = 13.6 TeV   ");
  //mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg,"","");
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecPos," pp#sqrt{s} = 13.6 TeV","");
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecPos," Electron(V0)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGPionPos," Pion(V0,TPC-TOF)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGProtPos," Proton(V0,TPC-TOF)","P");
  mLegend->AddEntry(graphdEdxMeanVsBGKaonPos," Kaon(TPC-TOF)","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass," BB Fit","L");
  mLegend->Draw();
  drawMyTextNDC(0.60,0.89,0.0345,"-ve   +ve");
  drawMyTextNDC(0.65, 0.39,0.04,Form("#chi^{2}/NDF: %3.1f / %3.0f",fchi2,fndf));
  //drawMyTextNDC(0.625, 0.680,0.04,Form("Runs: %s",mRunFill.Data()));*/

  mFuncBBvsBGThisPass->Draw("LSAME");
  mLegend = new TLegend(0.62,0.715,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.0425);
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg,"","");
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecNeg,"e V0-daut","P");
  mLegend->AddEntry(graphdEdxMeanVsBGPionNeg,"#pi V0,TPC-TOF","P");
  mLegend->AddEntry(graphdEdxMeanVsBGProtNeg,"p V0, TPC-TOF","P");
  mLegend->AddEntry(graphdEdxMeanVsBGKaonNeg,"K TPC-TOF","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass,"BB Fit","");
  mLegend->Draw();
  mLegend = new TLegend(0.68,0.715,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.0425);
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecPos,Form("%s",mDataSet.Data()),"");
  mLegend->AddEntry(graphdEdxMeanVsBGV0ElecPos,"e V0-daut","P");
  mLegend->AddEntry(graphdEdxMeanVsBGPionPos,"#pi V0,TPC-TOF","P");
  mLegend->AddEntry(graphdEdxMeanVsBGProtPos,"p V0, TPC-TOF","P");
  mLegend->AddEntry(graphdEdxMeanVsBGKaonPos,"K TPC-TOF","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass,"BB Fit(Norm.Slice)","L");
  mLegend->Draw();

  drawMyTextNDC(0.642,0.91,0.0345,"-ve   +ve");
  drawMyTextNDC(0.65, 0.45,0.04,Form("#chi^{2}/NDF: %3.1f / %3.0f",fchi2,fndf));
  drawMyTextNDC(0.625, 0.680,0.04,Form("Runs: %s",mRunFill.Data()));

  if(mPrint)
  {
    TString saving_path = Form("./figurePlots/%s/BBfit/",mDataSet.Data());
    saving_path = create_folder(saving_path);
    TString saving_name = Form("GraphFitdEdxvsBG%s.pdf",mDataSet.Data());
    Canvas2->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
  }
}

void TPCPIDBBFIT::AllRatioInOnePlot() {
  std::vector<TH1D*> hists = {
    hMeandEdxVsMomDataPion,
    hMeandEdxVsMomDataKaon,
    hMeandEdxVsMomDataProt,
    hMeandEdxVsMomDataPionNeg,
    hMeandEdxVsMomDataKaonNeg,
    hMeandEdxVsMomDataProtNeg,
    hMeandEdxVsMomDataV0Elec,
    hMeandEdxVsMomDataV0Pion,
    hMeandEdxVsMomDataV0Prot,
    hMeandEdxVsMomDataV0ElecNeg,
    hMeandEdxVsMomDataV0PionNeg,
    hMeandEdxVsMomDataV0ProtNeg
  };
  std::vector<std::string> names = {
    "Pion", "Kaon", "Prot",
    "PionNeg", "KaonNeg", "ProtNeg",
    "V0Elec", "V0Pion", "V0Prot",
    "V0ElecNeg", "V0PionNeg", "V0ProtNeg"
  };
  std::vector<TH1D*> ratiosDefault;
  std::vector<TH1D*> ratiosNewFit;

  TH1F *hEmpty2 = new TH1F("hEmpty2","",5000,0.08,2E4);
  TCanvas *Canvas = GetCanvas(Form("CdEdxBG"),mXpos,mYpos,mCansizeX,mCansizeY,0,0,0.02,0.02,0.14,0.01);
  Canvas->cd();
  TPad *padTop = GetPad(Form("padTop"), 0.0, 0.401, 1.0, 1.0, 0.02, 0.0, 0.14, 0.01);
  padTop->Draw();
  padTop->cd();
  padTop->SetTicks();
  padTop->SetLogx();
  padTop->SetLogy();
  padTop->SetLogz();
  padTop->SetGridy();
  SetTitleTH1(hEmpty2,"#LT dE/dx #GT (Normalized)",0.06,0.95,"#beta#gamma",0.065,1.18);
  SetAxisTH1(hEmpty2,21,1.2E4,0.21,2.4E4,0.06,0.06);
  hEmpty2->Draw("");
  SetMarkerTH1(graphdEdxMeanVsBG,"",24,0.7,2,2);
  graphdEdxMeanVsBG->Draw("PSAME");
  mFuncBBvsBGThisPass->Draw("LSAME");
  mFuncBBvsBGThisPass->SetLineColor(kBlue);
  double fchi2,fndf;
  fchi2 = mFuncBBvsBGThisPass->GetChisquare();
  fndf  = mFuncBBvsBGThisPass->GetNDF();

  mLegend = new TLegend(0.5,0.70,0.95,0.95);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.045);
  mLegend->AddEntry(graphdEdxMeanVsBG,Form("%s",mDataSet.Data()),"");
  mLegend->AddEntry(graphdEdxMeanVsBG,"V0-daut: e^{#pm}, #pi^{#pm}, p#bar{p}","P");
  mLegend->AddEntry(graphdEdxMeanVsBG,"TPC-TOF: #pi^{#pm}, K^{#pm}, p#bar{p}","P");
  mLegend->AddEntry(mFuncBBvsBGThisPass,"BB Fit (Norm.Slice)","L");
  mLegend->AddEntry(mFuncBBvsBGThisPass,Form("Runs: %s",mRunFill.Data()),"");
  mLegend->Draw();
  drawMyTextNDC(0.65, 0.455,0.04,Form("#chi^{2}/NDF: %3.1f / %3.0f",fchi2,fndf));

  Canvas->Update();
  Canvas->cd();
  DrawBottPad("TotalRatio");
  for (size_t i = 0; i < hists.size(); ++i) {
    TH1D* h = hists[i];
    const std::string& name = names[i];

    TH1D* hRatioDef = (TH1D*)h->Clone(("hdEdxMeanRatio" + name + "_Default").c_str());
    hRatioDef->Divide(mFuncBBvsBGDefault, 1.0);
    ratiosDefault.push_back(hRatioDef);

    TH1D* hRatioNew = (TH1D*)h->Clone(("hdEdxMeanRatio" + name + "_NewFit").c_str());
    hRatioNew->Divide(mFuncBBvsBGThisPass, 1.0);
    ratiosNewFit.push_back(hRatioNew);
  }
  bool firstDraw = true;
  for (size_t i = 0; i < names.size(); ++i) {
      SetMarkerTH1(ratiosDefault[i], "", 2, 0.8, kBlue+1, kBlue+1);  // set marker style
      SetMarkerTH1(ratiosNewFit[i], "", 24, 0.75, kRed+2, kRed+2);

      if (firstDraw) {
          ratiosDefault[i]->GetYaxis()->SetNdivisions(507);
          ratiosDefault[i]->GetYaxis()->SetRangeUser(0.8614,1.1525);
          ratiosDefault[i]->GetXaxis()->SetRangeUser(0.10,2E4);
          ratiosDefault[i]->SetTitle("All Particle Ratios to BB");
          ratiosDefault[i]->GetXaxis()->SetTitle("#beta#gamma");
          ratiosDefault[i]->GetYaxis()->SetTitle("Data / BB");
          ratiosDefault[i]->Draw("P");
          firstDraw = false;
      } else {
          ratiosDefault[i]->Draw("P SAME");
      }
      ratiosNewFit[i]->Draw("P SAME");
  }
  mLegend = new TLegend(0.35,0.25,0.575,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(ratiosNewFit[1],"NewFit","P");
  mLegend->Draw();
  mLegend = new TLegend(0.595,0.25,0.75,0.40);
  SetLegendTrilogy(mLegend);
  mLegend->SetTextSize(0.056);
  mLegend->AddEntry(ratiosDefault[1],"Deft","P");
  mLegend->Draw();

  TString saving_path = Form("./figurePlots/%s/BBfit/",mDataSet.Data());
  saving_path = create_folder(saving_path);
  TString saving_name = Form("RatioGraphFitdEdxvsBG%s.pdf",mDataSet.Data());
  Canvas->SaveAs(Form("%s%s",saving_path.Data(),saving_name.Data()));
}

void TPCPIDBBFIT::GetScoreandRatio() {
  Double_t ScorePion[2] = {0,};
  Double_t ScoreKaon[2] = {0,};
  Double_t ScoreProt[2] = {0,};
  Double_t ScoreElecV0[2] = {0,};
  Double_t ScorePionV0[2] = {0,};
  Double_t ScoreProtV0[2] = {0,};

  ///Ratios with TPC-TOF:
  RenormHistogram(hMeandEdxVsMomDataPion, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataPionNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataKaon, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataKaonNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataProt, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataProtNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0Pion, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0PionNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0Prot, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ProtNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0Elec, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ElecNeg, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ElecMod1, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ElecMod2, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ElecNegMod1, mFuncBBvsBGReference);
  RenormHistogram(hMeandEdxVsMomDataV0ElecNegMod2, mFuncBBvsBGReference);

  //AllRatioInOnePlot();

  //plotPID2D(hdEdxVsMomDataPion, hMeandEdxVsMomDataPion, hMeandEdxVsMomDataPionNeg, "TPCToF_Pions", 0.140, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass,ScorePion, 22,240,mPrint); // this function shows only tpc-tof particles canvas.
  //plotPID2D(hdEdxVsMomDataProt, hMeandEdxVsMomDataProt, hMeandEdxVsMomDataProtNeg, "TPCToF_ppbar", 0.938, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreProt,22,4.8E3,mPrint); // this function shows only tpc-tof particles in canvas.
  /*mXpos+=150;
  plotPID2DMerged(hdEdxDataPionPosMerged, hMeandEdxVsMomDataPion, hMeandEdxVsMomDataPionNeg, hMeandEdxVsMomDataV0Pion, hMeandEdxVsMomDataV0PionNeg, "Pion", 0.140, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass,ScorePion, 22,240,mPrint); // this function shows merged tpc-tof and V0 in canvas.
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataKaon, hMeandEdxVsMomDataKaon, hMeandEdxVsMomDataKaonNeg, "Kaon(TPC-TOF)", 0.495, 24,  EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreKaon, 22,2.4E3,mPrint);
  mXpos+=150;
  plotPID2DMerged(hdEdxDataProtPosMerged, hMeandEdxVsMomDataProt, hMeandEdxVsMomDataProtNeg, hMeandEdxVsMomDataV0Prot, hMeandEdxVsMomDataV0ProtNeg, "Proton", 0.938, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreProt,22,4.8E3,mPrint); // this function shows merged tpc-tof and V0 in canvas.
  mXpos+=150;
  plotPID2DElec(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod1, hMeandEdxVsMomDataV0ElecMod2, hMeandEdxVsMomDataV0ElecNeg, hMeandEdxVsMomDataV0ElecNegMod2, "V0_elecCompare", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecNeg, "Electron(V0)", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);
  TH1D* hMeandEdxVsMomDataV0ElecMod2copy = (TH1D*)hMeandEdxVsMomDataV0ElecMod2->Clone("hMeandEdxvsMomDataV0ElecMod2copy");
  TH1D* hMeandEdxVsMomDataV0ElecNegMod2copy = (TH1D*)hMeandEdxVsMomDataV0ElecNegMod2->Clone("hMeandEdxvsMomDataV0ElecNegMod2copy");
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod2copy, hMeandEdxVsMomDataV0ElecNegMod2copy, "V0_elecMod", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);*/

  mXpos+=150;
  plotPID2DMerged(hdEdxDataPionPosMerged, hMeandEdxVsMomDataPion, hMeandEdxVsMomDataPionNeg, hMeandEdxVsMomDataV0Pion, hMeandEdxVsMomDataV0PionNeg, "All_Pions", 0.140, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass,ScorePion, 22,240,mPrint); // this function shows merged tpc-tof and V0 in canvas.
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataKaon, hMeandEdxVsMomDataKaon, hMeandEdxVsMomDataKaonNeg, "TPCToF_Kaons", 0.495, 24,  EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreKaon, 22,2.4E3,mPrint);
  mXpos+=150;
  plotPID2DMerged(hdEdxDataProtPosMerged, hMeandEdxVsMomDataProt, hMeandEdxVsMomDataProtNeg, hMeandEdxVsMomDataV0Prot, hMeandEdxVsMomDataV0ProtNeg, "All_ppbar", 0.938, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreProt,22,4.8E3,mPrint); // this function shows merged tpc-tof and V0 in canvas.
  mXpos+=150;
  plotPID2DElec(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod1, hMeandEdxVsMomDataV0ElecMod2, hMeandEdxVsMomDataV0ElecNeg, hMeandEdxVsMomDataV0ElecNegMod2, "V0_elecCompare", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecNeg, "V0_elecOrigin", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);
  TH1D* hMeandEdxVsMomDataV0ElecMod2copy = (TH1D*)hMeandEdxVsMomDataV0ElecMod2->Clone("hMeandEdxvsMomDataV0ElecMod2copy");
  TH1D* hMeandEdxVsMomDataV0ElecNegMod2copy = (TH1D*)hMeandEdxVsMomDataV0ElecNegMod2->Clone("hMeandEdxvsMomDataV0ElecNegMod2copy");
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Elec, hMeandEdxVsMomDataV0ElecMod2copy, hMeandEdxVsMomDataV0ElecNegMod2copy, "V0_elecMod", 0.000511, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreElecV0, 34,240,mPrint);

  /// We do not need to plot the V0 Pion and V0 protons separately,
  // As we have already plotted them above, along with tpc-tof.
  /*
  /// Now Ratios with V0:
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Pion, hMeandEdxVsMomDataV0Pion, hMeandEdxVsMomDataV0PionNeg, "V0_Pions", 0.140, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScorePionV0, 22,240,mPrint);
  mXpos+=150;
  plotPID2D(hdEdxVsMomDataV0Prot, hMeandEdxVsMomDataV0Prot, hMeandEdxVsMomDataV0ProtNeg, "V0_ppbar", 0.938, 24, EColor::kRed, mDataSet,mFuncBBvsBGDefault,mFuncBBvsBGThisPass, ScoreProtV0, 22,4.2E3,mPrint);
  */
  Double_t sumScoreTGF = sqrt(ScorePion[0]*ScorePion[0] + ScoreKaon[0]*ScoreKaon[0] + ScoreProt[0]*ScoreProt[0] +
            ScoreElecV0[0]*ScoreElecV0[0] + ScorePionV0[0]*ScorePionV0[0] + ScoreProtV0[0]*ScoreProtV0[0]);
  Double_t sumScoreHPO = sqrt(ScorePion[1]*ScorePion[1] + ScoreKaon[1]*ScoreKaon[1] + ScoreProt[1]*ScoreProt[1] +
            ScoreElecV0[1]*ScoreElecV0[1] + ScorePionV0[1]*ScorePionV0[1] + ScoreProtV0[1]*ScoreProtV0[1]);
  cout<<" Total Score (All Species) from new BB (TGraph) Fit: "<<sumScoreTGF<<","<<endl;
  cout<<" Total Score (All Species) from Default Old BB par: "<<sumScoreHPO<<" (period)."<<endl;
}

void TPCPIDBBFIT::GetParamTXT() {
  Double_t params[6] = {0,};
  mFuncBBvsBGThisPass->GetParameters(params);
  TString saving_path = "outputFits/";
  saving_path = create_folder(saving_path);
  std::ofstream outTxt(Form("outputFits/BBparameters_%s.txt",mDataSet.Data()));
  cout<<" BB parameters: ";
  for(int i=0;i<5;i++){
    cout<<params[i];
    outTxt<<params[i];
    if(i<4){
      cout<<", ";
      outTxt<<" ";
    }
  }
  cout<<"\n";
  outTxt<<"\n";
  outTxt.close();
}

void TPCPIDBBFIT::PrintRunAndEnding() {
  std::set<int> run_set(target_runlist.begin(), target_runlist.end());
  std::vector skiped_runs_list(mSkippedRuns.begin(),mSkippedRuns.end());
  std::vector accepted_runs_list(mAcceptedRuns.begin(),mAcceptedRuns.end());
  if(skiped_runs_list.size() == 0) {
    cout<< "============Notice! there is no run skiped==============="<<endl;
  } else {
    cout<<"========Notice! skip runs:";
    for(Int_t i=0; i<skiped_runs_list.size(); i++)
    {
      cout<< skiped_runs_list[i]<<", ";
    }
    cout<<"========"<<endl;
  }
  if(accepted_runs_list.size() == 0) {
    cout<< "============Notice! there is no run accepted============="<<endl;
  } else {
    cout<<"========Notice! accept runs:";
    for(Int_t i=0; i<accepted_runs_list.size(); i++)
    {
      cout<< accepted_runs_list[i]<<", ";
    }
    cout<<"========"<<endl;
    if(accepted_runs_list.size() == target_runlist.size()) {
      cout<<"================N0 run is missing!=========================" <<endl;
    } else {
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
  cout<< "================BBfit Process Finished=====================" <<endl;
}
