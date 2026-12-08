#ifndef HISTOGRAM_STYLE_H
#define HISTOGRAM_STYLE_H

#include <string>
#include <vector>
#include <stdexcept>
#include <iostream>
#include <map>
#include <memory>
#include <filesystem>
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TString.h"
#include "TFile.h"
#include "THashList.h"
#include "TObjString.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPaveText.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TF1.h"
using namespace std;

namespace HistogramStyle {

inline TCanvas* GetCanvas(TString title, int xpos, int ypos, int sizeX, int sizeY, Bool_t gridx, Bool_t gridy, float topMgn, float botMgn, float leftMgn, float rightMgn) {
    TCanvas* c1 = new TCanvas(title, title, xpos, ypos, sizeX, sizeY);
    c1->SetTopMargin(topMgn);
    c1->SetRightMargin(rightMgn);
    c1->SetLeftMargin(leftMgn);
    c1->SetBottomMargin(botMgn);
    if (gridx) c1->SetGridx();
    if (gridy) c1->SetGridy();
    return c1;
}

inline TString create_folder(const TString& path) {
    std::filesystem::path folder_path((std::string)path);

    if (!std::filesystem::exists(folder_path)) {
        std::filesystem::create_directories(folder_path);
    }

    return path;
}


inline TH1D* RescaleByMean(TH1D* h1) {
    if (!h1) {
        std::cerr << "Error: Input histogram is null." << std::endl;
        return nullptr;
    }

    Double_t val, mean, error;
    Int_t nBinX = h1->GetNbinsX();
    const char* name1 = h1->GetName();
    TH1D* hnew = (TH1D*) h1->Clone(Form("%s_new", name1));
    hnew->Reset();

    for (int i = 1; i <= nBinX; i++) {
        mean = h1->GetBinCenter(i);
        val  = h1->GetBinContent(i);
        error = h1->GetBinError(i);
        if (val == 0 && error == 0) continue;
        hnew->SetBinContent(i, val / mean);
        hnew->SetBinError(i, error / mean);
    }

    return hnew;
}

inline TPad *GetPad(TString name,float xpos1,float ypos1,float xpos2,float ypos2,float topMar,float botMar,float leftMar,float rightMar){
  TPad *tpad = new TPad(name,"",xpos1,ypos1,xpos2,ypos2);
  //tpad->Draw();
  //tpad->cd();
  tpad->SetFillColor(0);
  tpad->SetBorderMode(0);
  tpad->SetBorderSize(2);
  tpad->SetTicks(1,1);
  tpad->SetFrameBorderMode(0);
  tpad->SetFrameBorderMode(0);

  tpad->SetRightMargin(rightMar);
  tpad->SetTopMargin(topMar);
  tpad->SetLeftMargin(leftMar);
  tpad->SetBottomMargin(botMar);
  return tpad;
}

inline void SetLabelSize(TH1 *h1,float yLabelsize,float xLabelsize,float zLabelsize,float offset){
  h1->GetXaxis()->SetLabelFont(42);
  h1->GetXaxis()->SetLabelSize(xLabelsize);
  h1->GetYaxis()->SetLabelFont(42);
  h1->GetYaxis()->SetLabelSize(yLabelsize);
  h1->GetZaxis()->SetLabelFont(42);
  h1->GetZaxis()->SetLabelSize(zLabelsize);
  h1->GetZaxis()->SetLabelOffset(offset);
}

inline void SetMarkerTH1(TH1 *h1,TString hTitle,int markSyle,float markSize,int markColor,int lineColor){
  h1->SetTitle(hTitle);
  h1->SetMarkerStyle(markSyle);
  h1->SetMarkerSize(markSize);
  h1->SetMarkerColor(markColor);
  h1->SetLineColor(lineColor);
}

inline void SetAxisTH1(TH1 *h1,float yAxisLow,float yAxisHigh,float xAxisLow,float xAxisHigh,float yLabelsize,float xLabelsize){
  if(!((xAxisLow == 0) && (xAxisHigh == 0)))
  {
    h1->GetXaxis()->SetRangeUser(xAxisLow,xAxisHigh);
  }
  if(!((yAxisLow == 0) && (yAxisHigh == 0)))
  {
    h1->GetYaxis()->SetRangeUser(yAxisLow,yAxisHigh);
  }
  h1->GetXaxis()->SetLabelFont(42);
  h1->GetXaxis()->SetLabelSize(xLabelsize);
  h1->GetYaxis()->SetLabelFont(42);
  h1->GetYaxis()->SetLabelSize(yLabelsize);
}

inline void SetTitleTH1(TH1 *h1,TString yTitle,float yTileSize,float yOffset,TString xTitle,float xTileSize,float xOffset){
  h1->GetYaxis()->SetTitle(yTitle);
  h1->GetYaxis()->SetTitleSize(yTileSize);
  h1->GetYaxis()->SetTitleOffset(yOffset);
  h1->GetYaxis()->CenterTitle(true);
  h1->GetYaxis()->SetTitleFont(42);
  h1->GetXaxis()->SetTitle(xTitle);
  h1->GetXaxis()->SetTitleSize(xTileSize);
  h1->GetXaxis()->SetTitleOffset(xOffset);
  h1->GetXaxis()->CenterTitle(true);
  h1->GetXaxis()->SetTitleFont(42);
}

inline void SetMarkerTH1(TGraphErrors *h1,TString hTitle,int markSyle,float markSize,int markColor,int lineColor){
  h1->SetTitle(hTitle);
  h1->SetMarkerStyle(markSyle);
  h1->SetMarkerSize(markSize);
  h1->SetMarkerColor(markColor);
  h1->SetLineColor(lineColor);
}

inline void SetMarkerTH1(TH2 *h1,TString hTitle,int markSyle,float markSize,int markColor,int lineColor){
  h1->SetTitle(hTitle);
  h1->SetMarkerStyle(markSyle);
  h1->SetMarkerSize(markSize);
  h1->SetMarkerColor(markColor);
  h1->SetLineColor(lineColor);
}

inline void SetAxisTH1(TH2 *h1,float yAxisLow,float yAxisHigh,float xAxisLow,float xAxisHigh,float yLabelsize,float xLabelsize){
  h1->GetYaxis()->SetRangeUser(yAxisLow,yAxisHigh);
  h1->GetXaxis()->SetRangeUser(xAxisLow,xAxisHigh);
  h1->GetXaxis()->SetLabelFont(42);
  h1->GetXaxis()->SetLabelSize(xLabelsize);
  h1->GetYaxis()->SetLabelFont(42);
  h1->GetYaxis()->SetLabelSize(yLabelsize);
}

inline void SetAxisTH1(TH2 *h1,float yAxisLow,float yAxisHigh,float xAxisLow,float xAxisHigh,float yLabelsize,float xLabelsize,float zLabelsize,float zLabOffset){
  h1->GetYaxis()->SetRangeUser(yAxisLow,yAxisHigh);
  if(!((xAxisLow == 0) && (xAxisHigh == 0)))
  {
    h1->GetXaxis()->SetRangeUser(xAxisLow,xAxisHigh);
  }
  h1->GetXaxis()->SetLabelFont(42);
  h1->GetXaxis()->SetLabelSize(xLabelsize);
  h1->GetYaxis()->SetLabelFont(42);
  h1->GetYaxis()->SetLabelSize(yLabelsize);
  h1->GetZaxis()->SetLabelFont(42);
  h1->GetZaxis()->SetLabelSize(zLabelsize);
  h1->GetZaxis()->SetLabelOffset(zLabOffset);
}

inline void SetTitleTH1(TH2 *h1,TString yTitle,float yTileSize,float yOffset,TString xTitle,float xTileSize,float xOffset){
  h1->GetYaxis()->SetTitle(yTitle);
  h1->GetYaxis()->SetTitleSize(yTileSize);
  h1->GetYaxis()->SetTitleOffset(yOffset);
  h1->GetYaxis()->CenterTitle(true);
  h1->GetYaxis()->SetTitleFont(42);
  h1->GetXaxis()->SetTitle(xTitle);
  h1->GetXaxis()->SetTitleSize(xTileSize);
  h1->GetXaxis()->SetTitleOffset(xOffset);
  h1->GetXaxis()->CenterTitle(true);
  h1->GetXaxis()->SetTitleFont(42);
}

inline void drawBox(Float_t xstart,Float_t ystart,Float_t xstop,Float_t ystop, Int_t color, Int_t style){
  /// bottom edge:
  TLine *line1 = new TLine(xstart,ystart,xstop,ystart);
  line1->SetLineColor(color);
  line1->SetLineStyle(style);
  line1->Draw();
  /// top edge:
  TLine *line2 = new TLine(xstart,ystop,xstop,ystop);
  line2->SetLineColor(color);
  line2->SetLineStyle(style);
  line2->Draw();
  /// left edge:
  TLine *line3 = new TLine(xstart,ystart,xstart,ystop);
  line3->SetLineColor(color);
  line3->SetLineStyle(style);
  line3->Draw();
  /// right edge:
  TLine *line4 = new TLine(xstop,ystart,xstop,ystop);
  line4->SetLineColor(color);
  line4->SetLineStyle(style);
  line4->Draw();
}

inline Double_t thetaFromEta(Double_t eta){
  return 2.*TMath::ATan(TMath::Exp(-1.*eta));
}

inline void drawMyline(Float_t xstrt,Float_t ystrt,Float_t xend,Float_t yend,Int_t iStyle,Int_t iWidth,Int_t icol){
  TLine *line = new TLine(xstrt, ystrt, xend, yend);
  line->SetLineStyle(iStyle);
  line->SetLineWidth(iWidth);
  line->SetLineColor(icol);
  line->Draw();
}

inline void drawMyText(Float_t xPos, Float_t yPos, Float_t size, TString text){
  TLatex *tex = new TLatex(xPos,yPos,text.Data());
  tex->SetTextFont(42);
  tex->SetTextSize(size);
  tex->SetLineWidth(2);
  tex->Draw();
}

inline void drawMyTextNDC(Float_t xPos, Float_t yPos, Float_t size, TString text){
  TLatex *tex = new TLatex();
  tex->SetTextFont(42);
  tex->SetTextSize(size);
  tex->SetLineWidth(2);
  tex->DrawLatexNDC(xPos,yPos,text.Data());
}

inline void drawMyTextNDC(Float_t xPos, Float_t yPos, Float_t size, TString text,Color_t col){
  TLatex *tex = new TLatex();
  tex->SetTextFont(42);
  tex->SetTextSize(size);
  tex->SetLineWidth(2);
  tex->SetTextColor(col);
  tex->DrawLatexNDC(xPos,yPos,text.Data());
}

inline void RebinTH2(TH2* hist2d, TH2*& newHist2d, int newXbins, const double* newXbinEdges){
  int nYbins = hist2d->GetNbinsY();
  double yMin = hist2d->GetYaxis()->GetXmin();
  double yMax = hist2d->GetYaxis()->GetXmax();
  TString histname = Form("%s_rebinned", hist2d->GetName());
  newHist2d = new TH2F(histname, "Rebinned TH2 Histogram;X;Y;Z", newXbins, newXbinEdges, nYbins, yMin, yMax);
  for (int ix = 1; ix <= hist2d->GetNbinsX(); ++ix) {
      double x = hist2d->GetXaxis()->GetBinCenter(ix);
      for (int iy = 1; iy <= hist2d->GetNbinsY(); ++iy) {
          double content = hist2d->GetBinContent(ix, iy);
          double error = hist2d->GetBinError(ix, iy);
          newHist2d->Fill(x, hist2d->GetYaxis()->GetBinCenter(iy), content);
          int newBin = newHist2d->FindBin(x, hist2d->GetYaxis()->GetBinCenter(iy));
          newHist2d->SetBinError(newBin, error);
        }
    }
}

inline void StandardSet(TH1* h1, string xaxisname, string yaxisname){
    h1->GetXaxis()->SetTitleOffset(1.1);
    h1->GetYaxis()->SetTitleOffset(1.1);
    h1->GetXaxis()->SetTitleSize(0.06);
    h1->GetYaxis()->SetTitleSize(0.06);
    h1->GetXaxis()->SetLabelSize(0.06);
    h1->GetXaxis()->SetLabelOffset(0.015);
    h1->GetYaxis()->SetLabelSize(0.06);
    h1->GetYaxis()->SetLabelOffset(0.015);
    h1->GetXaxis()->SetTitle(xaxisname.c_str());
    h1->GetYaxis()->SetTitle(yaxisname.c_str());
    h1->SetLineColor(1);
    h1->SetLineWidth(1);
    h1->SetMarkerStyle(20);
    h1->SetMarkerSize(1);
    h1->SetMarkerColor(1);
    h1->SetLineStyle(1);
    h1->SetStats(0);
    h1->SetTitle("");
}

inline void SetMarkerLine(TH1* h, int color, int markerstyle, int markersize, int linestyle, int linewidth){
    h->SetMarkerColor(color);
    h->SetMarkerStyle(markerstyle);
    h->SetMarkerSize(markersize);
    h->SetLineColor(color);
    h->SetLineStyle(linestyle);
    h->SetLineWidth(linewidth);
}

inline void SetTF1(TF1* f, int color, int linestyle, int linewidth){
    f->SetLineColor(color);
    f->SetLineStyle(linestyle);
    f->SetLineWidth(linewidth);
    f->SetNpx(1000);
}

inline TLatex* SetLatex(double x, double y, char* text, int textFont,double textsize, int textcolor) {
    TLatex* tex = new TLatex(x, y, text);
    tex->SetTextFont(textFont);
    tex->SetTextSize(textsize);
    tex->SetTextColor(textcolor);
    tex->SetNDC();
    tex->Draw();
    return tex;
}

    //set line
inline TLine* SetLine(double x1, double y1, double x2, double y2, int linecolor, int linestyle, int linewidth) {
    TLine* line = new TLine(x1, y1, x2, y2);
    line->SetLineColor(linecolor);
    line->SetLineStyle(linestyle);
    line->SetLineWidth(linewidth);
    line->Draw();
    return line;
}
}

#endif