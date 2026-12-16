#include "MendezStyle.h"
TLegend * MakeLegend(float left=0.7, float bottom=0.5, float right=0.9, float top=0.85)
{
  auto leg = new TLegend(left, bottom, right, top);
  leg->SetFillStyle(0);  // unfortunately can't set this in TStyle :(

  return leg;
}
// TString truthString = "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq37810-truth-spectrum.root";
TString probString =   "/home/jpmendez/analysis/spectral-truth-diff/output/prob0-oscprob.root";
// TString truthString =
// "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-truth-spectrum.root";
 TString truthString = "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-truth-spectrum.root";
// TString fitString =   "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-bestfit-spectrum.root";

void plotEnergyHist() {
  TH1D *hprob = new TH1D("truth", "hist", 25, 0, 2500);
  TFile *probFile = TFile::Open(probString, "READ");
  TMatrixT<double> *mat_prob = (TMatrixT<double>*)probFile->Get("probability");
  int binindex = 1;
  for (int i = 78; i < 103; i++) {
	hprob->SetBinContent(binindex, (*mat_prob)(0, i));
	cout <<(*mat_prob)(0,i) << ",";
	binindex++;
  }

  TCanvas *c = new TCanvas("c1", "Graph Draw Options", 200, 10, 600, 400);
  hprob->Draw();
}
