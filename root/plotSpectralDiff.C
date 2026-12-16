#include "MendezStyle.h"
TLegend * MakeLegend(float left=0.7, float bottom=0.5, float right=0.9, float top=0.85)
{
  auto leg = new TLegend(left, bottom, right, top);
  leg->SetFillStyle(0);  // unfortunately can't set this in TStyle :(

  return leg;
}
// TString truthString = "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq37810-truth-spectrum.root";
TString fitString =   "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-bestfit-spectrum.root";
// TString truthString =
// "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-truth-spectrum.root";
 TString truthString = "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-truth-spectrum.root";
// TString fitString =   "/home/jpmendez/analysis/spectral-truth-diff/data/test13-seq111050-bestfit-spectrum.root";

void plotSpectralDiff() {
  TH1D *truth = new TH1D("truth", "hist", 25, 0, 2500);
  TH1D *fit = new TH1D("fit","hist", 25, 0, 2500);

	TFile *truthFile = TFile::Open(truthString, "READ");
	TMatrixT<double> *truth_mat = (TMatrixT<double>*)truthFile->Get("spectrum");
	TFile *fitFile = TFile::Open(fitString, "READ");
	TMatrixT<double> *fit_mat =	(TMatrixT<double> *)fitFile->Get("matrix");
	int binindex = 1;
	for (int i = 52; i <= 77; i++) {
	  truth->SetBinContent(binindex, (*truth_mat)(0, i));
	  fit->SetBinContent(binindex, (*fit_mat)(0, i));
	  binindex++;
		}
				// truthFile.Close();
				// fitFile.Close();
	TCanvas *c = new TCanvas("c1","Graph Draw Options", 200,10,600,400);
	  TPad * p1;
	  TPad * p2;
	  p1 = p2 = nullptr;
	  mendezstyle::SplitCanvas(c, 0.3, p1, p2);
	  truth->SetLineColor(mendezstyle::colors::kOkabeItoSkyBlue);
	  fit->SetLineColor(mendezstyle::colors::kOkabeItoOrange);
	  truth->SetMaximum(8000);
	  fit->SetTitle("Spectral Comparison");
	  c->cd(); p1->Draw(); p1->cd();
	  truth->Draw();
	  fit->Draw("same");
	  c->Update();
	  c->cd(); p2->Draw(); p2->cd();
	  TH1D* diff = (TH1D*)fit->Clone("diff");
	  diff->Add(truth, -1);
	  diff->Divide(truth);
	  diff->GetYaxis()->SetTitle("(fit-truth)/truth");
	  diff->GetXaxis()->SetTitle("E_{#nu} (MeV)");
	  mendezstyle::CenterTitles(diff);
	  diff->SetLineColor(kRed);
	  diff->SetLineStyle(1);
	  diff->GetYaxis()->SetRangeUser(-1, 1);
	  diff->Draw("hist");
	  TLegend * leg = MakeLegend(0.65, 0.7, 0.7, 0.8);
	  leg->AddEntry(fit,"Best Fit", "l");
	  leg->AddEntry(truth,"Truth", "l");
	  leg->Draw("same");

  }
