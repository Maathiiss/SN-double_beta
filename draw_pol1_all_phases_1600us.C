#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TLine.h>
#include <TParameter.h>
#include <set>
#include <fstream>
#include <cmath>
#include <iostream>

static bool gGoodOMs[712];  // 520 OMs maximum

//////////////////////////////////////////////////////////////////////////////////////////////////////////
//                                      get data total times                                           //
//////////////////////////////////////////////////////////////////////////////////////////////////////////
double get_run_time(const char* f) {
    TFile* file = TFile::Open(f);
    if(!file) return 0;
    TParameter<double>* p = (TParameter<double>*) file->Get("run_time");
    double v = p->GetVal();
    file->Close();
    return v;
}

void get_times(double &t0, double &t1, double &t2a, double &t2b, double &t3, double &tt) {
    t0 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/phase_0.root");
    t1 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/phase_1.root");
    t2a = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/phase_2a.root");
    t2b = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/phase_2b.root");
    t3 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/phase_3.root");
    tt = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/all_phase.root");
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////
//                              cut OMs with general problems (unstable...)                             //
//////////////////////////////////////////////////////////////////////////////////////////////////////////
void LoadOMLists(const char* excludeFile, const char* includeFile)
{
    for(int i=0; i<712; ++i) gGoodOMs[i] = false;

    // Include
    std::ifstream finclude(includeFile);
    int om; double val;
    while(finclude >> om >> val) if(val > 0) gGoodOMs[om] = true;

    // Exclude
    std::ifstream fexclude(excludeFile);
    while(fexclude >> om) gGoodOMs[om] = false;
    
}

bool IsGoodOM(int om) {
    return gGoodOMs[om];
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////
//                     Fill histograms using the coresponding tree                                     //
//////////////////////////////////////////////////////////////////////////////////////////////////////////
void FillHistFromTree(TTree* tree, TH1D* hist) {
    double energy_elec_sum;
    double delta_y_elec, delta_z_elec, diff_time_elec, closest_alpha, closest_gamma, closest_elec;
    int cellules_non_associated, run_number, event_number;
    bool two_elec_more_350_keV;
    std::vector<int>* num_om_elec_f = nullptr;
    tree->SetBranchAddress("num_om_elec_f", &num_om_elec_f);
    tree->SetBranchAddress("run_number", &run_number);
    tree->SetBranchAddress("event_number", &event_number);
    tree->SetBranchAddress("energy_elec_sum", &energy_elec_sum);
    tree->SetBranchAddress("delta_y_elec", &delta_y_elec);
    tree->SetBranchAddress("delta_z_elec", &delta_z_elec);
    tree->SetBranchAddress("diff_time_elec", &diff_time_elec);
    tree->SetBranchAddress("closest_alpha", &closest_alpha);
    tree->SetBranchAddress("closest_gamma", &closest_gamma);
    tree->SetBranchAddress("closest_elec", &closest_elec);
    tree->SetBranchAddress("cellules_non_associated", &cellules_non_associated);
    tree->SetBranchAddress("two_elec_more_350_keV", &two_elec_more_350_keV);
    Long64_t n = tree->GetEntries();
    for(Long64_t i=0;i<n;++i){
        tree->GetEntry(i);
        // cuts hors OMs
        if(sqrt(delta_y_elec*delta_y_elec + delta_z_elec*delta_z_elec)>=100) continue;
        if(fabs(diff_time_elec)>=1.5) continue;
        if(cellules_non_associated!=0) continue;
        if(closest_alpha<=500) continue;
        if(fabs(closest_gamma)<=25) continue;
        if(fabs(closest_elec)<=25) continue;
	if(two_elec_more_350_keV!=1) continue;
	if(num_om_elec_f->size()>2) {
	  cout<<"event "<<event_number<<" run = "<<run_number<<endl;
	}
	if(num_om_elec_f->size()!=2) continue;
        // cut sur OMs
	if(!IsGoodOM((*num_om_elec_f)[0]) || !IsGoodOM((*num_om_elec_f)[1])) continue;
        hist->Fill(energy_elec_sum);
    }
}

//////////////////////////////////////////////////////////////////////////////////////////////////////////
//                                  Fonction principale                                                //
//////////////////////////////////////////////////////////////////////////////////////////////////////////
void draw_pol1_all_phases_1600us() {

    int nb_bins = 300;
    double min_energy_value = 0;
    double max_energy_value = 30;

    double tphase_0, tphase_1, tphase_2a, tphase_2b, tphase_3, tphase_tot;
    get_times(tphase_0, tphase_1, tphase_2a, tphase_2b, tphase_3, tphase_tot);

    TString basePath = "/sps/nemo/scratch/granjon/double_beta/tkrec_reco/simu";
    TString calibPath = "/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/";
    // =====================
    // Chargement OMs par phase
    // =====================
    const char* includeFiles[5] = { "calibration_phase_0.txt", "calibration_phase_1.txt", "calibration_phase_2a.txt", "calibration_phase_2b.txt", "calibration_phase_3.txt" };
    const char* excludeFiles[5] = { "phase_by_phase_calib/list_om_flag_phase_0.txt",
                                    "phase_by_phase_calib/list_om_flag_phase_1.txt",
                                    "phase_by_phase_calib/list_om_phase_2a.txt",
                                    "phase_by_phase_calib/list_om_phase_2b.txt",
                                    "phase_by_phase_calib/list_om_phase_3.txt" };
    const char* mcNames[]   = {"bb","bi","bi_foil","k","pa","tl"};
    const int nMC = 6;
    const char* phaseNames[] = {"0","1","2a","2b","3"};
    const int nPhases = 5;
    double biScale[nPhases] = {
      88E-3 * 15.3 * 86400 / (250000. * 100), // phase 0
      88E-3 * 15.3 * 86400 / (250000. * 100), // phase 1
      36E-3 * 15.3 * 86400 / (250000. * 100), // phase 2a
      36E-3 * 15.3 * 86400 / (250000. * 100), // phase 2b
      3E-3  * 15.3 * 86400 / (250000. * 100)  // phase 3
    };
    double phaseTimes[5] = { tphase_0, tphase_1, tphase_2a, tphase_2b, tphase_3 };
    TH1D* h_mc[nMC][nPhases];
    TH1D* mcHistos[nMC][nPhases];
    TH1D* h_final[nMC]; 
    for(int m=0;m<nMC;++m){
      for(int p=0;p<nPhases;++p){
	TString includeFile = calibPath + includeFiles[p];
        TString excludeFile = calibPath + excludeFiles[p];
	//cout<<"include = "<<includeFile<<" exclude = "<<excludeFile<<endl;
	LoadOMLists(excludeFile.Data(), includeFile.Data()); //change the OM list goodOMlist
        TString histName = Form("%s%s", mcNames[m], phaseNames[p]); // bb0, bi1, bi_foil2a...
        mcHistos[m][p] = new TH1D(histName,"", nb_bins, min_energy_value, max_energy_value);
        h_mc[m][p] = mcHistos[m][p]; 
        TString fileName = Form("%s/%s/phase_%s/%s_phase_%s.root", basePath.Data(), mcNames[m], phaseNames[p], mcNames[m], phaseNames[p]);
	//cout<<fileName<<endl;
        TFile* f = TFile::Open(fileName);
        TTree* t = (TTree*)f->Get("Event");
        FillHistFromTree(t, mcHistos[m][p]); // use the good OM list
        f->Close();
	 mcHistos[m][p]->Sumw2();
 	 // if(m == 1) { // bi
         //    mcHistos[m][p]->Scale(biScale[p]);
	 // }
	 double scale = phaseTimes[p] / tphase_tot;
	 mcHistos[m][p]->Scale(scale);
      }
      h_final[m] = (TH1D*) mcHistos[m][0]->Clone(Form("%s_hist", mcNames[m]));
      for(int p=1; p<nPhases; ++p){
        h_final[m]->Add(mcHistos[m][p]);
      }
    }

    // =====================================================                          
    // --- Finals hists (direct add) ---
    // =====================================================                                            

    TH1D* h_bb      = h_final[0];
    TH1D* h_bi      = h_final[1];
    TH1D* h_bi_foil = h_final[2];
    TH1D* h_k       = h_final[3];
    TH1D* h_pa      = h_final[4];
    TH1D* h_tl      = h_final[5];

    cout << "efficacite 2nu = " << h_bb->Integral() / (50000. * 100) << endl;

    // --- Colors ---
    h_bb->SetLineColor(kOrange);       h_bb->SetLineWidth(2);
    h_bi->SetLineColor(kMagenta+1); h_bi->SetLineWidth(2);
    h_bi_foil->SetLineColor(kViolet+1); h_bi_foil->SetLineWidth(2);
    h_k ->SetLineColor(kAzure+1);   h_k ->SetLineWidth(2);
    h_pa->SetLineColor(kGreen+2);   h_pa->SetLineWidth(2);
    h_tl->SetLineColor(kBlue+1);    h_tl->SetLineWidth(2);
    
    //    h_pa->Sumw2(); h_pa->Scale(0*17.3E-3 * 6.11 * 86400 / (50000. * 100));
    h_pa->Sumw2(); h_pa->Scale(2.5E-3 * 6.11 * 86400 / (50000. * 100));
    h_tl->Sumw2(); h_tl->Scale(2E-6 * 6.11 * 86400 / (50000. * 100));
    h_bi->Scale(61.5e-3 * 15.3 * 86400 / (250000. * 100));
    h_k->Sumw2(); h_k->Scale(58.7E-3 * 6.11 * 86400 / (50000. * 84));
    h_bi_foil->Sumw2(); h_bi_foil->Scale(10E-6 * 6.11 * 86400 / (50000. * 100));
    h_bb->Sumw2(); h_bb->Scale((log(2)/(8.7e19*365.25)) * 6.022e23*6110.0/81.9167 * 1/(50000.*100));
    // ln(2)/T1_2 * Na*m/M *1/N_simu = N_noyau_source * N_decay * 1/N_simu                              
    // = proba desint/j * Nb noyau ds sources * norm

    
    //total MC                                                                                          
    TH1D* h_total = (TH1D*)h_bb->Clone("h_total");
    h_total->Reset();
    h_total->Add(h_bb);
    h_total->Add(h_bi);
    h_total->Add(h_k);
    h_total->Add(h_pa);
    h_total->Add(h_tl);
    h_total->SetLineColor(kRed);
    h_total->SetLineWidth(2);


    // --- Phases data ---
    TString dataBasePath = "/sps/nemo/scratch/granjon/double_beta/tkrec_reco/ptd_pol1/root/";
    TH1D* h_data_ph[nPhases];
    TH1D* h_data = new TH1D("data_hist",";E1+E2 (MeV);Number of #beta #beta per day", nb_bins, min_energy_value, max_energy_value);
    for(int p=0; p<nPhases; ++p){
      TString includeFile = calibPath + includeFiles[p];
      TString excludeFile = calibPath + excludeFiles[p];
      LoadOMLists(excludeFile, includeFile);
      TString fileName = Form("%sphase_%s.root", dataBasePath.Data(), phaseNames[p]);
      //cout<<fileName<<endl;
      //cout<<"include = "<<includeFile<<" exclude = "<<excludeFile<<endl;
      TFile* f = TFile::Open(fileName);
      TString histName = Form("h%s", phaseNames[p]); // h0, h1, h2a, ...
      h_data_ph[p] = new TH1D(histName,"", nb_bins, min_energy_value, max_energy_value);
      TTree* t = (TTree*)f->Get("Event");
      FillHistFromTree(t, h_data_ph[p]);
      h_data->Add(h_data_ph[p]);
      f->Close();
    }
    h_data->Sumw2();
    h_data->SetMarkerStyle(20);
    h_data->SetLineColor(kBlack);
    h_data->SetLineWidth(2);

    double time_t = tphase_tot*1e9/(3600*24);
    h_data->Scale(1./time_t);
     gStyle->SetOptStat(0);
     
    // --- Canvas draw ---                                                                             
    TCanvas* c = new TCanvas("c","Comparison",800,600);
    h_data->Draw("E");
    h_bb->Draw("HIST SAME E");
    h_bi->Draw("HIST SAME E");
    h_bi_foil->Draw("HIST SAME E");
    h_k ->Draw("HIST SAME E");
    h_pa->Draw("HIST SAME E");
    h_tl->Draw("HIST SAME E");
    h_tl->Draw("HIST SAME E");
    h_total->Draw("HIST SAME E");

    cout<<" nb beta beta data per day "<<h_data->Integral()<<" total nb bb "<<h_data->Integral()*time_t<<" nb beta beta simu per day "<< h_bb->Integral()<< " nb radon per day "<<h_bi->Integral()<<" nb pa per day " <<h_pa->Integral()<<" nb k per day "<<h_k->Integral()<<" nb tl per day "<<h_tl->Integral()<<" total bb time "<<time_t<<endl;

    TLegend* leg = new TLegend(0.62, 0.55, 0.92, 0.92);
    leg->AddEntry(h_data, Form("Data %.1f #pm %.1f /day",h_data->Integral(),sqrt(h_data->Integral()/time_t)), "lep");
    leg->AddEntry(h_bb, "MC 2#nu#beta#beta: T_{1/2} = 8.7x10^{19} [CUPID-O]", "l");
    leg->AddEntry(h_bi, "MC RADON: differents concentration [SuperNEMO] ", "l");
    leg->AddEntry(h_bi_foil, "MC Bi Foil : 10 #mu Bq/kg [SuperNEMO target]", "l");
    leg->AddEntry(h_pa, "MC ^{234}Pa: 17 mBq/kg [NEMO-3]", "l");
    leg->AddEntry(h_k, "MC ^{40}K: 58 mBq/kg [NEMO-3]", "l");
    leg->AddEntry(h_tl, "MC ^{208}Tl: 2 #muBq/kg [SuperNEMO target]", "l");
    leg->AddEntry(h_total, "MC Total", "l");

    leg->Draw();

    c->SaveAs("comparison_scaled.root");
    
    // ---------------------------------------------------------------                                  
    // --- Canvas 2 : Ratio Data / MC_total                                                             
    // ---------------------------------------------------------------
    TH1D* h_ratio = (TH1D*)h_data->Clone("h_ratio");
    h_ratio->SetTitle(";E1+E2 (MeV);Data / MC_total");
    for (int i = 1; i <= h_ratio->GetNbinsX(); ++i) {
      double mc   = h_total->GetBinContent(i);
      double data = h_data->GetBinContent(i);
      if (mc != 0) {
        double diff_pct = 100.0 * (data - mc) / mc;
        h_ratio->SetBinContent(i, diff_pct);
        double err_data = h_data->GetBinError(i);
        double err_mc   = h_total->GetBinError(i);
        double err_ratio =
          100.0 * sqrt( (err_data*err_data)/(mc*mc)
                        + (data*data * err_mc*err_mc)/(mc*mc*mc*mc) );
        h_ratio->SetBinError(i, err_ratio);
      } else {
        h_ratio->SetBinContent(i, 0);
        h_ratio->SetBinError(i, 0);
      }
    }

    h_ratio->SetMarkerStyle(20);
    h_ratio->SetMarkerColor(kBlack);
    h_ratio->SetLineColor(kBlack);
    h_ratio->SetLineWidth(2);

    TCanvas* c3 = new TCanvas("c3","Data / MC ratio",800,600);
    c3->cd();

    TLine* l1 = new TLine(min_energy_value, 1, max_energy_value, 1);
    l1->SetLineColor(kRed+1);
    l1->SetLineStyle(2);
    l1->SetLineWidth(2);

    // ROI computation                                                                                 
    h_ratio->Draw("E");
    l1->Draw("SAME");
    double x_min = 2.7;
    double x_max = 3.1;
    double total_data = 0;
    double total_mc   = 0;
    double total_mc_err =0;
    for (int i = 1; i <= h_ratio->GetNbinsX(); ++i) {
      double bin_center = h_ratio->GetBinCenter(i);
      if (bin_center >= x_min && bin_center <= x_max) {
        total_data += h_data->GetBinContent(i);
        total_mc   += h_total->GetBinContent(i);
        total_mc_err   += h_total->GetBinError(i);
      }
    }

    std::cout << "Total Data between " << x_min << " and " << x_max << " MeV: " << total_data<<" total "<<total_data * time_t << std::endl;
    std::cout << "Total MC   between " << x_min << " and " << x_max << " MeV: " << total_mc << "total "<<total_mc*time_t<<" error "<<total_mc_err*time_t<<std::endl;


}
