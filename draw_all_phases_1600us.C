


#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////                                          get data total times
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
double get_run_time(const char* f) {
    TFile* file = TFile::Open(f);
    TParameter<double>* p = (TParameter<double>*) file->Get("run_time");
    double v = p->GetVal();
    file->Close();
    return v;
}

void get_times(double &t0, double &t1, double &t2a, double &t2b, double &t3, double &tt) {
    t0 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_0.root");
    t1 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_1.root");
    t2a = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_2a.root");
    t2b = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_2b.root");
    t3 = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_3.root");
    tt = get_run_time("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/all_phase.root");
}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////                                    cut OMs with general problems (unstable...)
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

TString MakeOMCut(const char* fileName)
{
    std::ifstream f(fileName);
    int om;
    std::vector<int> oms;
    while (f >> om) oms.push_back(om);

    TString cut = "(";
    for (size_t i = 0; i < oms.size(); ++i) {
        if (i > 0) cut += " && ";
        cut += Form("num_om_elec_f[0] != %d && num_om_elec_f[1] != %d", oms[i], oms[i]);
    }
    cut += ")";
    return cut;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////                                          draw histo on same
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void draw_all_phases_1600us() {
  //general values you can change
  int nb_bins = 300;
  int min_energy_value = 0;
  int max_energy_value = 30;
  //std::string var = "energy_elec";
  std::string var = "energy_elec_sum";

  // int nb_bins = 50;
  // int min_energy_value = 0;
  // int max_energy_value = 50;
  // std::string var = "closest_elec";
  
 
  //  int nb_bins = 50;
  // int min_energy_value = 0;
  // int max_energy_value = 200;
  // std::string var = "angle_3D_between_ep_em";

  
  double tphase_0, tphase_1, tphase_2a, tphase_2b, tphase_3, tphase_tot;
  get_times(tphase_0, tphase_1, tphase_2a, tphase_2b, tphase_3, tphase_tot);
    
  TString cut_phase0_before = "(sqrt(pow(delta_y_elec,2) + pow(delta_z_elec,2))<100)"
      "&& abs(diff_time_elec)<1.5 && cellules_non_associated==0 "
      " && closest_alpha>500"
      "&& two_elec_more_350_keV==1 && abs(closest_gamma)>25 && abs(closest_elec)>25";
    TString cut_phase0 = cut_phase0_before + " && " + MakeOMCut("/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/phase_by_phase_calib/list_om_flag_phase_0.txt");
    TString cut_phase1 = cut_phase0_before + " && " + MakeOMCut("/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/phase_by_phase_calib/list_om_flag_phase_1.txt");
    TString cut_phase2a = cut_phase0_before + " && " + MakeOMCut("/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/phase_by_phase_calib/list_om_phase_2a.txt");
    TString cut_phase2b = cut_phase0_before + " && " + MakeOMCut("/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/phase_by_phase_calib/list_om_phase_2b.txt");
    TString cut_phase3 = cut_phase0_before + " && " + MakeOMCut("/sps/nemo/scratch/granjon/full_gain_analysis/Bi/root/compute_a/phase_by_phase_calib/list_om_phase_3.txt");
    
    // --- Files ---
    TFile* f_bb0 = TFile::Open("bb/phase_0/bb_phase_0.root");
    TFile* f_bb1 = TFile::Open("bb/phase_1/bb_phase_1.root");
    TFile* f_bb2a = TFile::Open("bb/phase_2a/bb_phase_2a.root");
    TFile* f_bb2b = TFile::Open("bb/phase_2b/bb_phase_2b.root");
    TFile* f_bb3 = TFile::Open("bb/phase_3/bb_phase_3.root");
    TFile* f_bi_foil0 = TFile::Open("bi_foil/phase_0/bi_foil_phase_0.root");
    TFile* f_bi_foil1 = TFile::Open("bi_foil/phase_1/bi_foil_phase_1.root");
    TFile* f_bi_foil2a = TFile::Open("bi_foil/phase_2a/bi_foil_phase_2a.root");
    TFile* f_bi_foil2b = TFile::Open("bi_foil/phase_2b/bi_foil_phase_2b.root");
    TFile* f_bi_foil3 = TFile::Open("bi_foil/phase_3/bi_foil_phase_3.root");
    TFile* f_bi0 = TFile::Open("bi/phase_0/bi_phase_0.root");
    TFile* f_bi1 = TFile::Open("bi/phase_1/bi_phase_1.root");
    TFile* f_bi2a = TFile::Open("bi/phase_2a/bi_phase_2a.root");
    TFile* f_bi2b = TFile::Open("bi/phase_2b/bi_phase_2b.root");
    TFile* f_bi3 = TFile::Open("bi/phase_3/bi_phase_3.root");
    TFile* f_k0  = TFile::Open("k/phase_0/k_phase_0.root");
    TFile* f_k1  = TFile::Open("k/phase_1/k_phase_1.root");
    TFile* f_k2a  = TFile::Open("k/phase_2a/k_phase_2a.root");
    TFile* f_k2b  = TFile::Open("k/phase_2b/k_phase_2b.root");
    TFile* f_k3  = TFile::Open("k/phase_3/k_phase_3.root");
    TFile* f_pa0 = TFile::Open("pa/phase_0/pa_phase_0.root");
    TFile* f_pa1 = TFile::Open("pa/phase_1/pa_phase_1.root");
    TFile* f_pa2a = TFile::Open("pa/phase_2a/pa_phase_2a.root");
    TFile* f_pa2b = TFile::Open("pa/phase_2b/pa_phase_2b.root");
    TFile* f_pa3 = TFile::Open("pa/phase_3/pa_phase_3.root");
    TFile* f_tl0 = TFile::Open("tl/phase_0/tl_phase_0.root");
    TFile* f_tl1 = TFile::Open("tl/phase_1/tl_phase_1.root");
    TFile* f_tl2a = TFile::Open("tl/phase_2a/tl_phase_2a.root");
    TFile* f_tl2b = TFile::Open("tl/phase_2b/tl_phase_2b.root");
    TFile* f_tl3 = TFile::Open("tl/phase_3/tl_phase_3.root");
 
    // --- phase 0 hist ---
    TH1D* bb0  = new TH1D("bb0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi_foil0  = new TH1D("bi_foil0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi0  = new TH1D("bi0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* k0   = new TH1D("k0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* pa0  = new TH1D("pa0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* tl0  = new TH1D("tl0","",nb_bins,min_energy_value,max_energy_value);

    ((TTree*)f_bb0->Get("Event"))->Draw((var + ">>bb0").c_str(), cut_phase0, "goff");
    ((TTree*)f_bi0->Get("Event"))->Draw((var + ">>bi0").c_str(), cut_phase0, "goff");
    ((TTree*)f_bi_foil0->Get("Event"))->Draw((var + ">>bi_foil0").c_str(), cut_phase0, "goff");
    ((TTree*)f_k0 ->Get("Event"))->Draw((var + ">>k0" ).c_str(), cut_phase0, "goff");
    ((TTree*)f_pa0->Get("Event"))->Draw((var + ">>pa0").c_str(), cut_phase0, "goff");
    ((TTree*)f_tl0->Get("Event"))->Draw((var + ">>tl0").c_str(), cut_phase0, "goff");

    // --- phase 1 hist ---
    TH1D* bb1  = new TH1D("bb1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi1  = new TH1D("bi1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi_foil1  = new TH1D("bi_foil1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* k1   = new TH1D("k1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* pa1  = new TH1D("pa1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* tl1  = new TH1D("tl1","",nb_bins,min_energy_value,max_energy_value);

    ((TTree*)f_bb1->Get("Event"))->Draw((var + ">>bb1").c_str(), cut_phase1, "goff");
    ((TTree*)f_bi1->Get("Event"))->Draw((var + ">>bi1").c_str(), cut_phase1, "goff");
    ((TTree*)f_bi_foil1->Get("Event"))->Draw((var + ">>bi_foil1").c_str(), cut_phase1, "goff");
    ((TTree*)f_k1 ->Get("Event"))->Draw((var + ">>k1" ).c_str(), cut_phase1, "goff");
    ((TTree*)f_pa1->Get("Event"))->Draw((var + ">>pa1").c_str(), cut_phase1, "goff");
    ((TTree*)f_tl1->Get("Event"))->Draw((var + ">>tl1").c_str(), cut_phase1, "goff");

    // --- phase 2a hist ---
    TH1D* bb2a  = new TH1D("bb2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi_foil2a  = new TH1D("bi_foil2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi2a  = new TH1D("bi2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* k2a   = new TH1D("k2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* pa2a  = new TH1D("pa2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* tl2a  = new TH1D("tl2a","",nb_bins,min_energy_value,max_energy_value);

    ((TTree*)f_bb2a->Get("Event"))->Draw((var + ">>bb2a").c_str(), cut_phase2a, "goff");
    ((TTree*)f_bi2a->Get("Event"))->Draw((var + ">>bi2a").c_str(), cut_phase2a, "goff");
    ((TTree*)f_bi_foil2a->Get("Event"))->Draw((var + ">>bi_foil2a").c_str(), cut_phase2a, "goff");
    ((TTree*)f_k2a ->Get("Event"))->Draw((var + ">>k2a").c_str(), cut_phase2a, "goff");
    ((TTree*)f_pa2a->Get("Event"))->Draw((var + ">>pa2a").c_str(), cut_phase2a, "goff");
    ((TTree*)f_tl2a->Get("Event"))->Draw((var + ">>tl2a").c_str(), cut_phase2a, "goff");

    // --- phase 2b hist ---
    TH1D* bb2b  = new TH1D("bb2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi_foil2b  = new TH1D("bi_foil2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi2b  = new TH1D("bi2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* k2b   = new TH1D("k2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* pa2b  = new TH1D("pa2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* tl2b  = new TH1D("tl2b","",nb_bins,min_energy_value,max_energy_value);

    ((TTree*)f_bb2b->Get("Event"))->Draw((var + ">>bb2b").c_str(), cut_phase2b, "goff");
    ((TTree*)f_bi2b->Get("Event"))->Draw((var + ">>bi2b").c_str(), cut_phase2b, "goff");
    ((TTree*)f_bi_foil2b->Get("Event"))->Draw((var + ">>bi_foil2b").c_str(), cut_phase2b, "goff");
    ((TTree*)f_k2b ->Get("Event"))->Draw((var + ">>k2b").c_str(), cut_phase2b, "goff");
    ((TTree*)f_pa2b->Get("Event"))->Draw((var + ">>pa2b").c_str(), cut_phase2b, "goff");
    ((TTree*)f_tl2b->Get("Event"))->Draw((var + ">>tl2b").c_str(), cut_phase2b, "goff");

    // --- phase 3 hist ---
    TH1D* bb3  = new TH1D("bb3","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi_foil3  = new TH1D("bi_foil3","",nb_bins,min_energy_value,max_energy_value);
    TH1D* bi3  = new TH1D("bi3","",nb_bins,min_energy_value,max_energy_value);
    TH1D* k3   = new TH1D("k3","",nb_bins,min_energy_value,max_energy_value);
    TH1D* pa3  = new TH1D("pa3","",nb_bins,min_energy_value,max_energy_value);
    TH1D* tl3  = new TH1D("tl3","",nb_bins,min_energy_value,max_energy_value);

    ((TTree*)f_bb3->Get("Event"))->Draw((var + ">>bb3").c_str(), cut_phase3, "goff");
    ((TTree*)f_bi3->Get("Event"))->Draw((var + ">>bi3").c_str(), cut_phase3, "goff");
    ((TTree*)f_bi_foil3->Get("Event"))->Draw((var + ">>bi_foil3").c_str(), cut_phase3, "goff");
    ((TTree*)f_k3 ->Get("Event"))->Draw((var + ">>k3").c_str(), cut_phase3, "goff");
    ((TTree*)f_pa3->Get("Event"))->Draw((var + ">>pa3").c_str(), cut_phase3, "goff");
    ((TTree*)f_tl3->Get("Event"))->Draw((var + ">>tl3").c_str(), cut_phase3, "goff");

    
    //gStyle->SetErrorX(1.0);
    // --- Scale phase 0 and 1 ---
    double scale0 = tphase_0 / tphase_tot;
    double scale1 = tphase_1 / tphase_tot;
    cout<<"time phase 0 % "<<scale0<<" time phase 1 "<<scale1<<endl;
    bb0->Sumw2(); bb1->Sumw2();
    bi0->Sumw2(); bi1->Sumw2();
    bi_foil0->Sumw2(); bi_foil1->Sumw2();
    k0 ->Sumw2(); k1 ->Sumw2();
    pa0->Sumw2(); pa1->Sumw2();
    tl0->Sumw2(); tl1->Sumw2();
    bb0->Scale(scale0); bb1->Scale(scale1);
    bi0->Scale(scale0); bi1->Scale(scale1);
    k0 ->Scale(scale0); k1 ->Scale(scale1);
    pa0->Scale(scale0); pa1->Scale(scale1);
    tl0->Scale(scale0); tl1->Scale(scale1);
    // --- phase 2a & 2b ---
    double scale2a = tphase_2a / tphase_tot;   double scale2b = tphase_2b / tphase_tot;
    cout << "time phase 2a "<<scale2a << " time phase 2b " << scale2b << endl;
    bb2a->Sumw2();      bb2b->Sumw2();
    bi2a->Sumw2();      bi2b->Sumw2();
    bi_foil2a->Sumw2(); bi_foil2b->Sumw2();
    k2a->Sumw2();       k2b->Sumw2();
    pa2a->Sumw2();      pa2b->Sumw2();
    tl2a->Sumw2();      tl2b->Sumw2();
    bb2a->Scale(scale2a); bb2b->Scale(scale2b);
    bi2a->Scale(scale2a); bi2b->Scale(scale2b);
    bi_foil2a->Scale(scale2a); bi_foil2b->Scale(scale2b);
    k2a->Scale(scale2a); k2b->Scale(scale2b);
    pa2a->Scale(scale2a); pa2b->Scale(scale2b);
    tl2a->Scale(scale2a); tl2b->Scale(scale2b);
    // --- phase 3 ---
    double scale3 = tphase_3 / tphase_tot;   
    cout << "time phase 3 "<<scale3 << endl;
    bb3->Sumw2();        bi3->Sumw2();
    bi_foil3->Sumw2();   k3->Sumw2();
    pa3->Sumw2();        tl3->Sumw2();
    bb3->Scale(scale3);  bi3->Scale(scale3);
    bi_foil3->Scale(scale3); k3->Scale(scale3);
    pa3->Scale(scale3);  tl3->Scale(scale3);

    
    // =====================================================
    // --- Finals hists (direct add) ---
    // =====================================================

    TH1D* h_bb  = (TH1D*) bb0->Clone("bb_hist");  
    h_bb->Add(bb1); h_bb->Add(bb2a); h_bb->Add(bb2b); h_bb->Add(bb3);
    bi0->Sumw2();   bi0->Scale(88E-3 * 15.3 * 86400 / (250000. * 100)); // Phase 0
    bi1->Sumw2();   bi1->Scale(88E-3 * 15.3 * 86400 / (250000. * 100)); // Phase 1
    bi2a->Sumw2();  bi2a->Scale(36E-3 * 15.3 * 86400 / (250000. * 100)); // Phase 2a
    bi2b->Sumw2();  bi2b->Scale(36E-3 * 15.3 * 86400 / (250000. * 100)); // Phase 2b
    bi3->Sumw2();   bi3->Scale(3E-3 * 15.3 * 86400 / (250000. * 100)); // Phase 3

    TH1D* h_bi  = (TH1D*) bi0->Clone("bi_hist");
    h_bi->Add(bi1);
    h_bi->Add(bi2a);
    h_bi->Add(bi2b);
    h_bi->Add(bi3);
    TH1D* h_bi_foil  = (TH1D*) bi_foil0->Clone("bi_foil_hist");  
    h_bi_foil->Add(bi_foil1); h_bi_foil->Add(bi_foil2a); h_bi_foil->Add(bi_foil2b); h_bi_foil->Add(bi_foil3);
    TH1D* h_k  = (TH1D*) k0->Clone("k_hist");  
    h_k->Add(k1); h_k->Add(k2a); h_k->Add(k2b); h_k->Add(k3);
    TH1D* h_pa  = (TH1D*) pa0->Clone("pa_hist");  
    h_pa->Add(pa1); h_pa->Add(pa2a); h_pa->Add(pa2b); h_pa->Add(pa3);
    TH1D* h_tl  = (TH1D*) tl0->Clone("tl_hist");  
    h_tl->Add(tl1); h_tl->Add(tl2a); h_tl->Add(tl2b); h_tl->Add(tl3);

    cout << "efficacite 2nu = " << h_bb->Integral() / (50000. * 100) << endl;

    // --- Colors ---
    h_bb->SetLineColor(kOrange);       h_bb->SetLineWidth(2);
    h_bi->SetLineColor(kMagenta+1); h_bi->SetLineWidth(2);
    h_bi_foil->SetLineColor(kViolet+1); h_bi_foil->SetLineWidth(2);
    h_k ->SetLineColor(kAzure+1);   h_k ->SetLineWidth(2);
    h_pa->SetLineColor(kGreen+2);   h_pa->SetLineWidth(2);
    h_tl->SetLineColor(kBlue+1);    h_tl->SetLineWidth(2);

    h_pa->Sumw2(); h_pa->Scale(0*17.3E-3 * 6.11 * 86400 / (50000. * 100));
    h_tl->Sumw2(); h_tl->Scale(2E-6 * 6.11 * 86400 / (50000. * 100));
    h_k->Sumw2(); h_k->Scale(58.7E-3 * 6.11 * 86400 / (50000. * 84));
    //h_bi->Sumw2(); h_bi->Scale(95E-3 * 15.3 * 86400 / (250000. * 100));
    //h_bi->Sumw2(); h_bi->Scale(88E-3 * 15.3 * 86400 / (250000. * 100));
    h_bi_foil->Sumw2(); h_bi_foil->Scale(10E-6 * 6.11 * 86400 / (50000. * 100));
    h_bb->Sumw2(); h_bb->Scale((log(2)/(8.7e19*365.25)) * 6.022e23*6110.0/81.9167 * 1/(50000.*100)); // ln(2)/T1_2 * Na*m/M *1/N_simu = N_noyau_source * N_decay * 1/N_simu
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
    
    // --- Data ---
    TFile* f0 = TFile::Open("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_0.root");
    TFile* f1 = TFile::Open("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_1.root");
    TFile* f2a = TFile::Open("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_2a.root");
    TFile* f2b = TFile::Open("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_2b.root");
    TFile* f3 = TFile::Open("/sps/nemo/scratch/granjon/double_beta/tkrec_reco/root/phase_3.root");
    TH1D* h0 = new TH1D("h0","",nb_bins,min_energy_value,max_energy_value);
    TH1D* h1 = new TH1D("h1","",nb_bins,min_energy_value,max_energy_value);
    TH1D* h2a = new TH1D("h2a","",nb_bins,min_energy_value,max_energy_value);
    TH1D* h2b = new TH1D("h2b","",nb_bins,min_energy_value,max_energy_value);
    TH1D* h3 = new TH1D("h3","",nb_bins,min_energy_value,max_energy_value);
    TTree* t0 = (TTree*)f0->Get("Event");
    TTree* t1 = (TTree*)f1->Get("Event");
    TTree* t2a = (TTree*)f2a->Get("Event");
    TTree* t2b = (TTree*)f2b->Get("Event");
    TTree* t3 = (TTree*)f3->Get("Event");
    t0->Draw((var + ">>h0").c_str(), cut_phase0, "E goff");
    t1->Draw((var + ">>h1").c_str(), cut_phase1, "E goff");
    t2a->Draw((var + ">>h2a").c_str(), cut_phase2a, "E goff");
    t2b->Draw((var + ">>h2b").c_str(), cut_phase2b, "E goff");
    t3->Draw((var + ">>h3").c_str(), cut_phase3, "E goff");
    TH1D* h_data = new TH1D("data_hist"," ;E1+E2 (MeV);Number of #beta #beta per day", nb_bins,min_energy_value,max_energy_value);
    h_data->Sumw2();
    h_data->Add(h0);
    h_data->Add(h1);
    h_data->Add(h2a);
    h_data->Add(h2b);
    h_data->Add(h3);
    h_data->SetMarkerStyle(20);
    h_data->SetLineColor(kBlack);
    h_data->SetLineWidth(2);
    double time_t = (tphase_tot*1e9)/(3600*24);
    h_data->Scale(1./time_t);


    //  //scan values
    // TString vars = "run_number:event_number:energy_elec_sum";
    // std::ofstream outFile("Scan_delta_tdc_1600.txt");
    // std::streambuf* oldCout = std::cout.rdbuf(outFile.rdbuf());
    // t1->Scan(vars, cut_phase1, "colsize=20");
    // std::cout.rdbuf(oldCout);
    // outFile.close();
    // f0->Close();
    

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

    // Style graphique
    h_ratio->SetMarkerStyle(20);
    h_ratio->SetMarkerColor(kBlack);
    h_ratio->SetLineColor(kBlack);
    h_ratio->SetLineWidth(2);

    // Nouveau canvas
    TCanvas* c3 = new TCanvas("c3","Data / MC ratio",800,600);
    c3->cd();

    // Ligne horizontale à y=1 (MC de référence)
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
