#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <TString.h>

namespace constants {


  // Input file paths
  inline TString input_data_file() { return "SkimmedTree_UpdatednSigmaAndExpdEdx_Single_LHC25am_apass1.root"; }
  inline TString input_data_file_test() { return "/data3/meiyi/data/AO2D_merge_LHC24aq.root"; }
  inline TString input_mc_jpsi_file() { return "inputfile/mcsignal/signal_forsmear.root"; }
  inline TString input_mc_psi2s_file() { return "inputfile/mcsignal/signal_forsmear.root"; }


  // Hash list and cut names
  inline TString hash_list_name() { return "analysis-same-event-pairing"; }
  inline TString name_data_analsyis_cuts() { return "Jpsi_TPCPost_calib_debug6_myDCACuts"; }
  inline TString name_mc_analsyis_cuts() { return "Jpsi_TPCPost_calib_debug6_myDCACuts"; }


  // Collision systems
  inline TString collision_system() { return "pp"; }

  // Default fit and mass ranges
  inline float default_fit_min() { return 2.0; }
  inline float default_fit_max() { return 3.2; }
  inline float default_mass_window_min() { return 3.0; }
  inline float default_mass_window_max() { return 3.2; }

  // Default pT and centrality ranges
  inline float default_pt_min() { return 8.0; }
  inline float default_pt_max() { return 10.0; }
  inline float default_centrality_min() { return 0.0; }
  inline float default_centrality_max() { return 80.0; }



  // pT spectrum for 0-10%
inline constexpr int NpTbin_pp = 8;

inline constexpr Double_t pt_bin_pp[NpTbin_pp][2] = {
    {2, 2}, {3, 3}, {4, 4}, {5, 5}, {6, 6}, {7, 7}, {8, 8}, {9, 9}};

inline constexpr Double_t pTLims_pp[NpTbin_pp][2] = {
    {0.15, 1.0}, {1.0, 2.0}, {2.0, 3.0}, {3.0, 4.0},
    {4.0, 5.0}, {5.0, 7.0}, {7.0, 10.0}, {10.0, 15.0}};

// pT titles
inline const TString pT_Title_pp[NpTbin_pp] = {
    "0.15<p_{T}<1 GeV/c",
    "1<p_{T}<2 GeV/c",
    "2<p_{T}<3 GeV/c",
    "3<p_{T}<4 GeV/c",
    "4<p_{T}<5 GeV/c",
    "5<p_{T}<7 GeV/c",
    "7<p_{T}<10 GeV/c",
    "10<p_{T}<15 GeV/c"
};

} // namespace constants

//Eta Binning
const int Netabin = 6;

const Double_t EtaLims[Netabin][2] = {
    {-0.9, -0.6}, {-0.6, -0.3}, {-0.3, 0},
    {0, 0.3}, {0.3, 0.6}, {0.6, 0.9}
};

const Double_t eta_binning[Netabin + 1] = {-0.9, -0.6, -0.3, 0, 0.3, 0.6, 0.9};

const TString eta_Title[Netabin] = {
    "-0.9 < #eta < -0.6",
    "-0.6 < #eta < -0.3",
    "-0.3 < #eta < 0",
    "0 < #eta < 0.3",
    "0.3 < #eta < 0.6",
    "0.6 < #eta < 0.9"
};

const TString eta_Title_saving[Netabin] = {
    "eta_-0.9_-0.6",
    "eta_-0.6_-0.3",
    "eta_-0.3_0.0",
    "eta_0.0_0.3",
    "eta_0.3_0.6",
    "eta_0.6_0.9"
};
//p Binning
const int Npbin = 10;

const Double_t p_binning[Npbin + 1] = {1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 7.0, 10.0};

const Double_t pLims[Npbin][2] = {
    {0.2, 0.3}, {0.3, 0.4}, {0.4, 0.6}, {0.6, 0.8},
    {2.5, 3.0}, {0.8, 1.0}, {3.5, 4.0}, {4.0, 5.0},
    {5.0, 7.0}, {7.0, 10.0}
};

const TString p_Title[Npbin] = {
    "1.0<p<1.2 GeV/c",
    "1.2<p<1.5 GeV/c",
    "1.5<p<2 GeV/c",
    "2<p<2.5 GeV/c",
    "2.5<p<3 GeV/c",
    "3<p<3.5 GeV/c",
    "3.5<p<4 GeV/c",
    "4<p<5 GeV/c",
    "5<p<7 GeV/c",
    "7<p<10 GeV/c"
};

const TString p_Title_saving[Npbin] = {
    "pin_1.0_1.2",
    "pin_1.2_1.5",
    "pin_1.5_2.0",
    "pin_2.0_2.5",
    "pin_2.5_3.0",
    "pin_3.0_3.5",
    "pin_3.5_4.0",
    "pin_4.0_5.0",
    "pin_5.0_7.0",
    "pin_7.0_10.0"
};
//Kaon p Binning
const int Npbin_Kaon = 10;

const Double_t p_binning_Kaon[Npbin_Kaon + 1] = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3};

const Double_t pLims_Kaon[Npbin_Kaon][2] = {
    {0.3, 0.4}, {0.4, 0.5}, {0.5, 0.6}, {0.6, 0.7}, {0.7, 0.8},
    {0.8, 0.9}, {0.9, 1.0}, {1.0, 1.1}, {1.1, 1.2}, {1.2, 1.3}
};

const TString p_Title_Kaon[Npbin_Kaon] = {
    "0.3<p<0.4 GeV/c",
    "0.4<p<0.5 GeV/c",
    "0.5<p<0.6 GeV/c",
    "0.6<p<0.7 GeV/c",
    "0.7<p<0.8 GeV/c",
    "0.8<p<0.9 GeV/c",
    "0.9<p<1.0 GeV/c",
    "1.0<p<1.1 GeV/c",
    "1.1<p<1.2 GeV/c",
    "1.2<p<1.3 GeV/c"
};

const TString p_Title_saving_Kaon[Npbin_Kaon] = {
    "pin_0.3_0.4",
    "pin_0.4_0.5",
    "pin_0.5_0.6",
    "pin_0.6_0.7",
    "pin_0.7_0.8",
    "pin_0.8_0.9",
    "pin_0.9_1.0",
    "pin_1.0_1.1",
    "pin_1.1_1.2",
    "pin_1.2_1.3"
};

//Pion p Binning (TPC-TOF pions are limited to low momentum, p < 1.8 GeV/c)
const Double_t p_binning_Pion[Npbin + 1] = {0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 1.8};

const Double_t pLims_Pion[Npbin][2] = {
    {0.3, 0.4}, {0.4, 0.5}, {0.5, 0.6}, {0.6, 0.7}, {0.7, 0.8},
    {0.8, 0.9}, {0.9, 1.0}, {1.0, 1.2}, {1.2, 1.5}, {1.5, 1.8}
};

const TString p_Title_Pion[Npbin] = {
    "0.3<p<0.4 GeV/c",
    "0.4<p<0.5 GeV/c",
    "0.5<p<0.6 GeV/c",
    "0.6<p<0.7 GeV/c",
    "0.7<p<0.8 GeV/c",
    "0.8<p<0.9 GeV/c",
    "0.9<p<1.0 GeV/c",
    "1.0<p<1.2 GeV/c",
    "1.2<p<1.5 GeV/c",
    "1.5<p<1.8 GeV/c"
};

const TString p_Title_saving_Pion[Npbin] = {
    "pin_0.3_0.4",
    "pin_0.4_0.5",
    "pin_0.5_0.6",
    "pin_0.6_0.7",
    "pin_0.7_0.8",
    "pin_0.8_0.9",
    "pin_0.9_1.0",
    "pin_1.0_1.2",
    "pin_1.2_1.5",
    "pin_1.5_1.8"
};

//Proton p Binning (TPC-TOF protons start at p ~0.6 GeV/c where dE/dx stays
//below the 210 histogram edge; fine bins on the steep region, coarse on the plateau)
const Double_t p_binning_Prot[Npbin + 1] = {0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0};

const Double_t pLims_Prot[Npbin][2] = {
    {0.6, 0.7}, {0.7, 0.8}, {0.8, 0.9}, {0.9, 1.0}, {1.0, 1.2},
    {1.2, 1.5}, {1.5, 2.0}, {2.0, 3.0}, {3.0, 5.0}, {5.0, 10.0}
};

const TString p_Title_Prot[Npbin] = {
    "0.6<p<0.7 GeV/c",
    "0.7<p<0.8 GeV/c",
    "0.8<p<0.9 GeV/c",
    "0.9<p<1.0 GeV/c",
    "1.0<p<1.2 GeV/c",
    "1.2<p<1.5 GeV/c",
    "1.5<p<2.0 GeV/c",
    "2.0<p<3.0 GeV/c",
    "3.0<p<5.0 GeV/c",
    "5.0<p<10.0 GeV/c"
};

const TString p_Title_saving_Prot[Npbin] = {
    "pin_0.6_0.7",
    "pin_0.7_0.8",
    "pin_0.8_0.9",
    "pin_0.9_1.0",
    "pin_1.0_1.2",
    "pin_1.2_1.5",
    "pin_1.5_2.0",
    "pin_2.0_3.0",
    "pin_3.0_5.0",
    "pin_5.0_10.0"
};

//ncls Binning
const int Nnclsbin = 7;

const Double_t ncls_binning[Nnclsbin + 1] = {50, 70, 90, 110, 120, 130, 140, 160};

const Double_t nclsLims[Nnclsbin][2] = {
    {50, 70}, {70, 90}, {90, 110}, {110, 120},
    {120, 130}, {130, 140}, {140, 160}
};

const TString ncls_Title[Nnclsbin] = {
    "50 < TPCNcls < 70",
    "70 < TPCNcls < 90",
    "90 < TPCNcls < 110",
    "110 < TPCNcls < 120",
    "120 < TPCNcls < 130",
    "130 < TPCNcls < 140",
    "140 < TPCNcls < 160"
};

const TString ncls_Title_saving[Nnclsbin] = {
    "TPCNcls_50_70",
    "TPCNcls_70_90",
    "TPCNcls_90_110",
    "TPCNcls_110_120",
    "TPCNcls_120_130",
    "TPCNcls_130_140",
    "TPCNcls_140_160"
};

//Target Runlist
const std::vector<Int_t> target_runlist = {
    // LHC24aj_apass1 bath2
    // 552029, 552080, 552102, 552103, 552138, 552139, 552140, 552141, 552142, 552156, 552176, 552177, 552178, 552179, 552197, 552198, 552200,
    // 552201, 552203, 552204, 552205, 552206, 552283, 552285, 552304, 552340, 552341, 552353, 552369
    // LHC24aj_apass1 bath3
    // 552381, 552382, 552383, 552384, 552400, 552401, 552402, 552403
    // LHC24al_apass1 bath1
    // 553185, 553187, 553188, 553189, 553193, 553219, 553225, 553250, 553253, 553255, 553274, 553294, 553297, 553299, 553305
    // LHC24al_apass1 bath2
    // 553486, 553512, 553530, 553536, 553555, 553588, 553590, 553610, 553633, 553655
    // LHC24al_apass1 bath3
    // 553660, 553663, 553700, 553702, 553739, 553756, 553785, 553807, 553816, 553819, 553821, 553824, 553825, 553844, 553862, 553880, 553903
    //LHC24ao_apass1
   // 558387, 558390, 558406, 558409, 558422, 558433, 558449, 558482, 558551, 558602,
    //558606, 558615, 558627, 558633, 558656, 558676, 558685, 558726, 558744, 558750, 558757, 558783, 558801
    //LHC24af_apass1
    //550421, 550916, 550412, 550852, 550417, 550760, 550690, 550634, 550778, 550707, 550742, 550781,
    //550843, 550774, 550654, 550439, 550375, 550369, 550425, 550728, 550848, 550424, 550731
    //LHC22m
    //523142, 523148, 523182, 523186, 523298, 523308, 523397, 523399, 523401, 523541,
    //523669, 523671, 523677, 523728, 523779, 523783, 523786, 523788, 523789, 523792, 523797, 523821
    //LHC25ac_batch1
    //563182, 563183, 563279, 563291, 563317, 563335, 563348, 563509, 563523,
    //LHC25ac_batch3
    //563554, 563555, 563582, 563583, 563598, 563599, 563611, 563622, 563680, 563692, 563694, 563706, 563717, 563732, 563734, 563750, 563751
    //ah b6
    //565476, 565488, 565527, 565541, 565555, 565569, 565571, 565573, 565574, 565585, 565586, 565598, 565600, 565612, 565614, 565616, 565617, 565628, 565632,
};

#endif // CONSTANTS_H
