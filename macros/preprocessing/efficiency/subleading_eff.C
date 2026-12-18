// Sub-leading jet efficiency on the calibrated jet scale, from the merged output of dijet_ntuple.C.
//
// The efficiency of a sub-leading jet of transverse momentum pT is the Poisson probability that no other jet of the event
// hides it: p = exp( -( a1 * n(pT bin) + a2 * n(above) ) / N_events ), with the acceptance fractions a1 (jet of the same
// bin: acceptance without the away-side window and one jet area) and a2 (harder jet: acceptance without one jet area).
//
// Input:  <infile>   histograms h_caljets_<collection>_b<bunch>_f<flag> (centrality % x jet pT) and h_calevt_b<bunch>_f<flag>
//                    (events per centrality %); bunch 0 = main, 1 and 2 = the +-5 ns bunches; flag 0 = no untimed MBD tube.
// Output: <outdir>/probability_hists_AA_r03_<collection>_<variant>_<notube|main_notube>.root
//             h_pt2_correction_<1 % bin>, and per class c (0-10, 10-30, 30-50, 50-90 %): h_pt2_bin_correction_<c>,
//             h_pt2_bin_log_correction_<c>, h_jet_spectra_meas_<c>
//         <outdir>/subleading_eff_<collection>_<variant>.txt   event counts and the efficiencies of the first log bins
// notube = all three bunch classes; main_notube = main bunch only. The unfolding reads the notube file ($UNFOLD_EFF_FILE).
//
//   root -l -b -q 'subleading_eff.C+("dijetnt_rhonf_emf_div.root", "outdir")'
#ifndef _SUBLEADING_EFF_C_
#define _SUBLEADING_EFF_C_

#include <dijetana/DijetUtils.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

void subleading_eff( const std::string & infile, const std::string & outdir, const std::string & collection = "rhonf", const std::string & variant = "emf_div" )
{
    // centrality classes of the analysis [%]
    // centrality classes: CENTRALITY_EDGES of configs/analysis.config
    const std::vector< double > class_edges = DijetUtils::AnalysisConfig().get_list( "CENTRALITY_EDGES" );
    const std::vector< int > k_class_edge( class_edges.begin(), class_edges.end() );
    const int k_nclass = (int) k_class_edge.size() - 1;
    // logarithmic pT bins from 7 GeV (eight bins up to 30 GeV, continued with the same ratio)
    const int k_nlog = 15;
    double log_edge[k_nlog + 1];
    for ( int i = 0; i <= k_nlog; ++i )
    {
        log_edge[i] = 7.0 * std::pow( 30.0 / 7.0, i / 8.0 );
    }
    // linear pT bins of the counts and of the efficiency
    const int k_npt = 45;
    const double k_pt_lo = 5.0;
    const double k_pt_hi = 50.0;
    const double k_min_count_pt = 8.0; // jets below are not counted
    // acceptance fractions
    const double k_radius = 0.3;
    const double k_eta_width = 1.6;
    const double jet_area = TMath::Pi() * k_radius * k_radius;
    const double total_area = 2 * TMath::Pi() * k_eta_width;
    const double away_area = 2 * ( TMath::Pi() - 7 * TMath::Pi() / 8 ) * k_eta_width;
    const double a1 = ( total_area - away_area - jet_area ) / total_area;
    const double a2 = ( total_area - jet_area ) / total_area;

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "ERROR: cannot open " << infile << std::endl;
        gSystem -> Exit( 2 );
    }
    const int k_nbunch = 3;
    TH2D * h_jets[k_nbunch];
    TH1D * h_events[k_nbunch];
    for ( int b = 0; b < k_nbunch; ++b )
    {
        h_jets[b] = dynamic_cast< TH2D * >( f -> Get( Form( "h_caljets_%s_b%d_f0", collection.c_str(), b ) ) );
        h_events[b] = dynamic_cast< TH1D * >( f -> Get( Form( "h_calevt_b%d_f0", b ) ) );
        if ( !h_jets[b] || !h_events[b] )
        {
            std::cout << "ERROR: histograms of " << collection << " missing in " << infile << std::endl;
            gSystem -> Exit( 3 );
        }
    }

    // efficiency of every bin of prob from the jet counts and the number of events
    auto fill_probability = [ a1, a2 ]( TH1D * prob, const TH1D * counts, double nevents )
    {
        if ( nevents <= 0 )
        {
            return;
        }
        const int nbins = counts -> GetNbinsX();
        for ( int b = 1; b <= prob -> GetNbinsX(); ++b )
        {
            const int cb = counts -> GetXaxis() -> FindBin( prob -> GetBinCenter( b ) );
            const double n_same = counts -> GetBinContent( cb );
            const double n_above = counts -> Integral( cb + 1, nbins + 1 );
            const double p = std::exp( -( a1 * n_same + a2 * n_above ) / nevents );
            prob -> SetBinContent( b, p );
            prob -> SetBinError( b, p * std::sqrt( a1 * a1 * n_same + a2 * a2 * n_above ) / nevents );
        }
    };

    std::ofstream txt( outdir + "/subleading_eff_" + collection + "_" + variant + ".txt" );
    for ( int sel = 0; sel < 2; ++sel )
    {
        const std::string sel_name = sel ? "main_notube" : "notube";
        const int nbunch_used = sel ? 1 : k_nbunch;
        // the histograms booked below belong to this file and are deleted when it is closed
        TFile fout( ( outdir + "/probability_hists_AA_r03_" + collection + "_" + variant + "_" + sel_name + ".root" ).c_str(), "RECREATE" );

        // jet counts and events per 1 % of centrality
        std::vector< TH1D * > h_counts( 100 );
        std::vector< double > nevents( 100, 0 );
        for ( int c = 0; c < 100; ++c )
        {
            h_counts[c] = new TH1D( Form( "h_jet_spectra_etacut_%d", c ), ";#it{p}_{T} [GeV];Jets", k_npt, k_pt_lo, k_pt_hi );
            h_counts[c] -> Sumw2();
            for ( int b = 0; b < nbunch_used; ++b )
            {
                nevents[c] += h_events[b] -> GetBinContent( c + 1 );
                // the overflow bin is included: jets above the pT axis count as harder jets
                for ( int iy = 1; iy <= h_jets[b] -> GetNbinsY() + 1; ++iy )
                {
                    const double pt = h_jets[b] -> GetYaxis() -> GetBinCenter( iy );
                    const double v = h_jets[b] -> GetBinContent( c + 1, iy );
                    if ( pt < k_min_count_pt || v <= 0 )
                    {
                        continue;
                    }
                    const int bin = h_counts[c] -> FindBin( pt );
                    h_counts[c] -> SetBinContent( bin, h_counts[c] -> GetBinContent( bin ) + v );
                }
            }
            auto * h_prob = new TH1D( Form( "h_pt2_correction_%d", c ), ";#it{p}_{T} [GeV];Subleading Efficiency", k_npt, k_pt_lo, k_pt_hi );
            fill_probability( h_prob, h_counts[c], nevents[c] );
            h_prob -> Write();
        }

        // the centrality classes of the analysis
        for ( int c = 0; c < k_nclass; ++c )
        {
            auto * h_class_counts = new TH1D( Form( "h_jet_counts_%d", c ), ";#it{p}_{T} [GeV];Jets", k_npt, k_pt_lo, k_pt_hi );
            double class_events = 0;
            for ( int k = k_class_edge[c]; k < k_class_edge[c + 1]; ++k )
            {
                class_events += nevents[k];
                h_class_counts -> Add( h_counts[k] );
            }
            auto * h_prob = new TH1D( Form( "h_pt2_bin_correction_%d", c ), ";#it{p}_{T} [GeV];Subleading Efficiency", k_npt, k_pt_lo, k_pt_hi );
            auto * h_prob_log = new TH1D( Form( "h_pt2_bin_log_correction_%d", c ), ";#it{p}_{T} [GeV];Subleading Efficiency", k_nlog, log_edge );
            fill_probability( h_prob, h_class_counts, class_events );
            fill_probability( h_prob_log, h_class_counts, class_events );
            auto * h_spectrum = dynamic_cast< TH1D * >( h_class_counts -> Clone( Form( "h_jet_spectra_meas_%d", c ) ) );
            if ( class_events > 0 )
            {
                h_spectrum -> Scale( 1.0 / class_events, "width" );
            }
            h_prob -> Write();
            h_prob_log -> Write();
            h_spectrum -> Write();

            txt << Form( "sub-leading efficiency, %s, %s, %s, %d-%d%%, events %.0f (log bins from 7 GeV):", collection.c_str(), variant.c_str(), sel_name.c_str(), k_class_edge[c], k_class_edge[c + 1], class_events );
            for ( int b = 1; b <= 8; ++b )
            {
                txt << Form( " %.4f", h_prob_log -> GetBinContent( b ) );
            }
            txt << "\n";
        }
        fout.Close();
    }
    txt.close();
    f -> Close();
    std::cout << "wrote the efficiency files for " << collection << " " << variant << " in " << outdir << std::endl;
}

#endif
