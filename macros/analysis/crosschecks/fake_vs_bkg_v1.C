// fake_vs_bkg_v1.C
//
// Purpose: compare, per reco (pT1, pT2) cell of the final_v2 nominal, the yield that the data procedure would extract from the
//   simulation (exclusive window minus combinatoric background, divided by the Poisson masking efficiency) with the reco yield
//   the response itself carries (matched-only pair, matched + fakes), and compare data and simulation in normalization-free
//   ratios (background / window, sideband / window) and in absolute pair rates per minimum-bias event.
// Inputs:
//   - fills of comb_closure_fill_v11.C (13 samples, scale suffix _s0): h_ex_all / h_ex_MM (window, sideband), h_respM, h_truth, h_nev
//   - comb_closure_sim.txt (comb_closure_sim_v1.C): simulation background B(a) per cell (level from the sideband, simulation trend)
//   - final_v2 nominal: response_matrix_AA_cent_<c>_r03_nominal.root (h_flat_response, h_flat_fake_by_truth, h_reco_flat),
//     background_hists_AA_cent_<c>_r03.root (data h_dphi_exclusive_i_j and the stored data fit ffit_i_j),
//     unfolding_hists_AA_cent_<c>_r03_nominal.root (h_data_flat_pt1pt2), probability_hists_AA_r03.root (h_pt2_bin_log_correction_<c>)
// Outputs: fake_vs_bkg_v1.txt and PDFs in outdir.
// Choices: the data background is the chain's own (EFF_PER_PAIR line of the data-stage log; stored ffit if absent); cell yields of
//   the flat histograms are the sum of both halves off the diagonal and the diagonal bin as is (data and response conventions
//   agree within a file). Absolute simulation rates take sigma per unit weight = XSEC(jet30) / N(jet30) and the class fraction from
//   the jet30 fill (h_truth_c / h_nev bin 1, no window correction); N_coll and sigma_NN are assumed Glauber values (stated in the
//   output), the simulation has no quenching. The double ratio to 50-90 % cancels the cross-section units and the class fraction.

#ifndef _FAKE_VS_BKG_V1_C_
#define _FAKE_VS_BKG_V1_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int fake_vs_bkg_v1( const std::string & filldir = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_combclosure_20261223/fill",
                    const std::string & simtxt  = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/comb_closure_sim_v1/comb_closure_sim.txt",
                    const std::string & rundir  = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_20261221/runs/nominal",
                    const std::string & outdir  = "/sphenix/user/tmengel/ppg14/slides/nagle_review_ceo_20261221/plots/final_v2/fake_vs_bkg_v1" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncl = 4, k_nb = 15, k_ilo = 7, k_ihi = 9;
    const double edges[ 16 ] = { 7, 8.40, 10.07, 12.08, 14.49, 17.38, 20.85, 25.01, 30.0, 35.99, 43.16, 51.78, 62.1, 74.5, 89.4, 107.2 };
    const char * cname[ k_ncl ] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double n_mb[ k_ncl ] = { 70594500., 155562575., 153284487., 305671420. };
    // assumed Glauber values (Au+Au 200 GeV), not from this repository
    const double n_coll[ k_ncl ] = { 960., 660., 300., 55. };
    const double sigma_nn_mb = 42.0;
    const double xsec30 = 2.505e-9; // config XSEC of jet30; unit not stated in the config (barn assumed, see README)
    const std::vector< std::string > samples = { "jet10", "jet10e", "jet10m", "jet10n", "jet15e", "jet15n", "jet20", "jet20e",
                                                 "jet30", "jet30e", "jet40e", "jet50e", "jet5" };
    const double cut = 7.0 * TMath::Pi() / 8.0;

    // ------------------------------------------------------------------ simulation fills, summed
    std::map< std::string, TH1 * > hs;
    double t30[ k_ncl ] = { 0 }, nev30 = 0;
    for ( const auto & s : samples )
    {
        auto * f = TFile::Open( ( filldir + "/" + s + ".root" ).c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "fake_vs_bkg_v1 - bad file " << s << std::endl;
            return 1;
        }
        for ( int c = 0; c < k_ncl; ++c )
        {
            for ( int i = k_ilo; i <= k_ihi; ++i ) for ( int j = 0; j <= i; ++j ) for ( const std::string & k : { "all", "MM" } )
            {
                const std::string nm = Form( "h_ex_%s_c%d_%d_%d_s0", k.c_str(), c, i, j );
                auto * h = (TH1 *) f -> Get( nm.c_str() );
                if ( !h ) { std::cout << "fake_vs_bkg_v1 - missing " << nm << " in " << s << std::endl; return 1; }
                if ( !hs.count( nm ) ) { hs[ nm ] = (TH1 *) h -> Clone( ( nm + "_sum" ).c_str() ); hs[ nm ] -> SetDirectory( nullptr ); }
                else hs[ nm ] -> Add( h );
            }
            const std::string nr = Form( "h_respM_c%d", c );
            auto * hr = (TH2 *) f -> Get( nr.c_str() );
            if ( !hr ) { std::cout << "fake_vs_bkg_v1 - missing " << nr << std::endl; return 1; }
            auto * px = hr -> ProjectionX( Form( "%s_%s_px", nr.c_str(), s.c_str() ) );
            if ( !hs.count( nr ) ) { hs[ nr ] = (TH1 *) px -> Clone( ( nr + "_sum" ).c_str() ); hs[ nr ] -> SetDirectory( nullptr ); }
            else hs[ nr ] -> Add( px );
            if ( s == "jet30" ) t30[ c ] = ( (TH1 *) f -> Get( Form( "h_truth_c%d", c ) ) ) -> Integral();
        }
        if ( s == "jet30" ) nev30 = ( (TH1 *) f -> Get( "h_nev" ) ) -> GetBinContent( 1 );
        f -> Close();
    }

    // ------------------------------------------------------------------ simulation background B(a) from comb_closure_sim.txt
    std::map< std::string, double > bsim;
    {
        std::ifstream in( simtxt );
        if ( !in ) { std::cout << "fake_vs_bkg_v1 - cannot read " << simtxt << std::endl; return 1; }
        std::string line; int c = -1, i = -1, j = 0;
        while ( std::getline( in, line ) )
        {
            if ( line.rfind( "===== integrated", 0 ) == 0 ) break;
            if ( line.rfind( "=====", 0 ) == 0 ) { ++c; i = k_ilo - 1; continue; }
            if ( line.rfind( "-- pT1", 0 ) == 0 ) { ++i; j = 0; continue; }
            if ( c < 0 || line.find( "pT2[GeV]" ) != std::string::npos || line.empty() ) continue;
            std::istringstream ss( line );
            std::string rng; double v22, v33, neff, w, mm, ba;
            if ( !( ss >> rng >> v22 >> v33 >> neff >> w >> mm >> ba ) ) continue;
            ++j;
            bsim[ Form( "%d_%d_%d", c, i, j ) ] = ba;
            bsim[ Form( "W%d_%d_%d", c, i, j ) ] = w;
        }
    }

    auto win = [ & ]( TH1 * h ) { return h -> Integral( h -> FindBin( cut + 1e-6 ), h -> GetNbinsX() ); };
    auto sbpb = [ & ]( TH1 * h ) { const int a = h -> FindBin( 0.8 ), b = h -> FindBin( 2.5 ); return h -> Integral( a, b ) / ( b - a + 1 ); };
    auto cell = [ & ]( TH1 * h, int i, int j ) { const double v = h -> GetBinContent( i + k_nb * j + 1 ); return i == j ? v : v + h -> GetBinContent( j + k_nb * i + 1 ); };
    auto cell2 = [ & ]( TH2 * h, int i, int j ) {
        const double v = h -> Integral( i + k_nb * j + 1, i + k_nb * j + 1, 0, -1 );
        return i == j ? v : v + h -> Integral( j + k_nb * i + 1, j + k_nb * i + 1, 0, -1 ); };

    std::ofstream out( outdir + "/fake_vs_bkg_v1.txt" );
    out << "# fake_vs_bkg_v1: per reco cell (pT1 bin i, pT2 bin j). Simulation (sum of 13 fills, response weights): W = exclusive window pairs\n"
        << "# (dphi >= 7pi/8), MM = window pairs with both legs truth-matched, U = W - MM, B = background B(a) of comb_closure_sim.txt,\n"
        << "# S = W - B, effP = Poisson masking efficiency of the data (h_pt2_bin_log_correction_<c>, bin j), a = S / effP (data-like yield),\n"
        << "# b = h_respM (matched-only reco pair, the response's pair, before spike cut), effT = MM / b.\n"
        << "# Response file (same class): R = h_reco_flat (matched + fake), F = fake, M = matched, k = R / b (normalization between file and fills).\n"
        << "# Data: Wd = window pairs, SBd = sideband per bin (0.8-2.5), Bd = background of the chain (datastage log, EFF_PER_PAIR line), Sd = Wd - Bd,\n"
        << "# Dflat = h_data_flat cell (unfolding input, efficiency-weighted). v22 d = v22 the chain fixed (trend); S-, S+ = (Wd - B) / Sd with v22 -+ 0.03\n"
        << "# (level kept on the sideband). Note: the nominal response file is reweighted to the prior, so k = R / b is not a normalization check;\n"
        << "# k2 = same with the PRIMER2 response (no prior update, plain simulation truth).\n"
        << "# (unfolding input). Ratios: sim a/b; B/W and SB/W in data and simulation.\n";

    // collectors for the figures: [c][i - k_ilo] vectors over j
    std::vector< double > g_ab[ k_ncl ][ 3 ], g_x[ k_ncl ][ 3 ], g_abe[ k_ncl ][ 3 ];
    std::vector< double > g_bws[ k_ncl ][ 3 ], g_bwd[ k_ncl ][ 3 ], g_uws[ k_ncl ][ 3 ], g_sbs[ k_ncl ][ 3 ], g_sbd[ k_ncl ][ 3 ];
    std::vector< double > g_effT[ k_ncl ], g_effP[ k_ncl ], g_effx[ k_ncl ];
    double lead_d[ k_ncl ][ 3 ] = { { 0 } }, lead_s[ k_ncl ][ 3 ] = { { 0 } };

    for ( int c = 0; c < k_ncl; ++c )
    {
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * fb = TFile::Open( Form( "%s/unfolding_hists/background_hists_AA_cent_%d_r03.root", rundir.c_str(), c ) );
        auto * fu = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        auto * fp = TFile::Open( Form( "%s/unfolding_hists/probability_hists_AA_r03.root", rundir.c_str() ) );
        if ( !fr || fr -> IsZombie() || !fb || fb -> IsZombie() || !fu || fu -> IsZombie() || !fp || fp -> IsZombie() )
        {
            std::cout << "fake_vs_bkg_v1 - bad nominal file in class " << c << std::endl;
            return 1;
        }
        auto * fr2 = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", rundir.c_str(), c ) );
        auto * hR2 = ( fr2 && !fr2 -> IsZombie() ) ? (TH1 *) fr2 -> Get( "h_reco_flat_pt1pt2" ) : nullptr;
        auto * hR = (TH1 *) fr -> Get( "h_reco_flat_pt1pt2" );
        auto * hM = (TH2 *) fr -> Get( "h_flat_response_pt1pt2" );
        auto * hF = (TH2 *) fr -> Get( "h_flat_fake_by_truth_pt1pt2" );
        auto * hD = (TH1 *) fu -> Get( "h_data_flat_pt1pt2" );
        auto * he = (TH1 *) fp -> Get( Form( "h_pt2_bin_log_correction_%d", c ) );
        auto * hb = hs[ Form( "h_respM_c%d", c ) ];
        // chain values per cell from the data-stage log: background and weighted signal (EFF_PER_PAIR), fixed v22 / v33 (trend)
        std::map< std::string, double > lg;
        {
            std::ifstream in( Form( "%s/logs/chain/datastage_cent%d.log", rundir.c_str(), c ) );
            std::string line;
            while ( std::getline( in, line ) )
            {
                int ii, jj; double s0, s1, w0, w1, bk, mw, v;
                if ( sscanf( line.c_str(), "EFF_PER_PAIR bin %d,%d: signal %lf -> %lf (window %lf, weighted %lf, background %lf x %lf)", &ii, &jj, &s0, &s1, &w0, &w1, &bk, &mw ) == 8 )
                { lg[ Form( "B%d_%d", ii, jj ) ] = bk; lg[ Form( "S%d_%d", ii, jj ) ] = s1; }
                else if ( sscanf( line.c_str(), "FLOW_A2_TREND bin %d,%d: a2 fixed to %lf", &ii, &jj, &v ) == 3 ) lg[ Form( "v2%d_%d", ii, jj ) ] = v;
                else if ( sscanf( line.c_str(), "FLOW_A3_TREND bin %d,%d: a3 fixed to %lf", &ii, &jj, &v ) == 3 ) lg[ Form( "v3%d_%d", ii, jj ) ] = v;
            }
        }
        if ( !hR || !hM || !hF || !hD || !he )
        {
            std::cout << "fake_vs_bkg_v1 - missing histogram in class " << c << std::endl;
            return 1;
        }
        out << "\n===== " << cname[ c ] << "  (N_MB " << n_mb[ c ] << ") =====\n";
        for ( int i = k_ilo; i <= k_ihi; ++i )
        {
            out << Form( "-- pT1 %.1f-%.1f GeV\n", edges[ i ], edges[ i + 1 ] );
            out << Form( "%-11s %10s %10s %10s %10s %10s %6s %10s %10s %6s %6s | %10s %10s %10s %6s %6s | %9s %9s %9s %9s %9s | %6s %6s %6s %6s %6s\n",
                         "pT2", "W", "MM", "U", "B", "S", "effP", "a", "b", "a/b", "effT", "R", "F", "M", "k=R/b", "k2",
                         "Wd", "SBd/bin", "Bd", "Sd", "Dflat", "B/W s", "B/W d", "U/W s", "SB/W s", "SB/W d", "v22 d", "S-", "S+" );
            for ( int j = 0; j <= i; ++j )
            {
                auto * hw = hs[ Form( "h_ex_all_c%d_%d_%d_s0", c, i, j ) ];
                auto * hm = hs[ Form( "h_ex_MM_c%d_%d_%d_s0", c, i, j ) ];
                auto * hd = (TH1 *) fb -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) );
                auto * ff = (TF1 *) fb -> Get( Form( "ffit_%d_%d", i, j ) );
                if ( !hd ) { std::cout << "fake_vs_bkg_v1 - missing data dphi " << i << " " << j << std::endl; return 1; }
                const double W = win( hw ), MM = win( hm ), U = W - MM, SB = sbpb( hw );
                const double Wd = win( hd ), SBd = sbpb( hd );
                lead_d[ c ][ i - k_ilo ] += hd -> Integral();
                lead_s[ c ][ i - k_ilo ] += hw -> Integral();
                if ( j == 0 ) continue; // sub-leading underflow (7-8.4 GeV): not a measurement cell
                const double bw = hd -> GetBinWidth( 1 );
                const std::string lk = Form( "%d_%d", i, j );
                const double Bd = lg.count( "B" + lk ) ? lg[ "B" + lk ] : ( ff ? ff -> Integral( cut, TMath::Pi() ) / bw : -1 );
                // sensitivity of the data signal to v22: background with v22 +- 0.03, level fixed by the sideband
                const double v2 = lg.count( "v2" + lk ) ? lg[ "v2" + lk ] : 0, v3 = lg.count( "v3" + lk ) ? lg[ "v3" + lk ] : 0;
                auto shint = [ & ]( double x2, double x3, double a, double b2 ) { return ( b2 - a ) + x2 * ( std::sin( 2 * b2 ) - std::sin( 2 * a ) ) + 2.0 * x3 / 3.0 * ( std::sin( 3 * b2 ) - std::sin( 3 * a ) ); };
                const double sa = hd -> GetBinLowEdge( hd -> FindBin( 0.8 ) ), sbh = hd -> GetBinLowEdge( hd -> FindBin( 2.5 ) + 1 );
                auto bvar = [ & ]( double x2 ) { return Bd * ( shint( x2, v3, cut, TMath::Pi() ) / shint( x2, v3, sa, sbh ) ) / ( shint( v2, v3, cut, TMath::Pi() ) / shint( v2, v3, sa, sbh ) ); };
                const double sdn = ( Wd - bvar( std::max( 0.0, v2 - 0.03 ) ) ) / ( Wd - Bd ), sup = ( Wd - bvar( v2 + 0.03 ) ) / ( Wd - Bd );
                const std::string key = Form( "%d_%d_%d", c, i, j );
                const double B = bsim.count( key ) ? bsim[ key ] : -1;
                if ( bsim.count( "W" + key ) && std::fabs( bsim[ "W" + key ] / W - 1 ) > 0.01 )
                    std::cout << "fake_vs_bkg_v1 - WARNING window mismatch " << key << ": " << W << " vs table " << bsim[ "W" + key ] << std::endl;
                const double S = W - B, effP = he -> GetBinContent( j + 1 ), a = S / effP;
                const double b = hb -> GetBinContent( i * k_nb + j + 1 );
                const double R = cell( hR, i, j ), M = cell2( hM, i, j ), F = cell2( hF, i, j ), D = cell( hD, i, j );
                // relative error of a/b from Sumw2 of W, MM-independent: sigma(W) and sigma(sideband level) ~ sigma(W) * B / W (approx.)
                double ew = 0; hw -> IntegralAndError( hw -> FindBin( cut + 1e-6 ), hw -> GetNbinsX(), ew );
                const double ea = std::sqrt( ew * ew + std::pow( ew * B / std::max( W, 1e-9 ), 2 ) ) / effP;
                out << Form( "%5.1f-%-5.1f %10.4g %10.4g %10.4g %10.4g %10.4g %6.3f %10.4g %10.4g %6.3f %6.3f | %10.4g %10.4g %10.4g %6.3f %6.3f | %9.4g %9.4g %9.4g %9.4g %9.4g | %6.3f %6.3f %6.3f %6.3f %6.3f | %6.3f %6.3f %6.3f\n",
                             edges[ j ], edges[ j + 1 ], W, MM, U, B, S, effP, a, b, a / b, MM / b, R, F, M, R / b, hR2 ? cell( hR2, i, j ) / b : -1,
                             Wd, SBd, Bd, Wd - Bd, D, B / W, Bd / Wd, U / W, SB / W, SBd / Wd, v2, sdn, sup );
                const int ii = i - k_ilo;
                const double x = 0.5 * ( edges[ j ] + edges[ j + 1 ] );
                g_x[ c ][ ii ].push_back( x ); g_ab[ c ][ ii ].push_back( a / b ); g_abe[ c ][ ii ].push_back( ea / b );
                g_bws[ c ][ ii ].push_back( B / W ); g_bwd[ c ][ ii ].push_back( Bd / Wd ); g_uws[ c ][ ii ].push_back( U / W );
                g_sbs[ c ][ ii ].push_back( SB / W ); g_sbd[ c ][ ii ].push_back( SBd / Wd );
                if ( i == k_ilo ) { g_effx[ c ].push_back( x ); g_effT[ c ].push_back( MM / b ); g_effP[ c ].push_back( effP ); }
            }
        }
        if ( fr2 ) fr2 -> Close();
        fr -> Close(); fb -> Close(); fu -> Close(); fp -> Close();
    }

    // ------------------------------------------------------------------ absolute rates of exclusive pairs per leading bin
    out << "\n===== exclusive pairs (any sub-leading >= 7 GeV, all dphi) per MB event, per leading bin =====\n"
        << "# data: sum of h_dphi_exclusive_i_j over j = 0..i (unweighted, after the data event cuts) / N_MB.\n"
        << "# simulation: sum of h_ex_all over j (weights of the response, jet30 weight 1) x sigma30 / (N30 x f_c) x N_coll / sigma_NN,\n"
        << "#   f_c = h_truth_c(jet30) / h_nev(jet30, bin 1 = events read), sigma30 = " << xsec30 << " (barn assumed), sigma_NN = " << sigma_nn_mb << " mb,\n"
        << "#   N_coll assumed 960 / 660 / 300 / 55. No quenching in the simulation. dr = (data / sim) / (data / sim in 50-90 %).\n";
    out << "# N30 = " << nev30 << ", f_c = " << t30[ 0 ] / nev30 << " " << t30[ 1 ] / nev30 << " " << t30[ 2 ] / nev30 << " " << t30[ 3 ] / nev30 << "\n";
    out << Form( "%-8s %-12s %12s %12s %8s %8s\n", "class", "pT1", "data/MB", "sim/MB", "d/s", "dr" );
    double ratio[ k_ncl ][ 3 ];
    for ( int c = 0; c < k_ncl; ++c ) for ( int ii = 0; ii < 3; ++ii )
    {
        const double fc = t30[ c ] / nev30;
        const double sim = lead_s[ c ][ ii ] * ( xsec30 * 1e3 ) / ( nev30 * fc ) * n_coll[ c ] / sigma_nn_mb;
        ratio[ c ][ ii ] = ( lead_d[ c ][ ii ] / n_mb[ c ] ) / sim;
    }
    for ( int c = 0; c < k_ncl; ++c ) for ( int ii = 0; ii < 3; ++ii )
    {
        const double fc = t30[ c ] / nev30;
        const double sim = lead_s[ c ][ ii ] * ( xsec30 * 1e3 ) / ( nev30 * fc ) * n_coll[ c ] / sigma_nn_mb;
        out << Form( "%-8s %4.1f-%-7.1f %12.4g %12.4g %8.3f %8.3f\n", cname[ c ], edges[ ii + k_ilo ], edges[ ii + k_ilo + 1 ],
                     lead_d[ c ][ ii ] / n_mb[ c ], sim, ratio[ c ][ ii ], ratio[ c ][ ii ] / ratio[ 3 ][ ii ] );
    }
    out.close();
    std::cout << "Wrote " << outdir << "/fake_vs_bkg_v1.txt" << std::endl;

    // ------------------------------------------------------------------ figures
    const int col[ 3 ] = { kBlack, kAzure + 2, kRed + 1 };
    const int mk[ 3 ] = { 20, 21, 33 };
    auto label = [ & ]( int c, const char * extra, bool sim )
    {
        TLatex l; l.SetNDC(); l.SetTextSize( 0.045 );
        l.DrawLatex( 0.20, 0.88, sim ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.038 );
        l.DrawLatex( 0.20, 0.83, sim ? "PYTHIA 8 + HIJING, Au+Au 200 GeV" : "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( 0.20, 0.78, Form( "anti-k_{t} R = 0.3, %s, %s", cname[ c ], extra ) );
    };
    auto graph = [ & ]( const std::vector< double > & x, const std::vector< double > & y, const std::vector< double > * e, int k, double dx )
    {
        auto * g = new TGraphErrors( x.size() );
        for ( size_t n = 0; n < x.size(); ++n ) { g -> SetPoint( n, x[ n ] + dx, y[ n ] ); g -> SetPointError( n, 0, e ? ( *e )[ n ] : 0 ); }
        g -> SetMarkerStyle( mk[ k ] ); g -> SetMarkerColor( col[ k ] ); g -> SetLineColor( col[ k ] ); g -> SetMarkerSize( 1.2 );
        return g;
    };
    for ( int c = 0; c < k_ncl; ++c )
    {
        // a / b
        auto * cv = new TCanvas( Form( "c_ab_%d", c ), "", 500, 500 );
        auto * fr = cv -> DrawFrame( 7, 0, 45, 3.0, ";reco p_{T,2} [GeV];(W - B) / #varepsilon_{P} / response reco pair" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        TLine one( 7, 1, 45, 1 ); one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.Draw();
        TLegend lg( 0.55, 0.62, 0.93, 0.76 ); lg.SetBorderSize( 0 ); lg.SetFillStyle( 0 ); lg.SetTextSize( 0.035 );
        for ( int ii = 0; ii < 3; ++ii )
        {
            auto * g = graph( g_x[ c ][ ii ], g_ab[ c ][ ii ], &g_abe[ c ][ ii ], ii, 0.2 * ( ii - 1 ) ); g -> Draw( "P" );
            lg.AddEntry( g, Form( "p_{T,1} %.0f-%.0f GeV", edges[ ii + k_ilo ], edges[ ii + k_ilo + 1 ] ), "p" );
        }
        lg.Draw(); label( c, "exclusive", true ); cv -> RedrawAxis();
        cv -> SaveAs( Form( "%s/ab_vs_pt2_cent%d.pdf", outdir.c_str(), c ) );

        // B / W and SB / W, data vs simulation, pT1 25-30
        auto * cw = new TCanvas( Form( "c_bw_%d", c ), "", 500, 500 );
        auto * fw = cw -> DrawFrame( 7, 0, 32, 2.0, ";reco p_{T,2} [GeV];fraction of window pairs" );
        fw -> GetXaxis() -> SetNdivisions( 505 );
        TLegend lw( 0.36, 0.55, 0.90, 0.70 ); lw.SetBorderSize( 0 ); lw.SetFillStyle( 0 ); lw.SetTextSize( 0.033 );
        auto * g1 = graph( g_x[ c ][ 0 ], g_bwd[ c ][ 0 ], nullptr, 0, 0 ); g1 -> Draw( "PL" ); lw.AddEntry( g1, "data B / W (stored fit)", "pl" );
        auto * g2 = graph( g_x[ c ][ 0 ], g_bws[ c ][ 0 ], nullptr, 1, 0 ); g2 -> SetMarkerStyle( 25 ); g2 -> Draw( "PL" ); lw.AddEntry( g2, "simulation B / W", "pl" );
        auto * g3 = graph( g_x[ c ][ 0 ], g_uws[ c ][ 0 ], nullptr, 2, 0 ); g3 -> SetMarkerStyle( 27 ); g3 -> Draw( "PL" ); lw.AddEntry( g3, "sim. unmatched (W - MM) / W", "pl" );
        lw.Draw(); label( c, "p_{T,1} 25-30 GeV", false ); cw -> RedrawAxis();
        cw -> SaveAs( Form( "%s/bw_data_sim_lead25-30_cent%d.pdf", outdir.c_str(), c ) );

        // efficiency
        auto * ce = new TCanvas( Form( "c_eff_%d", c ), "", 500, 500 );
        auto * fe = ce -> DrawFrame( 7, 0, 32, 2.0, ";reco p_{T,2} [GeV];masking efficiency" );
        fe -> GetXaxis() -> SetNdivisions( 505 );
        TLegend le( 0.36, 0.59, 0.90, 0.70 ); le.SetBorderSize( 0 ); le.SetFillStyle( 0 ); le.SetTextSize( 0.033 );
        auto * e1 = graph( g_effx[ c ], g_effP[ c ], nullptr, 0, 0 ); e1 -> Draw( "PL" ); le.AddEntry( e1, "Poisson #varepsilon_{P} (data)", "pl" );
        auto * e2 = graph( g_effx[ c ], g_effT[ c ], nullptr, 1, 0 ); e2 -> SetMarkerStyle( 25 ); e2 -> Draw( "PL" ); le.AddEntry( e2, "sim. MM / matched-only pair", "pl" );
        le.Draw(); label( c, "p_{T,1} 25-30 GeV", true ); ce -> RedrawAxis();
        ce -> SaveAs( Form( "%s/eff_true_vs_poisson_lead25-30_cent%d.pdf", outdir.c_str(), c ) );
    }
    return 0;
}

#endif
