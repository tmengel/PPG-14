#ifndef _SEPT_LADDER_READOUT_V1_C_
#define _SEPT_LADDER_READOUT_V1_C_
// sept_ladder_readout_v1.C (2026-12-22): read-out of the September ladder (docs/SEPT_LADDER.md). Per entry and class: unfolded x_J in
// the 7 bins over 0.28-1 (unit area over 0.28-1) and <x_J>, as a text table, next to the September reference values.
// Projection exactly as w2_xchk_xj_v3.C / xj_means_v1.C: h_flat_unfold_pt1pt2_<BAYES_ITERATIONS(class)-1> refilled into a TH2D on
// the pT edges, histo_opps::project_xj over the leading bins measure_region(1)-(2) (30-43.2 GeV), WITHOUT the binning correction.
// Inputs:
//   entries: "label=pattern[@config];label=pattern[@config];..." ; pattern holds %d for the class (0-3); config = the binning config
//            the run was made with (default: the argument config). The iteration index comes from that config (per class).
//   config : default binning config ($DIJET_ANA/configs/unfolding_final_v2/binning_AA.config).
//   out    : optional text file (also printed).
// Columns: the 7 x_J bins (density, unit area over 0.28-1), <x_J> over 0.28-1, and "top_all" = top bin normalized over ALL x_J bins
// (the normalization of xj_means_v1.C / block 8, for comparison). September: 30-50 % top three bins 1.829 / 1.645 / 1.077, <x_J> 0.650;
// top bin 0-10 / 10-30 / 50-90 % 1.047 / 1.143 / 2.458.
//   root -l -b -q 'sept_ladder_readout_v1.C+("sub1=/path/unfolding_hists_AA_cent_%d_r03_nominal.root")'

#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int sept_ladder_readout_v1( const std::string & entries,
                            const std::string & config = "",
                            const std::string & out    = "" )
{
    const std::string def_cfg = config.empty() ? std::string( gSystem -> Getenv( "DIJET_ANA" ) ? gSystem -> Getenv( "DIJET_ANA" ) : "." ) + "/configs/unfolding_final_v2/binning_AA.config" : config;
    const char * cname[4] = { "0-10", "10-30", "30-50", "50-90" };
    const double sept_top[4] = { 1.047, 1.143, 1.077, 2.458 };
    std::ostringstream os;
    os << std::fixed << std::setprecision( 3 );

    std::vector<std::string> list;
    {
        std::stringstream ss( entries );
        std::string e;
        while ( std::getline( ss, e, ';' ) ) if ( !e.empty() ) list.push_back( e );
    }
    if ( list.empty() ) { std::cout << "ERROR: no entries" << std::endl; return 1; }

    int nbad = 0;
    for ( int c = 0; c < 4; ++c )
    {
        os << "class " << cname[c] << " %" << std::endl;
        os << std::left << std::setw( 22 ) << "label" << std::right;
        bool header = false;
        for ( const auto & e : list )
        {
            const size_t eq = e.find( '=' );
            if ( eq == std::string::npos ) { std::cout << "ERROR: entry without '=': " << e << std::endl; return 1; }
            const std::string lab = e.substr( 0, eq );
            std::string pat = e.substr( eq + 1 ), cfg = def_cfg;
            const size_t at = pat.find( '@' );
            if ( at != std::string::npos ) { cfg = pat.substr( at + 1 ); pat = pat.substr( 0, at ); }

            read_binning rb( cfg.c_str() );
            const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations( c ) - 1;
            float fpt[64], fxj[64];
            rb.get_pt_bins( fpt );
            rb.get_xj_bins( fxj );
            const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
            std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
            for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }

            if ( !header )
            {
                for ( int b = 1; b <= nbins; ++b ) { const double x = 0.5 * ( xjb[b - 1] + xjb[b] ); if ( x > 0.28 && x < 1.0 ) os << std::setw( 8 ) << Form( "%.3f", xjb[b - 1] ); }
                os << std::setw( 8 ) << "<xJ>" << std::setw( 9 ) << "top_all" << "   (iter, file)" << std::endl;
                header = true;
            }

            const std::string fn = Form( pat.c_str(), c );
            TFile * f = TFile::Open( fn.c_str() );
            if ( !f || f -> IsZombie() ) { os << std::left << std::setw( 22 ) << lab << std::right << " MISSING " << fn << std::endl; ++nbad; continue; }
            auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
            if ( !hf ) { os << std::left << std::setw( 22 ) << lab << std::right << " no h_flat_unfold_pt1pt2_" << it << " in " << fn << std::endl; ++nbad; f -> Close(); continue; }
            TH2D h2( Form( "h2_%s_%d", lab.c_str(), c ), "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
            TH1D hx( Form( "hx_%s_%d", lab.c_str(), c ), "", nbins, xjb.data() );
            hx.SetDirectory( nullptr );
            histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
            f -> Close();

            // unit area over 0.28-1 (density), and the all-bin normalization of xj_means_v1.C for the top bin
            double s = 0, sx = 0, sa = 0;
            for ( int b = 1; b <= nbins; ++b )
            {
                const double y = hx.GetBinContent( b );
                sa += y;
                const double x = hx.GetBinCenter( b );
                if ( x < 0.28 || x > 1.0 ) continue;
                s += y; sx += y * x;
            }
            if ( s <= 0 ) { os << std::left << std::setw( 22 ) << lab << std::right << " empty projection" << std::endl; ++nbad; continue; }
            os << std::left << std::setw( 22 ) << lab << std::right;
            double top_all = 0;
            for ( int b = 1; b <= nbins; ++b )
            {
                const double x = hx.GetBinCenter( b );
                if ( x < 0.28 || x > 1.0 ) continue;
                os << std::setw( 8 ) << hx.GetBinContent( b ) / s / hx.GetBinWidth( b );
                top_all = hx.GetBinContent( b ) / sa / hx.GetBinWidth( b );   // last bin in range = top bin
            }
            os << std::setw( 8 ) << sx / s << std::setw( 9 ) << top_all << "   (" << it << ", " << fn << ")" << std::endl;
        }
        os << std::left << std::setw( 22 ) << "September (ref)" << std::right;
        if ( c == 2 ) os << "   top three 1.829 / 1.645 / 1.077, <x_J> 0.650" << std::endl;
        else os << "   top bin " << sept_top[c] << std::endl;
        os << std::endl;
    }
    std::cout << os.str();
    if ( !out.empty() )
    {
        std::ofstream fo( out );
        fo << os.str();
        std::cout << "Wrote " << out << std::endl;
    }
    return nbad > 0 ? 1 : 0;
}

#endif
