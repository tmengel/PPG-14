// note_comb_nc_bins_aajes_v1.C (note worker, 2026-12-17; Tanner: "make the plot and check").
// Per-bin change of the unfolded x_J under the combinatoric non-closure cross check (COMBPT2Up / COMBPT2Dn: subtracted data
// scaled by 1 +- delta) relative to the nominal, per centrality class. Same projection as crosschecks/w2_xchk_xj_v2.C:
// h_flat_unfold_pt1pt2_<BAYES_ITERATIONS-1>, measurement window "range" (1 = 30-43.2 GeV), histo_opps::project_xj, unit area
// over all bins; bins with 0.28 < x_J < 1 are listed.
// Input : run directory with unfolding_hists/unfolding_hists_AA_cent_<c>_r03_{nominal,COMBPT2Up,COMBPT2Dn}.root (run from it,
//         read_binning uses relative paths), binning config.
// Output: <outdir>/comb_nc_bins.txt (class, x_J bin, nominal, up / nominal - 1, down / nominal - 1; largest per class).
//   root -l -b -q 'note_comb_nc_bins_aajes_v1.C+("<config>", "<run dir>", "<out dir>")'
#ifndef _NOTE_COMB_NC_BINS_AAJES_V1_C_
#define _NOTE_COMB_NC_BINS_AAJES_V1_C_

#include <dijetana/histo_opps.h>
#include <dijetana/read_binning.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

int note_comb_nc_bins_aajes_v1( const std::string & config = "",
                                const std::string & rundir = "",
                                const std::string & outdir = ".",
                                int range                  = 1 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    const int it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int wlo = rb.get_measure_region( range );
    const int whi = rb.get_measure_region( range + 1 );
    const char * k_cent[4] = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const char * k_var[3] = { "nominal", "COMBPT2Up", "COMBPT2Dn" };

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( Form( "%s/comb_nc_bins.txt", outdir.c_str() ) );
    txt << "# run dir " << rundir << ", leading " << ptb[wlo] << "-" << ptb[whi] << " GeV, iteration index " << it << std::endl;
    txt << "# class xJ_lo xJ_hi nominal up/nom-1 down/nom-1" << std::endl;
    for ( int c = 0; c < 4; ++c )
    {
        TH1D * h_xj[3] { nullptr };
        for ( int v = 0; v < 3; ++v )
        {
            auto * f = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", rundir.c_str(), c, k_var[v] ) );
            if ( !f || f -> IsZombie() ) { std::cout << "note_comb_nc_bins_aajes_v1 - cannot open " << k_var[v] << " class " << c << std::endl; return 1; }
            auto * h_flat = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
            if ( !h_flat ) { std::cout << "note_comb_nc_bins_aajes_v1 - no unfolded histogram in " << k_var[v] << std::endl; return 1; }
            TH2D h2( Form( "h2_%d_%d", c, v ), "", nbins, ptb.data(), nbins, ptb.data() );
            h2.SetDirectory( nullptr );
            for ( int ib = 0; ib < nbins * nbins; ++ib ) { h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), h_flat -> GetBinContent( ib + 1 ) ); }
            h_xj[v] = new TH1D( Form( "h_xj_%d_%d", c, v ), "", nbins, xjb.data() );
            h_xj[v] -> SetDirectory( nullptr );
            histo_opps::project_xj( &h2, h_xj[v], nbins, wlo, whi, sub_bin, nbins - 2 );
            h_xj[v] -> Scale( 1. / h_xj[v] -> Integral(), "width" );
            f -> Close();
        }
        double largest = 0., at = 0.;
        for ( int b = 1; b <= nbins; ++b )
        {
            const double x = h_xj[0] -> GetBinCenter( b );
            const double n = h_xj[0] -> GetBinContent( b );
            if ( x < 0.28 || x > 1.0 || n <= 0 ) { continue; }
            const double up = h_xj[1] -> GetBinContent( b ) / n - 1.;
            const double dn = h_xj[2] -> GetBinContent( b ) / n - 1.;
            txt << Form( "%s %.3f %.3f %.4f %+.4f %+.4f", k_cent[c], xjb[b - 1], xjb[b], n, up, dn ) << std::endl;
            const double m = std::max( std::fabs( up ), std::fabs( dn ) );
            if ( m > largest ) { largest = m; at = x; }
        }
        txt << Form( "# %s largest |change| %.4f at x_J = %.3f", k_cent[c], largest, at ) << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/comb_nc_bins.txt" << std::endl;
    return 0;
}

#endif
