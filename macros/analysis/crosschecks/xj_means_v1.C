#ifndef _XJ_MEANS_V1_C_
#define _XJ_MEANS_V1_C_
// xj_means_v1.C (CEO 2026-12-17): <x_J> (0.28-1.0) and the normalised x_J of unfolded results named in a list, for the cross
// checks of the A2W candidate (inclusive vs exclusive, flavor QQ / QG+GG / MIX38 vs the reduced nominal).
// Same projection as xjSystematics_v2.C: h_flat_unfold_pt1pt2_<BAYES_ITERATIONS-1>, leading bins 8-10 (30-43.2 GeV), histo_opps::project_xj.
// files: "label=path;label=path;..." (class taken from the file); output: one line per entry on stdout and h_xj_<label> in out.root.
//   root -l -b -q 'xj_means_v1.C+("<config>","lab=file;...","<out.root>")'
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>

#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int xj_means_v1( const std::string & config,
                 const std::string & files,
                 const std::string & outfile,
                 int wlo = 8,
                 int whi = 10 )
{
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin();   // read_binning fills the measurement settings only in get_pt_bins
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || fout -> IsZombie() ) return 1;
    std::stringstream ss( files ); std::string tok;
    while ( std::getline( ss, tok, ';' ) )
    {
        const size_t e = tok.find( '=' ); if ( e == std::string::npos ) continue;
        const std::string lab = tok.substr( 0, e ), fn = tok.substr( e + 1 );
        TFile * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "XJMEAN " << lab << " missing " << fn << std::endl; continue; }
        auto * hf = (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) );
        if ( !hf ) { std::cout << "XJMEAN " << lab << " no h_flat_unfold_pt1pt2_" << it << std::endl; f -> Close(); continue; }
        TH2D h2( Form( "h2_%s", lab.c_str() ), "", nbins, ptb.data(), nbins, ptb.data() );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
        f -> Close();
        auto * hx = new TH1D( Form( "h_xj_%s", lab.c_str() ), ";x_{J};1/N dN/dx_{J}", nbins, xjb.data() );
        histo_opps::project_xj( &h2, hx, nbins, wlo, whi, sub_bin, nbins - 2 );
        double s = 0, sx = 0, sa = 0;
        for ( int b = 1; b <= nbins; ++b ) sa += hx -> GetBinContent( b );
        for ( int b = 1; b <= nbins; ++b ) { const double x = hx -> GetBinCenter( b ); if ( x < 0.28 || x > 1.0 ) continue; s += hx -> GetBinContent( b ); sx += hx -> GetBinContent( b ) * x; }
        if ( sa > 0 ) for ( int b = 1; b <= nbins; ++b ) hx -> SetBinContent( b, hx -> GetBinContent( b ) / ( sa * hx -> GetBinWidth( b ) ) );
        std::cout << "XJMEAN " << lab << " " << ( s > 0 ? sx / s : -1. ) << std::endl;
        fout -> cd(); hx -> Write();
    }
    fout -> Close();
    std::cout << "Wrote " << outfile << std::endl;
    return 0;
}

#endif
