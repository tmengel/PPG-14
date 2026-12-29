#ifndef _PP_MBD_APPLY_V1_C_
#define _PP_MBD_APPLY_V1_C_
// pp_mbd_apply_v1.C (2026-12-29): applies the MBD efficiency correction of pp_mbd_eff_v1.C to the published p+p x_J result.
// The p+p unfolding keeps only simulated events with an MBD hit, so its truth is conditional on the hit; the correction per x_J bin
// is (truth dijets of all events) / (truth dijets with the hit), normalized for a unit-area distribution (h_corr of the merge).
// The corrected distribution is renormalized to unit area over 0.28-1. Statistical errors and systematic boxes are scaled with the
// values (the relative uncertainties of the measurement do not change); the statistical uncertainty of the correction itself
// (simulation statistics) is written separately (h_rel_mbd_pp [%], mean_mbd_stat_pp) and not added to the boxes.
// <x_J> = sum of content x width x bin center, as in the stored file (checked against mean_pp before the correction).
// Inputs : ppfile  pp_final_hists_aajes_projcorr.root; mbdfile pp_mbd_eff_v1.root (h_corr, h_eff)
// Output : outfile with the same object names (read by the figure macros unchanged) plus h_corr_mbd_pp, h_eff_mbd_pp, h_rel_mbd_pp,
//          mean_pp_nombd (the value before), mean_mbd_shift_pp, mean_mbd_stat_pp; text table next to it
//   root -l -b -q 'pp_mbd_apply_v1.C("pp_final_hists_aajes_projcorr.root","pp_mbd_eff_v1.root","out/pp_final_hists_aajes_projcorr.root")'
#include <TFile.h>
#include <TGraphAsymmErrors.h>
#include <TH1D.h>
#include <TKey.h>
#include <TParameter.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int pp_mbd_apply_v1( const std::string & ppfile, const std::string & mbdfile, const std::string & outfile )
{
    auto * fp = TFile::Open( ppfile.c_str() ); auto * fm = TFile::Open( mbdfile.c_str() );
    if ( !fp || fp -> IsZombie() || !fm || fm -> IsZombie() ) { std::cout << "pp_mbd_apply_v1 - cannot open the inputs" << std::endl; return 1; }
    auto * h = dynamic_cast< TH1D * >( fp -> Get( "h_final_xj_pp_unfold_range_1_iter_1" ) );
    auto * g = dynamic_cast< TGraphAsymmErrors * >( fp -> Get( "g_final_xj_pp_systematics_range_1_iter_1" ) );
    auto * hc = dynamic_cast< TH1D * >( fm -> Get( "h_corr" ) ); auto * he = dynamic_cast< TH1D * >( fm -> Get( "h_eff" ) );
    auto * pm = dynamic_cast< TParameter< double > * >( fp -> Get( "mean_pp" ) );
    if ( !h || !g || !hc || !he || !pm ) { std::cout << "pp_mbd_apply_v1 - missing objects" << std::endl; return 1; }
    auto mean = []( const TH1 * x ) { double s = 0, m = 0; for ( int b = 1; b <= x -> GetNbinsX(); ++b ) { s += x -> GetBinContent( b ) * x -> GetBinWidth( b ); m += x -> GetBinContent( b ) * x -> GetBinWidth( b ) * x -> GetBinCenter( b ); } return s > 0 ? m / s : 0.0; };
    const double m_old = mean( h );
    std::cout << "stored mean_pp " << pm -> GetVal() << ", recomputed from the histogram " << m_old << std::endl;
    if ( std::fabs( m_old - pm -> GetVal() ) > 2e-4 ) { std::cout << "pp_mbd_apply_v1 - the mean of the histogram does not reproduce mean_pp" << std::endl; return 1; }
    auto * hn = dynamic_cast< TH1D * >( h -> Clone() ); hn -> SetDirectory( nullptr );
    double area = 0;
    for ( int b = 1; b <= h -> GetNbinsX(); ++b )
    {
        const double c = hc -> GetBinContent( hc -> FindBin( h -> GetBinCenter( b ) ) );
        hn -> SetBinContent( b, h -> GetBinContent( b ) * c ); hn -> SetBinError( b, h -> GetBinError( b ) * c );
        area += hn -> GetBinContent( b ) * hn -> GetBinWidth( b );
    }
    double area_old = 0; for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { area_old += h -> GetBinContent( b ) * h -> GetBinWidth( b ); }
    hn -> Scale( area_old / area );
    auto * gn = dynamic_cast< TGraphAsymmErrors * >( g -> Clone() );
    for ( int i = 0; i < g -> GetN(); ++i )
    {
        const int b = h -> FindBin( g -> GetPointX( i ) );
        const double r = h -> GetBinContent( b ) > 0 ? hn -> GetBinContent( b ) / h -> GetBinContent( b ) : 1.0;
        gn -> SetPointY( i, g -> GetPointY( i ) * r ); gn -> SetPointEYlow( i, g -> GetErrorYlow( i ) * r ); gn -> SetPointEYhigh( i, g -> GetErrorYhigh( i ) * r );
    }
    const double m_new = mean( hn );
    // statistical uncertainty of the correction on <x_J>: bins of the correction independent
    double v = 0;
    auto * hr = dynamic_cast< TH1D * >( hn -> Clone( "h_rel_mbd_pp" ) ); hr -> SetDirectory( nullptr ); hr -> SetTitle( ";x_{J};statistical uncertainty of the MBD correction [%]" );
    for ( int b = 1; b <= hn -> GetNbinsX(); ++b )
    {
        const int bc = hc -> FindBin( hn -> GetBinCenter( b ) );
        const double rel = hc -> GetBinContent( bc ) > 0 ? hc -> GetBinError( bc ) / hc -> GetBinContent( bc ) : 0;
        hr -> SetBinContent( b, 100 * rel ); hr -> SetBinError( b, 0 );
        const double wgt = hn -> GetBinContent( b ) * hn -> GetBinWidth( b ) / area_old;
        v += std::pow( wgt * rel * ( hn -> GetBinCenter( b ) - m_new ), 2 );
    }
    auto * fo = TFile::Open( outfile.c_str(), "RECREATE" );
    for ( auto * ko : *fp -> GetListOfKeys() )
    {
        const std::string n = ko -> GetName();
        fo -> cd();
        if ( n == "h_final_xj_pp_unfold_range_1_iter_1" ) { hn -> Write( n.c_str() ); }
        else if ( n == "g_final_xj_pp_systematics_range_1_iter_1" ) { gn -> Write( n.c_str() ); }
        else if ( n == "mean_pp" ) { TParameter< double >( "mean_pp", m_new ).Write(); }
        else { dynamic_cast< TKey * >( ko ) -> ReadObj() -> Write( n.c_str() ); }
    }
    hc -> Write( "h_corr_mbd_pp" ); he -> Write( "h_eff_mbd_pp" ); hr -> Write();
    TParameter< double >( "mean_pp_nombd", m_old ).Write(); TParameter< double >( "mean_mbd_shift_pp", m_new - m_old ).Write(); TParameter< double >( "mean_mbd_stat_pp", std::sqrt( v ) ).Write();
    fo -> Close();
    std::ofstream txt( outfile.substr( 0, outfile.rfind( '.' ) ) + "_mbd.txt" );
    txt << "# pp_mbd_apply_v1: p+p x_J before and after the MBD efficiency correction (unit area over 0.28-1)\n# x_J bin   efficiency   correction   before   after   change [%]\n";
    for ( int b = 1; b <= h -> GetNbinsX(); ++b )
    {
        const int bc = hc -> FindBin( h -> GetBinCenter( b ) );
        txt << Form( "%.3f-%.3f   %.4f +- %.4f   %.4f +- %.4f   %.4f   %.4f   %+.2f\n", h -> GetBinLowEdge( b ), h -> GetBinLowEdge( b + 1 ), he -> GetBinContent( bc ), he -> GetBinError( bc ), hc -> GetBinContent( bc ), hc -> GetBinError( bc ),
                     h -> GetBinContent( b ), hn -> GetBinContent( b ), 100 * ( hn -> GetBinContent( b ) / h -> GetBinContent( b ) - 1 ) );
    }
    txt << Form( "<x_J> before %.4f, after %.4f, shift %+.4f, statistical uncertainty of the correction %.4f\n", m_old, m_new, m_new - m_old, std::sqrt( v ) );
    txt.close();
    std::cout << Form( "<x_J> before %.4f, after %.4f, shift %+.4f +- %.4f (stat of the correction)", m_old, m_new, m_new - m_old, std::sqrt( v ) ) << std::endl << "Wrote " << outfile << std::endl;
    return 0;
}
#endif
