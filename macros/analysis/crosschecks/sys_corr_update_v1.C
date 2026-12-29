#ifndef _SYS_CORR_UPDATE_V1_C_
#define _SYS_CORR_UPDATE_V1_C_
// sys_corr_update_v1.C (2026-12-29): uncertainties of the Au+Au / p+p ratio per x_J bin and of <x_J>(Au+Au) - <x_J>(p+p), with the JES
// and JER taken as correlated between the systems, for a NEW systematic recipe of Au+Au. sys_signed_cov_v2.C made these for recipe v11
// from the signed JES / JER shifts (h_ratio_tot_{corr,uncorr}_cent<c> [%], h_dmean_sys_{corr,uncorr}, bin c + 1). A change of recipe
// that leaves the JES and JER parts and p+p untouched changes both by the change of the Au+Au total alone:
//   X_new^2 = X_v11^2 - T_AA,v11^2 + T_AA,new^2      (X = uncorrelated or correlated; T = Au+Au total, per bin [%] or on <x_J>)
// Inputs : corrfile  sys_signed_cov_v2.root (recipe v11); oldsys / newsys  unfold_sys_v3_projcorr.root of recipe v11 / of the new recipe
// Output : <outdir>/sys_corr_update_v1.{root,txt} with the same object names as sys_signed_cov_v2.root (read by paper_f123_drafts_v3.C)
//   root -l -b -q 'sys_corr_update_v1.C("<corrfile>","<oldsys>","<newsys>","<outdir>")'
#include <TFile.h>
#include <TH1.h>
#include <TParameter.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

int sys_corr_update_v1( const std::string & corrfile, const std::string & oldsys, const std::string & newsys, const std::string & outdir )
{
    auto * fc = TFile::Open( corrfile.c_str() ); auto * fo = TFile::Open( oldsys.c_str() ); auto * fn = TFile::Open( newsys.c_str() );
    if ( !fc || fc -> IsZombie() || !fo || fo -> IsZombie() || !fn || fn -> IsZombie() ) { std::cout << "sys_corr_update_v1 - cannot open the inputs" << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    auto par = [ & ]( TFile * f, const std::string & n ) { auto * p = dynamic_cast< TParameter< double > * >( f -> Get( n.c_str() ) ); return p ? p -> GetVal() : -1.0; };
    auto upd = []( double x, double t_old, double t_new ) { return std::sqrt( std::max( 0.0, x * x - t_old * t_old + t_new * t_new ) ); };
    auto * out = TFile::Open( ( outdir + "/sys_corr_update_v1.root" ).c_str(), "RECREATE" );
    std::ofstream txt( outdir + "/sys_corr_update_v1.txt" );
    txt << "# sys_corr_update_v1: uncertainty of <x_J>(Au+Au) - <x_J>(p+p), JES and JER uncorrelated / correlated between the systems\n"
        << "class      recipe v11 uncorr  corr   |  new recipe uncorr  corr\n";
    const char * cname[ 4 ] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    for ( const char * kind : { "corr", "uncorr" } )
    {
        auto * hd = dynamic_cast< TH1 * >( fc -> Get( Form( "h_dmean_sys_%s", kind ) ) );
        if ( !hd ) { std::cout << "sys_corr_update_v1 - no h_dmean_sys_" << kind << std::endl; return 1; }
        auto * hn = dynamic_cast< TH1 * >( hd -> Clone() ); hn -> SetDirectory( nullptr );
        for ( int c = 0; c < 4; ++c )
        {
            hn -> SetBinContent( c + 1, upd( hd -> GetBinContent( c + 1 ), par( fo, Form( "mean_sys_cent%d", c ) ), par( fn, Form( "mean_sys_cent%d", c ) ) ) );
            auto * hr = dynamic_cast< TH1 * >( fc -> Get( Form( "h_ratio_tot_%s_cent%d", kind, c ) ) );
            auto * ho = dynamic_cast< TH1 * >( fo -> Get( Form( "h_rel_tot_cent%d", c ) ) ); auto * hw = dynamic_cast< TH1 * >( fn -> Get( Form( "h_rel_tot_cent%d", c ) ) );
            if ( !hr || !ho || !hw ) { std::cout << "sys_corr_update_v1 - missing histograms of class " << c << std::endl; return 1; }
            auto * hrn = dynamic_cast< TH1 * >( hr -> Clone() ); hrn -> SetDirectory( nullptr );
            for ( int b = 1; b <= hr -> GetNbinsX(); ++b )
            {
                const int bo = ho -> FindBin( hr -> GetBinCenter( b ) );
                hrn -> SetBinContent( b, upd( hr -> GetBinContent( b ), ho -> GetBinContent( bo ), hw -> GetBinContent( bo ) ) );
            }
            out -> cd(); hrn -> Write( Form( "h_ratio_tot_%s_cent%d", kind, c ) );
        }
        out -> cd(); hn -> Write( Form( "h_dmean_sys_%s", kind ) );
    }
    auto * hc = dynamic_cast< TH1 * >( fc -> Get( "h_dmean_sys_corr" ) ); auto * hu = dynamic_cast< TH1 * >( fc -> Get( "h_dmean_sys_uncorr" ) );
    auto * nc = dynamic_cast< TH1 * >( out -> Get( "h_dmean_sys_corr" ) ); auto * nu = dynamic_cast< TH1 * >( out -> Get( "h_dmean_sys_uncorr" ) );
    for ( int c = 0; c < 4; ++c )
    {
        txt << Form( "%-9s    %.4f          %.4f |  %.4f             %.4f\n", cname[ c ], hu -> GetBinContent( c + 1 ), hc -> GetBinContent( c + 1 ), nu -> GetBinContent( c + 1 ), nc -> GetBinContent( c + 1 ) );
    }
    txt.close(); out -> Close();
    std::cout << "Wrote " << outdir << "/sys_corr_update_v1.{root,txt}" << std::endl;
    return 0;
}
#endif
