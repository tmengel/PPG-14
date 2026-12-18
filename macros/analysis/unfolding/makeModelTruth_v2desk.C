// makeModelTruth_v2desk.C (desk work-sphnxuser03, 2026-12-17): makeModelTruth_AA.C with a selectable BASE. base = "sim" is the original
// (the simulation truth PRIMER2 reweighted to the model x_J: the model's x_J on the PYTHIA leading-jet spectrum); base = "data" reweights
// the nominal prior target instead, the data's primer result (unfolding_hists_AA_cent_<c>_r03_PRIMER2_nominal.root, h_flat_unfold_pt1pt2_<k>,
// k = PRIOR_TARGET_ITERATIONS - 1): the model's x_J on the DATA's leading-jet spectrum. Reason (12-17): with base sim, a JEWEL prior less
// imbalanced than the data made the result more imbalanced; the PYTHIA leading spectrum of the target (the data's is much steeper) dominated.
// Pseudo-truth with a model's x_J shape for the prior closure (2026-11-20): the simulation truth (PRIMER2, flat pT1 x pT2) is
// reweighted, one weight per pT-bin separation and applied in every leading bin, until its x_J over the measurement range matches the
// model curve (JEWEL or Hybrid histograms of the September analysis; bins without model content keep weight 1). Written in the
// format priorClosure_AA.C reads: unfolding_hists/unfolding_hists_AA_cent_<c>_r03_<tag>.root : h_flat_unfold_pt1pt2_1.
//   root -l -b -q 'makeModelTruth_AA.C("configs/binning_AA.config", 0, "JEWEL_xj_centrality.root", "h1_medium_0_10", "JEWELMED")'
#ifndef _MAKEMODELTRUTH_V2DESK_C_
#define _MAKEMODELTRUTH_V2DESK_C_

#include <dijetana/read_binning.h>

#include <TSystem.h>
#include <dijetana/histo_opps.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <iostream>
#include <string>
#include <vector>
int makeModelTruth_v2desk( const char * config, const int cent, const char * mfile, const char * mhist, const char * tag, const char * base = "data" )
{
    read_binning rb( config ); const int nbins = rb.get_nbins(), nb2 = nbins * nbins; float ipt[64], ixj[64]; rb.get_pt_bins( ipt ); rb.get_xj_bins( ixj );
    const int sub_bin = rb.get_measure_subleading_bin(), lo = rb.get_measure_region( 1 ), hi = rb.get_measure_region( 2 );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 ); for ( int i = 0; i <= nbins; ++i ) { ptb[i] = ipt[i]; xjb[i] = ixj[i]; }
    const bool on_data = std::string( base ) == "data";
    TFile * fr = on_data ? TFile::Open( Form( "unfolding_hists/unfolding_hists_AA_cent_%d_r03_PRIMER2_nominal.root", cent ) )
                         : TFile::Open( Form( "response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", cent ) );
    if ( !fr || fr->IsZombie() ) return 1;
    const std::string bname = on_data ? Form( "h_flat_unfold_pt1pt2_%d", rb.get_prior_target_iterations() - 1 ) : std::string( "h_truth_flat_pt1pt2" );
    TH1D * T = (TH1D *) fr->Get( bname.c_str() ); if ( !T ) { std::cerr << "no " << bname << std::endl; return 1; } T = (TH1D *) T->Clone( "T_base" ); T->SetDirectory( 0 ); fr->Close();
    for ( int k = 1; k <= T->GetNbinsX(); ++k ) if ( T->GetBinContent( k ) < 0 ) T->SetBinContent( k, 0 );
    std::cout << "MODELTRUTH base " << ( on_data ? "data primer " : "simulation truth " ) << bname << std::endl;
    TFile * fm = mfile[0] == '/' ? TFile::Open( mfile ) : TFile::Open( Form( "%s/%s", gSystem->Getenv( "MODEL_TRUTH_DIR" ) ? gSystem->Getenv( "MODEL_TRUTH_DIR" ) : ".", mfile ) );   /* 2026-11-21: an absolute path is used as given */ if ( !fm || fm->IsZombie() ) return 1;
    TH1D * M = (TH1D *) fm->Get( mhist ); if ( !M ) { std::cerr << "no " << mhist << std::endl; return 1; } M->SetDirectory( 0 ); fm->Close();
    auto xj = [&]( const TH1D * U ) { TH2D h2( "h2", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 ); for ( int ib = 0; ib < nb2; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), U->GetBinContent( ib + 1 ) );
        TH1D hx( "hx", "", nbins, xjb.data() ); hx.SetDirectory( 0 ); histo_opps::project_xj( &h2, &hx, nbins, lo, hi, sub_bin, nbins - 2 ); std::vector< double > v( nbins + 1, 0. ); for ( int b = 1; b <= nbins; ++b ) v[b] = hx.GetBinContent( b ); return v; };
    std::vector< double > m( nbins + 1, 0. ); for ( int b = 1; b <= nbins; ++b ) { const double x = 0.5 * ( xjb[b - 1] + xjb[b] ); const int mb = M->FindBin( x ); if ( x > 0.281 && mb >= 1 && mb <= M->GetNbinsX() ) m[b] = M->GetBinContent( mb ) * ( xjb[b] - xjb[b - 1] ); }
    std::vector< double > r( nbins, 1.0 ); TH1D * U = (TH1D *) T->Clone( "h_flat_unfold_pt1pt2_1" ); U->SetDirectory( 0 );
    for ( int it = 0; it < 40; ++it )
    {
        for ( int k = 0; k < nb2; ++k ) { const int a = k / nbins, b = k % nbins; U->SetBinContent( k + 1, T->GetBinContent( k + 1 ) * r[std::abs( a - b )] ); }
        const auto t = xj( U ); double st = 0, sm = 0; for ( int b = 1; b <= nbins; ++b ) if ( m[b] > 0 && t[b] > 0 ) { st += t[b]; sm += m[b]; }
        auto corr = [&]( int b ) { return ( b >= 1 && b <= nbins && m[b] > 0 && t[b] > 0 ) ? ( m[b] / sm ) / ( t[b] / st ) : -1.0; };
        for ( int d = 0; d < nbins; ++d ) { const double a = d == 0 ? corr( nbins ) : corr( nbins - d ), b = d == 0 ? -1. : corr( nbins - d + 1 ); const double c = ( a > 0 && b > 0 ) ? 0.5 * ( a + b ) : a > 0 ? a : b; if ( c > 0 ) r[d] *= c; }
    }
    const auto t = xj( U ); double st = 0, sm = 0; for ( int b = 1; b <= nbins; ++b ) if ( m[b] > 0 ) { st += t[b]; sm += m[b]; }
    std::cout << "MODELTRUTH " << tag << " cent " << cent << " truth/model per x_J bin:"; for ( int b = 1; b <= nbins; ++b ) if ( m[b] > 0 ) std::cout << " " << Form( "%.3f:%.2f", 0.5 * ( xjb[b - 1] + xjb[b] ), ( t[b] / st ) / ( m[b] / sm ) ); std::cout << std::endl;
    TFile * fo = TFile::Open( Form( "unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", cent, tag ), "recreate" ); U->Write(); fo->Close(); return 0;
}

#endif
