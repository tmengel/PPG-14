// Data statistical toys that re-derive the data-driven prior for every toy (2026-11-19).
//   from a run directory (output/unfolding/<name>, see macros/analysis/README.md) after "source setup.sh"
//   root -l -b -q 'unfoldDataStatPrior_AA.C("configs/binning_AA.config", <cent>, <ngrp>, "<out name>", <ntoys>, <seed>)'
// The old toys (unfoldDataStat_noempty_AA.cxx) unfold every fluctuated data set with the final response, whose prior was derived
// from the real data, so the fluctuation of the prior itself is not in the statistical error; they also left RooUnfoldBayes'
// handleFakes at its default (false, unlike the nominal unfold) and did not normalize the toys like the result.
// Here every toy repeats the prior chain of the analysis on its own fluctuated data:
//   U   = unfold( PRIMER2 response, toy )                                    (the primer pass; weights 1)
//   pass 0 (nominal): w = prior_qa::build_xj( PRIMER2 truth, U, three measurement ranges );  U = unfold( response(w), toy )
//   pass g = 1..ngrp (GRPPASSg): w = build_xj( PRIMER2 truth, U, one group per leading bin ); U = unfold( response(w), toy )
// response(w) is rebuilt from the stored PRIMER2 pieces (createResponse_exclusive_AA.cxx): fills x w(truth),
// truth incl. misses x w(truth), reco = weighted fills + fakes x w(truth bin of their truth pair) + fakes outside the binning (weight 1).
// The weights depend only on the truth bin, so this is exact; the macro checks it on the unfluctuated data against the stored result.
// Every toy is normalized like the result ((1/N) dN/dx_J over all x_J bins). Also written: the same toys with the prior held fixed
// (mode "fixed"), for comparison. Bayes, 2 iterations (index 1), handleFakes = true, as in unfoldData_noempty_AA.cxx.
// Output: uncertainties/datastatprior_AA_cent_<c>_r03_<out>.root (hp_xj_range_<r>_1 = prior re-derived, hpf_xj_range_<r>_1 = prior
// fixed; TTree toys with the normalized x_J of every toy and range) and a summary on stdout.
#ifndef _UNFOLDDATASTATPRIOR_AA_C_
#define _UNFOLDDATASTATPRIOR_AA_C_

#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>
#include <dijetana/priorReweightQA.h>
#include <RooUnfoldResponse.h>
#include <RooUnfoldBayes.h>
#include <TFile.h>
#include <TSystem.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TTree.h>
#include <TRandom3.h>
#include <TMath.h>
#include <string>
#include <vector>
#include <iostream>
int unfoldDataStatPrior_AA( const char * config = "configs/binning_AA.config", const int cent = 0, const int ngrp = 0, const char * outname = "nominal",
                            const int ntoys = 200, const unsigned seed = 4357, const char * sys = "nominal", const char * passname = "GRPPASS", const int smooth = 0 )
{
    read_binning rb( config );
    const int nbins = rb.get_nbins(), nb2 = nbins * nbins, mbins = rb.get_measure_bins();
    float ipt[64], ixj[64]; rb.get_pt_bins( ipt ); rb.get_xj_bins( ixj );
    const int sub_bin = rb.get_measure_subleading_bin();   // read_binning: only valid after get_pt_bins() (returns 0 before)
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 ); for ( int i = 0; i <= nbins; ++i ) { ptb[i] = ipt[i]; xjb[i] = ixj[i]; }
    std::vector< int > mreg( mbins + 1 ); for ( int r = 0; r <= mbins; ++r ) mreg[r] = rb.get_measure_region( r );
    const std::string tag = Form( "AA_cent_%d_r03", cent );

    // ---- stored PRIMER2 pieces
    TFile * fr = TFile::Open( Form( "response_matrices/response_matrix_%s_PRIMER2_%s.root", tag.c_str(), sys ) );
    if ( !fr || fr->IsZombie() ) { std::cerr << "no PRIMER2 response" << std::endl; return 1; }
    TH2D * R = (TH2D *) fr->Get( "h_flat_response_pt1pt2" ), * F = (TH2D *) fr->Get( "h_flat_fake_by_truth_pt1pt2" );
    TH1D * T = (TH1D *) fr->Get( "h_truth_flat_to_response_pt1pt2" ), * Ttest = (TH1D *) fr->Get( "h_truth_flat_pt1pt2" );
    TH1D * Rr = (TH1D *) fr->Get( "h_reco_flat_to_response_pt1pt2" ), * tmap = (TH1D *) fr->Get( "h_flat_truth_mapping" ), * rmap = (TH1D *) fr->Get( "h_flat_reco_mapping" );
    if ( !R || !F || !T || !Ttest || !Rr || !tmap || !rmap ) { std::cerr << "PRIMER2 file lacks the pieces (rerun createResponse after 2026-11-19)" << std::endl; return 1; }
    for ( TH1 * h : std::vector< TH1 * >{ R, F, T, Ttest, Rr, tmap, rmap } ) h->SetDirectory( 0 );
    fr->Close();
    int nreco = 0, ntruth = 0; for ( int i = 1; i <= nb2; ++i ) { nreco = std::max( nreco, (int) rmap->GetBinContent( i ) ); ntruth = std::max( ntruth, (int) tmap->GetBinContent( i ) ); }
    // files written before the 0.5 scaling of the fake piece was added (2026-11-19, 14:15) hold it doubled: detect and correct
    { double sref = 0, sfill = 0, sfake = 0; for ( int r = 0; r < nb2; ++r ) { sref += Rr->GetBinContent( r + 1 ); for ( int j = 0; j < nb2; ++j ) sfill += R->GetBinContent( r + 1, j + 1 ); for ( int k = 0; k <= nb2; ++k ) sfake += F->GetBinContent( r + 1, k + 1 ); }
      const double ratio = sfake > 0 ? ( sref - sfill ) / sfake : 1.; std::cout << "fake piece: (reco - fills) / fakes = " << ratio << std::endl;
      if ( std::fabs( ratio - 0.5 ) < 0.01 ) { F->Scale( 0.5 ); std::cout << "fake piece scaled by 0.5 (written before the fix)" << std::endl; } }
    // check of the pieces: fills + fakes must give the stored reco projection
    { double md = 0; for ( int r = 0; r < nb2; ++r ) { double s = 0; for ( int j = 0; j < nb2; ++j ) s += R->GetBinContent( r + 1, j + 1 ); for ( int k = 0; k <= nb2; ++k ) s += F->GetBinContent( r + 1, k + 1 );
          const double ref = Rr->GetBinContent( r + 1 ); if ( ref > 0 ) md = std::max( md, std::fabs( s / ref - 1 ) ); }
      std::cout << "pieces check: max |(fills + fakes) / reco - 1| = " << md << std::endl; if ( md > 1e-4 ) { std::cerr << "pieces do not add up" << std::endl; return 1; } }

    // ---- data (flat, with errors) and the stored results for the check
    const int nfin = rb.get_bayes_iterations();   // Bayes iterations of the final unfolding
    TFile * fd = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_%s.root", tag.c_str(), sys ) );
    if ( !fd || fd->IsZombie() ) { std::cerr << "no data file" << std::endl; return 1; }
    TH1D * hdata = (TH1D *) fd->Get( "h_data_flat_pt1pt2" ); hdata->SetDirectory( 0 );
    TH1D * href = (TH1D *) fd->Get( Form( "h_flat_unfold_pt1pt2_%d", nfin - 1 ) ); href->SetDirectory( 0 ); fd->Close();
    if ( ngrp > 0 ) { TFile * fg = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_%s%d.root", tag.c_str(), passname, ngrp ) ); if ( !fg || fg->IsZombie() ) { std::cerr << "no GRPPASS file" << std::endl; return 1; }
                      href = (TH1D *) fg->Get( Form( "h_flat_unfold_pt1pt2_%d", nfin - 1 ) ); href->SetDirectory( 0 ); fg->Close(); }
    TH1D * dskim = new TH1D( "dskim", "", nreco, 0, nreco ); dskim->SetDirectory( 0 ); histo_opps::skim_down_histo( dskim, hdata, rmap );

    // ---- response with truth-bin weights w (flat truth index j in ROOT bin j + 1; nullptr = 1), then unfold
    // STATPRIOR_FINAL_ITER (environment, 2026-11-20 late): Bayes iterations of the FINAL unfold only (3 in 0-30 %); the prior passes keep 2,
    // as in createResponse (prior_iteration = 1). Profiles are then named ..._<iterations - 1> and the file gets the suffix _it<n>.
    auto unfold = [&]( const TH1D * w, const TH1D * data, const int nit = 2 ) -> TH1D *
    {
        auto wt = [&]( int j ) { return w ? w->GetBinContent( j + 1 ) : 1.0; };
        TH1D rs( "rs", "", nreco, 0, nreco ), ts( "ts", "", ntruth, 0, ntruth ); TH2D ms( "ms", "", nreco, 0, nreco, ntruth, 0, ntruth );
        rs.SetDirectory( 0 ); ts.SetDirectory( 0 ); ms.SetDirectory( 0 );
        for ( int j = 0; j < nb2; ++j ) { const int bt = (int) tmap->GetBinContent( j + 1 ); if ( bt > 0 ) ts.SetBinContent( bt, T->GetBinContent( j + 1 ) * wt( j ) ); }
        for ( int r = 0; r < nb2; ++r )
        {
            const int br = (int) rmap->GetBinContent( r + 1 ); if ( br <= 0 ) continue;
            double reco = 0;
            for ( int j = 0; j < nb2; ++j ) { const double v = R->GetBinContent( r + 1, j + 1 ); if ( v == 0 ) continue; const double vw = v * wt( j ); reco += vw;
                                              const int bt = (int) tmap->GetBinContent( j + 1 ); if ( bt > 0 ) ms.SetBinContent( br, bt, vw ); }
            for ( int k = 0; k < nb2; ++k ) reco += F->GetBinContent( r + 1, k + 1 ) * wt( k );
            reco += F->GetBinContent( r + 1, nb2 + 1 );
            rs.SetBinContent( br, reco );
        }
        RooUnfoldResponse resp( &rs, &ts, &ms );
        RooUnfoldBayes bay( &resp, data, nit, false, true );
        TH1D * us = (TH1D *) bay.Hunfold(); us->SetDirectory( 0 );
        TH1D * uf = (TH1D *) Ttest->Clone( Form( "uf_%p", (void *) us ) ); uf->SetDirectory( 0 ); uf->Reset();
        histo_opps::fill_up_histo( us, uf, tmap ); delete us; return uf;
    };
    std::vector< prior_qa::lead_group > g3, g1;
    for ( int r = 0; r < mbins; ++r ) g3.push_back( { mreg[r], mreg[r + 1] } );
    for ( int ib = rb.get_truth_leading_bin(); ib < nbins - 1; ++ib ) g1.push_back( { ib, ib + 1 } );
    auto weights = [&]( const TH1D * U, const bool per_bin ) -> TH1D *
    {
        // PRIOR_SPACE perbin (nominal): one weight per truth (pt1, pt2) bin, as createResponse_exclusive_AA.cxx
        const bool flat = ( rb.get_prior_space() == "perbin" );
        prior_qa::weights w = flat ? prior_qa::build( Ttest, U, 1.0, nbins ) : prior_qa::build_xj( Ttest, U, 1.0, nbins, ipt, ixj, per_bin ? g1 : g3, sub_bin, nbins - 2, "", 20, per_bin ? smooth : 0 );
        TH1D * h = (TH1D *) w.weight->Clone( Form( "w_%p", (void *) U ) ); h->SetDirectory( 0 );
        delete w.truth; delete w.unfold; delete w.target; delete w.weight;   // build_xj allocates these per call (memory, 2026-11-19)
        return h;
    };
    // full chain on one data set; returns the final flat unfolded result and the final weights
    // passes 0 .. nupd - 1: three-range weights (prior updates); passes nupd .. nupd + ngrp - 1: one weight set per leading bin
    const int nupd = 1;   // one prior update, as the analysis chain
    std::cout << "prior updates in the chain: " << nupd << ( ngrp > 0 ? Form( ", then %d per-bin passes", ngrp ) : "" ) << std::endl;
    const int npass = nupd + ngrp;
    // Bayes iterations of the primer pass whose result is the first prior target
    const int nprim = rb.get_prior_target_iterations();
    std::cout << "Bayes iterations of the primer pass: " << nprim << std::endl;
    auto chain = [&]( const TH1D * data, TH1D *& wfinal ) -> TH1D *
    {
        TH1D * U = unfold( nullptr, data, nprim );
        for ( int p = 0; p < npass; ++p ) { TH1D * w = weights( U, p >= nupd ); TH1D * Un = unfold( w, data, p == npass - 1 ? nfin : 2 ); delete U; U = Un; if ( p < npass - 1 ) delete w; else wfinal = w; }
        return U;
    };
    // normalized x_J of one range
    auto xj = [&]( const TH1D * U, const int r ) -> std::vector< double >
    {
        TH2D h2( "h2", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 );
        for ( int ib = 0; ib < nb2; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), U->GetBinContent( ib + 1 ) );
        TH1D hx( "hx", "", nbins, xjb.data() ); hx.SetDirectory( 0 ); histo_opps::project_xj( &h2, &hx, nbins, mreg[r], mreg[r + 1], sub_bin, nbins - 2 );
        double s = 0; for ( int b = 1; b <= nbins; ++b ) s += hx.GetBinContent( b );
        std::vector< double > v( nbins, 0. ); for ( int b = 1; b <= nbins; ++b ) v[b - 1] = s > 0 ? hx.GetBinContent( b ) / ( s * hx.GetBinWidth( b ) ) : 0; return v;
    };

    // ---- check on the unfluctuated data: the primer pass first, then the full chain
    { TFile * fp = TFile::Open( Form( "unfolding_hists/unfolding_hists_%s_PRIMER2_%s.root", tag.c_str(), sys ) ); TH1D * hp2 = fp ? (TH1D *) fp->Get( Form( "h_flat_unfold_pt1pt2_%d", nprim - 1 ) ) : nullptr;
      if ( hp2 ) { TH1D * U0 = unfold( nullptr, dskim, nprim ); double mx = hp2->GetMaximum(), md = 0; for ( int i = 1; i <= nb2; ++i ) if ( hp2->GetBinContent( i ) > 1e-3 * mx ) md = std::max( md, std::fabs( U0->GetBinContent( i ) / hp2->GetBinContent( i ) - 1 ) );
                   std::cout << "check of the primer pass against the stored PRIMER2 result: max relative difference " << md << std::endl;
                   delete U0; }
      if ( fp ) fp->Close(); }
    TH1D * wnom = nullptr; TH1D * Unom = chain( dskim, wnom );
    { double mx = 0, md = 0; for ( int i = 1; i <= nb2; ++i ) mx = std::max( mx, href->GetBinContent( i ) );
      for ( int i = 1; i <= nb2; ++i ) if ( href->GetBinContent( i ) > 1e-3 * mx ) md = std::max( md, std::fabs( Unom->GetBinContent( i ) / href->GetBinContent( i ) - 1 ) );
      std::cout << "check against the stored " << ( ngrp > 0 ? Form( "%s%d", passname, ngrp ) : sys ) << " result: max relative difference " << md << std::endl;
      if ( md > 1e-3 ) { std::cerr << "rebuilt chain does not reproduce the stored result" << std::endl; return 1; } }

    // ---- toys
    TRandom3 rnd( seed );
    std::vector< TProfile * > hp( mbins ), hpf( mbins );
    for ( int r = 0; r < mbins; ++r ) { hp[r] = new TProfile( Form( "hp_xj_range_%d_%d", r, nfin - 1 ), ";x_{J};prior re-derived, mean +/- RMS", nbins, xjb.data(), "s" ); hp[r]->SetDirectory( 0 );
                                        hpf[r] = new TProfile( Form( "hpf_xj_range_%d_%d", r, nfin - 1 ), ";x_{J};prior fixed, mean +/- RMS", nbins, xjb.data(), "s" ); hpf[r]->SetDirectory( 0 ); }
    TFile * fo = new TFile( Form( "uncertainties/datastatprior_%s_%s%s.root", tag.c_str(), outname, nfin == 2 ? "" : Form( "_it%d", nfin ) ), "RECREATE" );
    TTree * tt = new TTree( "toys", "normalized x_J of every toy: v = prior re-derived, f = prior fixed" );
    int itoy = 0, rng = 0, nbv = nbins; std::vector< double > v( nbins ), f( nbins ); double * pv = v.data(), * pf = f.data();
    tt->Branch( "toy", &itoy, "toy/I" ); tt->Branch( "range", &rng, "range/I" ); tt->Branch( "nb", &nbv, "nb/I" );
    tt->Branch( "v", pv, "v[nb]/D" ); tt->Branch( "f", pf, "f[nb]/D" );
    for ( itoy = 0; itoy < ntoys; ++itoy )
    {
        TH1D * toy = (TH1D *) dskim->Clone( "toy" ); toy->SetDirectory( 0 );
        for ( int b = 1; b <= nreco; ++b ) toy->SetBinContent( b, std::max( 0., dskim->GetBinContent( b ) + rnd.Gaus() * dskim->GetBinError( b ) ) );
        TH1D * wt = nullptr; TH1D * Uv = chain( toy, wt ); delete wt;
        TH1D * Uf = unfold( wnom, toy, nfin );
        for ( rng = 0; rng < mbins; ++rng )
        {
            const std::vector< double > xv = xj( Uv, rng ), xf = xj( Uf, rng );
            for ( int b = 0; b < nbins; ++b ) { v[b] = xv[b]; f[b] = xf[b]; hp[rng]->Fill( xjb[b] + 0.5 * ( xjb[b + 1] - xjb[b] ), xv[b] ); hpf[rng]->Fill( xjb[b] + 0.5 * ( xjb[b + 1] - xjb[b] ), xf[b] ); }
            tt->Fill();
        }
        delete toy; delete Uv; delete Uf;
        if ( itoy % 50 == 0 ) std::cout << "toy " << itoy << std::endl;
    }
    fo->cd(); for ( int r = 0; r < mbins; ++r ) { hp[r]->Write(); hpf[r]->Write(); } tt->Write(); fo->Close();
    // summary for the measurement range
    const int r = 1; const std::vector< double > xn = xj( Unom, r );
    std::cout << "SUMMARY " << tag << " " << outname << " updates " << nupd << " ngrp " << ngrp << " ntoys " << ntoys << ": relative statistical error per x_J bin (bin center, nominal, fixed prior, re-derived prior)" << std::endl;
    double sw = 0, sf = 0, sv = 0;
    for ( int b = 1; b <= nbins; ++b ) { const double c = hp[r]->GetBinCenter( b ); if ( c < 0.281 || !( xn[b - 1] > 0 ) ) continue; const double ef = hpf[r]->GetBinError( b ) / xn[b - 1], ev = hp[r]->GetBinError( b ) / xn[b - 1], w = xn[b - 1] * hp[r]->GetBinWidth( b );
        sw += w; sf += w * ef; sv += w * ev; std::cout << Form( "SUMMARY   %.3f  %.4f  fixed %5.1f %%  re-derived %5.1f %%", c, xn[b - 1], 100 * ef, 100 * ev ) << std::endl; }
    std::cout << Form( "SUMMARY   yield-weighted: fixed prior %.1f %%, prior re-derived %.1f %%", 100 * sf / sw, 100 * sv / sw ) << std::endl;
    return 0;
}

#endif
