// Diagnosis of the JES term of a run directory (2026-12-12, lead 23; question: why the per-bin weighting has 11.4 % JES in 0-10 % and the
// x_J weighting 3 %). Diagnosis only, nothing is refit.
//   root -l -b -q 'jes_perbin_diag.C("<dir x_J weighting>,<dir per-bin weighting>", "<out dir>", "<config>", <class>)'
// For each directory and leading window r = 0..2, relative x_J shift of posJES and negJES against nominal (histo_opps::project_xj of
// h_flat_unfold_pt1pt2_<it>, (1/N)dN/dx_J), for iteration indices 0..5; the systematics use index 2 in 0-10, 10-30 % and 1 in 30-50, 50-90 %.
// The JES variations run at the fixed nominal prior (run_candidate.sh, PRIMER2_* linked to the nominal), so any prior effect is the same prior.
// Also: the same shift at reco level in simulation (h_reco_flat_pt1pt2 of the response files), the change of the truth prior
// (h_truth_flat_pt1pt2, expected zero) and the relative response-toy error of the nominal (uncertainties/..._nominal.root, hp_xj_range_<r>_<it>).
// Output: <out dir>/jes_diag_cent<c>.txt and jes_diag_cent<c>.pdf (shift per x_J bin, both weightings, response-toy band).
#ifndef _JES_PERBIN_DIAG_C_
#define _JES_PERBIN_DIAG_C_

#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>
#include <sPhenixStyle.C>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TObjString.h>
#include <TObjArray.h>
#include <TSystem.h>
#include <cstdio>
#include <string>
#include <vector>

int jes_perbin_diag( const std::string & dirs = "", const std::string & outdir = "", const std::string & cfg = "", const int c = 0 )
{
    SetsPhenixStyle();
    gSystem->Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::vector< std::string > dv; { TObjArray * a = TString( dirs ).Tokenize( "," ); for ( int i = 0; i < a->GetEntries(); ++i ) { dv.push_back( ( (TObjString *) a->At( i ) )->GetString().Data() ); } }
    const std::string cwd = gSystem->pwd();
    gSystem->cd( dv[0].c_str() ); read_binning rb( cfg.c_str() ); gSystem->cd( cwd.c_str() );
    const int nbins = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    int mreg[4]; for ( int i = 0; i < 4; ++i ) { mreg[i] = rb.get_measure_region( i ); }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int itsys = c < 2 ? 2 : 1;
    const char * var[3] = { "nominal", "posJES", "negJES" };

    auto xj = [&]( TH1 * hf, int r, const char * nm )
    {
        TH2D * h2 = new TH2D( Form( "%s_h2", nm ), "", nbins, ptb.data(), nbins, ptb.data() ); h2->SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) { const int b = h2->GetBin( ib / nbins + 1, ib % nbins + 1 ); h2->SetBinContent( b, hf->GetBinContent( ib + 1 ) ); h2->SetBinError( b, hf->GetBinError( ib + 1 ) ); }
        TH1D * hx = new TH1D( nm, "", nbins, xjb.data() ); hx->SetDirectory( 0 );
        histo_opps::project_xj( h2, hx, nbins, mreg[r], mreg[r + 1], sub_bin, nbins - 2 ); delete h2;
        const double s = hx->Integral(); if ( s > 0 ) { for ( int b = 1; b <= nbins; ++b ) { hx->SetBinContent( b, hx->GetBinContent( b ) / s / hx->GetBinWidth( b ) ); } }
        return hx;
    };
    // bins shown: x_J > 0.28 (as the result)
    std::vector< int > show; for ( int b = 1; b <= nbins; ++b ) { const double x = 0.5 * ( xjb[b - 1] + xjb[b] ); if ( x > 0.25 && x < 1.0 ) { show.push_back( b ); } }

    FILE * txt = fopen( Form( "%s/jes_diag_cent%d.txt", outdir.c_str(), c ), "w" );
    if ( !txt ) { std::cerr << "jes_perbin_diag: cannot write to " << outdir << std::endl; return 1; }
    fprintf( txt, "# class %d, systematic iteration index %d; shifts in percent of (1/N)dN/dx_J; ym = yield-weighted mean of (|+|+|-|)/2 over the shown bins\n", c, itsys );
    // stored for the figure: [dir][r][pm][bin], response-toy rel error [dir][r][bin]
    std::vector< std::vector< std::vector< std::vector< double > > > > sh( dv.size(), std::vector< std::vector< std::vector< double > > >( 3, std::vector< std::vector< double > >( 2 ) ) );
    std::vector< std::vector< std::vector< double > > > rs( dv.size(), std::vector< std::vector< double > >( 3 ) );
    std::vector< double > xc; for ( int b : show ) { xc.push_back( 0.5 * ( xjb[b - 1] + xjb[b] ) ); }

    for ( size_t k = 0; k < dv.size(); ++k )
    {
        TFile * fu[3]; TFile * fr[3];
        for ( int v = 0; v < 3; ++v )
        {
            fu[v] = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", dv[k].c_str(), c, var[v] ) );
            fr[v] = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_%s.root", dv[k].c_str(), c, var[v] ) );
            if ( !fu[v] || fu[v]->IsZombie() || !fr[v] || fr[v]->IsZombie() ) { std::cout << "ERROR: missing " << var[v] << " in " << dv[k] << std::endl; return 1; }
        }
        TFile * fun = TFile::Open( Form( "%s/uncertainties/uncertainties_AA_cent_%d_r03_nominal.root", dv[k].c_str(), c ) );
        fprintf( txt, "\n## %s\n", dv[k].c_str() );
        {   // truth prior change (expected 0: JES moves reco only) and integral of the reco
            TH1 * t0 = (TH1 *) fr[0]->Get( "h_truth_flat_pt1pt2" ); TH1 * t1 = (TH1 *) fr[1]->Get( "h_truth_flat_pt1pt2" ); TH1 * t2 = (TH1 *) fr[2]->Get( "h_truth_flat_pt1pt2" );
            double dmax = 0; for ( int b = 1; b <= t0->GetNbinsX(); ++b ) { if ( t0->GetBinContent( b ) > 0 ) { dmax = std::max( { dmax, std::fabs( t1->GetBinContent( b ) / t0->GetBinContent( b ) - 1 ), std::fabs( t2->GetBinContent( b ) / t0->GetBinContent( b ) - 1 ) } ); } }
            fprintf( txt, "# truth (prior) h_truth_flat_pt1pt2: largest relative change pos/neg vs nominal %.2e\n", dmax );
        }
        for ( int r = 0; r < 3; ++r )
        {
            fprintf( txt, "# window %d: %.1f-%.1f GeV\n# it   x_J:", r, ptb[mreg[r]], ptb[mreg[r + 1]] ); for ( double x : xc ) { fprintf( txt, "  %11.3f", x ); } fprintf( txt, "   ym\n" );
            auto line = [&]( const char * tag, TH1D * h0, TH1D * hp, TH1D * hn, bool keep )
            {
                fprintf( txt, "%-6s", tag ); double sw = 0, sy = 0;
                for ( size_t i = 0; i < show.size(); ++i )
                {
                    const int b = show[i]; const double y0 = h0->GetBinContent( b );
                    const double p = y0 > 0 ? 100 * ( hp->GetBinContent( b ) / y0 - 1 ) : 0, n = y0 > 0 ? 100 * ( hn->GetBinContent( b ) / y0 - 1 ) : 0;
                    fprintf( txt, "  %+5.1f/%+5.1f", p, n ); const double w = y0 * h0->GetBinWidth( b ); sw += w; sy += w * 0.5 * ( std::fabs( p ) + std::fabs( n ) );
                    if ( keep ) { sh[k][r][0].push_back( p ); sh[k][r][1].push_back( n ); }
                }
                fprintf( txt, "   %5.1f\n", sw > 0 ? sy / sw : 0 );
            };
            for ( int it = 0; it <= 5; ++it )
            {
                TH1D * h[3]; for ( int v = 0; v < 3; ++v ) { h[v] = xj( (TH1 *) fu[v]->Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ), r, Form( "u_%zu_%d_%d_%d", k, r, it, v ) ); }
                line( Form( "it%d%s", it, it == itsys ? "*" : " " ), h[0], h[1], h[2], it == itsys );
                for ( int v = 0; v < 3; ++v ) { delete h[v]; }
            }
            {   // reco level in simulation and data input (data identical for all three: check)
                TH1D * h[3]; for ( int v = 0; v < 3; ++v ) { h[v] = xj( (TH1 *) fr[v]->Get( "h_reco_flat_pt1pt2" ), r, Form( "s_%zu_%d_%d", k, r, v ) ); }
                line( "simrec", h[0], h[1], h[2], false ); for ( int v = 0; v < 3; ++v ) { delete h[v]; }
                TH1D * d[3]; for ( int v = 0; v < 3; ++v ) { d[v] = xj( (TH1 *) fu[v]->Get( "h_data_flat_pt1pt2" ), r, Form( "d_%zu_%d_%d", k, r, v ) ); }
                line( "data", d[0], d[1], d[2], false ); for ( int v = 0; v < 3; ++v ) { delete d[v]; }
            }
            fprintf( txt, "resp  " );
            TProfile * pr = fun ? (TProfile *) fun->Get( Form( "hp_xj_range_%d_%d", r, itsys ) ) : nullptr;
            for ( int b : show ) { const double v = pr && pr->GetBinContent( b ) > 0 ? 100 * pr->GetBinError( b ) / pr->GetBinContent( b ) : -1; rs[k][r].push_back( v ); fprintf( txt, "  %11.1f", v ); }
            fprintf( txt, "   (response-toy relative error of the nominal, %%)\n" );
        }
        for ( int v = 0; v < 3; ++v ) { fu[v]->Close(); fr[v]->Close(); } if ( fun ) { fun->Close(); }
    }
    fclose( txt );

    // figure: per window, shift (pos filled, neg open) per weighting, band = response-toy error of the per-bin nominal (last directory)
    TCanvas * cv = new TCanvas( Form( "c_jes_diag_cent%d", c ), "", 1500, 520 );
    const int col[2] = { kAzure + 2, kRed + 1 };
    const char * lab[2] = { "x_{J} weighting", "per-bin weighting" };
    for ( int r = 0; r < 3; ++r )
    {
        cv->cd(); TPad * pd = new TPad( Form( "p_%d", r ), "", 0.02 + r * 0.32, 0.0, 0.02 + ( r + 1 ) * 0.32, 0.90 ); pd->Draw(); pd->cd();
        pd->SetLeftMargin( 0.18 ); pd->SetRightMargin( 0.03 ); pd->SetTopMargin( 0.03 ); pd->SetBottomMargin( 0.16 );
        TH1F * f = pd->DrawFrame( 0.26, -40, 1.02, 40 ); f->GetXaxis()->SetTitle( "x_{J}" ); f->GetYaxis()->SetTitle( "JES shift of (1/N)dN/dx_{J} [%]" ); f->GetXaxis()->SetNdivisions( 505 );
        const size_t kl = dv.size() - 1;
        TGraphErrors * band = new TGraphErrors(); for ( size_t i = 0; i < xc.size(); ++i ) { band->SetPoint( i, xc[i], 0 ); band->SetPointError( i, 0.03, std::max( 0.0, rs[kl][r][i] ) ); }
        band->SetFillColorAlpha( kGray, 0.6 ); band->Draw( "2 same" );
        TLine * ln = new TLine( 0.26, 0, 1.02, 0 ); ln->SetLineStyle( 2 ); ln->SetLineColor( kGray + 2 ); ln->Draw();
        TLegend * lg = r == 0 ? new TLegend( 0.22, 0.70, 0.90, 0.95 ) : nullptr; if ( lg ) { lg->SetBorderSize( 0 ); lg->SetFillStyle( 0 ); lg->SetTextSize( 0.042 ); }
        for ( size_t k = 0; k < dv.size() && k < 2; ++k ) for ( int pm = 0; pm < 2; ++pm )
        {
            TGraph * g = new TGraph(); for ( size_t i = 0; i < xc.size(); ++i ) { g->SetPoint( i, xc[i] + ( k == 0 ? -0.008 : 0.008 ), sh[k][r][pm][i] ); }
            g->SetMarkerStyle( pm == 0 ? ( k == 0 ? 20 : 21 ) : ( k == 0 ? 24 : 25 ) ); g->SetMarkerColor( col[k] ); g->SetLineColor( col[k] ); g->SetMarkerSize( 1.3 ); g->Draw( "PL same" );
            if ( lg ) { lg->AddEntry( g, Form( "%s, JES %s2.6%%", lab[k], pm == 0 ? "+" : "#minus" ), "p" ); }
        }
        if ( lg ) { lg->AddEntry( band, "response stat. (per-bin nominal)", "f" ); lg->Draw(); }
        TLatex l; l.SetNDC(); l.SetTextSize( 0.045 ); l.DrawLatex( 0.22, 0.20, Form( "%.1f < p_{T,1} < %.1f GeV", ptb[mreg[r]], ptb[mreg[r + 1]] ) );
        pd->RedrawAxis();
    }
    cv->cd(); TLatex l; l.SetNDC(); l.SetTextSize( 0.04 );
    const int ce[5] = { 0, 10, 30, 50, 90 };
    l.DrawLatex( 0.03, 0.935, Form( "#it{#bf{sPHENIX}} Internal    Au+Au #sqrt{s_{NN}} = 200 GeV    anti-k_{t} R = 0.3    %d#minus%d%%    unfolded, iteration index %d, fixed nominal prior", ce[c], ce[c + 1], itsys ) );
    cv->SaveAs( Form( "%s/jes_diag_cent%d.pdf", outdir.c_str(), c ) );
    cv->SaveAs( Form( "%s/jes_diag_cent%d.png", outdir.c_str(), c ) );
    std::cout << "Wrote " << outdir << "/jes_diag_cent" << c << ".pdf" << std::endl;
    return 0;
}

#endif
