// Flavor cross-check of the unfolded x_J (2026-11-19): nominal response (PYTHIA flavor mix) against responses built from qq-only
// or qg/gg-only pairs, or from a fixed qq fraction (50, 66, 80 %), each with its own primer passes (crosschecks/run_flavor.sh).
// The prior target of the flavor variants is the nominal unfolded data; the truth side is flavor-specific.
//   from a run directory: root -l -b -q 'xjFlavorCompare.C("configs/binning_AA.config", "unfold_sys")'
// Lower row: variant / nominal. Errors: nominal statistical (response (+) data toys). Table: per-bin deviation, yield-weighted mean
// |deviation| and, for comparison, the total and prior systematic of xj_result.root / xj_systematics.txt.
// Outputs: <out>/fig_xj_flavor_compare.{png,pdf}, xj_flavor_compare.txt
#ifndef _XJFLAVORCOMPARE_C_
#define _XJFLAVORCOMPARE_C_

#include <sPhenixStyle.C>
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TGraphAsymmErrors.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TMath.h>
#include <string>
#include <vector>
void xjFlavorCompare( const char * config = "configs/binning_AA.config", const char * outdir = "unfold_sys", const int iter = 1, const int range = 1 )
{
    SetsPhenixStyle(); gStyle->SetOptStat( 0 ); gStyle->SetOptTitle( 0 ); gStyle->SetErrorX( 0 ); gStyle->SetEndErrorSize( 0 );
    read_binning rb( config ); const int nbins = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj ); std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 ); for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin(), l0 = rb.get_measure_region( range ), l1 = rb.get_measure_region( range + 1 ); const int ce[5] = { 0, 10, 30, 50, 90 };
    const int nv = 7; const char * sys[nv] = { "nominal", "QQ", "QGGG", "MIX50", "MIX66", "MIX80", "MIX38" };
    // qq share of matched pairs with 30 < pT,1 < 43.2, pT,2 > 10.1 GeV: PYTHIA 61 %; FLAVOR_QQ_FRAC 0.3845 / 0.5 / 0.66 / 0.8 of the
    // whole weighted yield gives 61 / 71 / 83 / 91 % there (labels use the measurement-window share)
    const char * lab[nv] = { "Nominal", "qq only", "qg + gg only", "qq share 50%", "qq share 66%", "qq share 80%", "qq share 38% (control)" };
    const bool draw[nv] = { true, true, true, false, true, false, true };
    const int col[nv] = { kBlack, kAzure + 2, kRed + 1, kGray + 1, kMagenta + 1, kGreen + 2, kGray + 2 }, mk[nv] = { 20, 25, 24, 26, 32, 27, 23 };
    const double msz[nv] = { 2.2, 2.0, 2.2, 2.0, 2.0, 2.8, 2.0 }, dx[nv] = { 0, -0.012, 0.012, 0, 0, 0.006, -0.005 }, xlo = 0.265, xhi = 1.02;
    auto get_xj = [&]( const char * s, const int c ) -> TH1D *
    {
        TFile * f = TFile::Open( Form( "unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", c, s ) ); if ( !f || f->IsZombie() ) return nullptr; TH1D * hf = (TH1D *) f->Get( Form( "h_flat_unfold_pt1pt2_%d", iter ) ); if ( !hf ) { f->Close(); return nullptr; }
        TH2D * h2 = new TH2D( Form( "h2_%d_%s", c, s ), "", nbins, ptb.data(), nbins, ptb.data() ); h2->SetDirectory( 0 ); for ( int ib = 0; ib < nbins * nbins; ++ib ) h2->SetBinContent( h2->GetBin( ib / nbins + 1, ib % nbins + 1 ), hf->GetBinContent( ib + 1 ) );
        TH1D * hx = new TH1D( Form( "hx_%d_%s", c, s ), "", nbins, xjb.data() ); hx->SetDirectory( 0 ); histo_opps::project_xj( h2, hx, nbins, l0, l1, sub_bin, nbins - 2 ); f->Close(); delete h2;
        double sum = 0; for ( int b = 1; b <= nbins; ++b ) sum += hx->GetBinContent( b ); if ( sum > 0 ) for ( int b = 1; b <= nbins; ++b ) hx->SetBinContent( b, hx->GetBinContent( b ) / ( sum * hx->GetBinWidth( b ) ) );
        for ( int b = 1; b <= nbins; ++b ) { double v2 = 0; for ( const char * fn : { "uncertainties", "datastat" } ) { TFile * fu = TFile::Open( Form( "uncertainties/%s_AA_cent_%d_r03_nominal.root", fn, c ) ); if ( !fu || fu->IsZombie() ) continue; TProfile * p = (TProfile *) fu->Get( Form( "hp_xj_range_%d_%d", range, iter ) );
                                             if ( p && p->GetBinContent( b ) > 0 ) v2 += TMath::Power( p->GetBinError( b ) / p->GetBinContent( b ), 2 ); fu->Close(); } hx->SetBinError( b, hx->GetBinContent( b ) * std::sqrt( v2 ) ); }
        return hx;
    };
    TFile * fr = TFile::Open( Form( "%s/xj_result.root", outdir ) );
    auto text = [&]( const double x, const double y, const char * s, const int size, const int color = kBlack, const int align = 11 )
    { TLatex l; l.SetNDC(); l.SetTextFont( 43 ); l.SetTextSize( size ); l.SetTextColor( color ); l.SetTextAlign( align ); l.DrawLatex( x, y, s ); };
    auto frame = [&]( TPad * p, const double y0, const double y1, const char * yt, const bool xlab )
    {
        p->cd(); TH1 * h = p->DrawFrame( xlo, y0, xhi, y1 ); TAxis * ax = h->GetXaxis(), * ay = h->GetYaxis();
        for ( TAxis * a : { ax, ay } ) { a->SetLabelFont( 43 ); a->SetTitleFont( 43 ); a->SetLabelSize( 36 ); a->SetTitleSize( 42 ); a->SetTickLength( 0.025 ); }
        ax->SetNdivisions( 504 ); ay->SetNdivisions( 505 ); if ( !xlab ) ax->SetLabelSize( 0 ); ay->SetTitle( yt ); ay->SetTitleOffset( 1.75 ); return h;
    };
    const int W = 2400, H = 1300; TCanvas * cv = new TCanvas( "cv", "", W, H );
    const double L = 0.075, R = 0.012, Wp = ( 1. - L - R ) / 4., top = 0.915, split = 0.385;
    FILE * txt = fopen( Form( "%s/xj_flavor_compare.txt", outdir ), "w" );
    if ( !txt ) { std::cerr << "xjFlavorCompare: cannot write to " << outdir << std::endl; return; }
    fprintf( txt, "Unfolded x_J, %.1f < pT,1 < %.1f GeV, pT,2 > 10.1 GeV: response from flavor-selected pairs, variant / nominal - 1 (percent) per x_J bin (0.31 ... 0.92),\n"
                  "yield-weighted mean |deviation|; last line: total and prior systematic of the result (yield-weighted, percent)\n", ptb[l0], ptb[l1] );
    for ( int c = 0; c < 4; ++c )
    {
        const double x1 = c == 0 ? 0. : L + c * Wp, x2 = c == 3 ? 1. : L + ( c + 1 ) * Wp, lm = c == 0 ? L / ( L + Wp ) : 0, rm = c == 3 ? R / ( Wp + R ) : 0;
        cv->cd(); TPad * pu = new TPad( Form( "pu%d", c ), "", x1, split, x2, top ); pu->SetTopMargin( 0.02 ); pu->SetBottomMargin( 0.012 ); pu->SetLeftMargin( lm ); pu->SetRightMargin( rm ); pu->SetFillStyle( 4000 ); pu->Draw();
        cv->cd(); TPad * pl = new TPad( Form( "pl%d", c ), "", x1, 0, x2, split ); pl->SetTopMargin( 0.012 ); pl->SetBottomMargin( 0.30 ); pl->SetLeftMargin( lm ); pl->SetRightMargin( rm ); pl->SetFillStyle( 4000 ); pl->Draw();
        TH1D * h[nv]; for ( int k = 0; k < nv; ++k ) h[k] = get_xj( sys[k], c ); if ( !h[0] ) continue;
        frame( pu, 0, 4.4, c == 0 ? "(1/#it{N}_{pair}) d#it{N}_{pair}/d#it{x}_{J}" : "", false );
        TH1 * fl = frame( pl, 0.45, 1.55, c == 0 ? "Ratio to nominal" : "", true ); fl->GetXaxis()->SetTitle( "#it{x}_{J}" ); fl->GetXaxis()->SetTitleOffset( 1.05 ); fl->GetXaxis()->CenterTitle();
        TLine one( xlo, 1, xhi, 1 ); one.SetLineStyle( 7 ); one.SetLineColor( kGray + 2 ); one.SetLineWidth( 2 ); one.DrawClone();
        // nominal statistical band in the ratio panel
        TGraphAsymmErrors * band = new TGraphAsymmErrors();
        for ( int b = 1; b <= nbins; ++b ) { const double x = h[0]->GetBinCenter( b ), y = h[0]->GetBinContent( b ); if ( x < 0.281 || !( y > 0 ) ) continue; const double e = h[0]->GetBinError( b ) / y; const int i = band->GetN(); band->SetPoint( i, x, 1 ); band->SetPointError( i, 0.02, 0.02, e, e ); }
        band->SetFillColorAlpha( kGray + 1, 0.35 ); band->SetLineWidth( 0 ); pl->cd(); band->Draw( "2 same" );
        fprintf( txt, "\n%d-%d %%\n", ce[c], ce[c + 1] );
        for ( int k = 0; k < nv; ++k )
        {
            if ( !h[k] ) { if ( k > 0 ) fprintf( txt, "  %-22s missing\n", lab[k] ); continue; }
            TGraphAsymmErrors * g = new TGraphAsymmErrors(), * r = new TGraphAsymmErrors(); double sw = 0, sd = 0; fprintf( txt, "  %-22s", lab[k] );
            for ( int b = 1; b <= nbins; ++b ) { const double x = h[k]->GetBinCenter( b ), y = h[k]->GetBinContent( b ), a = h[0]->GetBinContent( b ); if ( x < 0.281 || !( y > 0 ) || !( a > 0 ) ) continue;
                const int i = g->GetN(); g->SetPoint( i, x + dx[k], y ); g->SetPointError( i, 0, 0, k == 0 ? h[0]->GetBinError( b ) : 0, k == 0 ? h[0]->GetBinError( b ) : 0 );
                if ( k > 0 ) { r->SetPoint( r->GetN(), x + dx[k], y / a ); fprintf( txt, " %+6.1f", 100 * ( y / a - 1 ) ); sw += a * h[0]->GetBinWidth( b ); sd += a * h[0]->GetBinWidth( b ) * std::fabs( y / a - 1 ); } }
            if ( k > 0 ) fprintf( txt, "   mean |dev| %.1f %%", sw > 0 ? 100 * sd / sw : 0. ); fprintf( txt, "\n" );
            if ( !draw[k] ) continue;
            for ( TGraphAsymmErrors * q : { g, r } ) { q->SetMarkerStyle( mk[k] ); q->SetMarkerColor( col[k] ); q->SetLineColor( col[k] ); q->SetMarkerSize( msz[k] ); q->SetLineWidth( 3 ); }
            pu->cd(); g->Draw( "PZ same" ); if ( k > 0 ) { pl->cd(); r->Draw( "P same" ); }
        }
        if ( h[6] ) { fprintf( txt, "  relative to the control (split files mixed at an overall qq share of 38.45 %%):\n" );
            for ( int k = 1; k < 6; ++k ) { if ( !h[k] ) continue; double sw = 0, sd = 0; fprintf( txt, "    %-20s", lab[k] );
                for ( int b = 1; b <= nbins; ++b ) { const double x = h[k]->GetBinCenter( b ), y = h[k]->GetBinContent( b ), a = h[6]->GetBinContent( b ); if ( x < 0.281 || !( y > 0 ) || !( a > 0 ) ) continue;
                    fprintf( txt, " %+6.1f", 100 * ( y / a - 1 ) ); sw += a * h[6]->GetBinWidth( b ); sd += a * h[6]->GetBinWidth( b ) * std::fabs( y / a - 1 ); }
                fprintf( txt, "   mean |dev| %.1f %%\n", sw > 0 ? 100 * sd / sw : 0. ); } }
        if ( fr ) { TH1D * hs = (TH1D *) fr->Get( Form( "h_sys_cent%d_range%d", c, range ) ), * hn = (TH1D *) fr->Get( Form( "h_xj_cent%d_range%d", c, range ) ); double sw = 0, st = 0;
            if ( hs && hn ) for ( int b = 1; b <= nbins; ++b ) if ( hn->GetBinCenter( b ) > 0.281 && hn->GetBinContent( b ) > 0 ) { const double w = hn->GetBinContent( b ) * hn->GetBinWidth( b ); sw += w; st += w * hs->GetBinContent( b ); }
            fprintf( txt, "  total systematic of the result, yield-weighted: %.1f %%\n", sw > 0 ? st / sw : 0. ); }
        pu->cd(); text( lm + 0.05, 0.88, Form( "%d#minus%d%%", ce[c], ce[c + 1] ), 50 ); pu->RedrawAxis(); pl->RedrawAxis();
        if ( c == 2 ) { pu->cd(); TLegend * lg = new TLegend( 0.04, 0.47, 0.62, 0.86 ); lg->AddEntry( (TObject *) 0, "Response from", "" ); lg->SetBorderSize( 0 ); lg->SetFillStyle( 0 ); lg->SetTextFont( 43 ); lg->SetTextSize( 32 );
            for ( int q = 0; q < nv; ++q ) { if ( !draw[q] ) continue; TGraphAsymmErrors * d = new TGraphAsymmErrors(); d->SetMarkerStyle( mk[q] ); d->SetMarkerColor( col[q] ); d->SetLineColor( col[q] ); d->SetMarkerSize( msz[q] ); d->SetLineWidth( 3 ); lg->AddEntry( d, lab[q], q == 0 ? "pe" : "p" ); } lg->Draw(); }
    }
    fclose( txt );
    cv->cd(); text( L, 0.948, "#it{#bf{sPHENIX}} Internal     Au+Au #sqrt{#it{s}_{NN}} = 200 GeV     anti-#it{k}_{t}#kern[0.4]{#it{R}} = 0.3", 40 );
    text( 1. - R, 0.948, Form( "%.1f <#kern[0.3]{#it{p}_{T,1}} < %.1f GeV,#kern[0.5]{#it{p}_{T,2}} > 10.1 GeV,   band: nominal statistical", ptb[l0], ptb[l1] ), 40, kBlack, 31 );
    cv->SaveAs( Form( "%s/fig_xj_flavor_compare.png", outdir ) ); cv->SaveAs( Form( "%s/fig_xj_flavor_compare.pdf", outdir ) );
}

#endif
