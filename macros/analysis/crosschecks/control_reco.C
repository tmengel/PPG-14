// Reco-level control plots of a run directory (2026-12-12, lead 23): data after combinatoric subtraction (h_data_flat_pt1pt2 of
// unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root, the input of the unfolding) against the reco projection of the stitched
// response (h_reco_flat_pt1pt2 of response_matrices/response_matrix_AA_cent_<c>_r03_nominal.root; the sub-leading efficiency is folded into
// the response, so both are at the same level). Shapes only, each normalized to unit area in the plotted range.
//   root -l -b -q 'control_reco.C("<run dir>", "<out dir>", "<config>")'      (cwd is changed to the run dir for read_binning)
// Quantities, four centrality classes side by side, ratio data / simulation below:
//   leading pT (sub-leading above the measure cut), sub-leading pT (leading in the three measure windows), x_J in each measure window
//   (histo_opps::project_xj, as in the unfolding).
// Flat histograms are filled in both orderings; leading = max bin, sub-leading = min bin, each event counted twice everywhere (ratios unaffected).
// Table (control_reco.txt), per class and leading window (sub-leading above the measure cut):
//   fake fraction = fake / all reco (h_flat_fake_by_truth_pt1pt2 over h_reco_flat_pt1pt2), same-truth-window share = matched entries of
//   h_flat_response_pt1pt2 whose truth leading bin is in the same window / all matched, and the same over all reco; <x_J> data and simulation.
// Output: <out dir>/control_{leadpt,subpt,xj_range0,xj_range1,xj_range2}.pdf, control_reco.txt.
#ifndef _CONTROL_RECO_C_
#define _CONTROL_RECO_C_

#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>
#include <sPhenixStyle.C>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TSystem.h>
#include <cstdio>
#include <string>
#include <vector>

int control_reco( const std::string & rundir = "", const std::string & outdir = "", const std::string & cfg = "" )
{
    SetsPhenixStyle();
    gSystem->Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const std::string cwd = gSystem->pwd();
    gSystem->cd( rundir.c_str() ); read_binning rb( cfg.c_str() ); gSystem->cd( cwd.c_str() );
    const int nbins = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    int mreg[4]; for ( int i = 0; i < 4; ++i ) { mreg[i] = rb.get_measure_region( i ); }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int ce[5] = { 0, 10, 30, 50, 90 };
    const int nq = 5; const char * qname[nq] = { "leadpt", "subpt", "xj_range0", "xj_range1", "xj_range2" };
    FILE * txt = fopen( Form( "%s/control_reco.txt", outdir.c_str() ), "w" );
    if ( !txt ) { std::cerr << "control_reco: cannot write to " << outdir << std::endl; return 1; }
    fprintf( txt, "# run dir %s\n# measure windows (GeV): %.2f %.2f %.2f %.2f, sub-leading > %.2f GeV\n", rundir.c_str(), ptb[mreg[0]], ptb[mreg[1]], ptb[mreg[2]], ptb[mreg[3]], ptb[sub_bin] );
    fprintf( txt, "# cent window fake_frac same_window_share_matched same_window_share_allreco xjmean_data xjmean_sim data_sum sim_sum\n" );

    auto flat_to_h2 = [&]( TH1 * hf, const char * nm )
    {
        TH2D * h2 = new TH2D( nm, "", nbins, ptb.data(), nbins, ptb.data() ); h2->SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) { const int b = h2->GetBin( ib / nbins + 1, ib % nbins + 1 ); h2->SetBinContent( b, hf->GetBinContent( ib + 1 ) ); h2->SetBinError( b, hf->GetBinError( ib + 1 ) ); }
        return h2;
    };
    // leading (q=0) or sub-leading (q=1) pT spectrum from the symmetric h2
    auto spectrum = [&]( TH2D * h2, int q, const char * nm )
    {
        TH1D * h = new TH1D( nm, "", nbins, ptb.data() ); h->SetDirectory( 0 ); h->Sumw2();
        for ( int ix = 0; ix < nbins; ++ix ) for ( int iy = 0; iy < nbins; ++iy )
        {
            const int lo = std::min( ix, iy ), hi = std::max( ix, iy );
            if ( q == 0 && lo < sub_bin ) { continue; }
            if ( q == 1 && ( hi < mreg[0] || hi >= mreg[3] ) ) { continue; }
            const int b = ( q == 0 ? hi : lo ) + 1;
            const double v = h2->GetBinContent( ix + 1, iy + 1 ), e = h2->GetBinError( ix + 1, iy + 1 );
            h->SetBinContent( b, h->GetBinContent( b ) + v ); h->SetBinError( b, std::sqrt( h->GetBinError( b ) * h->GetBinError( b ) + e * e ) );
        }
        return h;
    };
    auto norm = [&]( TH1D * h )
    {
        const double s = h->Integral(); if ( s <= 0 ) { return 0.0; }
        for ( int b = 1; b <= h->GetNbinsX(); ++b ) { const double w = h->GetBinWidth( b ); h->SetBinContent( b, h->GetBinContent( b ) / s / w ); h->SetBinError( b, h->GetBinError( b ) / s / w ); }
        return s;
    };
    auto xjmean = [&]( TH1D * h )
    {
        double s = 0, sx = 0; for ( int b = 1; b <= h->GetNbinsX(); ++b ) { const double v = h->GetBinContent( b ) * h->GetBinWidth( b ); s += v; sx += v * h->GetBinCenter( b ); }
        return s > 0 ? sx / s : 0.0;
    };

    TH1D * hd[4][nq]; TH1D * hs[4][nq];
    for ( int c = 0; c < 4; ++c )
    {
        TFile * fd = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        TFile * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ) );
        if ( !fd || fd->IsZombie() || !fr || fr->IsZombie() ) { std::cout << "ERROR: missing input for class " << c << std::endl; return 1; }
        TH1 * hdf = (TH1 *) fd->Get( "h_data_flat_pt1pt2" ); TH1 * hsf = (TH1 *) fr->Get( "h_reco_flat_pt1pt2" );
        TH2 * hresp = (TH2 *) fr->Get( "h_flat_response_pt1pt2" ); TH2 * hfake = (TH2 *) fr->Get( "h_flat_fake_by_truth_pt1pt2" );
        if ( !hdf || !hsf || !hresp || !hfake ) { std::cout << "ERROR: missing histogram for class " << c << std::endl; return 1; }
        TH2D * d2 = flat_to_h2( hdf, Form( "d2_%d", c ) ); TH2D * s2 = flat_to_h2( hsf, Form( "s2_%d", c ) );
        for ( int q = 0; q < 2; ++q ) { hd[c][q] = spectrum( d2, q, Form( "hd_%d_%d", c, q ) ); hs[c][q] = spectrum( s2, q, Form( "hs_%d_%d", c, q ) ); norm( hd[c][q] ); norm( hs[c][q] ); }
        for ( int r = 0; r < 3; ++r )
        {
            hd[c][2 + r] = new TH1D( Form( "hd_%d_%d", c, 2 + r ), "", nbins, xjb.data() ); hd[c][2 + r]->SetDirectory( 0 ); hd[c][2 + r]->Sumw2();
            hs[c][2 + r] = new TH1D( Form( "hs_%d_%d", c, 2 + r ), "", nbins, xjb.data() ); hs[c][2 + r]->SetDirectory( 0 ); hs[c][2 + r]->Sumw2();
            histo_opps::project_xj( d2, hd[c][2 + r], nbins, mreg[r], mreg[r + 1], sub_bin, nbins - 2 );
            histo_opps::project_xj( s2, hs[c][2 + r], nbins, mreg[r], mreg[r + 1], sub_bin, nbins - 2 );
            const double nd = norm( hd[c][2 + r] ), ns = norm( hs[c][2 + r] );
            // fake fraction and same-truth-window share in this window
            double reco = 0, fake = 0, matched = 0, same = 0;
            for ( int ib = 0; ib < nbins * nbins; ++ib )
            {
                const int lo = std::min( ib / nbins, ib % nbins ), hi = std::max( ib / nbins, ib % nbins );
                if ( lo < sub_bin || hi < mreg[r] || hi >= mreg[r + 1] ) { continue; }
                reco += hsf->GetBinContent( ib + 1 );
                for ( int jy = 1; jy <= hfake->GetNbinsY(); ++jy ) { fake += hfake->GetBinContent( ib + 1, jy ); }
                for ( int jt = 0; jt < hresp->GetNbinsY(); ++jt )
                {
                    const double v = hresp->GetBinContent( ib + 1, jt + 1 ); if ( v == 0 ) { continue; }
                    matched += v; const int thi = std::max( jt / nbins, jt % nbins );
                    if ( thi >= mreg[r] && thi < mreg[r + 1] ) { same += v; }
                }
            }
            fprintf( txt, "%d-%d %d %.4f %.4f %.4f %.4f %.4f %.6g %.6g\n", ce[c], ce[c + 1], r, reco > 0 ? fake / reco : 0, matched > 0 ? same / matched : 0, reco > 0 ? same / reco : 0,
                     xjmean( hd[c][2 + r] ), xjmean( hs[c][2 + r] ), nd, ns );
        }
        fd->Close(); fr->Close(); delete d2; delete s2;
    }
    fclose( txt );

    for ( int q = 0; q < nq; ++q )
    {
        TCanvas * cv = new TCanvas( Form( "c_control_%s", qname[q] ), "", 2000, 760 );
        for ( int c = 0; c < 4; ++c )
        {
            const double x0 = 0.04 + c * 0.24, x1 = x0 + 0.24;
            for ( int p = 0; p < 2; ++p )
            {
                cv->cd(); TPad * pd = new TPad( Form( "p_%d_%d_%d", q, c, p ), "", x0, p == 0 ? 0.32 : 0.0, x1, p == 0 ? 0.92 : 0.32 ); pd->Draw(); pd->cd();
                pd->SetLeftMargin( c == 0 ? 0.20 : 0.02 ); pd->SetRightMargin( 0.02 ); pd->SetTopMargin( p == 0 ? 0.02 : 0.0 ); pd->SetBottomMargin( p == 0 ? 0.0 : 0.38 );
                const bool ispt = q < 2; const double xlo = ispt ? ( q == 0 ? ptb[sub_bin] : ptb[0] ) : 0.26, xhi = ispt ? ( q == 0 ? ptb[nbins] : ptb[mreg[3]] ) : 1.02;
                if ( p == 0 )
                {
                    if ( ispt ) { pd->SetLogy(); }
                    double ymax = 0, ymin = 1e30;
                    for ( TH1D * h : { hd[c][q], hs[c][q] } ) for ( int b = 1; b <= h->GetNbinsX(); ++b ) { const double v = h->GetBinContent( b ); if ( v > 0 && h->GetBinCenter( b ) > xlo && h->GetBinCenter( b ) < xhi ) { ymax = std::max( ymax, v ); ymin = std::min( ymin, v ); } }
                    TH1F * f = pd->DrawFrame( xlo, ispt ? ymin * 0.3 : 0.0, xhi, ispt ? ymax * 30 : ymax * 1.6 );
                    f->GetYaxis()->SetTitle( ispt ? "1/N dN/dp_{T} [GeV^{-1}]" : "1/N dN/dx_{J}" ); f->GetYaxis()->SetTitleSize( c == 0 ? 0.065 : 0 ); f->GetYaxis()->SetLabelSize( c == 0 ? 0.055 : 0 ); f->GetYaxis()->SetTitleOffset( 1.4 );
                    hs[c][q]->SetLineColor( kAzure + 2 ); hs[c][q]->SetFillColorAlpha( kAzure + 2, 0.35 ); hs[c][q]->SetLineWidth( 2 ); hs[c][q]->Draw( "hist same" );
                    hd[c][q]->SetMarkerStyle( 20 ); hd[c][q]->SetMarkerColor( kBlack ); hd[c][q]->SetLineColor( kBlack ); hd[c][q]->Draw( "PE same" );
                    TLatex l; l.SetNDC(); l.SetTextFont( 43 ); l.SetTextSize( 30 ); l.DrawLatex( pd->GetLeftMargin() + 0.05, 0.88, Form( "%d#minus%d%%", ce[c], ce[c + 1] ) );
                    if ( c == 3 ) { TLegend * lg = new TLegend( 0.40, 0.70, 0.95, 0.94 ); lg->SetBorderSize( 0 ); lg->SetFillStyle( 0 ); lg->SetTextFont( 43 ); lg->SetTextSize( 24 );
                        lg->AddEntry( hd[c][q], "data, comb. subtracted", "pe" ); lg->AddEntry( hs[c][q], "sim. reco (FULL response)", "f" ); lg->Draw(); }
                }
                else
                {
                    TH1F * f = pd->DrawFrame( xlo, 0.0, xhi, 2.0 );
                    f->GetXaxis()->SetTitle( q == 0 ? "p_{T,1}^{reco} [GeV]" : ( q == 1 ? "p_{T,2}^{reco} [GeV]" : "x_{J}^{reco}" ) ); f->GetXaxis()->SetTitleSize( 0.13 ); f->GetXaxis()->SetLabelSize( 0.11 ); f->GetXaxis()->SetTitleOffset( 1.0 );
                    f->GetYaxis()->SetTitle( "data / sim." ); f->GetYaxis()->SetTitleSize( c == 0 ? 0.12 : 0 ); f->GetYaxis()->SetLabelSize( c == 0 ? 0.10 : 0 ); f->GetYaxis()->SetTitleOffset( 0.75 ); f->GetYaxis()->SetNdivisions( 505 ); f->GetXaxis()->SetNdivisions( 505 );
                    if ( c ) { f->GetXaxis()->ChangeLabel( 1, -1, 0 ); }
                    TLine * ln = new TLine( xlo, 1, xhi, 1 ); ln->SetLineStyle( 2 ); ln->SetLineColor( kGray + 2 ); ln->Draw();
                    TH1D * rt = (TH1D *) hd[c][q]->Clone( Form( "rt_%d_%d", q, c ) ); rt->Divide( hs[c][q] ); rt->Draw( "PE same" );
                }
                pd->RedrawAxis();
            }
        }
        cv->cd(); TLatex l; l.SetNDC(); l.SetTextFont( 43 ); l.SetTextSize( 30 );
        const char * sel = q == 0 ? Form( "p_{T,2} > %.1f GeV", ptb[sub_bin] ) : ( q == 1 ? Form( "%.1f < p_{T,1} < %.1f GeV", ptb[mreg[0]], ptb[mreg[3]] ) : Form( "%.1f < p_{T,1} < %.1f GeV, p_{T,2} > %.1f GeV", ptb[mreg[q - 2]], ptb[mreg[q - 1]], ptb[sub_bin] ) );
        l.DrawLatex( 0.06, 0.945, Form( "#it{#bf{sPHENIX}} Internal    Au+Au #sqrt{s_{NN}} = 200 GeV    anti-k_{t} R = 0.3, reco level    %s    shapes, unit area", sel ) );
        cv->SaveAs( Form( "%s/control_%s.pdf", outdir.c_str(), qname[q] ) );
        cv->SaveAs( Form( "%s/control_%s.png", outdir.c_str(), qname[q] ) );
        std::cout << "Wrote " << outdir << "/control_" << qname[q] << ".pdf" << std::endl;
    }
    return 0;
}

#endif
