// note_event_selection.C
// Note figures for the event selection (replacement of fig:banana_cut, Sec. "Event selection"). The nominal selection vetoes events
// with an untimed MBD tube (any tube with a hit outside the timing window, S+N) and keeps all three bunch classes (main, -5 ns, +5 ns).
//   banana_<m>_{all,notube,removed}.pdf : dijet events, event-mean subtracted jet pT against centrality, before the veto, after the
//                                         veto and the vetoed events; each normalized to the number of dijet events before the veto in
//                                         its 1 % centrality column, so the three panels share one colour scale
//   evtsel_veto_fraction.pdf            : fraction of events removed by the untimed-tube veto against centrality, minimum-bias and dijet
//   evtsel_cent_bunch.pdf               : minimum-bias centrality per bunch class, each normalized to unit integral
// Input : evtselhist_all.root of macros/preprocessing/mbd/evtsel_hists.C merged by condor/data/merge.sh (DATA_EVTSELHIST;
//         h_banana_<m>, h_banana_notube_<m>, h_dij_cent_<m>, h_effevt_all, h_effevt_notube, h_cent_bunch), m = rho or sub1.
// Outputs: <outdir>/ as listed above.
// The ±3.5 sigma sum-ET band cut of the old figure is not part of the current selection; these panels show the cut that replaced it.
//   root -l -b -q 'note_event_selection.C+("evtselhist_all.root","out","rho")'
#ifndef _NOTE_EVENT_SELECTION_C_
#define _NOTE_EVENT_SELECTION_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <iostream>
#include <string>

int note_event_selection( const std::string & infile = "output/mbd/evtselhist_all.root",
                          const std::string & outdir = "plots/event_selection",
                          const std::string & method = "rho",
                          const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    auto * f = TFile::Open( infile.c_str() );
    if ( !f || f -> IsZombie() )
    {
        std::cout << "note_event_selection - cannot open " << infile << std::endl;
        return 1;
    }
    auto * h_all = dynamic_cast< TH2D * >( f -> Get( Form( "h_banana_%s", method.c_str() ) ) );
    auto * h_not = dynamic_cast< TH2D * >( f -> Get( Form( "h_banana_notube_%s", method.c_str() ) ) );
    auto * e_all = dynamic_cast< TH1D * >( f -> Get( "h_effevt_all" ) );
    auto * e_not = dynamic_cast< TH1D * >( f -> Get( "h_effevt_notube" ) );
    auto * h_cb = dynamic_cast< TH2D * >( f -> Get( "h_cent_bunch" ) );
    if ( !h_all || !h_not || !e_all || !e_not || !h_cb )
    {
        std::cout << "note_event_selection - missing histograms in " << infile << std::endl;
        return 1;
    }
    const std::string sub_label = method == "rho" ? "#rho subtraction" : "iterative subtraction";

    auto draw_labels = [&]( double x, double y, const std::string & line3 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        if ( !line3.empty() ) l.DrawLatex( x, y - 0.095, line3.c_str() );
    };
    int n_written = 0;
    auto save = [&]( TCanvas * cv, const std::string & name )
    {
        const std::string out = outdir + "/" + name;
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        ++n_written;
    };

    // ---------------- dijet events: mean subtracted pT against centrality, column-normalized to all dijet events
    auto * h_rem = static_cast< TH2D * >( h_all -> Clone( "h_banana_removed" ) );
    h_rem -> Add( h_not, -1 );
    const int nx = h_all -> GetNbinsX(), ny = h_all -> GetNbinsY();
    TH2D * hn[3] = { static_cast< TH2D * >( h_all -> Clone( "hn_all" ) ), static_cast< TH2D * >( h_not -> Clone( "hn_not" ) ),
                     static_cast< TH2D * >( h_rem -> Clone( "hn_rem" ) ) };
    double zmin = 1e9;
    for ( int ix = 1; ix <= nx; ++ix )
    {
        const double col = h_all -> Integral( ix, ix, 1, ny + 1 );
        for ( auto * h : hn )
        {
            for ( int iy = 1; iy <= ny; ++iy )
            {
                const double v = col > 0 ? h -> GetBinContent( ix, iy ) / col : 0;
                h -> SetBinContent( ix, iy, v );
                h -> SetBinError( ix, iy, 0 );
                if ( v > 0 ) zmin = std::min( zmin, v );
            }
        }
    }
    const char * tag[3] = { "all", "notube", "removed" };
    const char * what[3] = { "Dijet events, before the veto", "Dijet events, after the veto", "Dijet events vetoed" };
    for ( int k = 0; k < 3; ++k )
    {
        auto * cv = new TCanvas( Form( "c_banana_%s", tag[k] ), "", 500, 500 );
        cv -> SetRightMargin( 0.18 );
        cv -> SetLogz();
        hn[k] -> SetMinimum( std::max( zmin, 1e-6 ) );
        hn[k] -> SetMaximum( 1.0 );
        hn[k] -> GetXaxis() -> SetTitle( "Centrality [%]" );
        hn[k] -> GetYaxis() -> SetTitle( "#LT#it{p}_{T}^{unsub} #minus #it{p}_{T}^{sub}#GT [GeV]" );
        hn[k] -> GetXaxis() -> SetNdivisions( 505 );
        hn[k] -> GetZaxis() -> SetTitle( "Fraction of dijet events per centrality bin" );
        hn[k] -> GetZaxis() -> SetTitleOffset( 1.35 );
        hn[k] -> Draw( "COLZ" );
        draw_labels( 0.36, 0.88, what[k] );
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.036 );
        l.DrawLatex( 0.36, 0.74, sub_label.c_str() );
        cv -> RedrawAxis();
        save( cv, Form( "banana_%s_%s.pdf", method.c_str(), tag[k] ) );
    }

    // ---------------- fraction removed against centrality
    // 5 % centrality bins: rebin numerators and denominators, then divide (binomial errors)
    auto * m_all = static_cast< TH1D * >( e_all -> Rebin( 5, "m_all" ) );
    auto * m_not = static_cast< TH1D * >( e_not -> Rebin( 5, "m_not" ) );
    auto * d_all = static_cast< TH1D * >( h_all -> ProjectionX( "d_all1" ) -> Rebin( 5, "d_all" ) );
    auto * d_not = static_cast< TH1D * >( h_not -> ProjectionX( "d_not1" ) -> Rebin( 5, "d_not" ) );
    auto * fr_mb = static_cast< TH1D * >( m_all -> Clone( "fr_mb" ) );
    fr_mb -> Add( m_not, -1 );
    fr_mb -> Divide( fr_mb, m_all, 1, 1, "B" );
    auto * fr_dj = static_cast< TH1D * >( d_all -> Clone( "fr_dj" ) );
    fr_dj -> Add( d_not, -1 );
    fr_dj -> Divide( fr_dj, d_all, 1, 1, "B" );
    {
        auto * cv = new TCanvas( "c_veto_fraction", "", 500, 500 );
        cv -> SetLogy();
        const double ymax = 30 * std::max( fr_mb -> GetMaximum(), fr_dj -> GetMaximum() );
        double ymin = 1;
        for ( auto * h : { fr_mb, fr_dj } ) for ( int b = 1; b <= h -> GetNbinsX(); ++b ) if ( h -> GetBinContent( b ) > 0 ) ymin = std::min( ymin, h -> GetBinContent( b ) );
        auto * frm = cv -> DrawFrame( 0, 0.3 * ymin, 100, ymax );
        frm -> GetXaxis() -> SetTitle( "Centrality [%]" );
        frm -> GetYaxis() -> SetTitle( "Fraction of events removed" );
        fr_mb -> SetMarkerStyle( 20 );
        fr_mb -> SetMarkerColor( kBlack );
        fr_mb -> SetLineColor( kBlack );
        fr_dj -> SetMarkerStyle( 21 );
        fr_dj -> SetMarkerColor( kAzure + 2 );
        fr_dj -> SetLineColor( kAzure + 2 );
        fr_mb -> Draw( "PE same" );
        fr_dj -> Draw( "PE same" );
        draw_labels( 0.20, 0.88, "Untimed MBD tube veto, 5 % centrality bins" );
        auto * leg = new TLegend( 0.20, 0.66, 0.60, 0.76 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.036 );
        leg -> AddEntry( fr_mb, "Minimum-bias events", "PE" );
        leg -> AddEntry( fr_dj, Form( "Dijet events (%s)", sub_label.c_str() ), "PE" );
        leg -> Draw();
        cv -> RedrawAxis();
        save( cv, "evtsel_veto_fraction.pdf" );
        const double n_all = e_all -> Integral(), n_not = e_not -> Integral();
        std::cout << "  minimum-bias events " << n_all << ", removed by the veto " << n_all - n_not << " (" << 100 * ( n_all - n_not ) / n_all << " %)" << std::endl;
        std::cout << "  dijet events " << d_all -> Integral() << ", removed " << d_all -> Integral() - d_not -> Integral() << " ("
                  << 100 * ( d_all -> Integral() - d_not -> Integral() ) / d_all -> Integral() << " %)" << std::endl;
    }

    // ---------------- centrality per bunch class
    {
        auto * cv = new TCanvas( "c_cent_bunch", "", 500, 500 );
        const char * blab[3] = { "Main bunch", "#minus5 ns satellite", "+5 ns satellite" };
        const int col[3] = { kBlack, kAzure + 2, kRed + 1 };
        const int mrk[3] = { 20, 21, 33 };
        TH1D * hb[3];
        double ymax = 0;
        for ( int b = 0; b < 3; ++b )
        {
            hb[b] = h_cb -> ProjectionX( Form( "h_cent_b%d", b ), b + 1, b + 1 );
            std::cout << "  bunch class " << b << ": " << hb[b] -> Integral() << " minimum-bias events" << std::endl;
            if ( hb[b] -> Integral() > 0 ) hb[b] -> Scale( 1.0 / hb[b] -> Integral() );
            ymax = std::max( ymax, hb[b] -> GetMaximum() );
        }
        auto * frm = cv -> DrawFrame( 0, 0, 100, 1.8 * ymax );
        frm -> GetXaxis() -> SetTitle( "Centrality [%]" );
        frm -> GetYaxis() -> SetTitle( "Probability / 1 %" );
        frm -> GetYaxis() -> SetMaxDigits( 3 );
        auto * leg = new TLegend( 0.55, 0.66, 0.93, 0.83 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.036 );
        for ( int b = 0; b < 3; ++b )
        {
            hb[b] -> SetMarkerStyle( mrk[b] );
            hb[b] -> SetMarkerSize( 0.8 );
            hb[b] -> SetMarkerColor( col[b] );
            hb[b] -> SetLineColor( col[b] );
            hb[b] -> Draw( "PE same" );
            leg -> AddEntry( hb[b], blab[b], "PE" );
        }
        leg -> Draw();
        draw_labels( 0.20, 0.88, "Minimum-bias events" );
        cv -> RedrawAxis();
        save( cv, "evtsel_cent_bunch.pdf" );
    }
    f -> Close();
    return n_written > 0 ? 0 : 1;
}

#endif
