// note_signal_2d.C
// Note figure fig:2d_cpt1_25-30_data_comb (Sec. "Combinatoric subtraction"): the combinatorial-background-subtracted
// dijet yield in (pT,1, pT,2), integrated over the signal window 7pi/8 <= dphi < pi, one panel per centrality class.
// Inputs : <histdir>/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root (h_pt1_pt2_signal_exclusive) of
//          makeUnfoldingHists.C, and <histdir>/probability_hists_AA_r03.root (h_pt2_bin_log_correction_<c>).
//          The run directory must be an emf_div run (pT / 0.935); never emf_mul.
// Outputs: <outdir>/signal_cent<c>.pdf, c = 0..3
// The stored matrix is symmetrized (both triangles filled) with the diagonal weighted by 2 and is divided by the
// sub-leading efficiency of its pT,2 bin. The plot shows the lower triangle pT,2 <= pT,1 only, the diagonal divided
// back by 2, and by default the efficiency multiplied back in (raw yield: window pairs minus background, as the note
// caption says). eff_corrected = true keeps the efficiency-corrected values the unfolding reads.
// Bins with negative content are invisible on the log z scale; their number is printed.
//   root -l -b -q 'note_signal_2d.C+("run/unfolding_hists","out")'
#ifndef _NOTE_SIGNAL_2D_C_
#define _NOTE_SIGNAL_2D_C_

#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>

#include <iostream>
#include <string>

int note_signal_2d( const std::string & histdir = "unfolding_hists",
                    const std::string & outdir = "plots/data_comb_sub",
                    const bool eff_corrected = false,
                    const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const char * k_cent_label[k_ncent] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };

    TFile * fprob = nullptr;
    if ( !eff_corrected )
    {
        fprob = TFile::Open( ( histdir + "/probability_hists_AA_r03.root" ).c_str() );
        if ( !fprob || fprob -> IsZombie() )
        {
            std::cout << "note_signal_2d - cannot open " << histdir << "/probability_hists_AA_r03.root" << std::endl;
            return 1;
        }
    }

    auto draw_labels = [&]( double x, double y, const std::string & line3 )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, "Au+Au #sqrt{s_{NN}} = 200 GeV" );
        l.DrawLatex( x, y - 0.095, "anti-#it{k}_{t} #it{R} = 0.3, |#eta^{jet}| < 0.7" );
        l.DrawLatex( x, y - 0.14, line3.c_str() );
    };

    int n_written = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        const std::string fname = histdir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c );
        auto * f = TFile::Open( fname.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_signal_2d - cannot open " << fname << std::endl;
            return 1;
        }
        auto * hin = dynamic_cast< TH2D * >( f -> Get( "h_pt1_pt2_signal_exclusive" ) );
        TH1D * heff = fprob ? dynamic_cast< TH1D * >( fprob -> Get( Form( "h_pt2_bin_log_correction_%d", c ) ) ) : nullptr;
        if ( !hin || ( fprob && !heff ) )
        {
            std::cout << "note_signal_2d - missing h_pt1_pt2_signal_exclusive or h_pt2_bin_log_correction_" << c << std::endl;
            return 1;
        }
        auto * h = static_cast< TH2D * >( hin -> Clone( Form( "h_signal_2d_%d", c ) ) );
        h -> SetDirectory( nullptr );
        h -> Reset();
        int n_neg = 0;
        double sum = 0;
        for ( int i = 1; i <= h -> GetNbinsX(); ++i )
        {
            for ( int j = 1; j <= i; ++j )
            {
                double v = hin -> GetBinContent( i, j );
                double e = hin -> GetBinError( i, j );
                if ( i == j )
                {
                    v /= 2.0;
                    e /= 2.0;
                }
                if ( heff )
                {
                    v *= heff -> GetBinContent( j );
                    e *= heff -> GetBinContent( j );
                }
                if ( v < 0 ) ++n_neg;
                sum += v;
                h -> SetBinContent( i, j, v );
                h -> SetBinError( i, j, e );
            }
        }

        auto * cv = new TCanvas( Form( "c_signal_2d_%d", c ), "", 500, 500 );
        cv -> SetRightMargin( 0.19 );
        cv -> SetLogx();
        cv -> SetLogy();
        cv -> SetLogz();
        h -> GetXaxis() -> SetRangeUser( 10.1, 74.4 );   // the preload is filled from pT,1 = 25 GeV; avoids crowded 9/10 labels
        h -> GetYaxis() -> SetRangeUser( 8.4, 107.1 );   // headroom for the label stack
        h -> GetXaxis() -> SetMoreLogLabels();
        h -> GetYaxis() -> SetMoreLogLabels();
        h -> GetXaxis() -> SetNoExponent();
        h -> GetYaxis() -> SetNoExponent();
        h -> GetXaxis() -> SetTitle( "#it{p}_{T,1} [GeV]" );
        h -> GetYaxis() -> SetTitle( "#it{p}_{T,2} [GeV]" );
        h -> GetZaxis() -> SetTitle( eff_corrected ? "Signal pairs / #varepsilon_{sub}" : "Signal pairs" );
        h -> GetZaxis() -> SetTitleOffset( 1.45 );
        h -> SetMinimum( 1.0 );
        h -> SetMaximum( 3.0 * h -> GetMaximum() );
        h -> Draw( "COLZ" );
        auto * ld = new TLine( 10.1, 10.1, 74.4, 74.4 );
        ld -> SetLineStyle( 2 );
        ld -> SetLineColor( kGray + 2 );
        ld -> Draw();
        draw_labels( 0.20, 0.88, Form( "%s, 7#pi/8 #leq #Delta#phi < #pi", k_cent_label[c] ) );
        cv -> RedrawAxis();
        const std::string out = outdir + Form( "/signal_cent%d.pdf", c );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << "  (sum " << sum << ", " << n_neg << " negative bins hidden on log z)" << std::endl;
        ++n_written;
    }
    return n_written > 0 ? 0 : 1;
}

#endif
