// aa_residual_jes_v1.C (full-analysis, 2026-12-17, ppg14 worker w1): verbatim port of desks/work-sphnxuser03/local_tests/l30_aa_jes_v1.C
// (only the function name and the include guard renamed). Au+Au EM-fraction dependent residual JES c(class, reco pT, f_EM) of the
// A2W_AAJES_IS nominal (Tanner 2026-12-17). Usage: root -l -b -q 'aa_residual_jes_v1.C+("<maps>","aa_residual_jes_v1.root","aa_residual_jes_v1.txt")'
// Original header follows.
// l30_aa_jes_v1.C (desk work-sphnxuser03, 2026-12-17; Tanner "Do (a) and (b)"): (a) the Au+Au EM-fraction dependent residual JES and the JER
// of the A2w embedding, from the l28_emf_maps_v1.C maps (hadd of the embedding and MDC2 parts): per class and EM-fraction bin (0-0.2 ... 0.8-1.0;
// below 0 into the first, above 1 into the last), per truth-pT bin a Gaussian fit to the core of R = calibrated / truth pT (iterated, +-1.5 sigma)
// gives mu and sigma; mu(pT) is smoothed with a + b / pT + c / pT^2 and inverted numerically: for reco pT x, t solves x = mu(t) t, the
// correction is c = t / x. Output: h_jes_corr_c<c> (x reco pT 5-80 GeV in 75 bins, y EM fraction bins), h_mu_c<c>, h_jer_c<c> (sigma / mu per
// truth-pT bin and EM-fraction bin), and a text summary. Applied as pT -> c(class, pT, EM fraction) x pT to the calibrated pT of simulation
// and of data (after the in-situ 1 / 0.935).
#ifndef _AA_RESIDUAL_JES_V1_C_
#define _AA_RESIDUAL_JES_V1_C_
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <cmath>
#include <cstdio>
#include <string>
int aa_residual_jes_v1( const char * mapfile, const char * outfile, const char * txtfile )
{
    TFile * f = TFile::Open( mapfile ); if( !f || f -> IsZombie() ) return 1;
    const int NP = 9; const double pe[ NP + 1 ] = { 10, 12.5, 15, 20, 25, 30, 36, 43.2, 52, 70 };
    const int NE = 5; const double ee[ NE + 1 ] = { -0.1, 0.2, 0.4, 0.6, 0.8, 1.1 };   // first / last bins take the under- / overflow of the 0-1 range
    FILE * txt = fopen( txtfile, "w" );
    fprintf( txt, "# aa_residual_jes_v1: Au+Au EM-fraction residual JES from %s\n# per class and EM-fraction bin: mu, sigma / mu per truth-pT bin; fit a + b / pT + c / pT^2; correction at reco pT 20, 30, 40, 55 GeV\n", mapfile );
    TFile fo( outfile, "RECREATE" );
    for( int c = 0; c < 4; ++c )
    {
        auto * hc = new TH2D( Form( "h_jes_corr_c%d", c ), ";reco p_{T} [GeV];EM fraction", 75, 5, 80, NE, ee );
        auto * hm = new TH2D( Form( "h_mu_c%d", c ), ";truth p_{T} [GeV];EM fraction", NP, pe, NE, ee );
        auto * hj = new TH2D( Form( "h_jer_c%d", c ), ";truth p_{T} [GeV];EM fraction", NP, pe, NE, ee );
        fprintf( txt, "\nclass %d\n", c );
        for( int e = 0; e < NE; ++e )
        {
            auto * g = new TGraphErrors();
            fprintf( txt, "  EMf %.1f-%.1f  mu:", std::max( 0.0, ee[ e ] ), std::min( 1.0, ee[ e + 1 ] ) );
            std::string jtxt;
            for( int p = 0; p < NP; ++p )
            {
                auto * h2 = (TH2D *) f -> Get( Form( "h_R_c%d_p%d_all", c, p ) ); if( !h2 ) return 1;
                const int b0 = h2 -> GetXaxis() -> FindBin( ee[ e ] + 1e-4 ), b1 = h2 -> GetXaxis() -> FindBin( ee[ e + 1 ] - 1e-4 );
                auto * r = h2 -> ProjectionY( Form( "r_%d_%d_%d", c, e, p ), b0, b1 ); r -> GetXaxis() -> SetRangeUser( 0.2, 2.5 );
                if( r -> Integral() < 50 ) { fprintf( txt, "   -  " ); jtxt += "   -  "; continue; }
                double mu = r -> GetMean(), sg = r -> GetRMS();
                for( int it = 0; it < 4; ++it ) { TF1 fg( "fg", "gaus", mu - 1.5 * sg, mu + 1.5 * sg ); fg.SetParameters( r -> GetMaximum(), mu, sg ); r -> Fit( &fg, "QNR0" ); mu = fg.GetParameter( 1 ); sg = std::fabs( fg.GetParameter( 2 ) ); }
                const double ptc = 0.5 * ( pe[ p ] + pe[ p + 1 ] );
                g -> SetPoint( g -> GetN(), ptc, mu ); g -> SetPointError( g -> GetN() - 1, 0, sg / std::sqrt( r -> Integral() ) );
                hm -> SetBinContent( p + 1, e + 1, mu ); hj -> SetBinContent( p + 1, e + 1, mu > 0 ? sg / mu : 0 );
                fprintf( txt, " %.3f", mu ); jtxt += Form( " %.3f", mu > 0 ? sg / mu : 0 );
            }
            fprintf( txt, "\n                JER:%s\n", jtxt.c_str() );
            TF1 fm( Form( "fm_%d_%d", c, e ), "[0] + [1] / x + [2] / ( x * x )", 10, 70 ); fm.SetParameters( 1, 0, 0 );
            if( g -> GetN() >= 3 ) g -> Fit( &fm, "QNR0" );
            g -> SetName( Form( "g_mu_c%d_e%d", c, e ) ); fo.cd(); g -> Write(); fm.Write();
            fprintf( txt, "                fit a %.4f b %.3f c %.2f; correction:", fm.GetParameter( 0 ), fm.GetParameter( 1 ), fm.GetParameter( 2 ) );
            for( int ix = 1; ix <= hc -> GetNbinsX(); ++ix )
            {
                const double x = hc -> GetXaxis() -> GetBinCenter( ix ); double t = x;
                for( int it = 0; it < 50; ++it ) { const double tt = std::max( 8.0, std::min( 90.0, t ) ); const double m = fm.Eval( tt ); if( !( m > 0.2 ) ) break; t = x / m; }
                hc -> SetBinContent( ix, e + 1, t / x );
            }
            for( double x : { 20.0, 30.0, 40.0, 55.0 } ) fprintf( txt, " %.0f:%.3f", x, hc -> GetBinContent( hc -> GetXaxis() -> FindBin( x ), e + 1 ) );
            fprintf( txt, "\n" );
        }
        fo.cd(); hc -> Write(); hm -> Write(); hj -> Write();
    }
    fo.Close(); fclose( txt ); printf( "Wrote %s, %s\n", outfile, txtfile ); return 0;
}
#endif
