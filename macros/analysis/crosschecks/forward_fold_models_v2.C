#ifndef _FORWARD_FOLD_MODELS_V2_C_
#define _FORWARD_FOLD_MODELS_V2_C_
// forward_fold_models_v2.C (2026-12-22): forward_fold_models_v1.C with systematic uncertainties at the reconstructed level and one
// four-panel figure. No unfolding enters anywhere.
//   Systematics (forward_fold_sys_v1.sh: forward_fold_v1.C in the run views of the variations of the chain "final_v2"):
//     response side (JES +-2.6 %, JER up / down): every folded curve (p+p shape, models) is folded again with the varied response;
//       per source the larger of |up|, |down|, the two sources in quadrature.
//     data side (combinatoric subtraction: level, v22, v33, sideband range 2.0 / 2.2, non-closure): the reconstructed x_J of the
//       data from the varied data stage; per source the larger change, sources in quadrature.
//   Shift of <x_J> at the reconstructed level: data = <x_J>(data) - <x_J>(folded p+p shape); model = <x_J>(folded medium) -
//     <x_J>(folded vacuum of the same model). Each shift is recomputed in every variation (so what cancels between the two terms
//     cancels) and the changes are combined as above. The residual Au+Au JES below 25 GeV, the UE resolution term and the p+p
//     shape uncertainty are not varied here.
//   Figure 1 (forward_fold_models_panels.pdf): four panels, 0-10 to 50-90 %: data (stat bars, boxes = data-side systematics), folded
//     p+p shape, Hybrid and JEWEL bands (envelope of the variants, widened by the response systematics), X-SCAPE with its response
//     systematics; lower row folded / data. Unit area over 0.28 < x_J < 1.
//   Figure 2 (forward_fold_models_delta.pdf): the shifts against centrality (class order as the Delta<x_J> figure of the paper).
// Input : <nomdir>/c<c>.root (forward_fold_v1), <sysdir>/<variation>/c<c>.root. Output: <outdir>/..., forward_fold_models.txt
//   root -l -b -q 'forward_fold_models_v2.C("<nomdir>","<sysdir>","<outdir>")'
#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int forward_fold_models_v2( const std::string & nomdir, const std::string & sysdir, const std::string & outdir = "plots/forward_fold_models_v2" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0.5 );
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const double k_lo = 0.28, k_hi = 1.0;
    const int k_nx = 7;
    const std::vector<std::string> hyps = { "data", "pp", "hybrid_vacuum", "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake", "hybrid_tc170_wake",
                                            "xscape_vacuum", "xscape_medium", "jewel_vacuum", "jewel_norecoil", "jewel_recoil_4momsub", "result_it2" };
    // sources: pairs (or singles) of variations; side 'r' = response (folded curves), 'd' = data
    struct Src { std::string name; std::vector<std::string> vars; char side; };
    const std::vector<Src> srcs = { { "JES", { "posJES", "negJES" }, 'r' }, { "JER", { "posJER", "negJER" }, 'r' },
                                    { "comb level", { "COMBLVLUp", "COMBLVLDown" }, 'd' }, { "comb v22", { "COMBFIT2Up", "COMBFIT2Dn" }, 'd' }, { "comb v33", { "COMBFIT3Up", "COMBFIT3Dn" }, 'd' },
                                    { "sideband", { "COMBSB20", "COMBSB22" }, 'd' }, { "non-closure", { "COMBPT2Up", "COMBPT2Dn" }, 'd' } };
    typedef std::map< std::string, std::vector<double> > Set;   // hypothesis -> 7 densities (unit area over 0.28-1)
    std::vector<double> xlo( k_nx + 1, 0. ), derr[4];
    auto load = [&]( const std::string & file, Set & S, std::vector<double> * err )
    {
        auto * f = TFile::Open( file.c_str() );
        if ( !f || f -> IsZombie() ) return false;
        for ( const auto & n : hyps )
        {
            auto * h = (TH1D *) f -> Get( ( "h_rxj_" + n ).c_str() );
            if ( !h ) { std::cout << "forward_fold_models - no h_rxj_" << n << " in " << file << std::endl; return false; }
            std::vector<double> y, e; double s = 0; int k = 0;
            for ( int b = 1; b <= h -> GetNbinsX(); ++b )
            {
                const double x = h -> GetBinCenter( b ); if ( x < k_lo || x > k_hi ) continue;
                y.push_back( h -> GetBinContent( b ) ); e.push_back( h -> GetBinError( b ) ); s += y.back() * h -> GetBinWidth( b );
                if ( k <= k_nx ) { xlo[k] = h -> GetBinLowEdge( b ); xlo[k + 1] = h -> GetBinLowEdge( b + 1 ); } ++k;
            }
            if ( (int) y.size() != k_nx || s <= 0 ) return false;
            for ( auto & v : y ) v /= s;
            if ( err && n == "data" ) { for ( auto & v : e ) v /= s; *err = e; }
            S[n] = y;
        }
        f -> Close();
        return true;
    };
    auto mean = [&]( const std::vector<double> & y ) { double s = 0, sx = 0; for ( int b = 0; b < k_nx; ++b ) { const double w = y[b] * ( xlo[b + 1] - xlo[b] ); s += w; sx += w * 0.5 * ( xlo[b] + xlo[b + 1] ); } return sx / s; };

    std::ofstream txt( outdir + "/forward_fold_models.txt" );
    txt << "# forward_fold_models_v2: reconstructed-level shifts of <x_J> with statistical and systematic uncertainties (see the macro header)\n";
    struct Shift { double v, st, sy; };
    struct Band { double lo, hi, sy; };
    Shift s_data[4], s_res[4], s_xsc[4]; Band s_hyb[4], s_jew[4];
    Set N[4]; std::vector<double> sy_data[4]; std::map< std::string, std::vector<double> > sy_resp[4];

    for ( int c = 0; c < 4; ++c )
    {
        if ( !load( Form( "%s/c%d.root", nomdir.c_str(), c ), N[c], &derr[c] ) ) { std::cout << "forward_fold_models - cannot read the nominal of class " << c << std::endl; return 1; }
        std::map< std::string, Set > V;
        for ( const auto & s : srcs ) for ( const auto & v : s.vars ) if ( !load( Form( "%s/%s/c%d.root", sysdir.c_str(), v.c_str(), c ), V[v], nullptr ) ) { std::cout << "forward_fold_models - cannot read " << v << " of class " << c << std::endl; return 1; }
        // per-bin systematics: data (data side) and every folded curve (response side)
        sy_data[c].assign( k_nx, 0. );
        for ( const auto & n : hyps ) sy_resp[c][n].assign( k_nx, 0. );
        for ( const auto & s : srcs )
            for ( int b = 0; b < k_nx; ++b )
            {
                if ( s.side == 'd' ) { double m = 0; for ( const auto & v : s.vars ) m = std::max( m, std::fabs( V[v]["data"][b] - N[c]["data"][b] ) ); sy_data[c][b] = std::hypot( sy_data[c][b], m ); }
                else for ( const auto & n : hyps ) { if ( n == "data" ) continue; double m = 0; for ( const auto & v : s.vars ) m = std::max( m, std::fabs( V[v][n][b] - N[c][n][b] ) ); sy_resp[c][n][b] = std::hypot( sy_resp[c][n][b], m ); }
            }
        // shifts and their systematics (recomputed per variation)
        auto shift = [&]( Set & S, const std::string & a, const std::string & b ) { return mean( S[a] ) - mean( S[b] ); };
        auto sys_of = [&]( const std::string & a, const std::string & b )
        {
            double q = 0; const double nom = shift( N[c], a, b );
            for ( const auto & s : srcs ) { double m = 0; for ( const auto & v : s.vars ) m = std::max( m, std::fabs( shift( V[v], a, b ) - nom ) ); q = std::hypot( q, m ); }
            return q;
        };
        double es = 0; { const double m = mean( N[c]["data"] ); double s = 0; for ( int b = 0; b < k_nx; ++b ) s += N[c]["data"][b] * ( xlo[b + 1] - xlo[b] ); for ( int b = 0; b < k_nx; ++b ) es += std::pow( ( xlo[b + 1] - xlo[b] ) * ( 0.5 * ( xlo[b] + xlo[b + 1] ) - m ) / s * derr[c][b], 2 ); es = std::sqrt( es ); }
        s_data[c] = { shift( N[c], "data", "pp" ), es, sys_of( "data", "pp" ) };
        s_res[c] = { shift( N[c], "result_it2", "pp" ), 0., sys_of( "result_it2", "pp" ) };
        s_xsc[c] = { shift( N[c], "xscape_medium", "xscape_vacuum" ), 0., sys_of( "xscape_medium", "xscape_vacuum" ) };
        s_hyb[c] = { 1e9, -1e9, 0. }; s_jew[c] = { 1e9, -1e9, 0. };
        for ( const std::string n : { "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake", "hybrid_tc170_wake" } ) { const double d = shift( N[c], n, "hybrid_vacuum" ); s_hyb[c].lo = std::min( s_hyb[c].lo, d ); s_hyb[c].hi = std::max( s_hyb[c].hi, d ); s_hyb[c].sy = std::max( s_hyb[c].sy, sys_of( n, "hybrid_vacuum" ) ); }
        for ( const std::string n : { "jewel_norecoil", "jewel_recoil_4momsub" } ) { const double d = shift( N[c], n, "jewel_vacuum" ); s_jew[c].lo = std::min( s_jew[c].lo, d ); s_jew[c].hi = std::max( s_jew[c].hi, d ); s_jew[c].sy = std::max( s_jew[c].sy, sys_of( n, "jewel_vacuum" ) ); }
        auto sig = [&]( double model, double msy ) { return ( s_data[c].v - model ) / std::sqrt( s_data[c].st * s_data[c].st + s_data[c].sy * s_data[c].sy + msy * msy ); };
        txt << "\nclass " << cname[c] << "\n";
        txt << Form( "  data - folded p+p shape           %+.4f +- %.4f (stat) +- %.4f (sys)\n", s_data[c].v, s_data[c].st, s_data[c].sy );
        txt << Form( "  unfolded result refolded - p+p    %+.4f +- %.4f (sys)\n", s_res[c].v, s_res[c].sy );
        txt << Form( "  Hybrid   medium - vacuum, folded  %+.4f to %+.4f +- %.4f (sys)   data - model: %.1f to %.1f sigma\n", s_hyb[c].lo, s_hyb[c].hi, s_hyb[c].sy, sig( s_hyb[c].lo, s_hyb[c].sy ), sig( s_hyb[c].hi, s_hyb[c].sy ) );
        txt << Form( "  X-SCAPE  medium - vacuum, folded  %+.4f +- %.4f (sys)   data - model: %.1f sigma\n", s_xsc[c].v, s_xsc[c].sy, sig( s_xsc[c].v, s_xsc[c].sy ) );
        txt << Form( "  JEWEL    medium - vacuum, folded  %+.4f to %+.4f +- %.4f (sys)   data - model: %.1f to %.1f sigma\n", s_jew[c].lo, s_jew[c].hi, s_jew[c].sy, sig( s_jew[c].lo, s_jew[c].sy ), sig( s_jew[c].hi, s_jew[c].sy ) );
        txt << "  per x_J bin, data: value, stat %, sys % |";
        for ( int b = 0; b < k_nx; ++b ) txt << Form( " %.3f %.1f %.1f |", N[c]["data"][b], 100 * derr[c][b] / N[c]["data"][b], 100 * sy_data[c][b] / N[c]["data"][b] );
        txt << "\n";
    }

    // ---- figure 1: four panels
    {
        auto * cv = new TCanvas( "c_forward_fold_models_panels", "", 1500, 760 );
        const double L = 0.065, R = 0.01, YB = 0.36, T = 0.03, B = 0.13, W = ( 1 - L - R ) / 4;
        double ytop = 0; for ( int c = 0; c < 4; ++c ) for ( int b = 0; b < k_nx; ++b ) ytop = std::max( { ytop, N[c]["data"][b], N[c]["pp"][b] } );
        ytop *= 1.75;
        auto steps = [&]( const std::vector<double> & y, int col, int sty, int wid ) { auto * h = new TH1D( Form( "hs_%p_%d", (void *) &y, col ), "", k_nx, xlo.data() ); h -> SetDirectory( nullptr ); for ( int b = 0; b < k_nx; ++b ) h -> SetBinContent( b + 1, y[b] ); h -> SetLineColor( col ); h -> SetLineStyle( sty ); h -> SetLineWidth( wid ); h -> Draw( "HIST SAME" ); return h; };
        auto band = [&]( const std::vector<double> & lo, const std::vector<double> & hi, int col ) { auto * g = new TGraph(); int n = 0; for ( int b = 0; b < k_nx; ++b ) { g -> SetPoint( n++, xlo[b], lo[b] ); g -> SetPoint( n++, xlo[b + 1], lo[b] ); } for ( int b = k_nx; b-- > 0; ) { g -> SetPoint( n++, xlo[b + 1], hi[b] ); g -> SetPoint( n++, xlo[b], hi[b] ); } g -> SetFillColorAlpha( col, 0.40 ); g -> SetLineColor( col ); g -> SetLineWidth( 1 ); g -> Draw( "F SAME" ); return g; };
        TGraph * lh = nullptr, * lj = nullptr, * lx = nullptr; TH1D * lp = nullptr; TGraphErrors * ld = nullptr;
        for ( int c = 0; c < 4; ++c )
        {
            cv -> cd();
            const double x0 = c == 0 ? 0 : L + c * W, x1 = c == 3 ? 1 : L + ( c + 1 ) * W, lm = c == 0 ? L / ( x1 - x0 ) : 0, rm = c == 3 ? R / ( x1 - x0 ) : 0;
            auto * pu = new TPad( Form( "pu%d", c ), "", x0, YB, x1, 1 ); pu -> SetLeftMargin( lm ); pu -> SetRightMargin( rm ); pu -> SetTopMargin( T / ( 1 - YB ) ); pu -> SetBottomMargin( 0 ); pu -> SetFillStyle( 4000 ); pu -> Draw();
            auto * pl = new TPad( Form( "pl%d", c ), "", x0, 0, x1, YB ); pl -> SetLeftMargin( lm ); pl -> SetRightMargin( rm ); pl -> SetTopMargin( 0 ); pl -> SetBottomMargin( B / YB ); pl -> SetFillStyle( 4000 ); pl -> Draw();
            // envelopes with the response systematics (largest of the members' systematics per bin)
            auto envelope = [&]( const std::vector<std::string> & m, std::vector<double> & lo, std::vector<double> & hi, bool ratio )
            {
                lo.assign( k_nx, 1e9 ); hi.assign( k_nx, -1e9 );
                for ( int b = 0; b < k_nx; ++b )
                {
                    double sy = 0; for ( const auto & n : m ) { lo[b] = std::min( lo[b], N[c][n][b] ); hi[b] = std::max( hi[b], N[c][n][b] ); sy = std::max( sy, sy_resp[c][n][b] ); }
                    lo[b] = std::max( 0., lo[b] - sy ); hi[b] += sy;
                    if ( ratio ) { lo[b] /= N[c]["data"][b]; hi[b] /= N[c]["data"][b]; }
                }
            };
            const std::vector<std::string> mh = { "hybrid_tc145_nowake", "hybrid_tc145_wake", "hybrid_tc170_nowake", "hybrid_tc170_wake" }, mj = { "jewel_norecoil", "jewel_recoil_4momsub" }, mx = { "xscape_medium" };
            for ( int r = 0; r < 2; ++r )
            {
                ( r ? pl : pu ) -> cd();
                auto * fr = ( r ? pl : pu ) -> DrawFrame( k_lo, r ? 0. : 0.001, k_hi, r ? 4.4 : ytop, r ? ";x_{J}^{reco};" : ";;" );
                fr -> GetXaxis() -> SetLabelFont( 43 ); fr -> GetXaxis() -> SetLabelSize( r ? 22 : 0 ); fr -> GetXaxis() -> SetTitleFont( 43 ); fr -> GetXaxis() -> SetTitleSize( 26 ); fr -> GetXaxis() -> SetTitleOffset( 1.0 ); fr -> GetXaxis() -> SetNdivisions( 505 );
                fr -> GetYaxis() -> SetLabelFont( 43 ); fr -> GetYaxis() -> SetLabelSize( c == 0 ? 22 : 0 ); fr -> GetYaxis() -> SetTitleFont( 43 ); fr -> GetYaxis() -> SetTitleSize( 26 ); fr -> GetYaxis() -> SetTitleOffset( 1.9 ); fr -> GetYaxis() -> SetNdivisions( 505 );
                if ( c == 0 ) fr -> GetYaxis() -> SetTitle( r ? "Folded / data" : "1/N_{pair} dN_{pair}/dx_{J}^{reco}" );
                std::vector<double> lo, hi;
                envelope( mh, lo, hi, r ); auto * gh = band( lo, hi, kAzure + 2 );
                envelope( mj, lo, hi, r ); auto * gj = band( lo, hi, kRed + 1 );
                envelope( mx, lo, hi, r ); auto * gx = band( lo, hi, kGreen + 3 );
                std::vector<double> yp = N[c]["pp"]; if ( r ) for ( int b = 0; b < k_nx; ++b ) yp[b] /= N[c]["data"][b];
                auto * hp = steps( yp, kGray + 2, 2, 2 );
                for ( int b = 0; b < k_nx; ++b )
                {
                    const double y = r ? 1. : N[c]["data"][b], e = sy_data[c][b] / ( r ? N[c]["data"][b] : 1. );
                    auto * bx = new TBox( xlo[b], y - e, xlo[b + 1], y + e ); bx -> SetFillStyle( 0 ); bx -> SetLineColor( kBlack ); bx -> SetLineWidth( 1 ); bx -> Draw( "l" );
                }
                auto * gd = new TGraphErrors();
                for ( int b = 0; b < k_nx; ++b ) { const double sc = r ? N[c]["data"][b] : 1.; gd -> SetPoint( b, 0.5 * ( xlo[b] + xlo[b + 1] ), N[c]["data"][b] / sc ); gd -> SetPointError( b, 0.5 * ( xlo[b + 1] - xlo[b] ), derr[c][b] / sc ); }
                gd -> SetMarkerStyle( 20 ); gd -> SetMarkerSize( 1.1 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> Draw( "P SAME" );
                if ( r ) { TLine one; one.SetLineStyle( 2 ); one.SetLineColor( kGray + 2 ); one.DrawLine( k_lo, 1, k_hi, 1 ); }
                if ( !r ) { lh = gh; lj = gj; lx = gx; lp = hp; ld = gd; }
                TLatex t; t.SetNDC(); t.SetTextFont( 43 );
                if ( !r )
                {
                    t.SetTextSize( 24 ); t.SetTextAlign( 31 ); t.DrawLatex( 1 - rm - 0.04, 0.88, cname[c] ); t.SetTextAlign( 11 );
                    const double xl = lm + 0.06;
                    if ( c == 2 ) { t.DrawLatex( xl, 0.88, "#it{#bf{sPHENIX}} Internal" ); t.SetTextSize( 19 ); t.DrawLatex( xl, 0.81, "Au+Au #sqrt{s_{NN}} = 200 GeV" ); t.DrawLatex( xl, 0.75, "anti-k_{t} R = 0.3, reconstructed level" ); t.DrawLatex( xl, 0.69, "30 < p_{T,1}^{reco} < 43.2 GeV, p_{T,2}^{reco} > 10.1 GeV" ); }
                    if ( c == 3 )
                    {
                        auto * lg = new TLegend( xl, 0.50, 0.80, 0.84 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextFont( 43 ); lg -> SetTextSize( 19 );
                        lg -> AddEntry( ld, "Data (bars stat., boxes sys.)", "PE" ); lg -> AddEntry( lp, "p+p shape, folded", "L" ); lg -> AddEntry( lh, "Hybrid, folded", "F" ); lg -> AddEntry( lx, "X-SCAPE, folded", "F" ); lg -> AddEntry( lj, "JEWEL, folded", "F" );
                        lg -> Draw();
                    }
                }
                ( r ? pl : pu ) -> RedrawAxis();
            }
        }
        cv -> SaveAs( ( outdir + "/forward_fold_models_panels.pdf" ).c_str() );
    }
    // ---- figure 2: shifts against centrality (peripheral to central, as the Delta<x_J> figure of the paper)
    {
        auto * cv = new TCanvas( "c_forward_fold_models_delta", "", 600, 500 );
        cv -> SetLeftMargin( 0.18 );
        auto * fr = new TH1D( "h_frame_ffdelta", ";centrality class;#LTx_{J}^{reco}#GT #minus #LTx_{J}^{reco}#GT_{no medium}", 4, 0, 4 ); fr -> SetDirectory( nullptr );
        for ( int i = 0; i < 4; ++i ) fr -> GetXaxis() -> SetBinLabel( i + 1, cname[3 - i] );
        fr -> GetXaxis() -> SetLabelSize( 0.055 ); fr -> GetXaxis() -> SetTitleOffset( 1.25 );
        fr -> SetMinimum( -0.17 ); fr -> SetMaximum( 0.07 ); fr -> GetYaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetTitleOffset( 1.6 ); fr -> Draw( "AXIS" );
        TLine zero; zero.SetLineStyle( 2 ); zero.SetLineColor( kGray + 2 ); zero.DrawLine( 0, 0, 4, 0 );
        auto band = [&]( const std::vector<double> & lo, const std::vector<double> & hi, int col ) { auto * g = new TGraph(); for ( int i = 0; i < 4; ++i ) g -> SetPoint( i, i + 0.5, lo[3 - i] ); for ( int i = 0; i < 4; ++i ) g -> SetPoint( 4 + i, 3.5 - i, hi[i] ); g -> SetFillColorAlpha( col, 0.40 ); g -> SetLineColor( col ); g -> Draw( "F SAME" ); return g; };
        std::vector<double> lo( 4 ), hi( 4 );
        for ( int c = 0; c < 4; ++c ) { lo[c] = s_hyb[c].lo - s_hyb[c].sy; hi[c] = s_hyb[c].hi + s_hyb[c].sy; } auto * gh = band( lo, hi, kAzure + 2 );
        for ( int c = 0; c < 4; ++c ) { lo[c] = s_jew[c].lo - s_jew[c].sy; hi[c] = s_jew[c].hi + s_jew[c].sy; } auto * gj = band( lo, hi, kRed + 1 );
        for ( int c = 0; c < 4; ++c ) { lo[c] = s_xsc[c].v - s_xsc[c].sy; hi[c] = s_xsc[c].v + s_xsc[c].sy; } auto * gx = band( lo, hi, kGreen + 3 );
        for ( int i = 0; i < 4; ++i ) { const int c = 3 - i; auto * bx = new TBox( i + 0.5 - 0.08, s_data[c].v - s_data[c].sy, i + 0.5 + 0.08, s_data[c].v + s_data[c].sy ); bx -> SetFillColorAlpha( kGray + 1, 0.6 ); bx -> SetLineWidth( 0 ); bx -> Draw(); }
        auto * gd = new TGraphErrors(); for ( int i = 0; i < 4; ++i ) { gd -> SetPoint( i, i + 0.5, s_data[3 - i].v ); gd -> SetPointError( i, 0, s_data[3 - i].st ); }
        gd -> SetMarkerStyle( 20 ); gd -> SetMarkerColor( kBlack ); gd -> SetLineColor( kBlack ); gd -> Draw( "P SAME" );
        TLatex l; l.SetNDC(); l.SetTextFont( 42 ); l.SetTextSize( 0.045 ); l.DrawLatex( 0.22, 0.88, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.033 ); l.DrawLatex( 0.22, 0.83, "Au+Au #sqrt{s_{NN}} = 200 GeV, reconstructed level" );
        l.DrawLatex( 0.22, 0.79, "anti-k_{t} R = 0.3, 30 < p_{T,1}^{reco} < 43.2 GeV" );
        auto * lg = new TLegend( 0.22, 0.17, 0.62, 0.44 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 );
        lg -> SetHeader( "Models: medium #minus vacuum, folded" );
        lg -> AddEntry( gd, "Data #minus folded p+p (box: sys.)", "PE" ); lg -> AddEntry( gh, "Hybrid", "F" ); lg -> AddEntry( gx, "X-SCAPE", "F" ); lg -> AddEntry( gj, "JEWEL", "F" );
        lg -> Draw();
        cv -> RedrawAxis();
        cv -> SaveAs( ( outdir + "/forward_fold_models_delta.pdf" ).c_str() );
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/{forward_fold_models_panels.pdf,forward_fold_models_delta.pdf,forward_fold_models.txt}" << std::endl;
    return 0;
}
#endif
