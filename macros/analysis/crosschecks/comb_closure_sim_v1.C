#ifndef _COMB_CLOSURE_SIM_V1_C_
#define _COMB_CLOSURE_SIM_V1_C_
// comb_closure_sim_v1.C (2026-12-23): closure of the combinatoric subtraction in simulation on the response of the chain
// "final_v2", per sub-leading pT bin, for two background shapes (J. Nagle, paper-draft review 12-23: low pT2 in 0-30 % and cos 4):
//   (a) trend     1 + 2 v22 cos 2x + 2 v33 cos 3x, v22 / v33 from the simulation's own pT2 trend (trend file of
//                 comb_closure_plots.C "sim", the same derivation as the data trend of the config: estimate (ii), held constant
//                 above the last point), clamped to [0, 0.5];
//   (b) trend+v4  the same v22 / v33 plus 2 v44 cos 4x, v44 fitted per (pT1, pT2) bin to the |Delta eta| > 0.8 inclusive pairs over
//                 FLOW_FIT_LOW..HIGH (0-2.5), limits [-0.5, 0.5] (FLOW_FIT_V4: 1 of makeUnfoldingHists_v3.C).
// The level is taken from the exclusive pairs in the sideband 0.8-2.5 (bins FindBin(0.8)..FindBin(2.5), as the chain); S = exclusive
// pairs in the window (delta phi >= 7 pi / 8) - background; MM = window pairs whose two reco jets are both truth-matched (to any truth
// jet; h_ex_MM of the fill), as the brief defines it. M12 = both matched to the two LEADING truth jets (the note's earlier closure) is
// given as a second column: it is not a closure quantity, since pairs with the sub-leading reco jet matched to a third truth jet are
// genuine jet pairs that no background subtraction removes (S / M12 is 1.05-1.4 even where B / W < 1 %).
// The simulation is weighted: harmonic fits are chi2 fits with the Sumw2 errors (option "0RQ"), and the low-count rule of the chain
// (fewer pairs than fit bins -> flat background) uses N_eff = (sum w)^2 / sum w^2.
// Statistical uncertainty of S / MM: linear propagation of the independent Sumw2 variances of the unmatched window pairs U = W - MM,
// the sideband sum and MM (shape held fixed, as in the chain); for (b) the change of S for v44 +- its fit error is added in quadrature.
// v44 study: per pT2 bin, inclusive pairs summed over pT1 >= 25 GeV, fitted with v22, v33, v44 free over 0-2.5, against the Bessel
// expectation of a fake rate modulated as exp( a cos 2 (phi - Psi) ): v22 = ( I1 / I0 )^2 -> a -> v44 = ( I2 / I0 )^2.
// Inputs : filldir  fills of comb_closure_fill_v11.C (one file per sample, sample weights included, scale s0)
//          config   configs/unfolding_final_v2/binning_AA.config (bins, window, fit range)
//          trend    trend_<tag>.txt of comb_closure_plots.C "sim" on the same fills ("c <c> v22 p0 p1 v33 p0 p1 max m2 m3")
// Outputs: <outdir>/comb_closure_sim.txt, sm_vs_pt2_lead{25-30,30-36,36-43}.pdf, dphi_lowpt2_lead30-36_cent{0,1}.pdf,
//          dphi_sum_lead25_cent<c>.pdf, v44_vs_pt2.pdf
//   root -l -b -q 'comb_closure_sim_v1.C+("<filldir>","<config>","<trend>","<outdir>")'
#include <sPhenixStyle.C>

#include <dijetana/read_binning.h>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int comb_closure_sim_v1( const std::string & filldir = "/sphenix/tg/tg01/jets/tmengel/ppg14/final_v2_combclosure_20261223/fill",
                         const std::string & config  = "configs/unfolding_final_v2/binning_AA.config",
                         const std::string & trend   = "",
                         const std::string & outdir  = "plots/comb_closure_sim_v1" )
{
    SetsPhenixStyle();
    gStyle -> SetOptStat( 0 );
    gStyle -> SetEndErrorSize( 0 );
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncl = 4, k_ilo = 7, k_ihi = 12;
    const std::vector< std::string > k_cent = { "0-10%", "10-30%", "30-50%", "50-90%" };
    const double k_side_lo = 0.8, k_side_hi = 2.5;

    read_binning rb( config.c_str() );
    float fedges[ 64 ];
    rb.get_pt_bins( fedges );
    std::vector< double > edges( 16 );
    for ( int k = 0; k < 16; ++k ) edges[ k ] = fedges[ k ];
    const double cut = rb.get_dphicut(), flo = rb.get_flow_fit_low(), fhi = rb.get_flow_fit_high();
    auto ptc = [ & ]( int j ) { return 0.5 * ( edges[ j ] + edges[ j + 1 ] ); };
    auto clampv = []( double v ) { return std::min( 0.5, std::max( 0.0, v ) ); };
    std::cout << "window from " << cut << ", fit " << flo << "-" << fhi << ", pT edges";
    for ( int k = 0; k < 12; ++k ) std::cout << " " << edges[ k ];
    std::cout << std::endl;

    // ------------------------------------------------------------------ trend of the simulation
    double tp[ 4 ][ 6 ] = { { 0 } };
    {
        std::ifstream in( trend );
        if ( !in )
        {
            std::cout << "comb_closure_sim_v1 - cannot read trend " << trend << std::endl;
            return 1;
        }
        std::string l;
        int nread = 0;
        while ( std::getline( in, l ) )
        {
            int c;
            double a, b, d, e, m2 = 999, m3 = 999;
            if ( sscanf( l.c_str(), "c %d v22 %lf %lf v33 %lf %lf max %lf %lf", &c, &a, &b, &d, &e, &m2, &m3 ) >= 5 && c >= 0 && c < 4 )
            {
                tp[ c ][ 0 ] = a; tp[ c ][ 1 ] = b; tp[ c ][ 2 ] = d; tp[ c ][ 3 ] = e; tp[ c ][ 4 ] = m2; tp[ c ][ 5 ] = m3;
                ++nread;
            }
        }
        if ( nread != 4 )
        {
            std::cout << "comb_closure_sim_v1 - " << nread << " classes in " << trend << std::endl;
            return 1;
        }
    }
    auto v22t = [ & ]( int c, int j ) { return clampv( tp[ c ][ 0 ] + tp[ c ][ 1 ] * std::min( ptc( j ), tp[ c ][ 4 ] ) ); };
    auto v33t = [ & ]( int c, int j ) { return clampv( tp[ c ][ 2 ] + tp[ c ][ 3 ] * std::min( ptc( j ), tp[ c ][ 5 ] ) ); };

    // ------------------------------------------------------------------ fills, summed over the samples
    std::map< std::string, TH1D * > hs;
    auto key = []( const std::string & k, int c, int i, int j ) { return std::string( Form( "%s_%d_%d_%d", k.c_str(), c, i, j ) ); };
    {
        void * dir = gSystem -> OpenDirectory( filldir.c_str() );
        if ( !dir )
        {
            std::cout << "comb_closure_sim_v1 - cannot open " << filldir << std::endl;
            return 1;
        }
        std::vector< std::string > files;
        while ( const char * e = gSystem -> GetDirEntry( dir ) )
        {
            std::string s( e );
            if ( s.size() > 5 && s.substr( s.size() - 5 ) == ".root" ) files.push_back( s );
        }
        gSystem -> FreeDirectory( dir );
        std::sort( files.begin(), files.end() );
        std::cout << files.size() << " fills in " << filldir << ":";
        for ( const auto & s : files ) std::cout << " " << s;
        std::cout << std::endl;
        const std::vector< std::pair< std::string, std::string > > src = { { "all", "h_ex_all" }, { "M12", "h_ex_M12" }, { "MA", "h_ex_MM" }, { "in", "h_etain" } };
        for ( const auto & fn : files )
        {
            auto * f = TFile::Open( ( filldir + "/" + fn ).c_str() );
            if ( !f || f -> IsZombie() )
            {
                std::cout << "comb_closure_sim_v1 - bad file " << fn << std::endl;
                return 1;
            }
            for ( int c = 0; c < k_ncl; ++c ) for ( int i = k_ilo; i <= k_ihi; ++i ) for ( int j = 0; j <= i; ++j ) for ( const auto & s : src )
            {
                const std::string nm = Form( "%s_c%d_%d_%d_s0", s.second.c_str(), c, i, j );
                auto * h = static_cast< TH1D * >( f -> Get( nm.c_str() ) );
                if ( !h )
                {
                    std::cout << "comb_closure_sim_v1 - missing " << nm << " in " << fn << std::endl;
                    return 1;
                }
                const std::string k = key( s.first, c, i, j );
                if ( !hs.count( k ) )
                {
                    hs[ k ] = static_cast< TH1D * >( h -> Clone( ( "s_" + k ).c_str() ) );
                    hs[ k ] -> SetDirectory( nullptr );
                    if ( hs[ k ] -> GetSumw2N() == 0 ) hs[ k ] -> Sumw2();
                }
                else hs[ k ] -> Add( h );
            }
            f -> Close();
        }
    }
    auto H = [ & ]( const std::string & k, int c, int i, int j ) -> TH1D * { auto it = hs.find( key( k, c, i, j ) ); return it == hs.end() ? nullptr : it -> second; };

    // ------------------------------------------------------------------ helpers
    auto sum_var = []( TH1D * h, int b0, int b1, double & v )
    {
        double s = 0;
        v = 0;
        for ( int b = b0; b <= b1; ++b ) { s += h -> GetBinContent( b ); v += std::pow( h -> GetBinError( b ), 2 ); }
        return s;
    };
    auto neff_fit = [ & ]( TH1D * g )
    {
        double v = 0;
        const double s = sum_var( g, g -> FindBin( flo + 1e-4 ), g -> FindBin( fhi - 1e-4 ), v );
        return v > 0 ? s * s / v : 0.0;
    };
    auto low_count = [ & ]( TH1D * g ) { return neff_fit( g ) < g -> FindBin( fhi ) - g -> FindBin( flo ); };
    auto shape_int = []( double v2, double v3, double v4, double a, double b )
    {
        return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) )
               + 0.5 * v4 * ( std::sin( 4 * b ) - std::sin( 4 * a ) );
    };
    auto * ffit = new TF1( "ffit", "[0] * ( 1 + 2 * [1] * cos( 2.0 * x ) + 2 * [2] * cos( 3.0 * x ) + 2 * [3] * cos( 4.0 * x ) )", flo, fhi );
    // fit of an inclusive histogram: free = 0 -> v22, v33 fixed to v[0], v[1], v44 free; free = 1 -> all three free (v22, v33 in [0, 0.5])
    auto fit_v4 = [ & ]( TH1D * g, int free, double v[ 3 ], double e[ 3 ] ) -> bool
    {
        e[ 0 ] = e[ 1 ] = e[ 2 ] = 0;
        const int b_lo = g -> FindBin( flo + 1e-4 ), b_hi = g -> FindBin( fhi - 1e-4 );
        const double m = g -> Integral( b_lo, b_hi ) / ( b_hi - b_lo + 1 );
        if ( !( m > 0 ) ) return false;
        for ( int p = 0; p < 4; ++p ) ffit -> ReleaseParameter( p );
        ffit -> SetParameters( m, free ? 0.02 : v[ 0 ], free ? 0.01 : v[ 1 ], 0 );
        ffit -> SetParLimits( 0, 0, 100 * m + 1 );
        if ( free )
        {
            ffit -> SetParLimits( 1, 0, 0.5 );
            ffit -> SetParLimits( 2, 0, 0.5 );
        }
        else
        {
            ffit -> FixParameter( 1, v[ 0 ] );
            ffit -> FixParameter( 2, v[ 1 ] );
        }
        ffit -> SetParLimits( 3, -0.5, 0.5 );
        g -> Fit( ffit, "0RQ" );
        for ( int p = 0; p < 3; ++p ) { v[ p ] = ffit -> GetParameter( p + 1 ); e[ p ] = ffit -> GetParError( p + 1 ); }
        return true;
    };
    // background histogram for harmonics v (level from the exclusive sideband); returns the window sum
    auto make_bkg = [ & ]( TH1D * h, const double v[ 3 ], TH1D * out ) -> double
    {
        out -> Reset();
        const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        const double side_mean = h -> Integral( s0, s1 ) / ( s1 - s0 + 1 );
        const double shape_side = shape_int( v[ 0 ], v[ 1 ], v[ 2 ], k_side_lo, k_side_hi ) / ( k_side_hi - k_side_lo );
        if ( !( shape_side > 0 ) ) return 0;
        const double level = side_mean / shape_side, bw = h -> GetBinWidth( 1 );
        for ( int k = 1; k <= out -> GetNbinsX(); ++k )
        {
            const double a = out -> GetBinLowEdge( k ), b = a + out -> GetBinWidth( k );
            out -> SetBinContent( k, level * shape_int( v[ 0 ], v[ 1 ], v[ 2 ], a, b ) / bw );
        }
        return out -> Integral( out -> FindBin( cut + 1e-6 ), out -> GetNbinsX() );
    };

    // ------------------------------------------------------------------ per bin
    struct Bin
    {
        double W { 0 }, vW { 0 }, M { 0 }, vM { 0 }, MA { 0 }, vMA { 0 }, side { 0 }, vside { 0 };
        double B[ 2 ] { 0, 0 }, dS4 { 0 }, v[ 3 ] { 0, 0, 0 }, v44 { 0 }, e44 { 0 }, neff { 0 };
        bool flat { false }, ok { false };
    };
    std::map< std::string, Bin > bins;
    std::map< std::string, TH1D * > bk;   // backgrounds per bin and shape
    for ( int c = 0; c < k_ncl; ++c ) for ( int i = k_ilo; i <= k_ihi; ++i ) for ( int j = 1; j <= i; ++j )
    {
        TH1D * h = H( "all", c, i, j ), * g = H( "in", c, i, j ), * m = H( "M12", c, i, j ), * ma = H( "MA", c, i, j );
        Bin r;
        const int w0 = h -> FindBin( cut + 1e-6 ), w1 = h -> GetNbinsX(), s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        r.W = sum_var( h, w0, w1, r.vW );
        r.M = sum_var( m, w0, w1, r.vM );
        r.MA = sum_var( ma, w0, w1, r.vMA );
        r.side = sum_var( h, s0, s1, r.vside );
        r.neff = neff_fit( g );
        r.flat = low_count( g );
        double va[ 3 ] = { 0, 0, 0 }, vb[ 3 ] = { 0, 0, 0 }, eb[ 3 ] = { 0, 0, 0 };
        if ( !r.flat )
        {
            va[ 0 ] = vb[ 0 ] = v22t( c, j );
            va[ 1 ] = vb[ 1 ] = v33t( c, j );
            fit_v4( g, 0, vb, eb );
            r.v44 = vb[ 2 ];
            r.e44 = eb[ 2 ];
        }
        for ( int p = 0; p < 3; ++p ) r.v[ p ] = vb[ p ];
        for ( int s = 0; s < 2; ++s )
        {
            auto * o = static_cast< TH1D * >( h -> Clone( Form( "bk%d_%s", s, key( "", c, i, j ).c_str() ) ) );
            o -> SetDirectory( nullptr );
            r.B[ s ] = make_bkg( h, s == 0 ? va : vb, o );
            bk[ key( s == 0 ? "a" : "b", c, i, j ) ] = o;
        }
        if ( !r.flat && r.e44 > 0 )
        {
            TH1D tmp( *h );
            double vu[ 3 ] = { vb[ 0 ], vb[ 1 ], vb[ 2 ] + r.e44 }, vd[ 3 ] = { vb[ 0 ], vb[ 1 ], vb[ 2 ] - r.e44 };
            r.dS4 = 0.5 * std::fabs( make_bkg( h, vu, &tmp ) - make_bkg( h, vd, &tmp ) );
        }
        r.ok = r.M > 0;
        bins[ key( "", c, i, j ) ] = r;
    }
    // S / MM and its uncertainty for a set of bins (sums); s = shape 0 (a) / 1 (b); ma = MA as denominator
    struct Ratio { double R { 0 }, e { 0 }, S { 0 }, M { 0 }; };
    auto ratio = [ & ]( const std::vector< std::string > & ks, int s, bool use_ma ) -> Ratio
    {
        Ratio o;
        double U = 0, vU = 0, rs = 0, vrs = 0, M = 0, vM = 0, d4 = 0;
        for ( const auto & k : ks )
        {
            const Bin & b = bins[ k ];
            const double m = use_ma ? b.MA : b.M, vm = use_ma ? b.vMA : b.vM;
            const double r = b.side > 0 ? b.B[ s ] / b.side : 0;
            U += b.W - m;
            vU += std::max( 0.0, b.vW - vm );
            rs += b.B[ s ];
            vrs += r * r * b.vside;
            M += m;
            vM += vm;
            if ( s == 1 ) d4 += b.dS4 * b.dS4;
        }
        if ( !( M > 0 ) ) return o;
        o.S = M + U - rs;
        o.M = M;
        o.R = o.S / M;
        o.e = std::sqrt( ( vU + vrs + d4 ) / ( M * M ) + std::pow( U - rs, 2 ) * vM / std::pow( M, 4 ) );
        return o;
    };

    // ------------------------------------------------------------------ table
    std::ofstream txt( outdir + "/comb_closure_sim.txt" );
    txt << "# comb_closure_sim_v1: closure of the combinatoric subtraction in simulation (final_v2 response), fills " << filldir << "\n";
    txt << "# trend " << trend << "\n";
    txt << "# S / MM, S = exclusive window pairs (dphi >= 7pi/8) - background (level from the exclusive sideband 0.8-2.5); MM = window pairs with both\n";
    txt << "# reco jets truth-matched (any truth jet); S/M12 (both matched to the two leading truth jets) in the integrated table. (a) trend: v22, v33 from the simulation trend; (b) trend+v4: plus v44 fitted per bin to\n";
    txt << "# the |deta| > 0.8 inclusive pairs over " << flo << "-" << fhi << " (chi2, Sumw2). Uncertainty: linear propagation of the Sumw2 variances of\n";
    txt << "# U = W - MM, the sideband and MM; (b) adds half the change of S for v44 +- its fit error. B = background in the window, W = exclusive window pairs.\n";
    txt << "# simulation trend: c v22(p0 p1) v33(p0 p1) max:\n";
    for ( int c = 0; c < k_ncl; ++c ) txt << Form( "#   c%d v22 %.5f %+.5f v33 %.5f %+.5f max %.1f %.1f\n", c, tp[ c ][ 0 ], tp[ c ][ 1 ], tp[ c ][ 2 ], tp[ c ][ 3 ], tp[ c ][ 4 ], tp[ c ][ 5 ] );
    const std::vector< std::pair< std::string, std::pair< int, int > > > leads = { { "25-30", { 7, 7 } }, { "30-36", { 8, 8 } }, { "36-43.2", { 9, 9 } } };
    for ( int c = 0; c < k_ncl; ++c )
    {
        txt << "\n===== " << k_cent[ c ] << " =====\n";
        for ( int il = 0; il < 3; ++il )
        {
            const int i = leads[ il ].second.first;
            txt << "-- pT1 " << leads[ il ].first << " GeV\n";
            txt << Form( "%-12s %6s %6s %6s %12s %12s %12s %12s %8s %8s %16s %16s %16s\n", "pT2[GeV]", "v22", "v33", "Neff_in", "W", "MM", "B(a)", "B(b)", "B(a)/W", "B(b)/W", "S/MM (a)", "S/MM (b)", "v44" );
            for ( int j = 1; j <= i; ++j )
            {
                const std::string k = key( "", c, i, j );
                const Bin & b = bins[ k ];
                const Ratio ra = ratio( { k }, 0, true ), rb2 = ratio( { k }, 1, true );
                txt << Form( "%5.1f-%-6.1f %6.3f %6.3f %6.0f %12.4g %12.4g %12.4g %12.4g %8.3f %8.3f %7.3f +- %6.3f %7.3f +- %6.3f %7.3f +- %6.3f%s\n",
                             edges[ j ], edges[ j + 1 ], b.v[ 0 ], b.v[ 1 ], b.neff, b.W, b.MA, b.B[ 0 ], b.B[ 1 ], b.W > 0 ? b.B[ 0 ] / b.W : 0., b.W > 0 ? b.B[ 1 ] / b.W : 0.,
                             ra.R, ra.e, rb2.R, rb2.e, b.v44, b.e44, b.flat ? "  flat" : "" );
            }
        }
    }
    txt << "\n===== integrated: pT2 > 10.1 GeV (sub-leading bins from 10.07 GeV) =====\n";
    txt << Form( "%-8s %-10s %18s %18s %18s %18s\n", "class", "pT1[GeV]", "S/MM (a)", "S/MM (b)", "S/M12 (a)", "S/M12 (b)" );
    const std::vector< std::pair< std::string, std::pair< int, int > > > ilead = { { "25-30", { 7, 7 } }, { "30-36", { 8, 8 } }, { "36-43.2", { 9, 9 } }, { "30-43.2", { 8, 9 } } };
    for ( int c = 0; c < k_ncl; ++c ) for ( const auto & l : ilead )
    {
        std::vector< std::string > ks;
        for ( int i = l.second.first; i <= l.second.second; ++i ) for ( int j = 2; j <= i; ++j ) ks.push_back( key( "", c, i, j ) );
        Ratio r[ 4 ] = { ratio( ks, 0, true ), ratio( ks, 1, true ), ratio( ks, 0, false ), ratio( ks, 1, false ) };
        txt << Form( "%-8s %-10s", k_cent[ c ].c_str(), l.first.c_str() );
        for ( const auto & x : r ) txt << Form( "   %7.4f +- %6.4f", x.R, x.e );
        txt << "\n";
    }

    // ------------------------------------------------------------------ labels
    auto label = [ & ]( double x, double y, double sz, const std::vector< std::string > & extra )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( sz );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Simulation" );
        l.SetTextSize( 0.8 * sz );
        double yy = y - 1.05 * sz;
        for ( const auto & s : extra ) { l.DrawLatex( x, yy, s.c_str() ); yy -= 0.95 * sz; }
    };
    const std::string k_sys = "PYTHIA 8 + HIJING, #sqrt{s_{NN}} = 200 GeV";
    const std::string k_jet = "anti-k_{t} R = 0.3";

    // ------------------------------------------------------------------ figure 1: S / MM vs pT2 per class, three leading bins
    for ( int il = 0; il < 3; ++il )
    {
        const int i = leads[ il ].second.first;
        auto * cv = new TCanvas( Form( "c_sm_%d", il ), "", 1000, 900 );
        cv -> Divide( 2, 2, 0.001, 0.001 );
        for ( int c = 0; c < k_ncl; ++c )
        {
            cv -> cd( c + 1 );
            gPad -> SetLeftMargin( 0.16 ); gPad -> SetRightMargin( 0.04 ); gPad -> SetTopMargin( 0.05 ); gPad -> SetBottomMargin( 0.14 );
            auto * ga = new TGraphErrors(), * gb = new TGraphErrors();
            double ylo = 0.9, yhi = 1.1;
            for ( int j = 1; j <= i; ++j )
            {
                const std::string k = key( "", c, i, j );
                const Ratio ra = ratio( { k }, 0, true ), rb2 = ratio( { k }, 1, true );
                if ( ra.M <= 0 ) continue;
                const double x = ptc( j ), dx = 0.012 * ( edges[ j + 1 ] - edges[ j ] ) * 10;
                ga -> SetPoint( ga -> GetN(), x - 0.15 * dx, ra.R ); ga -> SetPointError( ga -> GetN() - 1, 0, ra.e );
                gb -> SetPoint( gb -> GetN(), x + 0.15 * dx, rb2.R ); gb -> SetPointError( gb -> GetN() - 1, 0, rb2.e );
                for ( const auto & q : { ra, rb2 } ) if ( q.e < 0.5 ) { ylo = std::min( ylo, q.R - q.e ); yhi = std::max( yhi, q.R + q.e ); }
            }
            ylo = std::max( -1.0, ylo - 0.1 * ( yhi - ylo ) );
            yhi = std::min( 3.0, yhi + 0.45 * ( yhi - ylo ) );
            auto * fr = gPad -> DrawFrame( 7, ylo, edges[ i + 1 ] + 1, yhi );
            fr -> SetTitle( ";p_{T,2}^{reco} [GeV];S / MM" );
            fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetNdivisions( 505 );
            TLine ln( 7, 1, edges[ i + 1 ] + 1, 1 ); ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawClone();
            TLine lm( 10.07, ylo, 10.07, yhi ); lm.SetLineStyle( 3 ); lm.SetLineColor( kGray + 2 ); lm.DrawClone();
            ga -> SetMarkerStyle( 20 ); ga -> SetMarkerColor( kBlack ); ga -> SetLineColor( kBlack );
            gb -> SetMarkerStyle( 25 ); gb -> SetMarkerColor( kRed + 1 ); gb -> SetLineColor( kRed + 1 );
            ga -> Draw( "P same" ); gb -> Draw( "P same" );
            label( 0.20, 0.88, 0.055, { k_sys + ", " + k_cent[ c ], k_jet + ", p_{T,1}^{reco} " + leads[ il ].first + " GeV" } );
            if ( c == 0 )
            {
                auto * lg = new TLegend( 0.55, 0.18, 0.93, 0.32 );
                lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 );
                lg -> AddEntry( ga, "(a) trend v_{22}, v_{33}", "pe" );
                lg -> AddEntry( gb, "(b) trend + v_{44} fit", "pe" );
                lg -> Draw();
            }
            gPad -> RedrawAxis();
        }
        std::string tagl = leads[ il ].first == "36-43.2" ? "36-43" : leads[ il ].first;
        const std::string fn = outdir + "/sm_vs_pt2_lead" + tagl + ".pdf";
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    }

    // ------------------------------------------------------------------ figure 2: delta phi, lead 30-36, three lowest pT2 bins, 0-10 and 10-30 %
    auto style_h = []( TH1D * h, int col, int mk, int ls )
    {
        h -> SetLineColor( col ); h -> SetMarkerColor( col ); h -> SetMarkerStyle( mk ); h -> SetLineStyle( ls ); h -> SetLineWidth( 2 ); h -> SetMarkerSize( 0.9 );
    };
    auto scale_to_side = [ & ]( TH1D * g, TH1D * h ) -> TH1D *
    {
        auto * o = static_cast< TH1D * >( g -> Clone( Form( "%s_sc", g -> GetName() ) ) );
        o -> SetDirectory( nullptr );
        const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        const double ig = g -> Integral( s0, s1 );
        if ( ig > 0 ) o -> Scale( h -> Integral( s0, s1 ) / ig );
        return o;
    };
    for ( int c = 0; c < 2; ++c )
    {
        const int i = 8;
        auto * cv = new TCanvas( Form( "c_dphi_%d", c ), "", 1500, 700 );
        cv -> Divide( 3, 1, 0.001, 0.001 );
        for ( int j = 1; j <= 3; ++j )
        {
            cv -> cd( j );
            gPad -> SetLeftMargin( 0.19 ); gPad -> SetRightMargin( 0.03 ); gPad -> SetTopMargin( 0.05 ); gPad -> SetBottomMargin( 0.13 );
            auto * h = static_cast< TH1D * >( H( "all", c, i, j ) -> Clone() ); h -> SetDirectory( nullptr );
            auto * m = static_cast< TH1D * >( H( "MA", c, i, j ) -> Clone() ); m -> SetDirectory( nullptr );
            auto * gs = scale_to_side( H( "in", c, i, j ), h );
            auto * ba = bk[ key( "a", c, i, j ) ], * bb = bk[ key( "b", c, i, j ) ];
            style_h( h, kBlack, 20, 1 ); style_h( gs, kAzure + 2, 25, 1 ); style_h( ba, kRed + 1, 1, 1 ); style_h( bb, kGreen + 3, 1, 2 );
            style_h( m, kViolet - 1, 1, 1 ); m -> SetFillColorAlpha( kViolet - 1, 0.35 );
            h -> SetTitle( ";#Delta#phi [rad];weighted pairs / (#pi/32)" );
            h -> SetMinimum( 0 );
            h -> SetMaximum( 2.3 * std::max( h -> GetMaximum(), gs -> GetMaximum() ) );
            h -> GetYaxis() -> SetMaxDigits( 3 ); h -> GetXaxis() -> SetNdivisions( 505 );
            h -> Draw( "PE" );
            m -> Draw( "hist same" );
            gs -> Draw( "PE same" );
            ba -> Draw( "hist same" );
            bb -> Draw( "hist same" );
            h -> Draw( "PE same" );
            const Bin & b = bins[ key( "", c, i, j ) ];
            label( 0.23, 0.90, 0.045, { "PYTHIA 8 + HIJING, " + k_cent[ c ], Form( "p_{T,1} 30-36, p_{T,2} %.1f-%.1f GeV", edges[ j ], edges[ j + 1 ] ),
                                         Form( "S/MM (a) %.3f, (b) %.3f", ratio( { key( "", c, i, j ) }, 0, true ).R, ratio( { key( "", c, i, j ) }, 1, true ).R ),
                                         Form( "v_{44} = %.3f #pm %.3f", b.v44, b.e44 ) } );
            if ( j == 1 )
            {
                auto * lg = new TLegend( 0.23, 0.48, 0.70, 0.70 );
                lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.036 );
                lg -> AddEntry( h, "exclusive pairs", "pe" );
                lg -> AddEntry( gs, "|#Delta#eta| > 0.8 incl. (sideband scaled)", "pe" );
                lg -> AddEntry( ba, "background (a) trend", "l" );
                lg -> AddEntry( bb, "background (b) trend + v_{44}", "l" );
                lg -> AddEntry( m, "MM (both truth-matched)", "f" );
                lg -> Draw();
            }
            gPad -> RedrawAxis();
        }
        const std::string fn = outdir + Form( "/dphi_lowpt2_lead30-36_cent%d.pdf", c );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    }

    // ------------------------------------------------------------------ figure 3: sums over pT1 >= 25, pT2 >= 8.4 GeV with ratio panel
    for ( int c = 0; c < k_ncl; ++c )
    {
        TH1D * sh = nullptr, * sg = nullptr, * sm = nullptr, * sa = nullptr, * sb = nullptr;
        auto add = []( TH1D *& s, TH1D * h, const char * nm )
        {
            if ( !s ) { s = static_cast< TH1D * >( h -> Clone( nm ) ); s -> SetDirectory( nullptr ); }
            else s -> Add( h );
        };
        for ( int i = k_ilo; i <= k_ihi; ++i ) for ( int j = 1; j <= i; ++j )
        {
            TH1D * h = H( "all", c, i, j );
            add( sh, h, Form( "sum_all_%d", c ) );
            auto * gs = scale_to_side( H( "in", c, i, j ), h );
            add( sg, gs, Form( "sum_in_%d", c ) );
            delete gs;
            add( sm, H( "MA", c, i, j ), Form( "sum_m12_%d", c ) );
            add( sa, bk[ key( "a", c, i, j ) ], Form( "sum_ba_%d", c ) );
            add( sb, bk[ key( "b", c, i, j ) ], Form( "sum_bb_%d", c ) );
        }
        auto * st = static_cast< TH1D * >( sh -> Clone( Form( "sum_true_%d", c ) ) );   // true background: exclusive - MM (both truth-matched)
        st -> Add( sm, -1 );
        auto * cv = new TCanvas( Form( "c_sum_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( Form( "p1_%d", c ), "", 0, 0.30, 1, 1 ), * p2 = new TPad( Form( "p2_%d", c ), "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 ); p1 -> SetLeftMargin( 0.18 ); p1 -> SetRightMargin( 0.04 );
        p2 -> SetTopMargin( 0.02 ); p2 -> SetBottomMargin( 0.35 ); p2 -> SetLeftMargin( 0.18 ); p2 -> SetRightMargin( 0.04 );
        p1 -> Draw(); p2 -> Draw();
        p1 -> cd();
        style_h( sh, kBlack, 20, 1 ); style_h( sg, kAzure + 2, 25, 1 ); style_h( sa, kRed + 1, 1, 1 ); style_h( sb, kGreen + 3, 1, 2 );
        style_h( st, kOrange + 7, 1, 1 ); style_h( sm, kViolet - 1, 1, 1 ); sm -> SetFillColorAlpha( kViolet - 1, 0.35 );
        sh -> SetTitle( ";#Delta#phi [rad];weighted pairs / (#pi/32)" );
        sh -> SetMinimum( 0 );
        sh -> SetMaximum( 2.2 * sh -> GetMaximum() );
        sh -> GetXaxis() -> SetLabelSize( 0 ); sh -> GetYaxis() -> SetMaxDigits( 3 );
        sh -> Draw( "PE" );
        sm -> Draw( "hist same" );
        st -> Draw( "hist same" );
        sg -> Draw( "PE same" );
        sa -> Draw( "hist same" );
        sb -> Draw( "hist same" );
        sh -> Draw( "PE same" );
        label( 0.22, 0.88, 0.045, { k_sys + ", " + k_cent[ c ], k_jet + ", p_{T,1} #geq 25 GeV, p_{T,2} #geq 8.4 GeV" } );
        auto * lg = new TLegend( 0.22, 0.52, 0.70, 0.76 );
        lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.033 );
        lg -> AddEntry( sh, "exclusive pairs", "pe" );
        lg -> AddEntry( sg, "|#Delta#eta| > 0.8 incl. (scaled per bin)", "pe" );
        lg -> AddEntry( sa, "background (a) trend", "l" );
        lg -> AddEntry( sb, "background (b) trend + v_{44}", "l" );
        lg -> AddEntry( st, "true background (exclusive - MM)", "l" );
        lg -> AddEntry( sm, "MM (both truth-matched)", "f" );
        lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr = p2 -> DrawFrame( 0, 0.5, TMath::Pi(), 1.5 );
        fr -> SetTitle( ";#Delta#phi [rad];ratio to (a)" );
        fr -> GetXaxis() -> SetLabelSize( 0.11 ); fr -> GetXaxis() -> SetTitleSize( 0.13 ); fr -> GetXaxis() -> SetTitleOffset( 1.1 );
        fr -> GetYaxis() -> SetLabelSize( 0.10 ); fr -> GetYaxis() -> SetTitleSize( 0.11 ); fr -> GetYaxis() -> SetTitleOffset( 0.7 );
        fr -> GetYaxis() -> SetNdivisions( 505 );
        TLine ln( 0, 1, TMath::Pi(), 1 ); ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawClone();
        auto * r1 = static_cast< TH1D * >( sh -> Clone( Form( "r_ex_%d", c ) ) ); r1 -> Divide( sa );
        auto * r2 = static_cast< TH1D * >( sg -> Clone( Form( "r_in_%d", c ) ) ); r2 -> Divide( sa );
        auto * r3 = static_cast< TH1D * >( sb -> Clone( Form( "r_bb_%d", c ) ) ); r3 -> Divide( sa );
        auto * r4 = static_cast< TH1D * >( st -> Clone( Form( "r_tr_%d", c ) ) ); r4 -> Divide( sa );
        for ( int k = 1; k <= r3 -> GetNbinsX(); ++k ) r3 -> SetBinError( k, 0 );
        r4 -> Draw( "hist same" ); r3 -> Draw( "hist same" ); r2 -> Draw( "PE same" ); r1 -> Draw( "PE same" );
        p2 -> RedrawAxis();
        const std::string fn = outdir + Form( "/dphi_sum_lead25_cent%d.pdf", c );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
        // sideband residual of the exclusive pairs to (a), (b) and of the true background to (a), as the data check
        const int s0 = sh -> FindBin( k_side_lo ), s1 = sh -> FindBin( k_side_hi ), w0 = sh -> FindBin( cut + 1e-6 ), w1 = sh -> GetNbinsX();
        double rms[ 3 ] = { 0, 0, 0 }, ers = 0;
        for ( int k = s0; k <= s1; ++k )
        {
            rms[ 0 ] += std::pow( sh -> GetBinContent( k ) / sa -> GetBinContent( k ) - 1, 2 );
            rms[ 1 ] += std::pow( sh -> GetBinContent( k ) / sb -> GetBinContent( k ) - 1, 2 );
            rms[ 2 ] += std::pow( st -> GetBinContent( k ) / sa -> GetBinContent( k ) - 1, 2 );
            ers += std::pow( sh -> GetBinError( k ) / sh -> GetBinContent( k ), 2 );
        }
        const int ns = s1 - s0 + 1;
        double tw = 0, ta = 0, tb = 0;
        for ( int k = w0; k <= w1; ++k ) { tw += st -> GetBinContent( k ); ta += sa -> GetBinContent( k ); tb += sb -> GetBinContent( k ); }
        txt << Form( "\nsum pT1 >= 25, pT2 >= 8.4 GeV, %s: sideband rms of exclusive/(a) - 1 = %.4f, exclusive/(b) - 1 = %.4f, true/(a) - 1 = %.4f (stat rms %.4f);"
                     " window: true background / (a) = %.4f, / (b) = %.4f\n",
                     k_cent[ c ].c_str(), std::sqrt( rms[ 0 ] / ns ), std::sqrt( rms[ 1 ] / ns ), std::sqrt( rms[ 2 ] / ns ), std::sqrt( ers / ns ), ta > 0 ? tw / ta : 0., tb > 0 ? tw / tb : 0. );
    }

    // ------------------------------------------------------------------ figure 4: v44 per pT2 bin and the Bessel expectation
    auto bessel_a = []( double v22 ) -> double
    {
        if ( v22 <= 0 ) return 0;
        const double t = std::sqrt( std::min( v22, 0.99 ) );
        double lo = 0, hi = 60;
        for ( int it = 0; it < 100; ++it )
        {
            const double a = 0.5 * ( lo + hi );
            if ( TMath::BesselI1( a ) / TMath::BesselI0( a ) < t ) lo = a; else hi = a;
        }
        return 0.5 * ( lo + hi );
    };
    auto v44_of = []( double a ) { return a > 0 ? std::pow( TMath::BesselI( 2, a ) / TMath::BesselI0( a ), 2 ) : 0.0; };
    txt << "\n===== v44 per pT2 bin: inclusive pairs summed over pT1 >= 25 GeV, fit 0-2.5 with v22, v33, v44 free (chi2, Sumw2) =====\n";
    txt << "# Bessel: v22 = (I1(a)/I0(a))^2 -> a -> v44 = (I2(a)/I0(a))^2; from the free v22 and from the trend v22\n";
    auto * cv4 = new TCanvas( "c_v44", "", 1000, 900 );
    cv4 -> Divide( 2, 2, 0.001, 0.001 );
    for ( int c = 0; c < k_ncl; ++c )
    {
        txt << "-- " << k_cent[ c ] << "\n";
        txt << Form( "%-12s %8s %16s %16s %16s %10s %10s %16s\n", "pT2[GeV]", "Neff", "v22 free", "v33 free", "v44 free", "v44 Bessel", "(trend)", "v44 trend-fixed" );
        auto * gf = new TGraphErrors(), * gt = new TGraphErrors(), * gp = new TGraphErrors(), * gq = new TGraphErrors();
        for ( int j = 1; j <= 7; ++j )
        {
            TH1D * g = nullptr;
            for ( int i = std::max( k_ilo, j ); i <= k_ihi; ++i )
            {
                if ( !g ) { g = static_cast< TH1D * >( H( "in", c, i, j ) -> Clone( Form( "v4sum_%d_%d", c, j ) ) ); g -> SetDirectory( nullptr ); }
                else g -> Add( H( "in", c, i, j ) );
            }
            if ( !g || low_count( g ) ) continue;
            double vf[ 3 ], ef[ 3 ], vt[ 3 ] = { v22t( c, j ), v33t( c, j ), 0 }, et[ 3 ];
            if ( !fit_v4( g, 1, vf, ef ) ) continue;
            fit_v4( g, 0, vt, et );
            const double pf = v44_of( bessel_a( vf[ 0 ] ) ), pt = v44_of( bessel_a( v22t( c, j ) ) );
            // error of the prediction from the v22 error (numerical)
            const double pfu = v44_of( bessel_a( vf[ 0 ] + ef[ 0 ] ) ), pfd = v44_of( bessel_a( std::max( 0.0, vf[ 0 ] - ef[ 0 ] ) ) );
            const double x = ptc( j );
            gf -> SetPoint( gf -> GetN(), x - 0.2, vf[ 2 ] ); gf -> SetPointError( gf -> GetN() - 1, 0, ef[ 2 ] );
            gt -> SetPoint( gt -> GetN(), x + 0.2, vt[ 2 ] ); gt -> SetPointError( gt -> GetN() - 1, 0, et[ 2 ] );
            gp -> SetPoint( gp -> GetN(), x, pf ); gp -> SetPointError( gp -> GetN() - 1, 0.5 * ( edges[ j + 1 ] - edges[ j ] ), 0.5 * std::fabs( pfu - pfd ) );
            gq -> SetPoint( gq -> GetN(), x, pt ); gq -> SetPointError( gq -> GetN() - 1, 0.5 * ( edges[ j + 1 ] - edges[ j ] ), 0 );
            txt << Form( "%5.1f-%-6.1f %8.0f %7.4f +- %6.4f %7.4f +- %6.4f %7.4f +- %6.4f %10.5f %10.5f %7.4f +- %6.4f\n", edges[ j ], edges[ j + 1 ], neff_fit( g ),
                         vf[ 0 ], ef[ 0 ], vf[ 1 ], ef[ 1 ], vf[ 2 ], ef[ 2 ], pf, pt, vt[ 2 ], et[ 2 ] );
            delete g;
        }
        cv4 -> cd( c + 1 );
        gPad -> SetLeftMargin( 0.17 ); gPad -> SetRightMargin( 0.04 ); gPad -> SetTopMargin( 0.05 ); gPad -> SetBottomMargin( 0.14 );
        double ylo = -0.02, yhi = 0.04;
        for ( auto * gg : { gf, gt, gp } ) for ( int k = 0; k < gg -> GetN(); ++k )
        {
            if ( gg -> GetEY()[ k ] > 0.1 ) continue;
            ylo = std::min( ylo, gg -> GetY()[ k ] - gg -> GetEY()[ k ] );
            yhi = std::max( yhi, gg -> GetY()[ k ] + gg -> GetEY()[ k ] );
        }
        yhi += 1.3 * ( yhi - ylo );
        auto * fr = gPad -> DrawFrame( 7, ylo, 32, yhi );
        fr -> SetTitle( ";p_{T,2}^{reco} [GeV];v_{44}" );
        fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetYaxis() -> SetNdivisions( 505 );
        TLine ln( 7, 0, 32, 0 ); ln.SetLineStyle( 2 ); ln.SetLineColor( kGray + 2 ); ln.DrawClone();
        gp -> SetFillColorAlpha( kAzure + 2, 0.35 ); gp -> SetLineColor( kAzure + 2 ); gp -> SetMarkerSize( 0 );
        gq -> SetLineColor( kGreen + 3 ); gq -> SetLineStyle( 2 ); gq -> SetMarkerSize( 0 ); gq -> SetLineWidth( 2 );
        gf -> SetMarkerStyle( 20 ); gf -> SetMarkerColor( kBlack ); gf -> SetLineColor( kBlack );
        gt -> SetMarkerStyle( 25 ); gt -> SetMarkerColor( kRed + 1 ); gt -> SetLineColor( kRed + 1 );
        if ( gp -> GetN() ) gp -> Draw( "2 same" );
        if ( gq -> GetN() ) gq -> Draw( "Z same" );
        if ( gf -> GetN() ) gf -> Draw( "P same" );
        if ( gt -> GetN() ) gt -> Draw( "P same" );
        label( 0.21, 0.88, 0.055, { k_sys + ", " + k_cent[ c ], "|#Delta#eta| > 0.8 incl. pairs, p_{T,1} #geq 25 GeV" } );
        if ( c == 0 )
        {
            auto * lg = new TLegend( 0.45, 0.50, 0.95, 0.72 );
            lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.04 );
            lg -> AddEntry( gf, "v_{44} fit, v_{22}, v_{33} free", "pe" );
            lg -> AddEntry( gt, "v_{44} fit, v_{22}, v_{33} from trend", "pe" );
            lg -> AddEntry( gp, "(I_{2}/I_{0})^{2} from free v_{22}", "f" );
            lg -> AddEntry( gq, "(I_{2}/I_{0})^{2} from trend v_{22}", "l" );
            lg -> Draw();
        }
        gPad -> RedrawAxis();
    }
    {
        const std::string fn = outdir + "/v44_vs_pt2.pdf";
        cv4 -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/comb_closure_sim.txt" << std::endl;
    return 0;
}

#endif
