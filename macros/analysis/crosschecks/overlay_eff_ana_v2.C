#ifndef _OVERLAY_EFF_ANA_V2_C_
#define _OVERLAY_EFF_ANA_V2_C_
// overlay_eff_ana_v2.C (2026-12-29): v1 with the overlay reco scale as an argument (default 1.37; 1.55 for the scale-matched fill
// condor/sim/overlay_eff_fill_s155_v1.job), shorter label and the legend moved off the points. Definitions unchanged:
// sub-leading (masking) efficiency measured on PYTHIA jets embedded into minimum-bias Au+Au DATA
// (fill: overlay_eff_fill_v1.C / overlay_eff_mb_v1.C, condor/sim/overlay_eff_fill_v1.{sh,job}), compared with the Poisson (chain)
// efficiency of the analysis and with the HIJING study mask_eff_v1.
//   true efficiency effT = P / respM (mode 0 of mask_eff_fill_v1.C): among respM pairs (two hardest truth-matched accepted jets, leading
//     25-74.5 GeV, sub-leading >= 8.4 GeV, |dphi| >= 7pi/8, spike cut) the fraction in which they are the two hardest accepted jets.
//     Weighted binomial uncertainty from the sums of w and w^2 (Sumw2 of the fill); N_eff = (sum w)^2 / sum w^2.
//   Poisson efficiencies, all as the analysis applies them (class histogram, looked up per pair at its pT,2, makeUnfoldingHists_v3.C
//     EFF_PER_PAIR) and averaged over the respM pairs as e_eff = sum w / sum( w / eff ) (the harmonic mean the correction divides by):
//     (i)    "data": h_pt2_bin_correction_<c> of the data probability file (calibrated data jets / 0.9311); looked up at the overlay
//            pT,2 = k_scale x raw. The overlay jets and the data jets are on different scales; (i-pct) uses h_pt2_correction_<percentile>.
//     (ii-a) "own": chain formula of subleading_eff.C on the accepted jets of the overlay events that are NOT truth matched (the data
//            background of the same events), same k_scale x raw scale as the signal jets.
//     (ii-b) "MB": chain formula on all accepted jets of minimum-bias data events (ppg04 data_v001 trees), raw x k_scale.
//     kappa = effT / e_eff. kappa_own and kappa_MB compare true and Poisson at ONE scale; kappa_data mixes scales.
//   Effective scale: the factor s at which the MB jets (raw x s) give the chain mu( pT ) = -ln p of the data file, fitted per class over
//     8.4-20.9 GeV by stretching the MB pT axis (mu_s( pT ) = mu_k( pT x k_scale / s ), linear interpolation of the 1 GeV chain).
//   (iii) HIJING: effT, eP(M0) and kappa(M0) of mask_eff_ana_v1.txt (rows 25-30, 30-36, 36-43.2; merged with respM weights).
// Inputs : <filldir> with Jet10, Jet20, Jet30, MB / part_*.root; <datafile> data probability file; <hijtxt> mask_eff_ana_v1.txt; <outdir>
// Outputs: <outdir>/overlay_eff_ana_v2.txt, overlay_eff_vs_pt2_cent<c>.pdf (efficiencies and kappa), overlay_kappa_rows_cent<c>.pdf
//   root -l -b -q 'overlay_eff_ana_v2.C("<filldir>","<datafile>","<hijtxt>","<outdir>")'
#include <sPhenixStyle.C>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int overlay_eff_ana_v2( const std::string & filldir, const std::string & datafile, const std::string & hijtxt, const std::string & outdir,
                        double k_scale = 1.37 )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    const int k_nc = 4, k_nsub = 7;
    const double k_alpha = 1.19951;
    std::vector< double > ptb( 16 );
    for ( int i = 0; i <= 15; ++i ) ptb[ i ] = 7.0 * std::pow( k_alpha, i );
    const std::vector< std::string > clname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int k_cl_lo[ 4 ] = { 0, 10, 30, 50 }, k_cl_hi[ 4 ] = { 10, 30, 50, 90 };
    // leading rows of the fill (0: 25-30, 1: 30-36, 2: 36-43.2, 3: 43.2-74.5); groups reported
    const std::vector< std::string > grname = { "25-30", "30-36", "36-43.2", "25-43.2", "25-74.5" };
    const int k_gr_lo[ 5 ] = { 1, 2, 3, 1, 1 }, k_gr_hi[ 5 ] = { 1, 2, 3, 3, 4 };
    const int k_ng = 5;
    const double jet_area = TMath::Pi() * 0.09, total_area = 2 * TMath::Pi() * 1.6, away_area = 2 * ( TMath::Pi() - 7 * TMath::Pi() / 8 ) * 1.6;
    const double a1 = ( total_area - away_area - jet_area ) / total_area, a2 = ( total_area - jet_area ) / total_area;

    // ------------------------------------------------------------------ sum of the parts of one sample directory
    auto sum_dir = [ & ]( const std::string & sample, std::map< std::string, TH1 * > & m ) -> int
    {
        const std::string dir = filldir + "/" + sample;
        void * d = gSystem -> OpenDirectory( dir.c_str() );
        if ( !d ) return 0;
        int n = 0;
        while ( const char * e = gSystem -> GetDirEntry( d ) )
        {
            const std::string fn = e;
            if ( fn.find( "part_" ) != 0 || fn.size() < 5 || fn.substr( fn.size() - 5 ) != ".root" ) continue;
            auto * f = TFile::Open( ( dir + "/" + fn ).c_str() );
            if ( !f || f -> IsZombie() ) continue;
            ++n;
            for ( auto * k : *f -> GetListOfKeys() )
            {
                auto * h = dynamic_cast< TH1 * >( f -> Get( k -> GetName() ) );
                if ( !h ) continue;
                if ( m.count( k -> GetName() ) ) m[ k -> GetName() ] -> Add( h );
                else
                {
                    auto * c = static_cast< TH1 * >( h -> Clone( Form( "%s_sum", k -> GetName() ) ) );
                    c -> SetDirectory( nullptr );
                    m[ k -> GetName() ] = c;
                }
            }
            f -> Close();
        }
        gSystem -> FreeDirectory( d );
        return n;
    };
    std::map< std::string, TH1 * > ovl, mb;
    int nparts = 0;
    for ( const std::string s : { "Jet10", "Jet20", "Jet30" } )
    {
        std::map< std::string, TH1 * > one;
        const int n = sum_dir( s, one );
        nparts += n;
        std::cout << s << ": " << n << " parts, read " << ( one.count( "h_nevt" ) ? one[ "h_nevt" ] -> GetBinContent( 1 ) : 0 ) << std::endl;
        for ( auto & kv : one )
        {
            if ( ovl.count( kv.first ) ) ovl[ kv.first ] -> Add( kv.second );
            else ovl[ kv.first ] = kv.second;
        }
    }
    const int nmb = sum_dir( "MB", mb );
    if ( !nparts || !nmb || !ovl.count( "h_rm3_c0" ) || !mb.count( "h_caljets_all" ) )
    {
        std::cout << "ERROR: overlay_eff_ana_v2 fill outputs missing in " << filldir << std::endl;
        return 1;
    }
    auto * fd = TFile::Open( datafile.c_str() );
    if ( !fd || fd -> IsZombie() )
    {
        std::cout << "ERROR: overlay_eff_ana_v2 cannot open " << datafile << std::endl;
        return 1;
    }
    TH1 * h_dcl[ k_nc ];
    for ( int c = 0; c < k_nc; ++c ) h_dcl[ c ] = static_cast< TH1 * >( fd -> Get( Form( "h_pt2_bin_correction_%d", c ) ) );
    std::vector< TH1 * > h_dpct( 100 );
    for ( int p = 0; p < 100; ++p ) h_dpct[ p ] = static_cast< TH1 * >( fd -> Get( Form( "h_pt2_correction_%d", p ) ) );

    // ------------------------------------------------------------------ chain formula (subleading_eff.C) from a percentile x pT jet histogram
    // counts in 1 GeV bins over 5-50 GeV, jets below 8 GeV not counted, overflow included; class = summed counts / summed events
    auto chain = [ & ]( const TH2D * hj, const TH1D * he, int p_lo, int p_hi, std::vector< double > & eff, std::vector< double > & err )
    {
        TH1D cnt( "cnt_tmp", "", 45, 5, 50 );
        double nev = 0;
        for ( int p = p_lo; p < p_hi; ++p )
        {
            nev += he -> GetBinContent( p + 1 );
            for ( int iy = 1; iy <= hj -> GetNbinsY() + 1; ++iy )
            {
                const double pt = hj -> GetYaxis() -> GetBinCenter( iy ), v = hj -> GetBinContent( p + 1, iy );
                if ( pt < 8.0 || v <= 0 ) continue;
                const int b = cnt.FindBin( pt );
                cnt.SetBinContent( b, cnt.GetBinContent( b ) + v );
            }
        }
        eff.assign( 47, 1.0 );
        err.assign( 47, 0.0 );
        if ( nev <= 0 ) return 0.0;
        for ( int b = 1; b <= 45; ++b )
        {
            const double ns = cnt.GetBinContent( b ), na = cnt.Integral( b + 1, 46 );
            eff[ b ] = std::exp( -( a1 * ns + a2 * na ) / nev );
            err[ b ] = eff[ b ] * std::sqrt( a1 * a1 * ns + a2 * a2 * na ) / nev;
        }
        return nev;
    };
    auto lookup = []( const std::vector< double > & v, double pt )
    {
        int b = 1 + (int) std::floor( pt - 5.0 );
        if ( b < 1 ) b = 1;
        if ( b > 45 ) b = 45;
        return v[ b ];
    };
    auto * hj_unm = static_cast< TH2D * >( ovl[ "h_caljets_unm" ] ), * hj_mb = static_cast< TH2D * >( mb[ "h_caljets_all" ] );
    auto * he_ovl = static_cast< TH1D * >( ovl[ "h_calevt" ] ), * he_mb = static_cast< TH1D * >( mb[ "h_calevt" ] );
    std::vector< double > e_own[ k_nc ], s_own[ k_nc ], e_mb[ k_nc ], s_mb[ k_nc ];
    double nev_own[ k_nc ], nev_mb[ k_nc ];
    for ( int c = 0; c < k_nc; ++c )
    {
        nev_own[ c ] = chain( hj_unm, he_ovl, k_cl_lo[ c ], k_cl_hi[ c ], e_own[ c ], s_own[ c ] );
        nev_mb[ c ] = chain( hj_mb, he_mb, k_cl_lo[ c ], k_cl_hi[ c ], e_mb[ c ], s_mb[ c ] );
    }

    // ------------------------------------------------------------------ effective scale of the MB jets against the data file
    // mu( pT ) of the 1 GeV chain at the bin centers, linearly interpolated; MB at scale s: mu_s( pT ) = mu_k( pT x k_scale / s )
    double s_eff[ k_nc ];
    for ( int c = 0; c < k_nc; ++c )
    {
        auto mu_mb = [ & ]( double pt )
        {
            const double u = pt - 5.5;
            int k = (int) std::floor( u );
            if ( k < 0 ) k = 0;
            if ( k > 43 ) k = 43;
            const double f = u - k, e0 = std::max( e_mb[ c ][ k + 1 ], 1e-12 ), e1 = std::max( e_mb[ c ][ k + 2 ], 1e-12 );
            return -std::log( e0 ) * ( 1 - f ) - std::log( e1 ) * f;
        };
        double best = 1e30;
        s_eff[ c ] = k_scale;
        for ( double s = 1.0; s <= 2.5; s += 0.005 )
        {
            double chi = 0;
            int n = 0;
            for ( int b = 1; b <= 45; ++b )
            {
                const double pt = h_dcl[ c ] -> GetBinCenter( b ), e = h_dcl[ c ] -> GetBinContent( b );
                if ( pt < ptb[ 1 ] || pt > ptb[ 6 ] || !( e > 0 ) || e > 0.995 ) continue;
                const double mm = mu_mb( pt * k_scale / s );
                if ( !( mm > 0 ) ) continue;
                chi += std::pow( std::log( mm / -std::log( e ) ), 2 );
                ++n;
            }
            if ( n > 0 && chi < best )
            {
                best = chi;
                s_eff[ c ] = s;
            }
        }
    }

    // ------------------------------------------------------------------ HIJING table (mask_eff_ana_v1.txt)
    struct Hij { double rm { 0 }, effT { 0 }, err { 0 }, eP { 0 }, kap { 0 }; };
    std::map< std::string, Hij > hij;   // key "c_row_sub", row 7/8/9 of the table
    {
        std::ifstream in( hijtxt );
        std::string line;
        int c = -1;
        bool table1 = false;
        while ( std::getline( in, line ) )
        {
            if ( line.find( "# TABLE 1" ) == 0 ) table1 = true;
            else if ( line.find( "# TABLE" ) == 0 ) table1 = false;
            if ( !table1 ) continue;
            for ( int k = 0; k < k_nc; ++k ) if ( line.find( "# class " + clname[ k ] ) == 0 ) c = k;
            if ( c < 0 || line.empty() || line[ 0 ] == '#' || line[ 0 ] == 'i' ) continue;
            std::istringstream ss( line );
            int row;
            std::string bin, eff;
            double rm, eP0, eP4;
            if ( !( ss >> row >> bin >> rm >> eff >> eP0 >> eP4 ) ) continue;
            std::vector< std::string > rest;
            std::string tok;
            while ( ss >> tok ) rest.push_back( tok );
            if ( rest.size() < 2 ) continue;
            const double kap = atof( rest[ rest.size() - 2 ].c_str() );
            const size_t q = eff.find( "+-" );
            Hij h;
            h.rm = rm;
            h.effT = atof( eff.substr( 0, q ).c_str() );
            h.err = q != std::string::npos ? atof( eff.substr( q + 2 ).c_str() ) : 0;
            h.eP = eP0;
            h.kap = kap;
            const double lo = atof( bin.substr( 0, bin.find( '-' ) ).c_str() );
            int sub = -1;
            for ( int i = 1; i <= 7; ++i ) if ( std::fabs( lo - ptb[ i ] ) < 0.06 ) sub = i - 1;
            if ( sub >= 0 ) hij[ Form( "%d_%d_%d", c, row, sub ) ] = h;
        }
    }
    auto hij_get = [ & ]( int c, int g, int sub, Hij & out ) -> bool
    {
        // groups 0-2 = table rows 7-9; group 3 = respM-weighted merge of rows 7-9 (effT arithmetic, eP harmonic); group 4 not in the table
        if ( g == 4 ) return false;
        std::vector< int > rows;
        if ( g < 3 ) rows = { 7 + g };
        else rows = { 7, 8, 9 };
        double rm = 0, num = 0, var = 0, den = 0;
        for ( const int r : rows )
        {
            const auto key = Form( "%d_%d_%d", c, r, sub );
            if ( !hij.count( key ) ) continue;
            const auto & h = hij[ key ];
            rm += h.rm;
            num += h.rm * h.effT;
            var += std::pow( h.rm * h.err, 2 );
            if ( h.eP > 0 ) den += h.rm / h.eP;
        }
        if ( !( rm > 0 ) || !( den > 0 ) ) return false;
        out.rm = rm;
        out.effT = num / rm;
        out.err = std::sqrt( var ) / rm;
        out.eP = rm / den;
        out.kap = out.effT / out.eP;
        return true;
    };

    // ------------------------------------------------------------------ per class, group and sub-leading bin
    struct Res
    {
        double effT { 0 }, err { 0 }, neff { 0 }, sumw { 0 }, ed { 0 }, edp { 0 }, eo { 0 }, eoe { 0 }, em { 0 }, eme { 0 };
        bool ok { false };
    };
    Res res[ k_nc ][ k_ng ][ k_nsub ];
    for ( int c = 0; c < k_nc; ++c )
    {
        auto * rm = static_cast< TH3D * >( ovl[ Form( "h_rm3_c%d", c ) ] ), * ps = static_cast< TH3D * >( ovl[ Form( "h_pass3_c%d", c ) ] );
        for ( int g = 0; g < k_ng; ++g )
        {
            for ( int i = 0; i < k_nsub; ++i )
            {
                Res & r = res[ c ][ g ][ i ];
                const int z0 = rm -> GetZaxis() -> FindBin( ptb[ i + 1 ] + 1e-4 ), z1 = rm -> GetZaxis() -> FindBin( ptb[ i + 2 ] - 1e-4 );
                double sr = 0, sr2 = 0, sp = 0, sp2 = 0, hd = 0, hdp = 0, ho = 0, hor = 0, hm = 0, hmr = 0;
                for ( int ix = 1; ix <= 100; ++ix )
                    for ( int iy = k_gr_lo[ g ]; iy <= k_gr_hi[ g ]; ++iy )
                        for ( int iz = z0; iz <= z1; ++iz )
                        {
                            const double w = rm -> GetBinContent( ix, iy, iz );
                            if ( !( w > 0 ) ) continue;
                            sr += w;
                            sr2 += std::pow( rm -> GetBinError( ix, iy, iz ), 2 );
                            sp += ps -> GetBinContent( ix, iy, iz );
                            sp2 += std::pow( ps -> GetBinError( ix, iy, iz ), 2 );
                            const double pt = rm -> GetZaxis() -> GetBinCenter( iz );
                            const double ed = h_dcl[ c ] -> GetBinContent( h_dcl[ c ] -> FindBin( pt ) );
                            const double edp = h_dpct[ ix - 1 ] ? h_dpct[ ix - 1 ] -> GetBinContent( h_dpct[ ix - 1 ] -> FindBin( pt ) ) : ed;
                            const double eo = lookup( e_own[ c ], pt ), em = lookup( e_mb[ c ], pt );
                            hd += w / std::max( ed, 1e-6 );
                            hdp += w / std::max( edp, 1e-6 );
                            ho += w / std::max( eo, 1e-6 );
                            hor += w / std::max( eo, 1e-6 ) * lookup( s_own[ c ], pt ) / std::max( eo, 1e-6 );
                            hm += w / std::max( em, 1e-6 );
                            hmr += w / std::max( em, 1e-6 ) * lookup( s_mb[ c ], pt ) / std::max( em, 1e-6 );
                        }
                if ( !( sr > 0 ) ) continue;
                r.ok = true;
                r.sumw = sr;
                r.neff = sr * sr / sr2;
                r.effT = sp / sr;
                // weighted binomial: var = ( (1-e)^2 sum w2_pass + e^2 sum w2_fail ) / ( sum w )^2
                const double sf2 = std::max( sr2 - sp2, 0.0 );
                r.err = std::sqrt( std::pow( 1 - r.effT, 2 ) * sp2 + r.effT * r.effT * sf2 ) / sr;
                r.ed = sr / hd;
                r.edp = sr / hdp;
                r.eo = sr / ho;
                r.eoe = r.eo * hor / ho;   // relative error of the chain, respM-weighted (counts fully correlated across pairs)
                r.em = sr / hm;
                r.eme = r.em * hmr / hm;
            }
        }
    }

    // ------------------------------------------------------------------ text output
    std::ofstream txt( outdir + "/overlay_eff_ana_v2.txt" );
    auto out = [ & ]( const std::string & s ) { txt << s << "\n"; std::cout << s << std::endl; };
    out( Form( "# overlay_eff_ana_v2  a1 = %.4f  a2 = %.4f  overlay parts %d  MB parts %d  scale %.2f", a1, a2, nparts, nmb, k_scale ) );
    out( Form( "# overlay h_nevt: read %.0f selected %.0f tlead>=10 %.0f respM %.0f spike %.0f;  MB selected events %.0f",
               ovl[ "h_nevt" ] -> GetBinContent( 1 ), ovl[ "h_nevt" ] -> GetBinContent( 2 ), ovl[ "h_nevt" ] -> GetBinContent( 3 ),
               ovl[ "h_nevt" ] -> GetBinContent( 4 ), ovl[ "h_nevt" ] -> GetBinContent( 5 ), he_mb -> Integral() ) );
    for ( int c = 0; c < k_nc; ++c )
        out( Form( "# class %s: chain events own %.0f MB %.0f; effective scale of the MB jets against the data file s_eff = %.3f (raw x s_eff)",
                   clname[ c ].c_str(), nev_own[ c ], nev_mb[ c ], s_eff[ c ] ) );
    out( "# effT = true masking efficiency (overlay, mode 0); Neff = (sum w)^2 / sum w^2 of the respM pairs; e_data / e_dpct = Poisson of the data file (class /" );
    out( "#   percentile histogram) at the overlay pT2; e_own = chain on the unmatched overlay jets; e_MB = chain on MB data jets x the fill scale;" );
    out( "#   k_* = effT / e_*; HIJING: effT, eP(M0), kappa(M0) of mask_eff_ana_v1 (group 25-43.2 = respM-weighted merge of the three rows)" );
    for ( int c = 0; c < k_nc; ++c )
    {
        for ( int g = 0; g < k_ng; ++g )
        {
            out( Form( "# class %s  leading %s GeV", clname[ c ].c_str(), grname[ g ].c_str() ) );
            out( "pT2[GeV]      Neff        effT     e_data  e_dpct   e_own(+-)        e_MB(+-)         k_data         k_own          k_MB    | HIJ effT        eP     kappa" );
            for ( int i = 0; i < k_nsub; ++i )
            {
                const Res & r = res[ c ][ g ][ i ];
                if ( !r.ok ) continue;
                Hij h;
                const bool hh = hij_get( c, g, i, h );
                const double kd = r.effT / r.ed, ko = r.effT / r.eo, km = r.effT / r.em;
                const double kde = kd * r.err / std::max( r.effT, 1e-9 );
                const double koe = ko * std::hypot( r.err / std::max( r.effT, 1e-9 ), r.eoe / r.eo );
                const double kme = km * std::hypot( r.err / std::max( r.effT, 1e-9 ), r.eme / r.em );
                out( Form( "%4.1f-%4.1f %8.0f  %.3f+-%.3f  %.3f   %.3f   %.3f+-%.3f  %.3f+-%.3f  %5.2f+-%4.2f  %5.2f+-%4.2f  %5.2f+-%4.2f | %s",
                           ptb[ i + 1 ], ptb[ i + 2 ], r.neff, r.effT, r.err, r.ed, r.edp, r.eo, r.eoe, r.em, r.eme, kd, kde, ko, koe, km, kme,
                           hh ? Form( "%.3f+-%.3f  %.3f  %5.2f", h.effT, h.err, h.eP, h.kap ) : "-" ) );
            }
        }
    }
    // mode fractions per class (all reco cells with leading 25-74.5 GeV)
    out( "# mode fractions (weighted, respM pairs with the spike cut): 0 pass, 1 event with a jet >= 74.5 GeV, 3 leading not m1, 4 l2 matched != m2, 5 l2 unmatched" );
    for ( int c = 0; c < k_nc; ++c )
    {
        auto * hm = static_cast< TH2D * >( ovl[ Form( "h_mode_c%d", c ) ] );
        std::vector< double > f( 6, 0 );
        double tot = 0;
        for ( int m = 0; m < 6; ++m )
        {
            for ( int x = 1; x <= hm -> GetNbinsX(); ++x ) f[ m ] += hm -> GetBinContent( x, m + 1 );
            tot += f[ m ];
        }
        out( Form( "class %-8s  f0 %.4f  f1 %.4f  f3 %.4f  f4 %.4f  f5 %.4f", clname[ c ].c_str(), f[ 0 ] / tot, f[ 1 ] / tot, f[ 3 ] / tot, f[ 4 ] / tot, f[ 5 ] / tot ) );
    }

    // ------------------------------------------------------------------ figures
    auto label = [ & ]( double x, double y, int c, const std::string & lead )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextSize( 0.045 );
        l.DrawLatex( x, y, "#it{#bf{sPHENIX}} Internal" );
        l.SetTextSize( 0.036 );
        l.DrawLatex( x, y - 0.05, Form( "PYTHIA 8 in Au+Au MB data, raw #times %.2f", k_scale ) );
        if ( lead.empty() ) l.DrawLatex( x, y - 0.095, Form( "anti-k_{t} R = 0.3, %s", clname[ c ].c_str() ) );
        else l.DrawLatex( x, y - 0.095, Form( "anti-k_{t} R = 0.3, %s, p_{T,1} %s GeV", clname[ c ].c_str(), lead.c_str() ) );
    };
    auto graph = [ & ]( int c, int g, int what, double dx ) -> TGraphErrors *
    {
        auto * gr = new TGraphErrors();
        for ( int i = 0; i < k_nsub; ++i )
        {
            const Res & r = res[ c ][ g ][ i ];
            const double x = 0.5 * ( ptb[ i + 1 ] + ptb[ i + 2 ] ) + dx, ex = 0;
            double y = -1, ey = 0;
            Hij h;
            const bool hh = hij_get( c, g, i, h );
            if ( what == 0 && r.ok ) { y = r.effT; ey = r.err; }
            if ( what == 1 && r.ok ) { y = r.ed; }
            if ( what == 2 && r.ok ) { y = r.eo; ey = r.eoe; }
            if ( what == 3 && r.ok ) { y = r.em; ey = r.eme; }
            if ( what == 4 && hh ) { y = h.effT; ey = h.err; }
            if ( what == 5 && r.ok ) { y = r.effT / r.ed; ey = y * r.err / std::max( r.effT, 1e-9 ); }
            if ( what == 6 && r.ok ) { y = r.effT / r.eo; ey = y * std::hypot( r.err / std::max( r.effT, 1e-9 ), r.eoe / r.eo ); }
            if ( what == 7 && r.ok ) { y = r.effT / r.em; ey = y * std::hypot( r.err / std::max( r.effT, 1e-9 ), r.eme / r.em ); }
            if ( what == 8 && hh ) { y = h.kap; ey = y * h.err / std::max( h.effT, 1e-9 ); }
            if ( what == 9 && hh ) { y = h.eP; }
            if ( y < 0 ) continue;
            const int n = gr -> GetN();
            gr -> SetPoint( n, x, y );
            gr -> SetPointError( n, ex, ey );
        }
        return gr;
    };
    auto style = [ ]( TGraphErrors * g, int col, int mk, double ms = 1.1 )
    {
        g -> SetMarkerColor( col );
        g -> SetLineColor( col );
        g -> SetMarkerStyle( mk );
        g -> SetMarkerSize( ms );
    };
    const int gmain = 3;   // leading 25-43.2 GeV
    for ( int c = 0; c < k_nc; ++c )
    {
        auto * cv = new TCanvas( Form( "c_eff_%d", c ), "", 500, 700 );
        auto * p1 = new TPad( "p1", "", 0, 0.30, 1, 1 );
        auto * p2 = new TPad( "p2", "", 0, 0, 1, 0.30 );
        p1 -> SetBottomMargin( 0.02 );
        p2 -> SetTopMargin( 0.02 );
        p2 -> SetBottomMargin( 0.35 );
        p1 -> Draw();
        p2 -> Draw();
        p1 -> cd();
        auto * fr = p1 -> DrawFrame( 8.0, 0.0, 31.0, 1.65 );
        fr -> GetYaxis() -> SetTitle( "Sub-leading efficiency" );
        fr -> GetXaxis() -> SetLabelSize( 0 );
        TLine l1( 8.0, 1.0, 31.0, 1.0 );
        l1.SetLineStyle( 2 );
        l1.SetLineColor( kGray + 2 );
        l1.Draw();
        auto * gT = graph( c, gmain, 0, -0.25 ), * gH = graph( c, gmain, 4, 0.25 ), * gD = graph( c, gmain, 1, 0 ), * gO = graph( c, gmain, 2, 0 ), * gM = graph( c, gmain, 3, 0 );
        auto * gHP = graph( c, gmain, 9, 0 );
        style( gT, kBlack, 20 );
        style( gH, kAzure + 2, 24 );
        style( gD, kRed + 1, 21, 0.9 );
        style( gO, kGreen + 3, 33, 1.3 );
        style( gM, kViolet - 1, 34, 1.0 );
        style( gHP, kAzure + 2, 25, 0.9 );
        gD -> SetLineStyle( 1 );
        gD -> Draw( "PL" );
        gO -> Draw( "PL" );
        gM -> Draw( "PL" );
        gHP -> Draw( "PL" );
        gH -> Draw( "P" );
        gT -> Draw( "P" );
        label( 0.19, 0.89, c, "25-43.2" );
        auto * lg = new TLegend( 0.47, 0.05, 0.93, 0.37 );
        lg -> SetBorderSize( 0 );
        lg -> SetFillStyle( 0 );
        lg -> SetTextSize( 0.031 );
        lg -> AddEntry( gT, "true, embedded in data", "PE" );
        lg -> AddEntry( gO, "Poisson, own background", "PL" );
        lg -> AddEntry( gM, Form( "Poisson, MB data #times %.2f", k_scale ), "PL" );
        lg -> AddEntry( gD, "Poisson, data (analysis)", "PL" );
        lg -> AddEntry( gH, "true, HIJING", "PE" );
        lg -> AddEntry( gHP, "Poisson, HIJING", "PL" );
        lg -> Draw();
        p1 -> RedrawAxis();
        p2 -> cd();
        auto * fr2 = p2 -> DrawFrame( 8.0, 0.0, 31.0, c == 0 ? 4.0 : 2.0 );
        fr2 -> GetXaxis() -> SetTitle( "p_{T,2}^{reco} [GeV]" );
        fr2 -> GetYaxis() -> SetTitle( "#kappa = true / Poisson" );
        fr2 -> GetXaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetYaxis() -> SetLabelSize( 0.09 );
        fr2 -> GetXaxis() -> SetTitleSize( 0.11 );
        fr2 -> GetYaxis() -> SetTitleSize( 0.09 );
        fr2 -> GetYaxis() -> SetTitleOffset( 0.75 );
        fr2 -> GetYaxis() -> SetNdivisions( 505 );
        TLine l2( 8.0, 1.0, 31.0, 1.0 );
        l2.SetLineStyle( 2 );
        l2.SetLineColor( kGray + 2 );
        l2.Draw();
        auto * kO = graph( c, gmain, 6, -0.25 ), * kD = graph( c, gmain, 5, 0 ), * kM = graph( c, gmain, 7, 0.1 ), * kH = graph( c, gmain, 8, 0.25 );
        style( kO, kGreen + 3, 33, 1.3 );
        style( kD, kRed + 1, 21, 0.9 );
        style( kM, kViolet - 1, 34, 1.0 );
        style( kH, kAzure + 2, 24 );
        kD -> Draw( "P" );
        kM -> Draw( "P" );
        kH -> Draw( "P" );
        kO -> Draw( "P" );
        p2 -> RedrawAxis();
        const std::string fn = outdir + Form( "/overlay_eff_vs_pt2_cent%d-%d.pdf", k_cl_lo[ c ], k_cl_hi[ c ] );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;

        // kappa_own per leading row
        auto * ck = new TCanvas( Form( "c_kap_%d", c ), "", 500, 500 );
        auto * frk = ck -> DrawFrame( 8.0, 0.0, 31.0, c == 0 ? 4.5 : 2.2 );
        frk -> GetXaxis() -> SetTitle( "p_{T,2}^{reco} [GeV]" );
        frk -> GetYaxis() -> SetTitle( "#kappa_{own} = true / Poisson (own background)" );
        TLine l3( 8.0, 1.0, 31.0, 1.0 );
        l3.SetLineStyle( 2 );
        l3.SetLineColor( kGray + 2 );
        l3.Draw();
        auto * lk = new TLegend( 0.55, 0.62, 0.93, 0.78 );
        lk -> SetBorderSize( 0 );
        lk -> SetFillStyle( 0 );
        lk -> SetTextSize( 0.035 );
        const int cols[ 5 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1 }, mks[ 5 ] = { 20, 21, 33, 24, 25 };
        for ( const int g : { 0, 1, 2, 4 } )
        {
            auto * gk = graph( c, g, 6, -0.3 + 0.2 * ( g == 4 ? 3 : g ) );
            style( gk, cols[ g == 4 ? 3 : g ], mks[ g == 4 ? 3 : g ] );
            gk -> Draw( "P" );
            lk -> AddEntry( gk, Form( "p_{T,1} %s GeV", grname[ g ].c_str() ), "PE" );
        }
        lk -> Draw();
        label( 0.19, 0.89, c, "" );
        ck -> RedrawAxis();
        const std::string fk = outdir + Form( "/overlay_kappa_rows_cent%d-%d.pdf", k_cl_lo[ c ], k_cl_hi[ c ] );
        ck -> SaveAs( fk.c_str() );
        std::cout << "Wrote " << fk << std::endl;
    }
    std::cout << "OK overlay_eff_ana_v2 -> " << outdir << std::endl;
    return 0;
}

#endif
