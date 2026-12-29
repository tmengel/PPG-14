#ifndef _MASK_EFF_ANA_V2_C_
#define _MASK_EFF_ANA_V2_C_
// mask_eff_ana_v2.C (2026-12-28): v1 with the figures fixed (label / legend overlaps, open markers in the activity plot);
//   tables identical to v1. Analysis of the sub-leading ("masking") efficiency study, slides/.../final_v2/mask_eff_v1.
// Question: is the per-pair Poisson efficiency of the chain (subleading_eff.C, applied as 1 / eff per exclusive pair in
// makeUnfoldingHists_v3.C) right at pT2 8.4-17.4 GeV in 0-10 % and 10-30 %?
//
// Inputs
//   filldir   mask_eff_fill_v1.C outputs of the 13 embedded samples (summed; the sample weights are inside the fills)
//   mbdir     mask_eff_mb_v1.sh outputs: mbsim_<v>.root (MB HIJING jets, h_caljets / h_calevt / h_nsum / h_nsum2 / h_nzero) and
//             probability_hists_AA_r03_rhonf_sim_<v>_notube.root (the simulation's own Poisson efficiency, chain formula)
//   datamb    data MB jet histograms of the chain (dijetnt_rhonf_emf_div.root, h_caljets_rhonf_b{0,1,2}_f0)
//   dataeff   data probability file of the chain (probability_hists_AA_r03_rhonf_emf_div_notube.root)
//   datadir   mask_eff_data_v1.C outputs (group_*.root, summed)
//   inclexdir mask_eff_inclex_v1.C tables (inclex_c<c>.txt; data F = sig_fine / S_in)
//   trend     simulation v22 / v33 trend (trend_simfv2.txt)
// Definitions (per class c, reco cell (i, j), i = leading bin 7 / 8 / 9 = 25-30 / 30-36 / 36-43.2 GeV, j = sub-leading bin)
//   respM     weighted response reco pairs (two hardest truth-matched jets, window, spike cut): the target yield
//   P         window pairs of the data-like processing whose (l1, l2) are the respM jets (mode 0); effT = P / respM
//   S_raw     W - r SB: data-like exclusive window pairs minus the background from the sideband 0.8-2.5 with the simulation trend
//   S_w(M)    the same with every pair weighted 1 / eff_M(pT2) (fine 0.1 GeV bins), i.e. the chain's corrected yield for model M
//   C(M)      S_w(M) / respM: closure of the method (subtraction and efficiency), 1 = closes
//   combC     S_raw / P: closure of the subtraction alone; e_eff(M) = S_raw / S_w(M); kappa(M) = effT / e_eff(M) (masking only)
//   models    M0 chain (simulation Poisson, smeared MB jets, = h_pt2_bin_correction of the sim probability file), M1 chain on MB jets
//             without the extra smearing, M2 chain per percentile averaged with the centrality of the respM pairs (Jensen), M3 cell
//             form (jets between pT2 and the upper cell edge with a1, harder jets with a2, at the pair's pT2; MB average), M4 = M3 per
//             percentile with the respM centrality (M3 + Jensen)
// Outputs (outdir): mask_eff_ana_v2.txt (all tables), PDFs.
//   root -l -b -q 'mask_eff_ana_v2.C+("filldir","mbdir","datamb","dataeff","datadir","inclexdir","binning_AA.config","trend","outdir")'

#include <sPhenixStyle.C>
#include <read_binning.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TSystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

int mask_eff_ana_v2( const std::string & filldir   = "fill",
                     const std::string & mbdir     = "mb",
                     const std::string & datamb    = "dijetnt_rhonf_emf_div.root",
                     const std::string & dataeff   = "probability_hists_AA_r03_rhonf_emf_div_notube.root",
                     const std::string & datadir   = "data",
                     const std::string & inclexdir = "inclex",
                     const std::string & config    = "binning_AA.config",
                     const std::string & trend     = "trend_simfv2.txt",
                     const std::string & outdir    = "." )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins();
    float ipt[ 64 ];
    rb.get_pt_bins( ipt );
    float ixj[ 64 ];
    rb.get_xj_bins( ixj );
    const double cut = rb.get_dphicut(), k_side_lo = 0.8, k_side_hi = 2.5;
    const int k_ncl = 4;
    const std::vector< int > rows = { 7, 8, 9 };
    const std::vector< std::string > rowname = { "25-30", "30-36", "36-43.2" };
    const std::vector< std::string > clname = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    const int k_cl_lo[ 4 ] = { 0, 10, 30, 50 }, k_cl_hi[ 4 ] = { 10, 30, 50, 90 };
    // subleading_eff.C acceptance fractions
    const double jet_area = TMath::Pi() * 0.09, total_area = 2 * TMath::Pi() * 1.6, away_area = 2 * ( TMath::Pi() - 7 * TMath::Pi() / 8 ) * 1.6;
    const double a1 = ( total_area - away_area - jet_area ) / total_area, a2 = ( total_area - jet_area ) / total_area;
    std::ofstream txt( outdir + "/mask_eff_ana_v2.txt" );
    auto out = [ & ]( const std::string & s ) { txt << s << "\n"; std::cout << s << std::endl; };
    out( Form( "# mask_eff_ana_v2  a1 = %.4f  a2 = %.4f  window %.4f  sideband %.1f-%.1f", a1, a2, cut, k_side_lo, k_side_hi ) );

    // ------------------------------------------------------------------ summed histograms of a directory
    auto sum_dir = []( const std::string & dir, const std::string & pattern ) -> std::map< std::string, TH1 * >
    {
        std::map< std::string, TH1 * > m;
        void * d = gSystem -> OpenDirectory( dir.c_str() );
        std::vector< std::string > files;
        while ( const char * e = gSystem -> GetDirEntry( d ) )
        {
            std::string s = e;
            if ( s.size() > 5 && s.substr( s.size() - 5 ) == ".root" && s.find( pattern ) != std::string::npos ) files.push_back( s );
        }
        gSystem -> FreeDirectory( d );
        std::sort( files.begin(), files.end() );
        std::cout << "sum_dir " << dir << ": " << files.size() << " files" << std::endl;
        for ( const auto & fn : files )
        {
            auto * f = TFile::Open( ( dir + "/" + fn ).c_str() );
            if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; continue; }
            TIter nx( f -> GetListOfKeys() );
            while ( auto * k = (TKey *) nx() )
            {
                auto * h = dynamic_cast< TH1 * >( k -> ReadObj() );
                if ( !h ) continue;
                auto it = m.find( h -> GetName() );
                if ( it == m.end() ) { auto * c = (TH1 *) h -> Clone(); c -> SetDirectory( nullptr ); m[ h -> GetName() ] = c; }
                else it -> second -> Add( h );
            }
            f -> Close();
        }
        return m;
    };
    auto S = sum_dir( filldir, "" );
    auto D = sum_dir( datadir, "group_" );
    if ( S.empty() || D.empty() ) { std::cout << "ERROR: no fill or data histograms" << std::endl; return 1; }
    auto get = [ & ]( std::map< std::string, TH1 * > & m, const std::string & n ) -> TH1 *
    {
        auto it = m.find( n );
        if ( it == m.end() ) { std::cout << "ERROR: missing " << n << std::endl; return nullptr; }
        return it -> second;
    };

    // ------------------------------------------------------------------ MB jets (per percentile counts)
    struct MB { TH2D * jets { nullptr }; TH1D * evt { nullptr }; };
    auto load_mb = []( const std::string & fn ) -> MB
    {
        MB r;
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return r; }
        for ( int b = 0; b < 3; ++b )
        {
            auto * j = (TH2D *) f -> Get( Form( "h_caljets_rhonf_b%d_f0", b ) );
            auto * e = (TH1D *) f -> Get( Form( "h_calevt_b%d_f0", b ) );
            if ( !j || !e ) continue;
            if ( !r.jets ) { r.jets = (TH2D *) j -> Clone( Form( "mbj_%s", fn.c_str() ) ); r.jets -> SetDirectory( nullptr ); r.evt = (TH1D *) e -> Clone( Form( "mbe_%s", fn.c_str() ) ); r.evt -> SetDirectory( nullptr ); }
            else { r.jets -> Add( j ); r.evt -> Add( e ); }
        }
        f -> Close();
        return r;
    };
    MB mbS = load_mb( mbdir + "/mbsim_smear.root" ), mbN = load_mb( mbdir + "/mbsim_nosmear.root" ), mbD = load_mb( datamb );
    if ( !mbS.jets || !mbN.jets || !mbD.jets ) { std::cout << "ERROR: MB histograms missing" << std::endl; return 1; }
    // jets above t (pT >= 8 counted by bin centre, as subleading_eff.C; linear inside the bin of t; overflow included)
    auto nab = []( const MB & m, int p, double t ) -> double
    {
        double s = 0;
        const int ny = m.jets -> GetNbinsY();
        for ( int iy = 1; iy <= ny + 1; ++iy )
        {
            const double lo = m.jets -> GetYaxis() -> GetBinLowEdge( iy ), w = m.jets -> GetYaxis() -> GetBinWidth( iy ), cen = lo + 0.5 * w;
            if ( iy <= ny && cen < 8.0 ) continue;
            const double v = m.jets -> GetBinContent( p + 1, iy );
            if ( iy > ny || lo >= t ) s += v;
            else if ( lo + w > t ) s += v * ( lo + w - t ) / w;
        }
        return s;
    };
    // cache of N(>t) per percentile on a 0.1 GeV grid from 8.0 to 50
    const int k_ng = 421;
    auto grid = [ & ]( const MB & m )
    {
        std::vector< std::vector< double > > g( 100, std::vector< double >( k_ng, 0 ) );
        for ( int p = 0; p < 100; ++p ) for ( int k = 0; k < k_ng; ++k ) g[ p ][ k ] = nab( m, p, 8.0 + 0.1 * k );
        return g;
    };
    auto gS = grid( mbS ), gN = grid( mbN ), gD = grid( mbD );
    auto gval = []( const std::vector< std::vector< double > > & g, int p, double t )
    {
        const double u = ( t - 8.0 ) / 0.1;
        int k = (int) std::floor( u );
        if ( k < 0 ) return g[ p ][ 0 ];
        if ( k >= k_ng - 1 ) return g[ p ][ k_ng - 1 ];
        const double f = u - k;
        return g[ p ][ k ] * ( 1 - f ) + g[ p ][ k + 1 ] * f;
    };
    auto nev = []( const MB & m, int p ) { return m.evt -> GetBinContent( p + 1 ); };
    // mean multiplicity of the masking for a pair at pT2 x in cell with upper edge u, per percentile; model 0 = chain (1 GeV bins), 1 = cell form
    auto mu_p = [ & ]( const std::vector< std::vector< double > > & g, const MB & m, int p, double x, double u, int model ) -> double
    {
        const double N = nev( m, p );
        if ( !( N > 0 ) ) return -1;
        if ( model == 0 )
        {
            const double x0 = std::floor( x );
            const double above = gval( g, p, x0 + 1 ), same = gval( g, p, x0 ) - above;
            return ( a1 * same + a2 * above ) / N;
        }
        const double au = gval( g, p, u ), ax = gval( g, p, x );
        return ( a1 * ( ax - au ) + a2 * au ) / N;
    };
    // class efficiency: MB average of the counts (exp of the mean, as the chain) or the weighted mean of the per-percentile exp
    auto eff_class = [ & ]( const std::vector< std::vector< double > > & g, const MB & m, int c, double x, double u, int model, const std::vector< double > * w ) -> double
    {
        if ( !w )
        {
            double num = 0, den = 0;
            for ( int p = k_cl_lo[ c ]; p < k_cl_hi[ c ]; ++p ) { const double N = nev( m, p ); if ( N > 0 ) { num += mu_p( g, m, p, x, u, model ) * N; den += N; } }
            return den > 0 ? std::exp( -num / den ) : 1.0;
        }
        double num = 0, den = 0;
        for ( int p = k_cl_lo[ c ]; p < k_cl_hi[ c ]; ++p )
        {
            const double ww = ( *w )[ p ];
            if ( !( ww > 0 ) ) continue;
            int q = p;
            while ( nev( m, q ) <= 0 && q < 99 ) ++q;   // simulation percentile 0 has no MB events: take the next one
            num += ww * std::exp( -mu_p( g, m, q, x, u, model ) );
            den += ww;
        }
        return den > 0 ? num / den : 1.0;
    };

    // ------------------------------------------------------------------ chain efficiency histograms
    auto load_eff = []( const std::string & fn, int c, TH1D *& fine, TH1D *& logb ) -> bool
    {
        auto * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) return false;
        fine = (TH1D *) f -> Get( Form( "h_pt2_bin_correction_%d", c ) );
        logb = (TH1D *) f -> Get( Form( "h_pt2_bin_log_correction_%d", c ) );
        if ( !fine || !logb ) return false;
        fine = (TH1D *) fine -> Clone( Form( "%s_%s", fine -> GetName(), fn.c_str() ) ); fine -> SetDirectory( nullptr );
        logb = (TH1D *) logb -> Clone( Form( "%s_%s", logb -> GetName(), fn.c_str() ) ); logb -> SetDirectory( nullptr );
        f -> Close();
        return true;
    };
    std::array< TH1D *, 4 > effS_f {}, effS_l {}, effN_f {}, effN_l {}, effD_f {}, effD_l {};
    for ( int c = 0; c < k_ncl; ++c )
        if ( !load_eff( mbdir + "/probability_hists_AA_r03_rhonf_sim_smear_notube.root", c, effS_f[ c ], effS_l[ c ] )
             || !load_eff( mbdir + "/probability_hists_AA_r03_rhonf_sim_nosmear_notube.root", c, effN_f[ c ], effN_l[ c ] )
             || !load_eff( dataeff, c, effD_f[ c ], effD_l[ c ] ) )
        { std::cout << "ERROR: efficiency histograms missing" << std::endl; return 1; }
    // the chain's per-pair efficiency (fine histogram, log-bin fallback, 1 above the range)
    auto chain_eff = [ & ]( TH1D * fine, TH1D * logb, double pt2, int j ) -> double
    {
        if ( pt2 >= fine -> GetXaxis() -> GetXmax() ) return 1.0;
        double e = fine -> GetBinContent( fine -> FindBin( pt2 ) );
        if ( e <= 0 ) e = logb -> GetBinContent( j + 1 );
        return e;
    };
    // check: chain formula from the MB grid reproduces the probability files
    {
        double dmax = 0;
        for ( int c = 0; c < k_ncl; ++c ) for ( double x = 8.5; x < 25; x += 1.0 )
        {
            dmax = std::max( dmax, std::fabs( eff_class( gS, mbS, c, x, 0, 0, nullptr ) / effS_f[ c ] -> GetBinContent( effS_f[ c ] -> FindBin( x ) ) - 1 ) );
            dmax = std::max( dmax, std::fabs( eff_class( gD, mbD, c, x, 0, 0, nullptr ) / effD_f[ c ] -> GetBinContent( effD_f[ c ] -> FindBin( x ) ) - 1 ) );
        }
        out( Form( "# check: chain formula from the MB jets against the probability files (sim smear, data), 8-25 GeV: max |ratio - 1| = %.2e", dmax ) );
    }

    // ------------------------------------------------------------------ simulation trend
    double tp[ 4 ][ 6 ] = {};
    {
        std::ifstream in( trend );
        std::string l;
        int nr = 0;
        while ( std::getline( in, l ) )
        {
            int c = -1;
            double a = 0, b = 0, d = 0, e = 0, m2 = 99, m3 = 99;
            if ( sscanf( l.c_str(), "c %d v22 %lf %lf v33 %lf %lf max %lf %lf", &c, &a, &b, &d, &e, &m2, &m3 ) >= 5 && c >= 0 && c < 4 )
            { tp[ c ][ 0 ] = a; tp[ c ][ 1 ] = b; tp[ c ][ 2 ] = d; tp[ c ][ 3 ] = e; tp[ c ][ 4 ] = m2; tp[ c ][ 5 ] = m3; ++nr; }
        }
        if ( nr != 4 ) { std::cout << "ERROR: trend " << trend << " has " << nr << " classes" << std::endl; return 1; }
    }
    auto clampv = []( double v ) { return std::min( 0.5, std::max( 0.0, v ) ); };
    auto ptc = [ & ]( int j ) { return 0.5 * ( ipt[ j ] + ipt[ j + 1 ] ); };
    auto shape_int = []( double v2, double v3, double a, double b ) { return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) ); };
    // background in the window = r x sideband sum (the level from the sideband mean, as the chain)
    const double bw = TMath::Pi() / 32;
    const int b_win0 = 29, b_win1 = 32, b_sb0 = 9, b_sb1 = 26;   // FindBin( 7pi/8 + 1e-6 ), FindBin( 0.8 ), FindBin( 2.5 ) of the 32-bin axis
    auto rfac = [ & ]( int c, int j )
    {
        const double v2 = clampv( tp[ c ][ 0 ] + tp[ c ][ 1 ] * std::min( ptc( j ), tp[ c ][ 4 ] ) ), v3 = clampv( tp[ c ][ 2 ] + tp[ c ][ 3 ] * std::min( ptc( j ), tp[ c ][ 5 ] ) );
        return shape_int( v2, v3, cut, TMath::Pi() ) / bw / ( b_sb1 - b_sb0 + 1 ) / ( shape_int( v2, v3, k_side_lo, k_side_hi ) / ( k_side_hi - k_side_lo ) );
    };

    // ------------------------------------------------------------------ weights of the Jensen average
    auto cent_w_sim = [ & ]( int c, int cell ) -> std::vector< double >
    {
        std::vector< double > w( 100, 0 );
        auto * h = (TH2D *) get( S, Form( "h_respM_cent_c%d", c ) );
        for ( int p = 0; p < 100; ++p ) w[ p ] = h -> GetBinContent( p + 1, cell + 1 );
        return w;
    };
    auto cent_w_row_sim = [ & ]( int c, int i ) -> std::vector< double >
    {
        std::vector< double > w( 100, 0 );
        auto * h = (TH2D *) get( S, Form( "h_respM_cent_c%d", c ) );
        for ( int p = 0; p < 100; ++p ) for ( int j = 0; j <= i; ++j ) w[ p ] += h -> GetBinContent( p + 1, i * nbins + j + 1 );
        return w;
    };
    auto cent_w_data = [ & ]( int c, int w ) -> std::vector< double >
    {
        std::vector< double > v( 100, 0 );
        auto * h = get( D, Form( "h_dcent_c%d_w%d", c, w ) );
        for ( int p = 0; p < 100; ++p ) v[ p ] = h -> GetBinContent( p + 1 );
        return v;
    };

    // ------------------------------------------------------------------ data inclusive / exclusive tables
    std::map< std::pair< int, int >, std::array< double, 4 > > incl[ 4 ];   // (i, j) -> R, eR, F, eF
    for ( int c = 0; c < k_ncl; ++c )
    {
        std::ifstream in( Form( "%s/inclex_c%d.txt", inclexdir.c_str(), c ) );
        std::string l;
        while ( std::getline( in, l ) )
        {
            if ( l.empty() || l[ 0 ] == '#' ) continue;
            std::istringstream is( l );
            std::vector< std::string > t;
            std::string s;
            while ( is >> s ) t.push_back( s );
            if ( t.size() < 21 ) continue;
            incl[ c ][ { std::stoi( t[ 0 ] ), std::stoi( t[ 1 ] ) } ] = { std::atof( t[ 13 ].c_str() ), std::atof( t[ 15 ].c_str() ), std::atof( t[ 18 ].c_str() ), std::atof( t[ 20 ].c_str() ) };
        }
    }

    // ------------------------------------------------------------------ per cell
    const int k_nm = 5;
    const std::vector< std::string > mname = { "M0 chain", "M1 chain nosmear", "M2 chain+Jensen", "M3 cell form", "M4 cell+Jensen" };
    struct Cell
    {
        double respM { 0 }, vrespM { 0 }, P { 0 }, vP { 0 }, W { 0 }, SB { 0 }, Sraw { 0 }, vSraw { 0 }, r { 0 };
        double Sw[ 5 ] {}, eC[ 5 ] {}, C[ 5 ] {}, eeff[ 5 ] {}, kap[ 5 ] {};
        double effT { 0 }, eeffT { 0 }, combC { 0 }, ecombC { 0 }, modef[ 6 ] {};
        double Sin { 0 }, vSin { 0 }, par { 0 }, rho { 0 }, erho { 0 }, Fsim { 0 }, Rsim { 0 };
        double dE[ 5 ] {};   // data effective efficiency for the models (data MB jets, simulation P shape): M0 chain (data), M2, M3, M4 analogues
        double f1 { 0 }, ef1 { 0 }, f2 { 0 }, ef2 { 0 }, f3 { 0 }, ef3 { 0 }, Fd { 0 }, eFd { 0 }, Rd { 0 }, eRd { 0 };
        bool ok { false };
    };
    std::map< std::array< int, 3 >, Cell > cells;
    for ( int c = 0; c < k_ncl; ++c ) for ( int ii = 0; ii < (int) rows.size(); ++ii ) for ( int j = 1; j <= 6; ++j )
    {
        const int i = rows[ ii ], cell = i * nbins + j;
        if ( j >= i ) continue;
        Cell & z = cells[ { c, i, j } ];
        auto * hrm = get( S, Form( "h_respM_c%d", c ) );
        auto * hmode = (TH2D *) get( S, Form( "h_effT_mode_c%d", c ) );
        auto * hall = (TH2D *) get( S, Form( "h_ex_all_c%d_%d", c, i ) );
        auto * heq = (TH2D *) get( S, Form( "h_ex_eqM_c%d_%d", c, i ) );
        auto * hin = (TH2D *) get( S, Form( "h_in_all_c%d_%d", c, i ) );
        auto * hpar = (TH2D *) get( S, Form( "h_in_par_c%d_%d", c, i ) );
        if ( !hrm || !hmode || !hall || !heq || !hin || !hpar ) return 1;
        z.respM = hrm -> GetBinContent( cell + 1 );
        z.vrespM = std::pow( hrm -> GetBinError( cell + 1 ), 2 );
        double msum = 0;
        for ( int m = 0; m < 6; ++m ) { z.modef[ m ] = hmode -> GetBinContent( cell + 1, m + 1 ); msum += z.modef[ m ]; }
        for ( int m = 0; m < 6; ++m ) z.modef[ m ] = msum > 0 ? z.modef[ m ] / msum : 0;
        if ( !( z.respM > 0 ) ) continue;
        z.r = rfac( c, j );
        const auto wJ = cent_w_sim( c, cell );
        const auto wD = cent_w_data( c, i == 7 ? 0 : 1 );
        // fine pT2 bins with centres inside the cell
        std::vector< int > fb;
        for ( int b = 1; b <= hall -> GetNbinsY(); ++b ) { const double y = hall -> GetYaxis() -> GetBinCenter( b ); if ( y >= ipt[ j ] && y < ipt[ j + 1 ] ) fb.push_back( b ); }
        const double u = ipt[ j + 1 ];
        double vPtot = 0, Win_v = 0, SBin_v = 0, Win = 0, SBin = 0, Pw[ 5 ] = {}, dnum[ 5 ] = {}, dden = 0;
        double sumq_vP[ 5 ] = {}, sumq2_vU[ 5 ] = {}, sumq2_vSB[ 5 ] = {}, sumqP_x[ 5 ] = {};
        std::vector< std::array< double, 5 > > qb;
        for ( const int b : fb )
        {
            const double x = hall -> GetYaxis() -> GetBinCenter( b );
            std::array< double, 5 > e = { chain_eff( effS_f[ c ], effS_l[ c ], x, j ), chain_eff( effN_f[ c ], effN_l[ c ], x, j ),
                                          eff_class( gS, mbS, c, x, u, 0, &wJ ), eff_class( gS, mbS, c, x, u, 1, nullptr ), eff_class( gS, mbS, c, x, u, 1, &wJ ) };
            std::array< double, 5 > ed = { chain_eff( effD_f[ c ], effD_l[ c ], x, j ), chain_eff( effD_f[ c ], effD_l[ c ], x, j ),
                                           eff_class( gD, mbD, c, x, u, 0, &wD ), eff_class( gD, mbD, c, x, u, 1, nullptr ), eff_class( gD, mbD, c, x, u, 1, &wD ) };
            double w = 0, vw = 0, sb = 0, vsb = 0, p = 0, vp = 0, wi = 0, vwi = 0, sbi = 0, vsbi = 0, pa = 0;
            for ( int k = b_win0; k <= b_win1; ++k )
            {
                w += hall -> GetBinContent( k, b ); vw += std::pow( hall -> GetBinError( k, b ), 2 );
                p += heq -> GetBinContent( k, b ); vp += std::pow( heq -> GetBinError( k, b ), 2 );
                wi += hin -> GetBinContent( k, b ); vwi += std::pow( hin -> GetBinError( k, b ), 2 );
                pa += hpar -> GetBinContent( k, b );
            }
            for ( int k = b_sb0; k <= b_sb1; ++k )
            {
                sb += hall -> GetBinContent( k, b ); vsb += std::pow( hall -> GetBinError( k, b ), 2 );
                sbi += hin -> GetBinContent( k, b ); vsbi += std::pow( hin -> GetBinError( k, b ), 2 );
            }
            z.W += w; z.SB += sb; z.P += p; vPtot += vp;
            z.vSraw += vw + z.r * z.r * vsb;
            Win += wi; SBin += sbi; Win_v += vwi; SBin_v += vsbi; z.par += pa;
            for ( int m = 0; m < k_nm; ++m )
            {
                const double q = e[ m ] > 0 ? 1.0 / e[ m ] : 0;
                z.Sw[ m ] += q * ( w - z.r * sb );
                Pw[ m ] += q * p;
                sumq_vP[ m ] += vp * q;               // used in the derivative terms below
                sumqP_x[ m ] += q * q * vp;
                sumq2_vU[ m ] += q * q * std::max( 0.0, vw - vp );
                sumq2_vSB[ m ] += q * q * vsb;
                if ( ed[ m ] > 0 ) dnum[ m ] += p / ed[ m ];
            }
            dden += p;
        }
        z.vP = vPtot;
        z.Sraw = z.W - z.r * z.SB;
        z.Sin = Win - z.r * SBin;
        z.vSin = Win_v + z.r * z.r * SBin_v;
        z.effT = z.P / z.respM;
        z.eeffT = std::sqrt( std::max( 0.0, z.vP * ( 1 - 2 * z.effT ) + z.effT * z.effT * z.vrespM ) ) / z.respM;
        z.combC = z.P > 0 ? z.Sraw / z.P : 0;
        z.ecombC = z.P > 0 ? std::sqrt( std::max( 0.0, z.vSraw - z.vP ) ) / z.P : 0;   // S_raw - P is independent of P
        const double vF = std::max( 0.0, z.vrespM - z.vP );
        for ( int m = 0; m < k_nm; ++m )
        {
            const double N = z.Sw[ m ], Dn = z.respM;
            z.C[ m ] = N / Dn;
            // var = sum_b var(P_b) (q_b / D - N / D^2)^2 + [ var(U_w) + r^2 var(SB_w) ] / D^2 + var(F) N^2 / D^4
            const double vPterm = sumqP_x[ m ] / ( Dn * Dn ) - 2 * N / ( Dn * Dn * Dn ) * sumq_vP[ m ] + N * N / std::pow( Dn, 4 ) * z.vP;
            z.eC[ m ] = std::sqrt( std::max( 0.0, vPterm + ( sumq2_vU[ m ] + z.r * z.r * sumq2_vSB[ m ] ) / ( Dn * Dn ) + vF * N * N / std::pow( Dn, 4 ) ) );
            z.eeff[ m ] = z.Sw[ m ] != 0 ? z.Sraw / z.Sw[ m ] : 0;
            z.kap[ m ] = z.eeff[ m ] > 0 ? z.effT / z.eeff[ m ] : 0;
            z.dE[ m ] = dnum[ m ] > 0 ? dden / dnum[ m ] : 0;
        }
        z.rho = z.Sin / z.respM;
        z.erho = std::sqrt( z.vSin + z.rho * z.rho * z.vrespM ) / z.respM;
        z.Fsim = z.Sin != 0 ? z.Sw[ 0 ] / z.Sin : 0;
        z.Rsim = z.Sin != 0 ? z.Sraw / z.Sin : 0;
        auto it = incl[ c ].find( { i, j } );
        if ( it != incl[ c ].end() ) { z.Rd = it -> second[ 0 ]; z.eRd = it -> second[ 1 ]; z.Fd = it -> second[ 2 ]; z.eFd = it -> second[ 3 ]; }
        // data factors (corrected / true): (1) the simulation closure; (2) F_data x rho_sim; (3) cell form + Jensen closure in the simulation
        // carried to the data with the data's own model ratio e_eff(M4) / e_eff(M0)
        z.f1 = z.C[ 0 ]; z.ef1 = z.eC[ 0 ];
        z.f2 = z.Fd * z.rho; z.ef2 = std::sqrt( std::pow( z.eFd * z.rho, 2 ) + std::pow( z.Fd * z.erho, 2 ) );
        z.f3 = z.dE[ 0 ] > 0 ? z.C[ 4 ] * z.dE[ 4 ] / z.dE[ 0 ] : 0; z.ef3 = z.dE[ 0 ] > 0 ? z.eC[ 4 ] * z.dE[ 4 ] / z.dE[ 0 ] : 0;
        z.ok = true;
    }

    // ------------------------------------------------------------------ tables
    out( "#" );
    out( "# TABLE 1: per class and reco cell (simulation). respM = target; effT = P / respM (true efficiency, mode 0); e_eff(M) = S_raw / S_w(M);" );
    out( "#   C(M) = S_w(M) / respM = closure of subtraction x efficiency (1 = closes); combC = S_raw / P; kappa(M) = effT / e_eff(M) (masking only)" );
    for ( int c = 0; c < k_ncl; ++c )
    {
        out( Form( "# class %s", clname[ c ].c_str() ) );
        out( Form( "%-3s %-12s %9s %15s %8s %8s %15s %15s %15s %15s %15s %15s %7s %7s", "i", "pT2[GeV]", "respM", "effT", "eP(M0)", "eP(M4)", "combC", "C(M0)", "C(M1)", "C(M2)", "C(M3)", "C(M4)", "kap(M0)", "kap(M4)" ) );
        for ( int i : rows ) for ( int j = 1; j <= 6; ++j )
        {
            auto it = cells.find( { c, i, j } );
            if ( it == cells.end() || !it -> second.ok ) continue;
            const Cell & z = it -> second;
            out( Form( "%-3d %5.1f-%-6.1f %9.4g %7.4f+-%6.4f %8.4f %8.4f %7.3f+-%6.3f %7.3f+-%6.3f %7.3f+-%6.3f %7.3f+-%6.3f %7.3f+-%6.3f %7.3f+-%6.3f %7.3f %7.3f", i, ipt[ j ], ipt[ j + 1 ], z.respM,
                       z.effT, z.eeffT, z.eeff[ 0 ], z.eeff[ 4 ], z.combC, z.ecombC, z.C[ 0 ], z.eC[ 0 ], z.C[ 1 ], z.eC[ 1 ], z.C[ 2 ], z.eC[ 2 ], z.C[ 3 ], z.eC[ 3 ], z.C[ 4 ], z.eC[ 4 ], z.kap[ 0 ], z.kap[ 4 ] ) );
        }
    }
    out( "#" );
    out( "# TABLE 2: modes of the respM pairs in the data-like processing (fractions): 0 pass, 1 bad event (jet >= max bin), 2 m1 or m2 not accepted" );
    out( "#   (unsubtracted E < 0), 3 an unmatched / other jet outranks m1, 4 l2 matched != m2 (empty by construction), 5 l2 unmatched (masked)" );
    for ( int c = 0; c < 2; ++c ) for ( int i : rows ) for ( int j = 1; j <= 4; ++j )
    {
        auto it = cells.find( { c, i, j } );
        if ( it == cells.end() || !it -> second.ok ) continue;
        const Cell & z = it -> second;
        out( Form( "c%d i%d %5.1f-%-6.1f  %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f", c, i, ipt[ j ], ipt[ j + 1 ], z.modef[ 0 ], z.modef[ 1 ], z.modef[ 2 ], z.modef[ 3 ], z.modef[ 4 ], z.modef[ 5 ] ) );
    }
    out( "#" );
    out( "# TABLE 3: inclusive / exclusive. sim: S_in, rho = S_in / respM, par = window inclusive pairs that are (m1, m2), R_sim = S_raw / S_in, F_sim = S_w(M0) / S_in;" );
    out( "#   data: R, F from mask_eff_inclex_v1 (F = sig_fine / S_in). Estimate (2) of the data factor = F_data x rho_sim." );
    for ( int c = 0; c < k_ncl; ++c ) for ( int i : rows ) for ( int j = 1; j <= 6; ++j )
    {
        auto it = cells.find( { c, i, j } );
        if ( it == cells.end() || !it -> second.ok ) continue;
        const Cell & z = it -> second;
        out( Form( "c%d i%d %5.1f-%-6.1f rho %6.3f+-%5.3f  par/respM %6.3f  R_sim %6.3f effT %6.3f  F_sim %6.3f  | R_data %6.3f+-%5.3f  F_data %6.3f+-%5.3f", c, i, ipt[ j ], ipt[ j + 1 ],
                   z.rho, z.erho, z.par / z.respM, z.Rsim, z.effT, z.Fsim, z.Rd, z.eRd, z.Fd, z.eFd ) );
    }
    out( "#" );
    out( "# TABLE 4: data efficiencies for the models (data MB jets, effective over the cell with the simulation's surviving-pair pT2 shape):" );
    out( "#   eD(M0) = chain (as applied), eD(M2) chain + Jensen (centrality of the data leading-jet events), eD(M3) cell form, eD(M4) cell + Jensen" );
    for ( int c = 0; c < k_ncl; ++c ) for ( int i : rows ) for ( int j = 1; j <= 6; ++j )
    {
        auto it = cells.find( { c, i, j } );
        if ( it == cells.end() || !it -> second.ok ) continue;
        const Cell & z = it -> second;
        out( Form( "c%d i%d %5.1f-%-6.1f eD(M0) %7.4f eD(M2) %7.4f eD(M3) %7.4f eD(M4) %7.4f  ratio M4/M0 %6.3f | sim eP(M0) %7.4f eP(M4) %7.4f", c, i, ipt[ j ], ipt[ j + 1 ],
                   z.dE[ 0 ], z.dE[ 2 ], z.dE[ 3 ], z.dE[ 4 ], z.dE[ 0 ] > 0 ? z.dE[ 4 ] / z.dE[ 0 ] : 0, z.eeff[ 0 ], z.eeff[ 4 ] ) );
    }
    out( "#" );
    out( "# TABLE 5: factor by which the corrected DATA yield is too high (> 1) or too low (< 1) = corrected / true, per class and cell, pT2 8.4-17.4." );
    out( "#   (1) = C_sim(M0): the simulation closure of the chain method; (2) = F_data x rho_sim (inclusive normalisation, simulation third-jet content);" );
    out( "#   (3) = C_sim(M4) x eD(M4) / eD(M0) (refined model, residual from the simulation). x_J range of the cell: [pT2 lo / pT1 hi, pT2 hi / pT1 lo]." );
    for ( int c = 0; c < k_ncl; ++c ) for ( int i : rows ) for ( int j = 1; j <= 4; ++j )
    {
        auto it = cells.find( { c, i, j } );
        if ( it == cells.end() || !it -> second.ok ) continue;
        const Cell & z = it -> second;
        std::string xb;
        const double xlo = ipt[ j ] / ipt[ i + 1 ], xhi = ipt[ j + 1 ] / ipt[ i ];
        for ( int k = 0; k < nbins; ++k ) if ( ixj[ k + 1 ] > xlo + 1e-4 && ixj[ k ] < xhi - 1e-4 ) xb += Form( " [%.3f,%.3f]", ixj[ k ], ixj[ k + 1 ] );
        out( Form( "c%d i%d %5.1f-%-6.1f (1) %6.3f+-%5.3f  (2) %6.3f+-%5.3f  (3) %6.3f+-%5.3f  x_J %.3f-%.3f:%s", c, i, ipt[ j ], ipt[ j + 1 ], z.f1, z.ef1, z.f2, z.ef2, z.f3, z.ef3, xlo, xhi, xb.c_str() ) );
    }

    // ------------------------------------------------------------------ Task 2 (a): other jets per event in leading-jet events against MB
    out( "#" );
    out( "# TABLE 6: other accepted jets above t per event in leading-jet events, per region of |dphi| to the leading jet (0 toward < pi/3, 1 transverse," );
    out( "#   2 away > 2pi/3), divided by the MB expectation (MB jets above t per event x 1/3, weighted with the centrality of the same events)." );
    out( "#   sim: U = unmatched (UE fluctuations / fakes), M = matched (jets of the hard event, not m1 / m2); data: all other jets (incl. the partner l2)" );
    const std::vector< double > thr = { 8.4, 10.1, 12.1, 14.5, 17.4 };
    auto nab1d = []( TH2D * h, int reg, double t )
    {
        double s = 0;
        for ( int b = 1; b <= h -> GetNbinsX(); ++b )
        {
            const double lo = h -> GetXaxis() -> GetBinLowEdge( b ), w = h -> GetXaxis() -> GetBinWidth( b );
            const double v = h -> GetBinContent( b, reg + 1 );
            if ( lo >= t ) s += v; else if ( lo + w > t ) s += v * ( lo + w - t ) / w;
        }
        return s;
    };
    auto mb_exp = [ & ]( const std::vector< std::vector< double > > & g, const MB & m, const std::vector< double > & w, double t )
    {
        double num = 0, den = 0;
        for ( int p = 0; p < 100; ++p )
        {
            if ( !( w[ p ] > 0 ) ) continue;
            int q = p;
            while ( nev( m, q ) <= 0 && q < 99 ) ++q;
            num += w[ p ] * gval( g, q, t ) / nev( m, q );
            den += w[ p ];
        }
        return den > 0 ? num / den / 3.0 : 0;
    };
    std::map< std::array< int, 4 >, std::array< double, 3 > > act;   // (c, w, reg, ithr) -> U ratio, M ratio, data ratio
    for ( int c = 0; c < k_ncl; ++c ) for ( int w = 0; w < 2; ++w )
    {
        auto * hU = (TH2D *) get( S, Form( "h_oth_U_c%d_w%d", c, w ) ), * hM = (TH2D *) get( S, Form( "h_oth_M_c%d_w%d", c, w ) );
        auto * hn = get( S, Form( "h_noth_c%d", c ) );
        auto * hd = (TH2D *) get( D, Form( "h_doth_c%d_w%d", c, w ) );
        auto * hdc = get( D, Form( "h_dcent_c%d_w%d", c, w ) );
        if ( !hU || !hM || !hn || !hd || !hdc ) return 1;
        const double ns = hn -> GetBinContent( w + 1 ), nd = hdc -> Integral();
        std::vector< double > wS( 100, 0 );
        for ( int i : rows ) { if ( ( w == 0 ) != ( i == 7 ) ) continue; const auto v = cent_w_row_sim( c, i ); for ( int p = 0; p < 100; ++p ) wS[ p ] += v[ p ]; }
        const auto wDd = cent_w_data( c, w );
        for ( int reg = 0; reg < 3; ++reg ) for ( size_t k = 0; k < thr.size(); ++k )
        {
            const double eS = mb_exp( gS, mbS, wS, thr[ k ] ), eD = mb_exp( gD, mbD, wDd, thr[ k ] );
            const double u = nab1d( hU, reg, thr[ k ] ) / ns, mm = nab1d( hM, reg, thr[ k ] ) / ns, d = nab1d( hd, reg, thr[ k ] ) / nd;
            act[ { c, w, reg, (int) k } ] = { eS > 0 ? u / eS : 0, eS > 0 ? mm / eS : 0, eD > 0 ? d / eD : 0 };
            out( Form( "c%d lead %-7s reg %d t %5.1f | MB exp sim %8.5f data %8.5f | sim U %8.5f (%5.2f) M %8.5f (%5.2f) | data %8.5f (%5.2f)", c, w ? "30-43.2" : "25-30", reg, thr[ k ],
                       eS, eD, u, eS > 0 ? u / eS : 0, mm, eS > 0 ? mm / eS : 0, d, eD > 0 ? d / eD : 0 ) );
        }
    }

    // ------------------------------------------------------------------ Task 2: Poisson shape of the MB multiplicity (simulation)
    out( "#" );
    out( "# TABLE 7: simulation MB jets above t (full acceptance), per class: P(0) measured against exp(-<n>) per percentile, and the dispersion var/mean" );
    {
        TFile f( ( mbdir + "/mbsim_smear.root" ).c_str() );
        auto * hs = (TH2D *) f.Get( "h_nsum" ), * hs2 = (TH2D *) f.Get( "h_nsum2" ), * hz = (TH2D *) f.Get( "h_nzero" );
        if ( !hs || !hs2 || !hz ) { std::cout << "ERROR: h_nsum missing" << std::endl; return 1; }
        const double tk[ 8 ] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25, 30 };
        for ( int c = 0; c < k_ncl; ++c ) for ( int k = 0; k < 6; ++k )
        {
            double N = 0, z0 = 0, ep = 0, mean = 0, disp = 0;
            for ( int p = k_cl_lo[ c ]; p < k_cl_hi[ c ]; ++p )
            {
                const double n = nev( mbS, p );
                if ( !( n > 0 ) ) continue;
                const double m1 = hs -> GetBinContent( p + 1, k + 1 ) / n, m2 = hs2 -> GetBinContent( p + 1, k + 1 ) / n;
                N += n; z0 += hz -> GetBinContent( p + 1, k + 1 ); ep += n * std::exp( -m1 ); mean += n * m1;
                if ( m1 > 0 ) disp += n * ( m2 - m1 * m1 ) / m1;
            }
            out( Form( "c%d t %5.1f  <n> %7.4f  P0 %7.4f  exp(-n) per pct %7.4f  ratio %6.4f  exp(-<n>) class %7.4f  var/mean %6.3f", c, tk[ k ], mean / N, z0 / N, ep / N, ep > 0 ? z0 / ep : 0,
                       std::exp( -mean / N ), disp / N ) );
        }
        f.Close();
    }

    // ------------------------------------------------------------------ Task 2 (b): where the masking jets are
    out( "#" );
    out( "# TABLE 8: masking jets (mode 5, l2 unmatched): fraction with |dphi(l2, m1)| > 7pi/8 (uniform 0.125), < pi/3 (uniform 0.333, minus the" );
    out( "#   area of m1), and with DeltaR(l2, m2) < 1.0, by sub-leading bin of m2" );
    for ( int c = 0; c < k_ncl; ++c )
    {
        auto * h1 = (TH2D *) get( S, Form( "h_mask_dphi1_c%d_m5", c ) ), * h2 = (TH2D *) get( S, Form( "h_mask_dr2_c%d_m5", c ) );
        if ( !h1 || !h2 ) return 1;
        for ( int j = 1; j <= 4; ++j )
        {
            const double n1 = h1 -> Integral( 1, 32, j + 1, j + 1 ), n2 = h2 -> Integral( 1, 40, j + 1, j + 1 );
            if ( !( n1 > 0 ) ) continue;
            out( Form( "c%d pT2 %5.1f-%-6.1f  away %6.3f  toward %6.3f  dR<1 %6.3f", c, ipt[ j ], ipt[ j + 1 ], h1 -> Integral( 29, 32, j + 1, j + 1 ) / n1,
                       h1 -> Integral( 1, 10, j + 1, j + 1 ) / n1, h2 -> Integral( 1, 10, j + 1, j + 1 ) / n2 ) );
        }
    }

    // ------------------------------------------------------------------ Task 2 (c): effT against centrality percentile vs Poisson per percentile
    out( "#" );
    out( "# TABLE 9: simulation true efficiency against centrality percentile (h_pass_cent / h_respM_cent) and the per-percentile Poisson (chain form," );
    out( "#   cell form) at the cell centre, in 2 % groups, 0-10 % and 10-30 %" );
    std::map< std::array< int, 3 >, std::vector< std::array< double, 5 > > > vsc;   // (c, i, j) -> pct, effT, err, chain_p, cell_p
    for ( int c = 0; c < 2; ++c ) for ( int i : { 7, 8 } ) for ( int j = 1; j <= 4; ++j )
    {
        auto * hr = (TH2D *) get( S, Form( "h_respM_cent_c%d", c ) ), * hp = (TH2D *) get( S, Form( "h_pass_cent_c%d", c ) );
        const int cell = i * nbins + j;
        std::string l = Form( "c%d i%d %5.1f-%-6.1f:", c, i, ipt[ j ], ipt[ j + 1 ] );
        const double x = std::sqrt( ipt[ j ] * ipt[ j + 1 ] );
        for ( int p0 = k_cl_lo[ c ]; p0 < k_cl_hi[ c ]; p0 += 2 )
        {
            double r = 0, vr = 0, pp = 0, vp = 0, ec = 0, ecell = 0, nw = 0;
            for ( int p = p0; p < p0 + 2; ++p )
            {
                r += hr -> GetBinContent( p + 1, cell + 1 ); vr += std::pow( hr -> GetBinError( p + 1, cell + 1 ), 2 );
                pp += hp -> GetBinContent( p + 1, cell + 1 ); vp += std::pow( hp -> GetBinError( p + 1, cell + 1 ), 2 );
                int q = p; while ( nev( mbS, q ) <= 0 && q < 99 ) ++q;
                const double ww = hr -> GetBinContent( p + 1, cell + 1 );
                ec += ww * std::exp( -mu_p( gS, mbS, q, x, ipt[ j + 1 ], 0 ) ); ecell += ww * std::exp( -mu_p( gS, mbS, q, x, ipt[ j + 1 ], 1 ) ); nw += ww;
            }
            if ( !( r > 0 ) || !( nw > 0 ) ) continue;
            const double e = pp / r, ee = std::sqrt( std::max( 0.0, vp * ( 1 - 2 * e ) + e * e * vr ) ) / r;
            vsc[ { c, i, j } ].push_back( { p0 + 1.0, e, ee, ec / nw, ecell / nw } );
            l += Form( " [%d-%d%%] %.3f+-%.3f (%.3f, %.3f)", p0, p0 + 2, e, ee, ec / nw, ecell / nw );
        }
        out( l );
    }

    // ------------------------------------------------------------------ figures
    auto label = [ & ]( double x, double y, const std::vector< std::string > & ls, bool sim )
    {
        TLatex t; t.SetNDC(); t.SetTextSize( 0.045 );
        t.DrawLatex( x, y, sim ? "#it{#bf{sPHENIX}} Simulation" : "#it{#bf{sPHENIX}} Internal" );
        t.SetTextSize( 0.038 );
        double yy = y - 0.05;
        for ( const auto & s : ls ) { t.DrawLatex( x, yy, s.c_str() ); yy -= 0.045; }
    };
    const int cols[ 6 ] = { kBlack, kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7 };
    const int mks[ 6 ] = { 20, 21, 33, 34, 24, 25 };
    auto style = []( TGraphErrors * g, int col, int mk ) { g -> SetLineColor( col ); g -> SetMarkerColor( col ); g -> SetMarkerStyle( mk ); g -> SetMarkerSize( 1.1 ); };
    // (A) efficiencies against pT2: data chain, simulation chain, simulation true (three leading rows)
    {
        auto * cv = new TCanvas( "c_eff", "", 1000, 1000 );
        cv -> Divide( 2, 2 );
        for ( int c = 0; c < k_ncl; ++c )
        {
            cv -> cd( c + 1 );
            gPad -> SetLogy();
            auto * fr = gPad -> DrawFrame( 8, c < 2 ? 0.008 : 0.2, 26, c < 2 ? 8.0 : 2.5 );
            fr -> GetXaxis() -> SetTitle( "p_{T,2} [GeV]" ); fr -> GetYaxis() -> SetTitle( "sub-leading efficiency" );
            auto * lg = new TLegend( 0.42, 0.18, 0.93, 0.46 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
            auto draw_h = [ & ]( TH1D * h, int col, int ls, const char * nm )
            {
                auto * g = new TGraphErrors();
                for ( int b = 1; b <= h -> GetNbinsX(); ++b ) { const double x = h -> GetBinCenter( b ); if ( x > 8 && x < 26 ) g -> SetPoint( g -> GetN(), x, h -> GetBinContent( b ) ); }
                g -> SetLineColor( col ); g -> SetLineStyle( ls ); g -> SetLineWidth( 2 ); g -> Draw( "L" ); lg -> AddEntry( g, nm, "l" );
            };
            draw_h( effD_f[ c ], kBlack, 1, "data Poisson (chain)" );
            draw_h( effS_f[ c ], kAzure + 2, 1, "sim. Poisson (chain)" );
            draw_h( effN_f[ c ], kAzure + 2, 2, "sim. Poisson, no extra smearing" );
            for ( size_t ii = 0; ii < rows.size(); ++ii )
            {
                auto * g = new TGraphErrors();
                for ( int j = 1; j <= 6; ++j )
                {
                    auto it = cells.find( { c, rows[ ii ], j } );
                    if ( it == cells.end() || !it -> second.ok ) continue;
                    const int n = g -> GetN();
                    g -> SetPoint( n, std::sqrt( ipt[ j ] * ipt[ j + 1 ] ) + 0.25 * ( (int) ii - 1 ), it -> second.effT );
                    g -> SetPointError( n, 0, it -> second.eeffT );
                }
                style( g, cols[ ii + 2 ], mks[ ii + 3 ] ); g -> Draw( "P" );
                lg -> AddEntry( g, Form( "sim. true, p_{T,1} %s GeV", rowname[ ii ].c_str() ), "p" );
            }
            lg -> Draw();
            label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV, " + clname[ c ], "anti-k_{t} R = 0.3" }, false );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/mask_eff_vs_pt2.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/mask_eff_vs_pt2.pdf" << std::endl;
    }
    // (B) closure C(M) against pT2 per class and leading row
    {
        auto * cv = new TCanvas( "c_clo", "", 1500, 1000 );
        cv -> Divide( 3, 2 );
        int pad = 0;
        for ( int c = 0; c < 2; ++c ) for ( size_t ii = 0; ii < rows.size(); ++ii )
        {
            cv -> cd( ++pad );
            auto * fr = gPad -> DrawFrame( 8, 0.0, 26, 3.5 );
            fr -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" ); fr -> GetYaxis() -> SetTitle( "corrected / response reco yield" );
            TLine l1( 8, 1, 26, 1 ); l1.SetLineStyle( 2 ); l1.SetLineColor( kGray + 2 ); l1.DrawClone();
            auto * lg = new TLegend( 0.45, 0.52, 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
            const int ms[ 4 ] = { 0, 2, 4, -1 };
            for ( int q = 0; q < 4; ++q )
            {
                auto * g = new TGraphErrors();
                for ( int j = 1; j <= 6; ++j )
                {
                    auto it = cells.find( { c, rows[ ii ], j } );
                    if ( it == cells.end() || !it -> second.ok ) continue;
                    const Cell & z = it -> second;
                    const int n = g -> GetN();
                    const double v = ms[ q ] >= 0 ? z.C[ ms[ q ] ] : z.combC, e = ms[ q ] >= 0 ? z.eC[ ms[ q ] ] : z.ecombC;
                    g -> SetPoint( n, std::sqrt( ipt[ j ] * ipt[ j + 1 ] ) + 0.2 * ( q - 1.5 ), v ); g -> SetPointError( n, 0, e );
                }
                style( g, cols[ q ], mks[ q ] ); g -> Draw( "P" );
                lg -> AddEntry( g, ms[ q ] >= 0 ? Form( "C, %s", mname[ ms[ q ] ].c_str() ) : "comb. subtraction only (S_{raw}/P)", "p" );
            }
            lg -> Draw();
            label( 0.20, 0.88, { "HIJING + PYTHIA 8 embedded, " + clname[ c ], "reco p_{T,1} " + rowname[ ii ] + " GeV" }, true );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/mask_eff_closure_sim.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/mask_eff_closure_sim.pdf" << std::endl;
    }
    // (C) true efficiency against centrality, 0-10 % and 10-30 %, leading 25-30 GeV
    {
        auto * cv = new TCanvas( "c_cent", "", 1000, 1000 );
        cv -> Divide( 2, 2 );
        int pad = 0;
        for ( int c = 0; c < 2; ++c ) for ( int i : { 7, 8 } )
        {
            cv -> cd( ++pad );
            auto * fr = gPad -> DrawFrame( k_cl_lo[ c ], 0, k_cl_hi[ c ], c == 0 ? 1.6 : 2.0 );
            fr -> GetXaxis() -> SetTitle( "centrality [%]" ); fr -> GetYaxis() -> SetTitle( "sub-leading efficiency" );
            auto * lg = new TLegend( 0.20, 0.57, 0.93, 0.71 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 ); lg -> SetNColumns( 2 );
            for ( int j = 1; j <= 4; ++j )
            {
                auto it = vsc.find( { c, i, j } );
                if ( it == vsc.end() ) continue;
                auto * g = new TGraphErrors(), * gp = new TGraphErrors(), * gc = new TGraphErrors();
                for ( const auto & v : it -> second ) { const int n = g -> GetN(); g -> SetPoint( n, v[ 0 ], v[ 1 ] ); g -> SetPointError( n, 0, v[ 2 ] ); gp -> SetPoint( n, v[ 0 ], v[ 3 ] ); gc -> SetPoint( n, v[ 0 ], v[ 4 ] ); }
                style( g, cols[ j - 1 ], mks[ j - 1 ] ); g -> Draw( "P" );
                gp -> SetLineColor( cols[ j - 1 ] ); gp -> SetLineWidth( 2 ); gp -> Draw( "L" );
                gc -> SetLineColor( cols[ j - 1 ] ); gc -> SetLineWidth( 2 ); gc -> SetLineStyle( 2 ); gc -> Draw( "L" );
                lg -> AddEntry( g, Form( "true, p_{T,2} %.1f-%.1f", ipt[ j ], ipt[ j + 1 ] ), "p" );
            }
            lg -> Draw();
            label( 0.20, 0.88, { "HIJING + PYTHIA 8, reco p_{T,1} " + rowname[ i - 7 ] + " GeV", "lines: Poisson per %", "solid chain, dashed cell form" }, true );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/mask_eff_vs_cent.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/mask_eff_vs_cent.pdf" << std::endl;
    }
    // (D) activity: other jets per event / MB expectation, transverse region, against threshold
    {
        auto * cv = new TCanvas( "c_act", "", 1000, 1000 );
        cv -> Divide( 2, 2 );
        for ( int c = 0; c < k_ncl; ++c )
        {
            cv -> cd( c + 1 );
            auto * fr = gPad -> DrawFrame( 7.5, 0, 19, c < 3 ? 4.0 : 6.0 );
            fr -> GetXaxis() -> SetTitle( "jet p_{T} threshold [GeV]" ); fr -> GetYaxis() -> SetTitle( "other jets per event / MB expectation" );
            TLine l1( 7.5, 1, 19, 1 ); l1.SetLineStyle( 2 ); l1.SetLineColor( kGray + 2 ); l1.DrawClone();
            auto * lg = new TLegend( 0.20, 0.55, 0.93, 0.76 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.030 ); lg -> SetNColumns( 2 );
            int q = 0;
            for ( int w = 0; w < 2; ++w ) for ( int s = 0; s < 3; ++s )
            {
                auto * g = new TGraphErrors();
                for ( size_t k = 0; k < thr.size(); ++k )
                {
                    const auto & a = act[ { c, w, 1, (int) k } ];
                    const double v = s == 0 ? a[ 0 ] : ( s == 1 ? a[ 0 ] + a[ 1 ] : a[ 2 ] );
                    g -> SetPoint( g -> GetN(), thr[ k ] + 0.15 * ( q - 2.5 ), v );
                }
                const int mko[ 3 ] = { 24, 25, 27 }; style( g, cols[ s ], w ? mko[ s ] : mks[ s ] ); g -> Draw( "P" );
                lg -> AddEntry( g, Form( "%s, p_{T,1} %s", s == 0 ? "sim. unmatched" : ( s == 1 ? "sim. all" : "data" ), w ? "30-43.2" : "25-30" ), "p" );
                ++q;
            }
            lg -> Draw();
            label( 0.20, 0.88, { "Au+Au, " + clname[ c ] + ", transverse region", "MB: same centrality distribution" }, false );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/mask_eff_activity.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/mask_eff_activity.pdf" << std::endl;
    }
    // (E) Task 4 factors
    {
        auto * cv = new TCanvas( "c_fac", "", 1500, 1000 );
        cv -> Divide( 3, 2 );
        int pad = 0;
        for ( int c = 0; c < 2; ++c ) for ( size_t ii = 0; ii < rows.size(); ++ii )
        {
            cv -> cd( ++pad );
            auto * fr = gPad -> DrawFrame( 8, 0, 18, 3.5 );
            fr -> GetXaxis() -> SetTitle( "reco p_{T,2} [GeV]" ); fr -> GetYaxis() -> SetTitle( "corrected / true (data)" );
            TLine l1( 8, 1, 18, 1 ); l1.SetLineStyle( 2 ); l1.SetLineColor( kGray + 2 ); l1.DrawClone();
            auto * lg = new TLegend( 0.40, 0.55, 0.93, 0.74 ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.034 );
            for ( int q = 0; q < 3; ++q )
            {
                auto * g = new TGraphErrors();
                for ( int j = 1; j <= 4; ++j )
                {
                    auto it = cells.find( { c, rows[ ii ], j } );
                    if ( it == cells.end() || !it -> second.ok ) continue;
                    const Cell & z = it -> second;
                    const double v = q == 0 ? z.f1 : ( q == 1 ? z.f2 : z.f3 ), e = q == 0 ? z.ef1 : ( q == 1 ? z.ef2 : z.ef3 );
                    const int n = g -> GetN();
                    g -> SetPoint( n, std::sqrt( ipt[ j ] * ipt[ j + 1 ] ) + 0.2 * ( q - 1 ), v ); g -> SetPointError( n, 0, e );
                }
                style( g, cols[ q ], mks[ q ] ); g -> Draw( "P" );
                lg -> AddEntry( g, q == 0 ? "(1) sim. closure, chain" : ( q == 1 ? "(2) F_{data} #times #rho_{sim}" : "(3) refined model, sim. residual" ), "p" );
            }
            lg -> Draw();
            label( 0.20, 0.88, { "Au+Au #sqrt{s_{NN}} = 200 GeV, " + clname[ c ], "reco p_{T,1} " + rowname[ ii ] + " GeV" }, false );
            gPad -> RedrawAxis();
        }
        cv -> SaveAs( ( outdir + "/mask_eff_factor_data.pdf" ).c_str() );
        std::cout << "Wrote " << outdir << "/mask_eff_factor_data.pdf" << std::endl;
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/mask_eff_ana_v2.txt" << std::endl;
    return 0;
}
#endif
