#ifndef _VAR_SHIFT_SIG_V1_C_
#define _VAR_SHIFT_SIG_V1_C_
// var_shift_sig_v1.C (2026-12-22): statistical precision of the systematic shifts of the chain "final_v2", from the projection
// toys of var_shift_stat_v1.C (same seed for the nominal and every variation), and the size of the sub-leading efficiency
// correction as the upper limit of the inclusive term. A study for a decision; nothing of the published result is changed.
// Per class and variation, per x_J bin (unit-area fractions over 0.28-1, nominal binning correction applied to both) and on <x_J>:
//   shift       variation - nominal (untoyed)
//   sigma       spread of the shift over the toys. Data toys: toy t of the variation minus toy t of the nominal (the same
//               fluctuation where the data are shared). Response toys: the same if the response has the dimensions of the nominal
//               (aligned cell by cell), else the two spreads in quadrature. INCLUSIVE has its own data and response: both parts
//               in quadrature (uncorrelated, an upper limit of the noise).
//   net         sqrt( max( 0, shift^2 - sigma^2 ) )
// Inclusive term with the limit: min( |inclusive shift|, |NOEFF shift| ) per bin and on <x_J>, where NOEFF is the nominal chain
// with the efficiency set to 1 (final_v2_noeff_v1.sh): the uncertainty of the correction is not taken larger than the correction.
// Inputs : <toydir>/<variation>/var_shift_stat_c<c>.root (tree toys: type, toy, x_proj[7], mean; h_xj_proj_nominal)
//          <corrfile> proj_correction_v10.root (h_corr_nominal_cent<c>, h_rel_tot_after_cent<c>, h_rel_inclusive_after_cent<c>)
//          <noefffile pattern> with %d = class: unfolding_hists_AA_cent_%d_r03_nominal.root of the NOEFF run; <config>
// Output : <outdir>/var_shift_sig.txt
//   root -l -b -q 'var_shift_sig_v1.C("<config>","<toydir>","<corrfile>","<noeff pattern>","<outdir>")'
#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int var_shift_sig_v1( const std::string & config, const std::string & toydir, const std::string & corrfile,
                      const std::string & noeffpattern, const std::string & outdir = "plots/var_shift_sig" )
{
    const int k_nx = 7;
    const std::vector<std::string> vars = { "posJES", "negJES", "posJER", "negJER", "COMBLVLUp", "COMBLVLDown", "COMBFIT2Up", "COMBFIT2Dn",
                                            "COMBFIT3Up", "COMBFIT3Dn", "COMBSB20", "COMBSB22", "COMBPT2Up", "COMBPT2Dn", "INCLUSIVE" };
    const char * cname[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    read_binning rb( config.c_str() );
    const int nbins = rb.get_nbins(), it = rb.get_bayes_iterations() - 1;
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    const int sub_bin = rb.get_measure_subleading_bin(), wlo = rb.get_measure_region( 1 ), whi = rb.get_measure_region( 2 );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    auto * fc = TFile::Open( corrfile.c_str() );
    if ( !fc || fc -> IsZombie() ) { std::cout << "var_shift_sig - cannot open " << corrfile << std::endl; return 1; }
    gSystem -> Exec( ( "mkdir -p " + outdir ).c_str() );
    std::ofstream txt( outdir + "/var_shift_sig.txt" );
    txt << "# var_shift_sig_v1: shift, toy spread of the shift and net shift per variation; per-bin values in % of the corrected unit-area x_J, <x_J> absolute\n";

    struct Toys { std::vector<double> nom; std::vector< std::vector<double> > d, r; };   // fractions per bin: untoyed, data toys, response toys
    for ( int c = 0; c < 4; ++c )
    {
        auto * hcorr = (TH1 *) fc -> Get( Form( "h_corr_nominal_cent%d", c ) );
        auto * htot = (TH1 *) fc -> Get( Form( "h_rel_tot_after_cent%d", c ) );
        auto * hinc = (TH1 *) fc -> Get( Form( "h_rel_inclusive_after_cent%d", c ) );
        if ( !hcorr || !htot || !hinc ) { std::cout << "var_shift_sig - missing objects of class " << c << std::endl; return 1; }
        // corrected, renormalized fractions and their mean
        auto corr = [&]( std::vector<double> y ) { double s = 0; for ( int b = 0; b < k_nx; ++b ) { y[b] *= hcorr -> GetBinContent( b + 1 ); s += y[b]; } for ( auto & v : y ) v /= s; return y; };
        auto mean = [&]( const std::vector<double> & y ) { double m = 0; for ( int b = 0; b < k_nx; ++b ) m += y[b] * hcorr -> GetBinCenter( b + 1 ); return m; };
        auto load = [&]( const std::string & v, Toys & T )
        {
            auto * f = TFile::Open( Form( "%s/%s/var_shift_stat_c%d.root", toydir.c_str(), v.c_str(), c ) );
            if ( !f || f -> IsZombie() ) return false;
            auto * h = (TH1 *) f -> Get( "h_xj_proj_nominal" ); auto * t = (TTree *) f -> Get( "toys" );
            if ( !h || !t ) return false;
            T.nom.resize( k_nx ); for ( int b = 0; b < k_nx; ++b ) T.nom[b] = h -> GetBinContent( b + 1 );
            T.nom = corr( T.nom );
            int type = 0, toy = 0; double x[7];
            t -> SetBranchAddress( "type", &type ); t -> SetBranchAddress( "toy", &toy ); t -> SetBranchAddress( "x_proj", x );
            for ( Long64_t i = 0; i < t -> GetEntries(); ++i )
            {
                t -> GetEntry( i );
                std::vector<double> y( x, x + k_nx );
                ( type == 0 ? T.d : T.r ).push_back( corr( y ) );
            }
            f -> Close();
            return true;
        };
        // spread of q(toy) over a toy set; q = bin b (0-6) or the mean (b = 7)
        auto val = [&]( const std::vector<double> & y, int b ) { return b < k_nx ? y[b] : mean( y ); };
        auto rms = [&]( const std::vector< std::vector<double> > & A, const std::vector< std::vector<double> > * B, int b )
        {
            double s = 0, s2 = 0; const size_t n = B ? std::min( A.size(), B -> size() ) : A.size();
            for ( size_t i = 0; i < n; ++i ) { const double v = val( A[i], b ) - ( B ? val( ( *B )[i], b ) : 0. ); s += v; s2 += v * v; }
            return n > 1 ? std::sqrt( std::max( 0., s2 / n - s * s / n / n ) ) : 0.;
        };
        Toys N;
        if ( !load( "nominal", N ) ) { std::cout << "var_shift_sig - no nominal toys of class " << c << std::endl; return 1; }
        // NOEFF projection (as the result: projection, nominal correction)
        std::vector<double> y_ne;
        {
            auto * f = TFile::Open( Form( noeffpattern.c_str(), c ) );
            auto * hf = f && !f -> IsZombie() ? (TH1 *) f -> Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ) : nullptr;
            if ( hf )
            {
                TH2D h2( "h2_tmp", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( nullptr );
                for ( int ib = 0; ib < nbins * nbins; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
                TH1D hx( "hx_tmp", "", nbins, xjb.data() ); hx.SetDirectory( nullptr );
                histo_opps::project_xj( &h2, &hx, nbins, wlo, whi, sub_bin, nbins - 2 );
                y_ne.assign( k_nx, 0. ); double s = 0;
                for ( int b = 1; b <= nbins; ++b ) { const double x = hx.GetBinCenter( b ); const int bc = hcorr -> FindBin( x ); if ( x < 0.28 || x > 1.0 || bc < 1 || bc > k_nx ) continue; y_ne[bc - 1] = hx.GetBinContent( b ); s += y_ne[bc - 1]; }
                for ( auto & v : y_ne ) v /= s;
                y_ne = corr( y_ne );
            }
            else std::cout << "var_shift_sig - no NOEFF run of class " << c << std::endl;
        }
        txt << "\nclass " << cname[c] << "   nominal <x_J> " << Form( "%.4f", mean( N.nom ) ) << "; data-toy spread of <x_J> " << Form( "%.4f", rms( N.d, nullptr, k_nx ) ) << "\n";
        txt << "  variation     <x_J>: shift   sigma   |shift|/sigma  net   | per bin: |shift| % (sigma %) for the 7 x_J bins\n";
        std::vector<double> inc_shift( k_nx + 1, 0. ), inc_sig( k_nx + 1, 0. );
        for ( const auto & v : vars )
        {
            Toys V;
            if ( !load( v, V ) ) { txt << "  " << v << " missing\n"; continue; }
            const bool own_data = ( v == "INCLUSIVE" );
            std::vector<double> sh( k_nx + 1 ), sg( k_nx + 1 );
            for ( int b = 0; b <= k_nx; ++b )
            {
                sh[b] = val( V.nom, b ) - val( N.nom, b );
                const double sd = own_data ? std::hypot( rms( V.d, nullptr, b ), rms( N.d, nullptr, b ) ) : rms( V.d, &N.d, b );
                // response toys: aligned only if the spread of the per-toy difference is below the uncorrelated combination
                const double ru = std::hypot( rms( V.r, nullptr, b ), rms( N.r, nullptr, b ) ), ra = rms( V.r, &N.r, b );
                const double sr = own_data ? ru : std::min( ru, ra );
                sg[b] = std::hypot( sd, sr );
            }
            txt << Form( "  %-12s %+.4f  %.4f  %5.1f  %.4f |", v.c_str(), sh[k_nx], sg[k_nx], sg[k_nx] > 0 ? std::fabs( sh[k_nx] ) / sg[k_nx] : 0., std::sqrt( std::max( 0., sh[k_nx] * sh[k_nx] - sg[k_nx] * sg[k_nx] ) ) );
            for ( int b = 0; b < k_nx; ++b ) txt << Form( " %5.1f (%4.1f)", 100. * std::fabs( sh[b] ) / N.nom[b], 100. * sg[b] / N.nom[b] );
            txt << "\n";
            if ( own_data ) { inc_shift = sh; inc_sig = sg; }
        }
        if ( !y_ne.empty() )
        {
            txt << Form( "  efficiency correction (nominal - NOEFF): <x_J> %+.4f | per bin %%:", mean( N.nom ) - mean( y_ne ) );
            for ( int b = 0; b < k_nx; ++b ) txt << Form( " %5.1f", 100. * std::fabs( y_ne[b] / N.nom[b] - 1 ) );
            txt << "\n  inclusive term: v10 | limited by the correction | total v10 -> total with the limited term, per bin %:\n";
            for ( int b = 0; b < k_nx; ++b )
            {
                const double i10 = hinc -> GetBinContent( b + 1 ), eff = 100. * std::fabs( y_ne[b] / N.nom[b] - 1 ), lim = std::min( i10, eff ), t10 = htot -> GetBinContent( b + 1 );
                const double t9 = std::sqrt( std::max( 0., t10 * t10 - i10 * i10 ) );
                txt << Form( "    %.3f-%.3f  %6.1f | %6.1f | %6.1f -> %6.1f\n", hcorr -> GetBinLowEdge( b + 1 ), hcorr -> GetBinLowEdge( b + 2 ), i10, lim, t10, std::hypot( t9, lim ) );
            }
            const double mi = std::fabs( inc_shift[k_nx] ), me = std::fabs( mean( N.nom ) - mean( y_ne ) );
            txt << Form( "    <x_J>: inclusive %.4f (toy sigma %.4f), correction %.4f, limited term %.4f\n", mi, inc_sig[k_nx], me, std::min( mi, me ) );
        }
    }
    txt.close();
    std::cout << "Wrote " << outdir << "/var_shift_sig.txt" << std::endl;
    return 0;
}
#endif
