// fiveidx_unfold_compare_v4.C (PPG-14 port, 2026-12-17): fiveidx_unfold_compare_v3.C with a layout option for the note figures
// refold_w30-36_excl_incl / refold_w36-43_excl_incl; numbers, compare.txt and the histograms are those of v3. With old_look = false
// (default): the refold pages start one pT,2 bin lower (the bin below the measured floor is drawn in full instead of as a bar cut by
// the frame edge), their y range follows the largest point plus error so no bar is cut, the label stack is longer and the data stay
// below it, a dotted line marks the measured pT,2 floor (10.07 GeV), and the acceptance reads "z-dependent acceptance,
// |eta^jet| < 0.8 at z = 0" (the acceptance of the trees) instead of |eta^jet| < 0.7. old_look = true gives the v3 pages.
//   root -l -b -q 'fiveidx_unfold_compare_v4.C+("Exclusive (nominal)=<run dir>;Inclusive=<run dir>","<binning_AA.config>","<outdir>",2,false)'
// fiveidx_unfold_compare_v3.C (ppg14 lead 26, 2026-12-15): fiveidx_unfold_compare_v2.C with one addition for the p+p cross check: a run
// directory given with the suffix "@0" is read with class index 0 in every pad (the p+p run has one class only; iterations 2), and the
// pad label then reads "Au+Au ..., <class> and p+p". Everything else as v2.
// fiveidx_unfold_compare_v3.C (ppg14 lead 26, 2026-12-15): fiveidx_unfold_compare_v1.C with the Bayes iteration of class 0 as the fourth argument
// (iter0, default 2 = the 2 / 2 / 2 / 2 of the iteration scan; 3 reproduces v1).
// fiveidx_unfold_compare_v3.C (ppg14 lead 26, 2026-12-15; CEO order 12-15, test of the response fill proposed in the five-index study).
// Compares up to three unfolding run directories (nominal A1_scaled per-bin result and the test runs with the converted five-index
// pair trees), all four classes, one wide page (four pads) per quantity:
//   xj.pdf             unfolded x_J, leading 30-43.2 GeV, (1/N) dN/dx_J at the nominal iteration (3 / 2 / 2 / 2); bars = response toys (+)
//                      data toys with the prior re-derived, as xjSystematics_v4.C (drawn only where the toy files exist)
//   refold_w<k>.pdf    refolded / measured against reco pT2, reco leading window 30-36 and 36-43.2 GeV (definition A of
//                      close030_grid_v2.C: response x unfolded / truth, divided by the simulated matched fraction of the reco bin;
//                      bars = statistical error of the measured yield)
//   prior_pythia.pdf   truth leading-pT spectrum of the final response (the prior) / the one of the pass without prior reweighting
//                      (PRIMER2: same event weights, PYTHIA shape), each run against its own PRIMER2
//   fake_frac.pdf      1 - matched / all reco pairs of the final response against reco pT2, reco leading 30-43.2 GeV
//   miss_frac.pdf      1 - matched / all truth pairs of the final response against truth pT2, truth leading 30-43.2 GeV
//   compare.txt        the numbers of every page
// Inputs per run directory: unfolding_hists/unfolding_hists_AA_cent_<c>_r03_nominal.root, response_matrices/response_matrix_AA_cent_<c>_
// r03_{nominal,PRIMER2_nominal}.root, uncertainties/. The flat (pT1, pT2) index is i * nbins + j; leading = max, sub-leading = min.
//   root -l -b -q 'fiveidx_unfold_compare_v3.C+("nominal=<dir>,new fill=<dir>,new fill, truth 0+1=<dir>","<binning_AA.config>","<outdir>")'
//   (labels and directories separated by '=', runs by ';')
#ifndef _FIVEIDX_UNFOLD_COMPARE_V4_C_
#define _FIVEIDX_UNFOLD_COMPARE_V4_C_

#include <sPhenixStyle.C>
#include "read_binning.h"
#include "histo_opps.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TProfile.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int fiveidx_unfold_compare_v4( const std::string & runs = "", const std::string & cfg = "binning_AA.config", const std::string & outdir = "plots", const int iter0 = 2,
                               const bool old_look = false )
{
    SetsPhenixStyle();
    read_binning rb( cfg.c_str() );
    const int nbins = rb.get_nbins(), n2 = nbins * nbins;
    float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int k_wlo = 8, k_whi = 10;                 // leading 30-43.2 GeV (bins 8 and 9)
    const int k_iter[4] = { iter0, 2, 2, 2 };            // Bayes iterations of the result per class
    const char * cl[4] = { "0-10 %", "10-30 %", "30-50 %", "50-90 %" };
    if ( std::fabs( ptb[k_wlo] - 30.0 ) > 0.1 || std::fabs( ptb[k_whi] - 43.2 ) > 0.1 ) { std::cerr << "leading window bins are not 30-43.2 GeV" << std::endl; return 1; }
    int range = -1;
    for ( int i = 0; i < rb.get_measure_bins(); ++i ) if ( rb.get_measure_region( i ) == k_wlo && rb.get_measure_region( i + 1 ) == k_whi ) range = i;
    std::cout << "toy range index of 30-43.2 GeV: " << range << std::endl;

    std::vector< std::string > label, dir;
    { std::stringstream ss( runs ); std::string item; while ( std::getline( ss, item, ';' ) ) { const auto p = item.find( '=' ); if ( p == std::string::npos ) { std::cerr << "bad run " << item << std::endl; return 1; } label.push_back( item.substr( 0, p ) ); dir.push_back( item.substr( p + 1 ) ); } }
    const int nr = label.size();
    std::vector< bool > fix0( nr, false ); bool any0 = false;
    for ( int ir = 0; ir < nr; ++ir ) if ( dir[ir].size() > 2 && dir[ir].substr( dir[ir].size() - 2 ) == "@0" ) { dir[ir] = dir[ir].substr( 0, dir[ir].size() - 2 ); fix0[ir] = true; any0 = true; }
    if ( nr < 1 || nr > 3 ) { std::cerr << "one to three runs" << std::endl; return 1; }

    auto get = [&]( const std::string & file, const char * h ) -> TH1 *
    {
        TFile * f = TFile::Open( file.c_str() ); if ( !f || f -> IsZombie() ) return nullptr;
        TH1 * o = (TH1 *) f -> Get( h ); if ( o ) o -> SetDirectory( 0 ); f -> Close(); return o;
    };
    auto lead = [&]( int k ) { return TMath::Max( k / nbins, k % nbins ); };
    auto sub = [&]( int k ) { return TMath::Min( k / nbins, k % nbins ); };

    // per run and class: the plotted histograms
    struct Res { bool ok; TH1D * xj; double mean; TH1D * rf[2]; double rfw[3]; TH1D * prior; TH1D * fake; TH1D * miss; double ftot, mtot; };
    std::vector< std::vector< Res > > res( nr, std::vector< Res >( 4 ) );
    for ( int ir = 0; ir < nr; ++ir ) for ( int c = 0; c < 4; ++c )
    {
        Res & o = res[ir][c]; o.ok = false;
        const int cf = fix0[ir] ? 0 : c, it = fix0[ir] ? 2 : k_iter[c];
        const std::string U = dir[ir] + Form( "/unfolding_hists/unfolding_hists_AA_cent_%d_r03_nominal.root", cf );
        const std::string R = dir[ir] + Form( "/response_matrices/response_matrix_AA_cent_%d_r03_nominal.root", cf );
        const std::string R2 = dir[ir] + Form( "/response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", cf );
        auto * hd = (TH1D *) get( U, "h_data_flat_pt1pt2" ); auto * hr = (TH1D *) get( R, "h_reco_flat_pt1pt2" );
        auto * T = (TH1D *) get( R, "h_truth_flat_pt1pt2" ); auto * M = (TH2D *) get( R, "h_flat_response_pt1pt2" );
        auto * T2 = (TH1D *) get( R2, "h_truth_flat_pt1pt2" );
        auto * u = (TH1D *) get( U, Form( "h_flat_unfold_pt1pt2_%d", it - 1 ) );
        if ( !hd || !hr || !T || !M || !T2 || !u ) { std::cout << "SKIP missing input: " << label[ir] << " class " << c << " (" << dir[ir] << ")" << std::endl; continue; }
        const std::string tag = Form( "_%d_%d", ir, c );
        // x_J
        TH2D h2( "h2tmp", "", nbins, ptb.data(), nbins, ptb.data() ); h2.SetDirectory( 0 );
        for ( int ib = 0; ib < n2; ++ib ) h2.SetBinContent( h2.GetBin( ib / nbins + 1, ib % nbins + 1 ), u -> GetBinContent( ib + 1 ) );
        o.xj = new TH1D( ( "hxj" + tag ).c_str(), "", nbins, xjb.data() ); o.xj -> SetDirectory( 0 );
        histo_opps::project_xj( &h2, o.xj, nbins, k_wlo, k_whi, sub_bin, nbins - 2 );
        const double s = o.xj -> Integral(); double num = 0;
        for ( int b = 1; b <= nbins; ++b ) num += o.xj -> GetBinContent( b ) * o.xj -> GetBinCenter( b );
        o.mean = s > 0 ? num / s : 0;
        TProfile * pt[2] = { nullptr, nullptr };
        if ( range >= 0 )
        {
            pt[0] = (TProfile *) get( dir[ir] + Form( "/uncertainties/uncertainties_AA_cent_%d_r03_nominal.root", cf ), Form( "hp_xj_range_%d_%d", range, it - 1 ) );
            pt[1] = (TProfile *) get( dir[ir] + Form( "/uncertainties/datastatprior_AA_cent_%d_r03_nominal%s.root", cf, it == 2 ? "" : Form( "_it%d", it ) ), Form( "hp_xj_range_%d_%d", range, it - 1 ) );
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            const double v = s > 0 ? o.xj -> GetBinContent( b ) / ( s * o.xj -> GetBinWidth( b ) ) : 0; double r2 = 0;
            for ( int k = 0; k < 2; ++k ) if ( pt[k] && pt[k] -> GetBinContent( b ) > 0 ) r2 += TMath::Power( pt[k] -> GetBinError( b ) / pt[k] -> GetBinContent( b ), 2 );
            o.xj -> SetBinContent( b, v ); o.xj -> SetBinError( b, v * std::sqrt( r2 ) );
        }
        if ( !pt[0] || !pt[1] ) std::cout << "NOTE no toy file(s) for " << label[ir] << " class " << c << ": x_J without (full) statistical bars" << std::endl;
        // refold (definition A) and the fake fraction
        std::vector< double > mr( n2, 0 ), f( n2, 0 ), mt( n2, 0 );
        for ( int r = 0; r < n2; ++r ) for ( int t = 0; t < n2; ++t ) { const double m = M -> GetBinContent( r + 1, t + 1 ); mr[r] += m; mt[t] += m; }
        for ( int t = 0; t < n2; ++t )
        {
            const double tt = T -> GetBinContent( t + 1 ); if ( !( tt > 0 ) ) continue;
            const double w = u -> GetBinContent( t + 1 ) / tt; if ( w == 0 ) continue;
            for ( int r = 0; r < n2; ++r ) f[r] += M -> GetBinContent( r + 1, t + 1 ) * w;
        }
        for ( int r = 0; r < n2; ++r ) { const double p = hr -> GetBinContent( r + 1 ) > 0 ? mr[r] / hr -> GetBinContent( r + 1 ) : 0; f[r] = p > 0 ? f[r] / p : 0; }
        for ( int w = 0; w < 3; ++w )    // windows 25-30 (number only), 30-36, 36-43.2
        {
            const int kw = k_wlo - 1 + w;
            std::vector< double > D( nbins, 0 ), E2( nbins, 0 ), S( nbins, 0 ); double Dt = 0, St = 0;
            for ( int k = 0; k < n2; ++k ) if ( lead( k ) == kw )
            {
                const double dd = hd -> GetBinContent( k + 1 ), e = hd -> GetBinError( k + 1 );
                if ( !( dd != 0 ) || !( e > 0 ) ) continue;
                D[sub( k )] += dd; E2[sub( k )] += e * e; S[sub( k )] += f[k]; Dt += dd; St += f[k];
            }
            o.rfw[w] = Dt > 0 ? St / Dt : 0;
            if ( w == 0 ) continue;
            o.rf[w - 1] = new TH1D( Form( "hrf%s_%d", tag.c_str(), w ), "", nbins, ptb.data() ); o.rf[w - 1] -> SetDirectory( 0 );
            for ( int b = 0; b < nbins; ++b ) if ( D[b] > 0 ) { o.rf[w - 1] -> SetBinContent( b + 1, S[b] / D[b] ); o.rf[w - 1] -> SetBinError( b + 1, S[b] / D[b] * std::sqrt( E2[b] ) / D[b] ); }
        }
        // prior / PYTHIA against truth leading pT; fake and miss fractions at leading 30-43.2 GeV
        o.prior = new TH1D( ( "hpr" + tag ).c_str(), "", nbins, ptb.data() ); o.prior -> SetDirectory( 0 );
        o.fake = new TH1D( ( "hfk" + tag ).c_str(), "", nbins, ptb.data() ); o.fake -> SetDirectory( 0 );
        o.miss = new TH1D( ( "hms" + tag ).c_str(), "", nbins, ptb.data() ); o.miss -> SetDirectory( 0 );
        std::vector< double > a( nbins, 0 ), b2( nbins, 0 ), ra( nbins, 0 ), rm( nbins, 0 ), ta( nbins, 0 ), tm( nbins, 0 ); double RA = 0, RM = 0, TA = 0, TM = 0;
        for ( int k = 0; k < n2; ++k )
        {
            a[lead( k )] += T -> GetBinContent( k + 1 ); b2[lead( k )] += T2 -> GetBinContent( k + 1 );
            if ( lead( k ) < k_wlo || lead( k ) >= k_whi ) continue;
            ra[sub( k )] += hr -> GetBinContent( k + 1 ); rm[sub( k )] += mr[k]; ta[sub( k )] += T -> GetBinContent( k + 1 ); tm[sub( k )] += mt[k];
            RA += hr -> GetBinContent( k + 1 ); RM += mr[k]; TA += T -> GetBinContent( k + 1 ); TM += mt[k];
        }
        for ( int b = 0; b < nbins; ++b )
        {
            if ( b2[b] > 0 && a[b] > 0 ) o.prior -> SetBinContent( b + 1, a[b] / b2[b] );
            if ( ra[b] > 0 ) o.fake -> SetBinContent( b + 1, TMath::Max( 1e-4, 1 - rm[b] / ra[b] ) );
            if ( ta[b] > 0 ) o.miss -> SetBinContent( b + 1, TMath::Max( 1e-4, 1 - tm[b] / ta[b] ) );
        }
        o.ftot = RA > 0 ? 1 - RM / RA : 0; o.mtot = TA > 0 ? 1 - TM / TA : 0;
        o.ok = true;
    }

    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
    std::ofstream txt( outdir + "/compare.txt" );
    txt << "# fiveidx_unfold_compare_v4.C (= v3 numbers): leading 30-43.2 GeV, iterations " << iter0 << " / 2 / 2 / 2. refold = refolded / measured (definition A) per reco leading window.\n";
    for ( int ir = 0; ir < nr; ++ir ) txt << "# run " << ir << " = " << label[ir] << " : " << dir[ir] << "\n";
    for ( int c = 0; c < 4; ++c ) for ( int ir = 0; ir < nr; ++ir )
    {
        const Res & o = res[ir][c]; if ( !o.ok ) continue;
        std::stringstream ss;
        ss << "class " << cl[c] << " | " << label[ir] << Form( " | <xJ> %.4f | refold 25-30 %.3f 30-36 %.3f 36-43.2 %.3f | fake fraction %.4f miss fraction %.4f", o.mean, o.rfw[0], o.rfw[1], o.rfw[2], o.ftot, o.mtot );
        ss << " | xJ:"; for ( int b = 1; b <= nbins; ++b ) if ( o.xj -> GetBinContent( b ) > 0 ) ss << Form( " [%.2f] %.3f+-%.3f", o.xj -> GetBinLowEdge( b ), o.xj -> GetBinContent( b ), o.xj -> GetBinError( b ) );
        for ( int w = 0; w < 2; ++w ) { ss << " | refold " << ( w == 0 ? "30-36" : "36-43.2" ) << " vs pT2:"; for ( int b = 1; b <= nbins; ++b ) if ( o.rf[w] -> GetBinContent( b ) > 0 ) ss << Form( " [%.1f] %.2f+-%.2f", o.rf[w] -> GetBinLowEdge( b ), o.rf[w] -> GetBinContent( b ), o.rf[w] -> GetBinError( b ) ); }
        ss << " | prior/PYTHIA vs truth pT1:"; for ( int b = 1; b <= nbins; ++b ) if ( o.prior -> GetBinContent( b ) > 0 ) ss << Form( " [%.1f] %.3g", o.prior -> GetBinLowEdge( b ), o.prior -> GetBinContent( b ) );
        ss << " | fake vs reco pT2:"; for ( int b = 1; b <= nbins; ++b ) if ( o.fake -> GetBinContent( b ) > 0 ) ss << Form( " [%.1f] %.3f", o.fake -> GetBinLowEdge( b ), o.fake -> GetBinContent( b ) );
        ss << " | miss vs truth pT2:"; for ( int b = 1; b <= nbins; ++b ) if ( o.miss -> GetBinContent( b ) > 0 ) ss << Form( " [%.1f] %.3f", o.miss -> GetBinLowEdge( b ), o.miss -> GetBinContent( b ) );
        txt << ss.str() << "\n"; std::cout << "CMP " << ss.str().substr( 0, ss.str().find( " | xJ:" ) ) << std::endl;
    }
    txt.close(); std::cout << "Wrote " << outdir << "/compare.txt" << std::endl;

    const int col[3] = { kBlack, kRed + 1, kAzure + 2 };
    const int mk[3] = { 20, 21, 25 };
    // one wide page: four pads; pick = histogram of the result; ref = dashed line at this y (none if < -900)
    auto page = [&]( const char * name, const char * xt, const char * yt, double xlo, double xhi, double ylo, double yhi, bool logx, bool logy, double ref,
                     const std::function< TH1D * ( const Res & ) > & pick, const char * line3, bool errors )
    {
        TCanvas cv( Form( "c_%s", name ), "", 1840, 560 );
        const bool is_refold = std::string( name ).rfind( "refold", 0 ) == 0;
        const double ylg = old_look ? 0.705 : 0.655;
        std::vector< TPad * > pads; std::vector< TObject * > keep;
        for ( int c = 0; c < 4; ++c )
        {
            cv.cd(); auto * p = new TPad( Form( "p%d", c ), "", 0.25 * c, 0, 0.25 * ( c + 1 ), 1 ); pads.push_back( p );
            p -> SetLeftMargin( 0.19 ); p -> SetRightMargin( 0.03 ); p -> SetBottomMargin( 0.17 ); p -> SetTopMargin( 0.05 ); p -> SetLogx( logx ); p -> SetLogy( logy ); p -> Draw(); p -> cd();
            double ytop = logy ? yhi : yhi * ( 1.0 + 0.15 * std::max( 0, nr - 2 ) );
            if ( !old_look && is_refold )
            {
                // largest point + error inside the frame, data kept in the lower 45 % of the pad (label stack and legend above)
                double m = 0;
                for ( int ir = 0; ir < nr; ++ir )
                {
                    const Res & o = res[ir][c]; if ( !o.ok ) continue;
                    TH1D * h = pick( o ); if ( !h ) continue;
                    for ( int b = 1; b <= h -> GetNbinsX(); ++b ) if ( h -> GetBinContent( b ) != 0 && h -> GetBinCenter( b ) > xlo && h -> GetBinCenter( b ) < xhi ) m = std::max( m, h -> GetBinContent( b ) + h -> GetBinError( b ) );
                }
                ytop = std::max( 2.0, m / 0.45 );
            }
            auto * fr = p -> DrawFrame( xlo, ylo, xhi, ytop ); fr -> GetXaxis() -> SetTitle( xt ); fr -> GetYaxis() -> SetTitle( yt );
            fr -> GetXaxis() -> SetTitleSize( 0.06 ); fr -> GetYaxis() -> SetTitleSize( 0.06 ); fr -> GetXaxis() -> SetLabelSize( 0.05 ); fr -> GetYaxis() -> SetLabelSize( 0.05 );
            fr -> GetXaxis() -> SetTitleOffset( 1.2 ); fr -> GetYaxis() -> SetTitleOffset( 1.5 ); fr -> GetXaxis() -> SetNdivisions( 505 ); fr -> GetXaxis() -> SetMoreLogLabels(); fr -> GetXaxis() -> SetNoExponent();
            if ( !old_look && is_refold ) { auto * lf = new TLine( ptb[sub_bin], 0, ptb[sub_bin], ytop ); lf -> SetLineStyle( 3 ); lf -> SetLineColor( kGray + 2 ); lf -> Draw(); keep.push_back( lf ); }
            if ( ref > -900 ) { auto * l = new TLine( xlo, ref, xhi, ref ); l -> SetLineStyle( 2 ); l -> SetLineColor( kGray + 2 ); l -> Draw(); keep.push_back( l ); }
            auto * lg = new TLegend( 0.22, ylg - 0.055 * nr, 0.70, ylg ); lg -> SetBorderSize( 0 ); lg -> SetFillStyle( 0 ); lg -> SetTextSize( 0.045 ); keep.push_back( lg );
            for ( int ir = 0; ir < nr; ++ir )
            {
                const Res & o = res[ir][c]; if ( !o.ok ) continue;
                TH1D * h = pick( o ); if ( !h ) continue;
                h -> SetMarkerColor( col[ir] ); h -> SetLineColor( col[ir] ); h -> SetMarkerStyle( mk[ir] ); h -> SetMarkerSize( 1.1 );
                auto * g = (TH1D *) h -> Clone( Form( "%s_draw_%s", h -> GetName(), name ) ); g -> SetDirectory( 0 ); keep.push_back( g );
                for ( int b = 1; b <= g -> GetNbinsX(); ++b ) if ( !( g -> GetBinContent( b ) != 0 ) ) { g -> SetBinContent( b, -1e9 ); g -> SetBinError( b, 0 ); } else if ( !errors ) g -> SetBinError( b, 0 );
                g -> Draw( errors ? "E1 X0 P same" : "HIST P same" ); lg -> AddEntry( g, label[ir].c_str(), "p" );
            }
            TLatex t; t.SetNDC(); t.SetTextSize( 0.052 ); t.DrawLatex( 0.22, 0.89, "#it{#bf{sPHENIX}} Internal" );
            t.SetTextSize( 0.043 ); t.DrawLatex( 0.22, 0.835, Form( any0 ? "Au+Au %s and p+p, #sqrt{s_{NN}} = 200 GeV" : "Au+Au #sqrt{s_{NN}} = 200 GeV, %s", cl[c] ) );
            if ( old_look ) { t.DrawLatex( 0.22, 0.785, "anti-k_{t} R = 0.3, |#eta^{jet}| < 0.7" ); t.DrawLatex( 0.22, 0.735, line3 ); }
            else { t.DrawLatex( 0.22, 0.785, "anti-k_{t} R = 0.3" ); t.SetTextSize( 0.036 ); t.DrawLatex( 0.22, 0.737, "z-dependent acceptance, |#eta^{jet}| < 0.8 at z = 0" ); t.SetTextSize( 0.043 ); t.DrawLatex( 0.22, 0.685, line3 ); }
            lg -> Draw(); p -> RedrawAxis();
        }
        cv.SaveAs( Form( "%s/%s.pdf", outdir.c_str(), name ) ); std::cout << "Wrote " << outdir << "/" << name << ".pdf" << std::endl;
        for ( auto * k : keep ) delete k;
        for ( auto * p : pads ) delete p;
    };
    const double x2lo = ptb[sub_bin], x2hi = 43.2, x2lo_rf = old_look ? ptb[sub_bin] : ptb[sub_bin - 1];
    page( "xj", "x_{J}", "(1/N) dN/dx_{J}", 0.2, 1.0, 0, 4.6, false, false, -999, []( const Res & o ) { return o.xj; }, "unfolded, 30 < p_{T,1} < 43.2 GeV", true );
    page( "refold_w30-36", "Reco p_{T,2} [GeV]", "Refolded / measured", x2lo_rf, 36.0, 0, 4.0, true, false, 1, []( const Res & o ) { return o.rf[0]; }, "reco 30 < p_{T,1} < 36 GeV", true );
    page( "refold_w36-43", "Reco p_{T,2} [GeV]", "Refolded / measured", x2lo_rf, x2hi, 0, 4.0, true, false, 1, []( const Res & o ) { return o.rf[1]; }, "reco 36 < p_{T,1} < 43.2 GeV", true );
    page( "prior_pythia", "Truth p_{T,1} [GeV]", "Prior / PYTHIA", 8.4, 90.0, 5e-3, 5e3, true, true, 1, []( const Res & o ) { return o.prior; }, "truth pairs of the response", false );
    page( "fake_frac", "Reco p_{T,2} [GeV]", "Fake fraction of the response", x2lo, x2hi, 0, 1.6, true, false, -999, []( const Res & o ) { return o.fake; }, "reco 30 < p_{T,1} < 43.2 GeV", false );
    page( "miss_frac", "Truth p_{T,2} [GeV]", "Miss fraction of the response", 8.4, x2hi, 0, 1.6, true, false, -999, []( const Res & o ) { return o.miss; }, "truth 30 < p_{T,1} < 43.2 GeV", false );
    return 0;
}

#endif
