// note_sys_variations.C
// Note figures of Sec. "Systematic uncertainties": fig:jessys, fig:jersys, fig:combsys, fig:priorsys (one PDF per class:
// unfolded x_J with the band of that source, lower panel variation / nominal) and fig:allsys (relative uncertainty per source
// and total against x_J). Also writes the result file the final-result and comparison macros read.
// Inputs : an unfolding run directory (e.g. output/unfolding/<run>/emf_div/one_update) with
//            unfolding_hists/unfolding_hists_AA_cent_<c>_r03_<var>.root (h_flat_unfold_pt1pt2_<iteration index>),
//            uncertainties/uncertainties_AA_cent_<c>_r03_nominal.root (response toys, hp_xj_range_<r>_<it>),
//            uncertainties/datastatprior_AA_cent_<c>_r03_nominal[_it<N>].root (data toys with the prior re-derived);
//          the binning config of that run (binning_AA.config).
// Outputs: <outdir>/h_{JES,JER,COMB,PRIOR,SYS}_xj_unfolded_AA_cent_<c>_r03_range_<r>_iter_<it>.pdf,
//          <outdir>/note_xj_result.root (h_xj_cent<c>_range<r> with statistical errors, h_sys / h_stat / h_src_<SRC> in percent),
//          <outdir>/note_sys_table.txt (yield-weighted means per source).
// Choices (frozen or policy, CLAUDE.md 2026-12-11):
//   - iteration indices per class from the string "iters" (default "2111" = 3 / 2 / 2 / 2 Bayes iterations);
//   - two-sided sources (JES, JER, combinatoric level and fit errors) enter as the mean of |up| and |down| (policy);
//     twoside = "max" reproduces xjSystematics.C (max of |up|, |down|) for comparison only;
//   - combinatoric = level (+) v22 fit error (+) v33 fit error (+) largest shape test (NR04, NR20, NSB), as xjSystematics.C;
//   - prior = |PRIOR / nominal - 1| (one-sided); its definition is an open decision (B), the figure says so in the README;
//   - the inclusive selection is not in the total (INCL_SYS=0); no INCLUSIVE variation is read.
// x_J is projected from the unfolded (pT,1, pT,2) histogram as in xjSystematics.C (histo_opps::project_xj) and
// normalized to (1/N) dN/dx_J over all x_J bins.
//   root -l -b -q 'note_sys_variations.C+("<run dir>","<run dir config>/binning_AA.config","out")'
#ifndef _NOTE_SYS_VARIATIONS_C_
#define _NOTE_SYS_VARIATIONS_C_

#include <sPhenixStyle.C>

#include "read_binning.h"
#include "histo_opps.h"

#include <TBox.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TSystem.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>
#include <vector>

int note_sys_variations( const std::string & rundir = "archive/output/unfolding/candidate13_v002/emf_div/one_update",
                         const std::string & config = "archive/configs/unfolding_candidate13/emf_div/binning_AA.config",
                         const std::string & outdir = "plots/systematics",
                         const std::string & iters = "2111",
                         const std::string & twoside = "mean",
                         const int range = 1,
                         const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gStyle -> SetErrorX( 0 );
    if ( gSystem -> AccessPathName( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_0_r03_nominal.root", rundir.c_str() ) ) )
    {
        std::cout << "note_sys_variations - no nominal unfolding in " << rundir << std::endl;
        return 1;
    }
    if ( iters.size() < 4 )
    {
        std::cout << "note_sys_variations - iters needs four digits (iteration index per class)" << std::endl;
        return 1;
    }
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    read_binning rb( config );
    const int nbins = rb.get_nbins();
    float fpt[64], fxj[64];
    rb.get_pt_bins( fpt );
    rb.get_xj_bins( fxj );
    std::vector< double > ptb( nbins + 1 ), xjb( nbins + 1 );
    for ( int i = 0; i <= nbins; ++i )
    {
        ptb[i] = fpt[i];
        xjb[i] = fxj[i];
    }
    const int sub_bin = rb.get_measure_subleading_bin();
    const int l0 = rb.get_measure_region( range );
    const int l1 = rb.get_measure_region( range + 1 );
    const bool use_max = ( twoside == "max" );

    const int k_ncent = 4;
    const int k_ce[k_ncent + 1] = { 0, 10, 30, 50, 90 };
    int itc[k_ncent];
    for ( int c = 0; c < k_ncent; ++c )
    {
        itc[c] = iters[c] - '0';
    }
    const double k_xmin = 0.281;

    int id = 0;
    auto get_xj = [&]( const std::string & var, int c ) -> TH1D *
    {
        auto * f = TFile::Open( Form( "%s/unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", rundir.c_str(), c, var.c_str() ) );
        if ( !f || f -> IsZombie() )
        {
            return nullptr;
        }
        auto * hf = dynamic_cast< TH1D * >( f -> Get( Form( "h_flat_unfold_pt1pt2_%d", itc[c] ) ) );
        if ( !hf )
        {
            f -> Close();
            return nullptr;
        }
        ++id;
        auto * h2 = new TH2D( Form( "h2_%d", id ), "", nbins, ptb.data(), nbins, ptb.data() );
        h2 -> SetDirectory( nullptr );
        for ( int ib = 0; ib < nbins * nbins; ++ib )
        {
            h2 -> SetBinContent( h2 -> GetBin( ib / nbins + 1, ib % nbins + 1 ), hf -> GetBinContent( ib + 1 ) );
        }
        auto * hx = new TH1D( Form( "hx_%s_%d_%d", var.c_str(), c, id ), "", nbins, xjb.data() );
        hx -> SetDirectory( nullptr );
        histo_opps::project_xj( h2, hx, nbins, l0, l1, sub_bin, nbins - 2 );
        f -> Close();
        delete h2;
        double s = 0;
        for ( int b = 1; b <= nbins; ++b )
        {
            s += hx -> GetBinContent( b );
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            hx -> SetBinContent( b, s > 0 ? hx -> GetBinContent( b ) / ( s * hx -> GetBinWidth( b ) ) : 0 );
            hx -> SetBinError( b, 0 );
        }
        return hx;
    };

    // relative statistical uncertainty: response toys (+) data toys with the prior re-derived (as xjSystematics.C)
    bool warned_stat[k_ncent] = { false, false, false, false };
    auto rel_stat = [&]( int c, int b ) -> double
    {
        double v2 = 0;
        const std::string fn[2] = {
            Form( "%s/uncertainties/uncertainties_AA_cent_%d_r03_nominal.root", rundir.c_str(), c ),
            Form( "%s/uncertainties/datastatprior_AA_cent_%d_r03_nominal%s.root", rundir.c_str(), c,
                  itc[c] == 1 ? "" : Form( "_it%d", itc[c] + 1 ) ) };
        for ( int k = 0; k < 2; ++k )
        {
            auto * f = TFile::Open( fn[k].c_str() );
            auto * p = ( f && !f -> IsZombie() ) ? dynamic_cast< TProfile * >( f -> Get( Form( "hp_xj_range_%d_%d", range, itc[c] ) ) ) : nullptr;
            if ( !p )
            {
                if ( !warned_stat[c] )
                {
                    std::cout << "note_sys_variations - WARNING class " << c << ": no hp_xj_range_" << range << "_" << itc[c] << " in "
                              << fn[k] << "; statistical uncertainty incomplete" << std::endl;
                    warned_stat[c] = true;
                }
            }
            else if ( p -> GetBinContent( b ) > 0 )
            {
                v2 += std::pow( p -> GetBinError( b ) / p -> GetBinContent( b ), 2 );
            }
            if ( f )
            {
                f -> Close();
            }
        }
        return std::sqrt( v2 );
    };

    auto draw_labels = [&]( double x, double y, int c, const char * extra )
    {
        TLatex l;
        l.SetNDC();
        l.SetTextFont( 42 );
        l.SetTextSize( 0.050 );
        l.DrawLatex( x, y, Form( "#it{#bf{sPHENIX}} %s", status.c_str() ) );
        l.SetTextSize( 0.040 );
        l.DrawLatex( x, y - 0.055, Form( "Au+Au #sqrt{s_{NN}} = 200 GeV, %d#minus%d%%", k_ce[c], k_ce[c + 1] ) );
        l.DrawLatex( x, y - 0.105, "anti-#it{k}_{t} #it{R} = 0.3, unfolded" );
        l.DrawLatex( x, y - 0.155, Form( "%.1f < #it{p}_{T,1} < %.1f GeV, #it{p}_{T,2} > %.1f GeV", ptb[l0], ptb[l1], ptb[sub_bin] ) );
        if ( extra && extra[0] )
        {
            l.DrawLatex( x, y - 0.205, extra );
        }
    };

    struct source
    {
        std::string name;                       // file tag
        std::string title;                      // legend
        std::vector< std::string > up, down;    // paired variations (mean or max of |up|, |down| per pair, quadrature over pairs)
        std::vector< std::string > alt;         // one-sided alternatives: largest |alt / nominal - 1|
        std::vector< std::string > alt_title;
        std::vector< std::string > pair_title;
    };
    const std::vector< source > k_src = {
        { "JES", "JES #pm2.6%", { "posJES" }, { "negJES" }, {}, {}, { "JES" } },
        { "JER", "JER", { "posJER" }, { "negJER" }, {}, {}, { "JER" } },
        { "COMB", "Combinatoric", { "COMBLVLUp", "COMBFIT2Up", "COMBFIT3Up" }, { "COMBLVLDown", "COMBFIT2Dn", "COMBFIT3Dn" },
          { "COMBNR04", "COMBNR20", "COMBNSB" }, { "fit range 0.4#minus2.5", "fit range 0#minus2.0", "sideband shape" },
          { "level #pm1#sigma", "#it{v}_{2,2} #pm1#sigma", "#it{v}_{3,3} #pm1#sigma" } },
        { "PRIOR", "Prior", {}, {}, { "PRIOR" }, { "prior variation" }, {} } };
    const int k_src_col[4] = { kAzure + 2, kViolet - 1, kGreen + 3, kOrange + 7 };
    const int k_line_col[6] = { kAzure + 2, kRed + 1, kGreen + 3, kViolet - 1, kOrange + 7, kGray + 2 };

    auto * fout = TFile::Open( Form( "%s/note_xj_result.root", outdir.c_str() ), "RECREATE" );
    FILE * txt = fopen( Form( "%s/note_sys_table.txt", outdir.c_str() ), "w" );
    fprintf( txt, "Yield-weighted mean relative uncertainties (percent), x_J > %.2f, leading %.1f-%.1f GeV, iteration indices %s, two-sided = %s\n",
             k_xmin, ptb[l0], ptb[l1], iters.c_str(), twoside.c_str() );
    fprintf( txt, "class      stat   JES   JER  COMB PRIOR  total\n" );

    for ( int c = 0; c < k_ncent; ++c )
    {
        auto * hn = get_xj( "nominal", c );
        if ( !hn )
        {
            std::cout << "note_sys_variations - class " << c << ": no nominal" << std::endl;
            continue;
        }
        for ( int b = 1; b <= nbins; ++b )
        {
            hn -> SetBinError( b, hn -> GetBinContent( b ) * rel_stat( c, b ) );
        }
        auto * h_stat = new TH1D( Form( "h_stat_cent%d_range%d", c, range ), "", nbins, xjb.data() );
        auto * h_tot = new TH1D( Form( "h_sys_cent%d_range%d", c, range ), "", nbins, xjb.data() );
        for ( int b = 1; b <= nbins; ++b )
        {
            h_stat -> SetBinContent( b, hn -> GetBinContent( b ) > 0 ? 100 * hn -> GetBinError( b ) / hn -> GetBinContent( b ) : 0 );
        }
        std::vector< TH1D * > h_rel;
        double ymax = 0;
        for ( int b = 1; b <= nbins; ++b )
        {
            if ( hn -> GetBinCenter( b ) > k_xmin )
            {
                ymax = std::max( ymax, hn -> GetBinContent( b ) + hn -> GetBinError( b ) );
            }
        }

        for ( size_t s = 0; s < k_src.size(); ++s )
        {
            const auto & src = k_src[s];
            auto * hr = new TH1D( Form( "h_src_%s_cent%d_range%d", src.name.c_str(), c, range ), "", nbins, xjb.data() );
            std::vector< TH1D * > ratios;
            std::vector< std::string > rtitle;
            std::vector< int > rstyle;
            bool any = false;
            for ( size_t p = 0; p < src.up.size(); ++p )
            {
                auto * hu = get_xj( src.up[p], c );
                auto * hd = get_xj( src.down[p], c );
                if ( !hu || !hd )
                {
                    std::cout << "note_sys_variations - class " << c << ": missing " << src.up[p] << " / " << src.down[p] << std::endl;
                    continue;
                }
                any = true;
                for ( int b = 1; b <= nbins; ++b )
                {
                    const double n = hn -> GetBinContent( b );
                    if ( !( n > 0 ) )
                    {
                        continue;
                    }
                    const double du = std::fabs( hu -> GetBinContent( b ) / n - 1 );
                    const double dd = std::fabs( hd -> GetBinContent( b ) / n - 1 );
                    const double d = use_max ? std::max( du, dd ) : 0.5 * ( du + dd );
                    hr -> SetBinContent( b, std::sqrt( std::pow( hr -> GetBinContent( b ), 2 ) + std::pow( 100 * d, 2 ) ) );
                }
                for ( auto * hv : { hu, hd } )
                {
                    auto * rr = static_cast< TH1D * >( hv -> Clone( Form( "%s_ratio", hv -> GetName() ) ) );
                    rr -> Divide( hn );
                    for ( int b = 1; b <= nbins; ++b )
                    {
                        rr -> SetBinError( b, 0 );
                    }
                    ratios.push_back( rr );
                    rtitle.push_back( hv == hu ? src.pair_title[p] + " up" : src.pair_title[p] + " down" );
                    rstyle.push_back( hv == hu ? 1 : 2 );
                }
            }
            std::vector< double > alt_max( nbins + 1, 0 );
            for ( size_t a = 0; a < src.alt.size(); ++a )
            {
                auto * ha = get_xj( src.alt[a], c );
                if ( !ha )
                {
                    std::cout << "note_sys_variations - class " << c << ": missing " << src.alt[a] << std::endl;
                    continue;
                }
                any = true;
                for ( int b = 1; b <= nbins; ++b )
                {
                    const double n = hn -> GetBinContent( b );
                    if ( n > 0 )
                    {
                        alt_max[b] = std::max( alt_max[b], std::fabs( ha -> GetBinContent( b ) / n - 1 ) );
                    }
                }
                auto * rr = static_cast< TH1D * >( ha -> Clone( Form( "%s_ratio", ha -> GetName() ) ) );
                rr -> Divide( hn );
                for ( int b = 1; b <= nbins; ++b )
                {
                    rr -> SetBinError( b, 0 );
                }
                ratios.push_back( rr );
                rtitle.push_back( src.alt_title[a] );
                rstyle.push_back( 3 );
            }
            for ( int b = 1; b <= nbins; ++b )
            {
                hr -> SetBinContent( b, std::sqrt( std::pow( hr -> GetBinContent( b ), 2 ) + std::pow( 100 * alt_max[b], 2 ) ) );
            }
            h_rel.push_back( hr );
            if ( !any )
            {
                continue;
            }

            // figure: x_J with the band of this source, lower panel variation / nominal
            auto * cv = new TCanvas( Form( "c_%s_%d", src.name.c_str(), c ), "", 500, 700 );
            auto * p1 = new TPad( Form( "p1_%s_%d", src.name.c_str(), c ), "", 0, 0.30, 1, 1 );
            auto * p2 = new TPad( Form( "p2_%s_%d", src.name.c_str(), c ), "", 0, 0, 1, 0.30 );
            p1 -> SetBottomMargin( 0.02 );
            p1 -> SetTopMargin( 0.05 );
            p2 -> SetTopMargin( 0.03 );
            p2 -> SetBottomMargin( 0.35 );
            p1 -> Draw();
            p2 -> Draw();
            p1 -> cd();
            auto * fr = p1 -> DrawFrame( k_xmin, 0, 1.0, ymax * 2.45 );
            fr -> GetXaxis() -> SetLabelSize( 0 );
            fr -> GetYaxis() -> SetTitle( "1/#it{N}_{pair} d#it{N}_{pair}/d#it{x}_{J}" );
            fr -> GetYaxis() -> SetTitleOffset( 1.3 );
            fr -> GetXaxis() -> SetNdivisions( 505 );
            for ( int b = 1; b <= nbins; ++b )
            {
                const double x0 = hn -> GetXaxis() -> GetBinLowEdge( b ), x1 = hn -> GetXaxis() -> GetBinUpEdge( b );
                const double v = hn -> GetBinContent( b ), d = v * hr -> GetBinContent( b ) / 100;
                if ( x0 < k_xmin - 1e-3 || !( v > 0 ) )
                {
                    continue;
                }
                auto * bx = new TBox( x0, v - d, x1, v + d );
                bx -> SetFillColorAlpha( k_src_col[s], 0.35 );
                bx -> SetLineWidth( 0 );
                bx -> Draw();
            }
            hn -> SetMarkerStyle( 20 );
            hn -> SetMarkerColor( kBlack );
            hn -> SetLineColor( kBlack );
            hn -> Draw( "PE same" );
            draw_labels( 0.19, 0.88, c, "" );
            const int nrow = 1 + ( static_cast< int >( 2 * src.up.size() + src.alt.size() ) + 1 ) / 2;
            auto * leg = new TLegend( 0.19, 0.69 - 0.045 * nrow, 0.93, 0.69 );
            leg -> SetBorderSize( 0 );
            leg -> SetFillStyle( 0 );
            leg -> SetTextSize( 0.034 );
            leg -> SetNColumns( 2 );
            leg -> AddEntry( hn, "nominal (stat.)", "pe" );
            auto * hb = new TH1D( Form( "hb_%s_%d", src.name.c_str(), c ), "", 1, 0, 1 );
            hb -> SetFillColorAlpha( k_src_col[s], 0.35 );
            hb -> SetLineWidth( 0 );
            leg -> AddEntry( hb, Form( "%s uncertainty", src.title.c_str() ), "f" );
            p1 -> RedrawAxis();

            p2 -> cd();
            double rlo = 1, rhi = 1;
            for ( auto * rr : ratios )
            {
                for ( int b = 1; b <= nbins; ++b )
                {
                    if ( rr -> GetBinCenter( b ) > k_xmin && hn -> GetBinContent( b ) > 0 )
                    {
                        rlo = std::min( rlo, rr -> GetBinContent( b ) );
                        rhi = std::max( rhi, rr -> GetBinContent( b ) );
                    }
                }
            }
            const double span = std::max( 0.05, std::max( rhi - 1, 1 - rlo ) * 1.3 );
            auto * f2 = p2 -> DrawFrame( k_xmin, 1 - span, 1.0, 1 + span );
            f2 -> GetXaxis() -> SetTitle( "#it{x}_{J}" );
            f2 -> GetYaxis() -> SetTitle( "var. / nom." );
            for ( auto * ax : { f2 -> GetXaxis(), f2 -> GetYaxis() } )
            {
                ax -> SetLabelSize( 0.10 );
                ax -> SetTitleSize( 0.11 );
                ax -> SetNdivisions( 505 );
            }
            f2 -> GetYaxis() -> SetTitleOffset( 0.6 );
            f2 -> GetXaxis() -> SetTitleOffset( 1.2 );
            auto * l1 = new TLine( k_xmin, 1, 1.0, 1 );
            l1 -> SetLineStyle( 2 );
            l1 -> SetLineColor( kGray + 2 );
            l1 -> Draw();
            for ( size_t k = 0; k < ratios.size(); ++k )
            {
                auto * rr = ratios[k];
                const size_t npair = 2 * src.up.size();
                const size_t icol = k < npair ? k / 2 : src.up.size() + ( k - npair );
                rr -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
                rr -> SetLineColor( k_line_col[icol % 6] );
                rr -> SetLineStyle( rstyle[k] );
                rr -> SetLineWidth( 2 );
                rr -> Draw( "HIST same" );
                leg -> AddEntry( rr, rtitle[k].c_str(), "l" );
            }
            p1 -> cd();
            leg -> Draw();
            p2 -> RedrawAxis();
            const std::string fn = Form( "%s/h_%s_xj_unfolded_AA_cent_%d_r03_range_%d_iter_%d.pdf", outdir.c_str(), src.name.c_str(), c, range, itc[c] );
            cv -> SaveAs( fn.c_str() );
            std::cout << "Wrote " << fn << std::endl;
        }

        // total and the breakdown figure
        for ( int b = 1; b <= nbins; ++b )
        {
            double v2 = 0;
            for ( auto * hr : h_rel )
            {
                v2 += std::pow( hr -> GetBinContent( b ), 2 );
            }
            h_tot -> SetBinContent( b, std::sqrt( v2 ) );
        }
        auto * cv = new TCanvas( Form( "c_sys_%d", c ), "", 500, 500 );
        double smax = 0;
        for ( int b = 1; b <= nbins; ++b )
        {
            if ( hn -> GetBinCenter( b ) > k_xmin && hn -> GetBinContent( b ) > 0 )
            {
                smax = std::max( smax, std::max( h_tot -> GetBinContent( b ), h_stat -> GetBinContent( b ) ) );
            }
        }
        const bool logy = smax > 60;
        if ( logy )
        {
            cv -> SetLogy();
        }
        auto * fr = cv -> DrawFrame( k_xmin, logy ? 0.1 : 0, 1.0, logy ? smax * 1000 : smax * 2.4 );
        fr -> GetXaxis() -> SetTitle( "#it{x}_{J}" );
        fr -> GetYaxis() -> SetTitle( "Relative uncertainty [%]" );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        auto mask = [&]( TH1D * h )
        {
            auto * hm = static_cast< TH1D * >( h -> Clone( Form( "%s_m", h -> GetName() ) ) );
            for ( int b = 1; b <= nbins; ++b )
            {
                if ( !( hn -> GetBinContent( b ) > 0 ) || hn -> GetBinCenter( b ) < k_xmin )
                {
                    hm -> SetBinContent( b, 0 );
                }
                hm -> SetBinError( b, 0 );
            }
            hm -> GetXaxis() -> SetRangeUser( k_xmin, 1.0 );
            return hm;
        };
        auto * hsm = mask( h_stat );
        hsm -> SetFillColorAlpha( kGray, 0.6 );
        hsm -> SetLineWidth( 0 );
        hsm -> Draw( "HIST same" );
        auto * leg = new TLegend( 0.19, 0.49, 0.80, 0.66 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.034 );
        leg -> SetNColumns( 2 );
        leg -> AddEntry( hsm, "statistical", "f" );
        for ( size_t s = 0; s < h_rel.size(); ++s )
        {
            auto * hm = mask( h_rel[s] );
            hm -> SetLineColor( k_src_col[s] );
            hm -> SetLineWidth( 2 );
            hm -> Draw( "HIST same" );
            leg -> AddEntry( hm, k_src[s].title.c_str(), "l" );
        }
        auto * htm = mask( h_tot );
        htm -> SetLineColor( kBlack );
        htm -> SetLineWidth( 3 );
        htm -> Draw( "HIST same" );
        leg -> AddEntry( htm, "total systematic", "l" );
        leg -> Draw();
        draw_labels( 0.19, 0.88, c, Form( "%d iterations, two-sided: %s", itc[c] + 1, use_max ? "max" : "mean" ) );
        cv -> RedrawAxis();
        const std::string fn = Form( "%s/h_SYS_xj_unfolded_AA_cent_%d_r03_range_%d_iter_%d.pdf", outdir.c_str(), c, range, itc[c] );
        cv -> SaveAs( fn.c_str() );
        std::cout << "Wrote " << fn << std::endl;

        // table: yield-weighted means
        double sw = 0, sst = 0, stt = 0;
        std::vector< double > ss( h_rel.size(), 0 );
        for ( int b = 1; b <= nbins; ++b )
        {
            if ( hn -> GetBinCenter( b ) < k_xmin )
            {
                continue;
            }
            const double w = hn -> GetBinContent( b ) * hn -> GetBinWidth( b );
            sw += w;
            sst += w * h_stat -> GetBinContent( b );
            stt += w * h_tot -> GetBinContent( b );
            for ( size_t s = 0; s < h_rel.size(); ++s )
            {
                ss[s] += w * h_rel[s] -> GetBinContent( b );
            }
        }
        fprintf( txt, "%2d-%2d %%  %5.1f", k_ce[c], k_ce[c + 1], sw > 0 ? sst / sw : 0 );
        for ( double v : ss )
        {
            fprintf( txt, " %5.1f", sw > 0 ? v / sw : 0 );
        }
        fprintf( txt, "  %5.1f\n", sw > 0 ? stt / sw : 0 );

        fout -> cd();
        hn -> Write( Form( "h_xj_cent%d_range%d", c, range ) );
        h_tot -> Write();
        h_stat -> Write();
        for ( auto * hr : h_rel )
        {
            hr -> Write();
        }
    }
    fclose( txt );
    fout -> Close();
    std::cout << "Wrote " << outdir << "/note_xj_result.root and note_sys_table.txt" << std::endl;
    return 0;
}

#endif
