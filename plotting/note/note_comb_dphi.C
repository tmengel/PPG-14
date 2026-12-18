// note_comb_dphi.C
// Note figures of the combinatoric subtraction in data (Sec. "Combinatoric background" and its appendix):
//   mode "modulation": fig:comb_result. Per class, the pair delta-phi summed over pT,1 >= 25 GeV and pT,2 >= 8.4 GeV:
//                      exclusive pairs (black), |delta eta| > 0.8 pairs scaled to the exclusive sideband (blue), the nominal
//                      background (orange) and the COMBFIT2/3 Up/Dn and COMBLVL Up/Down variations (dark red, dashed);
//                      tan band = level (sideband) region, green band = signal window.
//   mode "fits"      : fig:cpt1_25-30_data_comb and fig:cpt1_25-30_cent10-30_data_comb. One panel per pT,2 bin for one
//                      leading bin: exclusive delta-phi, nominal background, and exclusive minus background.
//   mode "all"       : both.
// Inputs : <histdir>/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root of makeUnfoldingHists.C (run directory
//          unfolding_hists/; h_dphi_exclusive_<i>_<j>, h_dphi_eta_inclusive_<i>_<j>), the unfolding configs <confdir>/binning_AA.config
//          and binning_<VAR>_AA.config (flow trends, level, constrained-fit keys), and <combdir> = COMB_DIR of the run (dphi_constrained/
//          files named by COMB_EXTERNAL). emf_div configs and run directories only; never emf_mul.
// Outputs: <outdir>/dphi_COMB_modulation_AA_cent_<c>_r03.pdf (modulation),
//          <outdir>/fit_result_cent_<lo>-<hi>_pt1_<a>-<b>_pt2_<x>-<y>.pdf (fits)
// The preload file stores no fit functions, so the background is rebuilt here exactly as makeUnfoldingHists.C does it:
// shape 1 + 2 v22 cos 2x + 2 v33 cos 3x with v22, v33 from FLOW_A2_TREND / FLOW_A3_TREND at the centre of the pT,2 bin (shifted by the
// trend error for FLOW_ERR_SHIFT), level = exclusive sideband 0.8-2.5 (FLOW_NORM_MODE 1, FLOW_LEVEL_SHIFT), and in the leading bins
// COMB_EXTERNAL_LEAD_LO..HI of classes <= COMB_EXTERNAL_MAXCLASS the window yield of the constrained fit (h_bkg_con).
// The macro prints the rebuilt window background next to h_bkg_con as a check.
//   root -l -b -q 'note_comb_dphi.C+("<run>/unfolding_hists","<configs>/emf_div","<COMB_DIR>","out","all")'
#ifndef _NOTE_COMB_DPHI_C_
#define _NOTE_COMB_DPHI_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TEnv.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

int note_comb_dphi( const std::string & histdir = "unfolding_hists",
                    const std::string & confdir = "archive/configs/unfolding_candidate13/emf_div",
                    const std::string & combdir = "archive/output/combinatoric/candidate_v001/emf_div",
                    const std::string & outdir = "plots/combsub",
                    const std::string & mode = "all",
                    const int fit_lead_bin = 7,
                    const std::string & fit_classes = "01",
                    const std::string & status = "Internal" )
{
    SetsPhenixStyle();
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

    const int k_ncent = 4;
    const char * k_cent_label[k_ncent] = { "0#minus10%", "10#minus30%", "30#minus50%", "50#minus90%" };
    const int k_cent_edge[k_ncent + 1] = { 0, 10, 30, 50, 90 };
    const double k_pi = TMath::Pi();
    const double k_side_lo = 0.8, k_side_hi = 2.5;   // level region of makeUnfoldingHists.C (read_binning.h)
    const std::vector< std::string > k_vars = { "COMBFIT2Up", "COMBFIT2Dn", "COMBFIT3Up", "COMBFIT3Dn", "COMBLVLUp", "COMBLVLDown" };

    // configuration of one variation (binning_AA.config = nominal)
    struct Conf
    {
        bool ok { false };
        int nb { 15 };
        double ptmin { 7 }, alpha { 1.19951 }, dcut { 7 * TMath::Pi() / 8 }, low_fit { 0 }, high_fit { 2.5 };
        double err_shift { 0 }, lvl_shift { 0 };
        int err_which { 0 }, maxclass { -1 }, lead_lo { 99 }, lead_hi { -1 };
        double a2[k_ncent][2] {}, a3[k_ncent][2] {}, c2[k_ncent][3] {}, c3[k_ncent][3] {};
        bool a2_on[k_ncent] {}, a3_on[k_ncent] {};
        std::string ext;
    };
    auto read_conf = [&]( const std::string & name ) -> Conf
    {
        Conf c;
        const std::string path = confdir + "/" + name;
        if ( gSystem -> AccessPathName( path.c_str() ) )
        {
            std::cout << "note_comb_dphi - missing config " << path << std::endl;
            return c;
        }
        TEnv e( path.c_str() );
        c.ok = true;
        c.nb = e.GetValue( "nbins", 15 );
        c.ptmin = e.GetValue( "minimum", 7.0 );
        c.alpha = e.GetValue( "alpha", 1.19951 );
        c.dcut = e.GetValue( "dphi_top", 1.0 ) * k_pi / e.GetValue( "dphi_bottom", 2.0 );
        c.low_fit = e.GetValue( "FLOW_FIT_LOW", 0.0 );
        c.high_fit = e.GetValue( "FLOW_FIT_HIGH", 2.5 );
        c.err_shift = e.GetValue( "FLOW_ERR_SHIFT", 0.0 );
        c.err_which = e.GetValue( "FLOW_ERR_WHICH", 0 );
        c.lvl_shift = e.GetValue( "FLOW_LEVEL_SHIFT", 0.0 );
        for ( int k = 0; k < k_ncent; ++k )
        {
            const std::string t2 = e.GetValue( Form( "FLOW_A2_TREND_C%d", k ), "" ), t3 = e.GetValue( Form( "FLOW_A3_TREND_C%d", k ), "" );
            c.a2_on[k] = !t2.empty() && sscanf( t2.c_str(), "%lf:%lf", &c.a2[k][0], &c.a2[k][1] ) == 2;
            c.a3_on[k] = !t3.empty() && sscanf( t3.c_str(), "%lf:%lf", &c.a3[k][0], &c.a3[k][1] ) == 2;
            const std::string v2 = e.GetValue( Form( "FLOW_A2_TREND_COV_C%d", k ), "" ), v3 = e.GetValue( Form( "FLOW_A3_TREND_COV_C%d", k ), "" );
            if ( !v2.empty() ) sscanf( v2.c_str(), "%lf:%lf:%lf", &c.c2[k][0], &c.c2[k][1], &c.c2[k][2] );
            if ( !v3.empty() ) sscanf( v3.c_str(), "%lf:%lf:%lf", &c.c3[k][0], &c.c3[k][1], &c.c3[k][2] );
        }
        c.ext = e.GetValue( "COMB_EXTERNAL", "" );
        if ( !c.ext.empty() )
        {
            const std::string key = "$(COMB_DIR)";
            const auto pos = c.ext.find( key );
            if ( pos != std::string::npos ) c.ext.replace( pos, key.size(), combdir );
            c.maxclass = e.GetValue( "COMB_EXTERNAL_MAXCLASS", 3 );
            c.lead_lo = e.GetValue( "COMB_EXTERNAL_LEAD_LO", 8 );
            c.lead_hi = e.GetValue( "COMB_EXTERNAL_LEAD_HI", 9 );
        }
        return c;
    };

    const Conf nom = read_conf( "binning_AA.config" );
    if ( !nom.ok )
    {
        return 1;
    }
    std::vector< Conf > var_conf;
    for ( const auto & v : k_vars ) var_conf.push_back( read_conf( "binning_" + v + "_AA.config" ) );
    std::vector< double > ptb( nom.nb + 1 );
    for ( int i = 0; i <= nom.nb; ++i ) ptb[i] = nom.ptmin * std::pow( nom.alpha, i );

    // constrained-fit window yields, per config and class (exclusive family)
    auto get_con = [&]( const Conf & cf, int c, const char * fam, TH2D *& h_con, TH2D *& h_win )
    {
        h_con = nullptr;
        h_win = nullptr;
        if ( cf.ext.empty() || c > cf.maxclass ) return;
        auto * fe = TFile::Open( Form( cf.ext.c_str(), fam, c ) );
        if ( !fe || fe -> IsZombie() )
        {
            std::cout << "note_comb_dphi - missing constrained fit " << Form( cf.ext.c_str(), fam, c ) << std::endl;
            return;
        }
        h_con = dynamic_cast< TH2D * >( fe -> Get( "h_bkg_con" ) );
        h_win = dynamic_cast< TH2D * >( fe -> Get( "h_nwin" ) );
        if ( h_con ) h_con -> SetDirectory( nullptr );
        if ( h_win ) h_win -> SetDirectory( nullptr );
        fe -> Close();
    };

    // shape integral of 1 + 2 v2 cos 2x + 2 v3 cos 3x over [a, b]
    auto shape_int = []( double v2, double v3, double a, double b )
    {
        return ( b - a ) + v2 * ( std::sin( 2 * b ) - std::sin( 2 * a ) ) + 2.0 / 3.0 * v3 * ( std::sin( 3 * b ) - std::sin( 3 * a ) );
    };

    // background of one (leading, sub-leading) bin as a histogram on the delta-phi binning of h; returns false if not computable
    struct Bkg
    {
        double v2 { 0 }, v3 { 0 }, win { 0 }, con { -1 };
    };
    auto make_bkg = [&]( const Conf & cf, int c, int i, int j, TH1D * h, TH1D * g, TH2D * h_con, TH2D * h_win, TH1D * out, Bkg & res ) -> bool
    {
        out -> Reset();
        const int b_lo = g -> FindBin( cf.low_fit ), b_hi = g -> FindBin( cf.high_fit );
        const double ncounts = g -> Integral( b_lo, b_hi );
        const double ptc = 0.5 * ( ptb[j] + ptb[j + 1] );
        double v2 = 0, v3 = 0, e2 = 0, e3 = 0;
        if ( ncounts >= b_hi - b_lo )
        {
            if ( cf.a2_on[c] ) v2 = std::min( 0.5, std::max( 0.0, cf.a2[c][0] + cf.a2[c][1] * ptc ) );
            if ( cf.a3_on[c] ) v3 = std::min( 0.5, std::max( 0.0, cf.a3[c][0] + cf.a3[c][1] * ptc ) );
            if ( !cf.a2_on[c] || !cf.a3_on[c] )
            {
                std::cout << "note_comb_dphi - no FLOW_A2/A3_TREND for class " << c << ": free harmonics are not rebuilt, set to 0" << std::endl;
            }
        }
        e2 = std::sqrt( std::max( 0.0, cf.c2[c][0] + 2 * ptc * cf.c2[c][1] + ptc * ptc * cf.c2[c][2] ) );
        e3 = std::sqrt( std::max( 0.0, cf.c3[c][0] + 2 * ptc * cf.c3[c][1] + ptc * ptc * cf.c3[c][2] ) );
        if ( std::fabs( cf.err_shift ) > 1e-6 )
        {
            const double v2n = v2, v3n = v3;
            if ( cf.err_which != 3 ) v2 = std::min( 0.5, std::max( 0.0, v2n + cf.err_shift * e2 ) );
            if ( cf.err_which == 0 ) v3 = std::min( 0.5, std::max( 0.0, v3n - cf.err_shift * e3 ) );
            if ( cf.err_which == 3 ) v3 = std::min( 0.5, std::max( 0.0, v3n + cf.err_shift * e3 ) );
        }
        const int s0 = h -> FindBin( k_side_lo ), s1 = h -> FindBin( k_side_hi );
        const double side_sum = h -> Integral( s0, s1 ), side_mean = side_sum / ( s1 - s0 + 1 );
        const double shape_side = shape_int( v2, v3, k_side_lo, k_side_hi ) / ( k_side_hi - k_side_lo );
        if ( !( shape_side > 0 ) ) return false;
        double level = side_mean / shape_side;
        if ( std::fabs( cf.lvl_shift ) > 1e-6 && side_sum > 0 ) level *= 1.0 + cf.lvl_shift / std::sqrt( side_sum );
        const double nwin_bins = ( k_pi - cf.dcut ) / ( k_pi / 32. );
        double win = nwin_bins * level * shape_int( v2, v3, cf.dcut, k_pi ) / ( k_pi - cf.dcut );
        const double window = h -> Integral( h -> FindBin( cf.dcut ), h -> GetNbinsX() + 1 );
        res.con = -1;
        if ( h_con && h_win && i >= cf.lead_lo && i <= cf.lead_hi )
        {
            const double w = h_win -> GetBinContent( i + 1, j + 1 ), b = h_con -> GetBinContent( i + 1, j + 1 );
            if ( w > 0 && b == b && std::fabs( w - window ) <= 0.5 && win > 0 )
            {
                level *= b / win;
                res.con = b;
                win = b;
            }
        }
        const double bw = h -> GetBinWidth( 1 );
        for ( int k = 1; k <= out -> GetNbinsX(); ++k )
        {
            const double a = out -> GetBinLowEdge( k ), b = a + out -> GetBinWidth( k );
            out -> SetBinContent( k, level * shape_int( v2, v3, a, b ) / bw );
        }
        res.v2 = v2;
        res.v3 = v3;
        res.win = win;
        return true;
    };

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
    auto draw_bands = [&]( double y0, double y1, double dcut )
    {
        auto * b_side = new TBox( k_side_lo, y0, k_side_hi, y1 );
        b_side -> SetFillColorAlpha( kOrange - 9, 0.35 );
        b_side -> Draw();
        auto * b_sig = new TBox( dcut, y0, k_pi, y1 );
        b_sig -> SetFillColorAlpha( kGreen - 9, 0.35 );
        b_sig -> Draw();
    };

    const bool do_mod = ( mode == "all" || mode == "modulation" );
    const bool do_fit = ( mode == "all" || mode == "fits" );
    int n_written = 0;

    for ( int c = 0; c < k_ncent; ++c )
    {
        const bool fit_this = do_fit && fit_classes.find( std::to_string( c ) ) != std::string::npos;
        if ( !do_mod && !fit_this ) continue;
        const std::string infile = histdir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c );
        auto * f = TFile::Open( infile.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_comb_dphi - cannot open " << infile << std::endl;
            return 1;
        }
        TH2D * h_con = nullptr, * h_win = nullptr;
        get_con( nom, c, "exclusive", h_con, h_win );
        std::vector< TH2D * > v_con( k_vars.size(), nullptr ), v_win( k_vars.size(), nullptr );
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( var_conf[v].ok ) get_con( var_conf[v], c, "exclusive", v_con[v], v_win[v] );

        // ---------------- modulation: sum over pT,1 >= ptb[mod_lead_lo], pT,2 >= ptb[1]
        if ( do_mod )
        {
            const int mod_lead_lo = 7, mod_sub_lo = 1;
            TH1D * h_ex = nullptr, * h_gap = nullptr, * h_b = nullptr;
            std::vector< TH1D * > h_bv( k_vars.size(), nullptr );
            for ( int i = mod_lead_lo; i < nom.nb; ++i )
            {
                for ( int j = mod_sub_lo; j <= i; ++j )
                {
                    auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                    auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                    if ( !h || !g ) continue;
                    if ( !h_ex )
                    {
                        h_ex = static_cast< TH1D * >( h -> Clone( Form( "h_ex_%d", c ) ) );
                        h_ex -> Reset();
                        h_gap = static_cast< TH1D * >( h_ex -> Clone( Form( "h_gap_%d", c ) ) );
                        h_b = static_cast< TH1D * >( h_ex -> Clone( Form( "h_b_%d", c ) ) );
                        for ( size_t v = 0; v < k_vars.size(); ++v ) h_bv[v] = static_cast< TH1D * >( h_ex -> Clone( Form( "h_bv_%d_%zu", c, v ) ) );
                    }
                    h_ex -> Add( h );
                    h_gap -> Add( g );
                    auto * tmp = static_cast< TH1D * >( h_ex -> Clone( "tmp_b" ) );
                    Bkg r;
                    if ( make_bkg( nom, c, i, j, h, g, h_con, h_win, tmp, r ) ) h_b -> Add( tmp );
                    for ( size_t v = 0; v < k_vars.size(); ++v )
                    {
                        if ( var_conf[v].ok && make_bkg( var_conf[v], c, i, j, h, g, v_con[v], v_win[v], tmp, r ) ) h_bv[v] -> Add( tmp );
                    }
                    delete tmp;
                }
            }
            if ( !h_ex || h_ex -> Integral() <= 0 )
            {
                std::cout << "note_comb_dphi - no exclusive pairs for class " << c << std::endl;
            }
            else
            {
                const int s0 = h_ex -> FindBin( k_side_lo ), s1 = h_ex -> FindBin( k_side_hi );
                if ( h_gap -> Integral( s0, s1 ) > 0 ) h_gap -> Scale( h_ex -> Integral( s0, s1 ) / h_gap -> Integral( s0, s1 ) );
                auto * cv = new TCanvas( Form( "c_mod_%d", c ), "", 500, 500 );
                cv -> SetLeftMargin( 0.18 );
                const double ymax = 1.75 * std::max( h_ex -> GetMaximum(), h_gap -> GetMaximum() );
                const double ymin = 0.0;
                auto * fr = cv -> DrawFrame( 0, ymin, k_pi, ymax );
                fr -> GetXaxis() -> SetTitle( "#Delta#phi [rad]" );
                fr -> GetYaxis() -> SetTitle( Form( "Pairs / (#pi/%d)", h_ex -> GetNbinsX() ) );
                fr -> GetYaxis() -> SetTitleOffset( 1.7 );
                fr -> GetYaxis() -> SetMaxDigits( 3 );
                fr -> GetXaxis() -> SetNdivisions( 505 );
                draw_bands( ymin, 0.62 * ymax, nom.dcut );
                for ( size_t v = 0; v < k_vars.size(); ++v )
                {
                    if ( !var_conf[v].ok ) continue;
                    h_bv[v] -> SetLineColor( kRed + 3 );
                    h_bv[v] -> SetLineStyle( 2 );
                    h_bv[v] -> SetLineWidth( 1 );
                    h_bv[v] -> Draw( "hist same ][" );
                }
                h_b -> SetLineColor( kOrange + 7 );
                h_b -> SetLineWidth( 3 );
                h_b -> Draw( "hist same ][" );
                h_gap -> SetMarkerStyle( 24 );
                h_gap -> SetMarkerColor( kAzure + 2 );
                h_gap -> SetLineColor( kAzure + 2 );
                h_gap -> Draw( "PE same" );
                h_ex -> SetMarkerStyle( 20 );
                h_ex -> SetMarkerColor( kBlack );
                h_ex -> SetLineColor( kBlack );
                h_ex -> Draw( "PE same" );
                draw_labels( 0.22, 0.88, Form( "%s, #it{p}_{T,1} #geq %.0f GeV, #it{p}_{T,2} #geq %.1f GeV", k_cent_label[c], ptb[mod_lead_lo], ptb[mod_sub_lo] ) );
                auto * leg = new TLegend( 0.22, 0.56, 0.60, 0.72 );
                leg -> SetBorderSize( 0 );
                leg -> SetFillStyle( 0 );
                leg -> SetTextSize( 0.032 );
                leg -> AddEntry( h_ex, "Exclusive pairs", "PE" );
                leg -> AddEntry( h_gap, "|#Delta#eta| > 0.8 pairs (scaled)", "PE" );
                leg -> AddEntry( h_b, "Background (nominal)", "L" );
                if ( var_conf[0].ok ) leg -> AddEntry( h_bv[0], "COMBFIT, COMBLVL variations", "L" );
                leg -> Draw();
                cv -> RedrawAxis();
                const std::string out = outdir + Form( "/dphi_COMB_modulation_AA_cent_%d_r03.pdf", c );
                cv -> SaveAs( out.c_str() );
                std::cout << "Wrote " << out << std::endl;
                ++n_written;
                const int w0 = h_ex -> FindBin( nom.dcut );
                std::cout << "  class " << c << ": window pairs " << h_ex -> Integral( w0, h_ex -> GetNbinsX() ) << ", background " << h_b -> Integral( w0, h_b -> GetNbinsX() ) << std::endl;
            }
        }

        // ---------------- per-bin fits for one leading bin
        if ( fit_this )
        {
            const int i = fit_lead_bin;
            for ( int j = 1; j <= i; ++j )
            {
                auto * h = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_exclusive_%d_%d", i, j ) ) );
                auto * g = dynamic_cast< TH1D * >( f -> Get( Form( "h_dphi_eta_inclusive_%d_%d", i, j ) ) );
                if ( !h || !g || h -> Integral() <= 0 ) continue;
                auto * hb = static_cast< TH1D * >( h -> Clone( Form( "hb_%d_%d_%d", c, i, j ) ) );
                Bkg r;
                if ( !make_bkg( nom, c, i, j, h, g, h_con, h_win, hb, r ) ) continue;
                auto * hs = static_cast< TH1D * >( h -> Clone( Form( "hs_%d_%d_%d", c, i, j ) ) );
                hs -> Add( hb, -1 );
                auto * cv = new TCanvas( Form( "c_fit_%d_%d_%d", c, i, j ), "", 500, 500 );
                cv -> SetLeftMargin( 0.18 );
                const double ymax = 3.2 * std::max( h -> GetMaximum(), hs -> GetMaximum() );
                const double ymin = std::min( 0.0, 1.3 * hs -> GetMinimum() );
                auto * fr = cv -> DrawFrame( 0, ymin, k_pi, ymax );
                fr -> GetXaxis() -> SetTitle( "#Delta#phi [rad]" );
                fr -> GetYaxis() -> SetTitle( Form( "Pairs / (#pi/%d)", h -> GetNbinsX() ) );
                fr -> GetYaxis() -> SetTitleOffset( 1.7 );
                fr -> GetYaxis() -> SetMaxDigits( 3 );
                fr -> GetXaxis() -> SetNdivisions( 505 );
                draw_bands( ymin, 0.36 * ymax, nom.dcut );
                auto * l0 = new TLine( 0, 0, k_pi, 0 );
                l0 -> SetLineStyle( 2 );
                l0 -> SetLineColor( kGray + 2 );
                l0 -> Draw();
                hb -> SetLineColor( kRed + 1 );
                hb -> SetLineStyle( 2 );
                hb -> SetLineWidth( 2 );
                hb -> Draw( "hist same ][" );
                hs -> SetMarkerStyle( 21 );
                hs -> SetMarkerColor( kAzure + 2 );
                hs -> SetLineColor( kAzure + 2 );
                hs -> Draw( "PE same" );
                h -> SetMarkerStyle( 20 );
                h -> SetMarkerColor( kBlack );
                h -> SetLineColor( kBlack );
                h -> Draw( "PE same" );
                draw_labels( 0.22, 0.88, Form( "%s, %.0f < #it{p}_{T,1} < %.0f GeV", k_cent_label[c], ptb[i], ptb[i + 1] ) );
                TLatex t;
                t.SetNDC();
                t.SetTextFont( 42 );
                t.SetTextSize( 0.036 );
                t.DrawLatex( 0.22, 0.695, Form( "%.1f < #it{p}_{T,2} < %.1f GeV", ptb[j], ptb[j + 1] ) );
                t.SetTextSize( 0.032 );
                t.DrawLatex( 0.22, 0.645, Form( "#it{v}_{2,2} = %.3f, #it{v}_{3,3} = %.3f (trends)", r.v2, r.v3 ) );
                t.DrawLatex( 0.22, 0.60, Form( "#it{B}_{window} = %.0f of %.0f pairs%s", r.win, h -> Integral( h -> FindBin( nom.dcut ), h -> GetNbinsX() ), r.con >= 0 ? " (constrained fit)" : "" ) );
                auto * leg = new TLegend( 0.20, 0.45, 0.60, 0.585 );
                leg -> SetBorderSize( 0 );
                leg -> SetFillStyle( 0 );
                leg -> SetTextSize( 0.032 );
                leg -> AddEntry( h, "Exclusive pairs", "PE" );
                leg -> AddEntry( hb, "Background", "L" );
                leg -> AddEntry( hs, "Exclusive #minus background", "PE" );
                leg -> Draw();
                cv -> RedrawAxis();
                auto lab = []( double x ) { return static_cast< int >( std::floor( x + 0.01 ) ); };
                const std::string out = outdir + Form( "/fit_result_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.pdf", k_cent_edge[c], k_cent_edge[c + 1], lab( ptb[i] ), lab( ptb[i + 1] ), lab( ptb[j] ), lab( ptb[j + 1] ) );
                cv -> SaveAs( out.c_str() );
                std::cout << "Wrote " << out << "  (v22 " << r.v2 << ", v33 " << r.v3 << ", window background " << r.win << ( r.con >= 0 ? " = h_bkg_con" : "" ) << ")" << std::endl;
                ++n_written;
            }
        }
        f -> Close();
    }
    if ( n_written == 0 )
    {
        std::cout << "note_comb_dphi - nothing written" << std::endl;
        return 1;
    }
    return 0;
}

#endif
