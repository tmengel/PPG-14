// note_comb_data_sim.C
// Note figure fig:combdef (appendix, combinatoric systematic): per centrality class, the pair delta-phi summed over
// pT,1 >= 25 GeV and pT,2 >= 8.4 GeV in data: exclusive pairs (black), |delta eta| > 0.8 pairs scaled to the exclusive sideband
// (blue), the nominal background (orange), the COMBFIT2/3 Up/Dn and COMBLVL Up/Down variations (dark red, dashed) and the
// background with v22, v33 taken from simulation instead of the data trends (teal, dashed). Tan band = level (sideband) region,
// green band = signal window.
// Inputs : <histdir>/unfolding_hists_preload_AA_cent_<c>_r03_nominal.root of makeUnfoldingHists.C (data run directory
//          unfolding_hists/), the unfolding configs <confdir>/binning_AA.config and binning_<VAR>_AA.config, <combdir> = COMB_DIR of
//          the run (dphi_constrained/), and <simfile> = comb_closure.root of comb_closure_ana2.C (PYTHIA8 embedded in HIJING:
//          s_gap_<c>_<i>_<j>, the |delta eta| > 0.8 reco pairs). emf_div configs and run directories only; never emf_mul.
// Outputs: <outdir>/dphi_COMB_data_sim_overlay_AA_cent_<c>_r03.pdf
// Data background: rebuilt as in note_comb_dphi.C / makeUnfoldingHists.C (trend v22, v33 at the pT,2 bin centre, level from the
// exclusive sideband 0.8-2.5, constrained-fit window yield where the run uses it). Simulation background: per sub-leading bin j,
// the simulated |delta eta| > 0.8 pairs summed over the leading bins in the file (25-43 GeV) are fit over 0-2.5 with
// B (1 + 2 v22 cos 2x + 2 v33 cos 3x); v22, v33 of that fit replace the trend values, with the same data level normalization and
// no constrained-fit override. A bin with fewer than 30 effective entries, or a failed fit, takes the fit of all bins j >= 1.
//   root -l -b -q 'note_comb_data_sim.C+("<run>/unfolding_hists","<configs>/emf_div","<COMB_DIR>","comb_closure.root","out")'
#ifndef _NOTE_COMB_DATA_SIM_C_
#define _NOTE_COMB_DATA_SIM_C_

#include <sPhenixStyle.C>

#include <TBox.h>
#include <TCanvas.h>
#include <TEnv.h>
#include <TF1.h>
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

int note_comb_data_sim( const std::string & histdir = "unfolding_hists",
                        const std::string & confdir = "archive/configs/unfolding_candidate13/emf_div",
                        const std::string & combdir = "archive/output/combinatoric/candidate_v001/emf_div",
                        const std::string & simfile = "comb_closure.root",
                        const std::string & outdir = "plots/combsub",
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
            std::cout << "note_comb_data_sim - missing config " << path << std::endl;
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
            std::cout << "note_comb_data_sim - missing constrained fit " << Form( cf.ext.c_str(), fam, c ) << std::endl;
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
                std::cout << "note_comb_data_sim - no FLOW_A2/A3_TREND for class " << c << ": free harmonics are not rebuilt, set to 0" << std::endl;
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


    auto * fsim = TFile::Open( simfile.c_str() );
    if ( !fsim || fsim -> IsZombie() )
    {
        std::cout << "note_comb_data_sim - cannot open " << simfile << std::endl;
        return 1;
    }

    // simulated v22, v33 per class and sub-leading bin (index nb = all bins j >= 1)
    auto fit_sim = [&]( TH1D * g, double & v2, double & v3 ) -> bool
    {
        if ( !g || g -> GetEffectiveEntries() < 30 ) return false;
        const int nfit = g -> FindBin( 2.5 - 1e-4 );
        auto * ff = new TF1( "f_sim_tmp", "[0] * ( 1 + 2 * [1] * cos(2.0 * x) + 2 * [2] * cos(3.0 * x))", 0, 2.5 );
        ff -> SetParameters( g -> Integral( 1, nfit ) / nfit, 0.05, 0.05 );
        ff -> SetParLimits( 0, 0, 1e15 );
        ff -> SetParLimits( 1, 0, 0.5 );
        ff -> SetParLimits( 2, 0, 0.5 );
        const int st = g -> Fit( ff, "0RQ" );
        v2 = ff -> GetParameter( 1 );
        v3 = ff -> GetParameter( 2 );
        delete ff;
        // status 3 / 4 (a harmonic at its limit 0 or 0.5) is kept: the limits are those of comb_closure_ana2.C
        return st >= 0 && std::isfinite( v2 ) && std::isfinite( v3 );
    };
    std::vector< std::vector< double > > sim_v2( k_ncent, std::vector< double >( nom.nb + 1, -1 ) ), sim_v3 = sim_v2;
    for ( int c = 0; c < k_ncent; ++c )
    {
        TH1D * g_all = nullptr;
        for ( int j = 1; j < nom.nb; ++j )
        {
            TH1D * g_j = nullptr;
            for ( int i = j; i < nom.nb; ++i )
            {
                auto * g = dynamic_cast< TH1D * >( fsim -> Get( Form( "s_gap_%d_%d_%d", c, i, j ) ) );
                if ( !g || ptb[i] < 25.0 - 0.1 ) continue;
                if ( !g_j ) { g_j = static_cast< TH1D * >( g -> Clone( Form( "g_sim_%d_%d", c, j ) ) ); g_j -> SetDirectory( nullptr ); }
                else g_j -> Add( g );
                if ( !g_all ) { g_all = static_cast< TH1D * >( g -> Clone( Form( "g_sim_%d", c ) ) ); g_all -> SetDirectory( nullptr ); }
                else g_all -> Add( g );
            }
            double v2 = 0, v3 = 0;
            if ( fit_sim( g_j, v2, v3 ) )
            {
                sim_v2[c][j] = v2;
                sim_v3[c][j] = v3;
            }
        }
        double v2 = 0, v3 = 0;
        if ( fit_sim( g_all, v2, v3 ) )
        {
            sim_v2[c][nom.nb] = v2;
            sim_v3[c][nom.nb] = v3;
        }
        std::cout << "  class " << c << ": simulated v22, v33 (all pT,2) = " << sim_v2[c][nom.nb] << ", " << sim_v3[c][nom.nb] << "; per pT,2 bin:";
        for ( int j = 1; j < nom.nb; ++j ) if ( sim_v2[c][j] >= 0 ) std::cout << Form( " [%.1f] %.3f/%.3f", ptb[j], sim_v2[c][j], sim_v3[c][j] );
        std::cout << std::endl;
    }

    int n_written = 0;
    for ( int c = 0; c < k_ncent; ++c )
    {
        const std::string infile = histdir + Form( "/unfolding_hists_preload_AA_cent_%d_r03_nominal.root", c );
        auto * f = TFile::Open( infile.c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cout << "note_comb_data_sim - cannot open " << infile << std::endl;
            return 1;
        }
        TH2D * h_con = nullptr, * h_win = nullptr;
        get_con( nom, c, "exclusive", h_con, h_win );
        std::vector< TH2D * > v_con( k_vars.size(), nullptr ), v_win( k_vars.size(), nullptr );
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( var_conf[v].ok ) get_con( var_conf[v], c, "exclusive", v_con[v], v_win[v] );

        const int mod_lead_lo = 7, mod_sub_lo = 1;
        TH1D * h_ex = nullptr, * h_gap = nullptr, * h_b = nullptr, * h_bs = nullptr;
        std::vector< TH1D * > h_bv( k_vars.size(), nullptr );
        bool sim_ok = sim_v2[c][nom.nb] >= 0;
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
                    h_bs = static_cast< TH1D * >( h_ex -> Clone( Form( "h_bs_%d", c ) ) );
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
                if ( sim_ok )
                {
                    // simulated harmonics as a constant "trend"; same level normalization, no constrained-fit override
                    Conf cs = nom;
                    cs.ext.clear();
                    cs.err_shift = 0;
                    cs.lvl_shift = 0;
                    const int js = sim_v2[c][j] >= 0 ? j : nom.nb;
                    cs.a2[c][0] = sim_v2[c][js];
                    cs.a2[c][1] = 0;
                    cs.a3[c][0] = sim_v3[c][js];
                    cs.a3[c][1] = 0;
                    cs.a2_on[c] = cs.a3_on[c] = true;
                    if ( make_bkg( cs, c, i, j, h, g, nullptr, nullptr, tmp, r ) ) h_bs -> Add( tmp );
                }
                delete tmp;
            }
        }
        if ( !h_ex || h_ex -> Integral() <= 0 )
        {
            std::cout << "note_comb_data_sim - no exclusive pairs for class " << c << std::endl;
            continue;
        }
        const int s0 = h_ex -> FindBin( k_side_lo ), s1 = h_ex -> FindBin( k_side_hi );
        if ( h_gap -> Integral( s0, s1 ) > 0 ) h_gap -> Scale( h_ex -> Integral( s0, s1 ) / h_gap -> Integral( s0, s1 ) );
        auto * cv = new TCanvas( Form( "c_datasim_%d", c ), "", 500, 500 );
        cv -> SetLeftMargin( 0.18 );
        const double ymax = 2.4 * std::max( h_ex -> GetMaximum(), h_gap -> GetMaximum() );
        const double ymin = 0.0;
        auto * fr = cv -> DrawFrame( 0, ymin, k_pi, ymax );
        fr -> GetXaxis() -> SetTitle( "#Delta#phi [rad]" );
        fr -> GetYaxis() -> SetTitle( Form( "Pairs / (#pi/%d)", h_ex -> GetNbinsX() ) );
        fr -> GetYaxis() -> SetTitleOffset( 1.7 );
        fr -> GetYaxis() -> SetMaxDigits( 3 );
        fr -> GetXaxis() -> SetNdivisions( 505 );
        draw_bands( ymin, 0.45 * ymax, nom.dcut );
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
        if ( sim_ok )
        {
            h_bs -> SetLineColor( kCyan + 2 );
            h_bs -> SetLineStyle( 7 );
            h_bs -> SetLineWidth( 3 );
            h_bs -> Draw( "hist same ][" );
        }
        h_gap -> SetMarkerStyle( 24 );
        h_gap -> SetMarkerColor( kAzure + 2 );
        h_gap -> SetLineColor( kAzure + 2 );
        h_gap -> Draw( "PE same" );
        h_ex -> SetMarkerStyle( 20 );
        h_ex -> SetMarkerColor( kBlack );
        h_ex -> SetLineColor( kBlack );
        h_ex -> Draw( "PE same" );
        draw_labels( 0.22, 0.88, Form( "%s, #it{p}_{T,1} #geq %.0f GeV, #it{p}_{T,2} #geq %.1f GeV", k_cent_label[c], ptb[mod_lead_lo], ptb[mod_sub_lo] ) );
        auto * leg = new TLegend( 0.22, 0.52, 0.60, 0.72 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.031 );
        leg -> AddEntry( h_ex, "Exclusive pairs", "PE" );
        leg -> AddEntry( h_gap, "|#Delta#eta| > 0.8 pairs (scaled)", "PE" );
        leg -> AddEntry( h_b, "Background (nominal)", "L" );
        if ( var_conf[0].ok ) leg -> AddEntry( h_bv[0], "COMBFIT, COMBLVL variations", "L" );
        if ( sim_ok ) leg -> AddEntry( h_bs, "Background, #it{v}_{n,n} from PYTHIA8+HIJING", "L" );
        leg -> Draw();
        cv -> RedrawAxis();
        const std::string out = outdir + Form( "/dphi_COMB_data_sim_overlay_AA_cent_%d_r03.pdf", c );
        cv -> SaveAs( out.c_str() );
        std::cout << "Wrote " << out << std::endl;
        ++n_written;
        const int w0 = h_ex -> FindBin( nom.dcut ), w1 = h_ex -> GetNbinsX();
        std::cout << "  class " << c << ": window pairs " << h_ex -> Integral( w0, w1 ) << ", background nominal " << h_b -> Integral( w0, w1 )
                  << ", with simulated v_nn " << h_bs -> Integral( w0, w1 ) << "; variations";
        for ( size_t v = 0; v < k_vars.size(); ++v ) if ( var_conf[v].ok ) std::cout << " " << k_vars[v] << " " << h_bv[v] -> Integral( w0, w1 );
        std::cout << std::endl;
        f -> Close();
    }
    fsim -> Close();
    return n_written > 0 ? 0 : 1;
}

#endif
