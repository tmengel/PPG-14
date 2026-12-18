#ifndef _UE_MB_TERMS_C_
#define _UE_MB_TERMS_C_
// ue_mb_terms.C (2026-12-13, lead 24): UE smearing terms from MINIMUM-BIAS samples only (Tanner 12-13: random-cone widths only from
// MB HIJING vs MB data, never from embedded cones). One call = one simulation type (scaled or unscaled MDC2 MB HIJING) against data_v002.
// Inputs: rc_cones.C event trees E (one R = 0.3 rhonf random cone per event; cent, et_cemc/ihcal/ohcal, res).
//   data x = E   = et_cemc + et_ihcal + et_ohcal                     (et_<layer> = sumeT_corr_<layer>, data centrality 0-90 %)
//   sim  x = E'  = s_c et_cemc + s_i et_ihcal + s_o et_ohcal         (mode "unscaled": towers not scaled, flat factors on the sums)
//          x = E                                                     (mode "scaled": towers already scaled in the tree, factors ignored)
// Three terms (d = w_data^2 - w_sim^2, s = sign(d) sqrt|d|; widths: core = RMS in an iterated +-3 sigma window / 0.9866, plain = RMS):
//   (i)   class term: data cones of a data centrality class vs sim cones of the SAME class in the simulation's own centrality;
//   (ii)  sum-E_T term: widths in bins of x (10 GeV fine bins on [-50, 2000), merged from low x until both samples have >= min_cones);
//         pol2 fit of d(x); table of s(x) and d(x) every 25 GeV in the uesumet format (record; not used by the nominal chain);
//   (iii) PPG22 class term (E' weight method): every sim event enters every class c with
//         w_c = n_data,c(x bin) / n_sim(x bin) (10 GeV bins), no sim class cut; weighted sim width vs data width of the class.
// Also written: the event-weight functions w_c(x) and the density ratio w(x) = (n_data(x)/N_data) / (n_sim(x)/N_sim) for 0-90 %,
// for the response weighting of lead 25. All widths come from fine histograms of the cone delta pT (0.05 GeV bins on [-80, 200) GeV;
// the bin-width bias of the variance is 2e-4 GeV^2); errors from the fourth moment with the effective number of entries.
//   root -l -b -q 'ue_mb_terms.C+("cevents_data.root", "cevents_mb_unscaled.root", "unscaled", "0.99,1.29,1.34", "<outdir>", "mb_unscaled")'
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TMatrixDSym.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

int ue_mb_terms( const char * data_file, const char * sim_file, const char * mode = "unscaled", const char * scales = "0.99,1.29,1.34",
                    const char * outdir = ".", const char * tag = "mb_unscaled", const int min_cones = 4000, const int npol = 2 )
{
    const bool unscaled = std::string( mode ) == "unscaled";
    double sc[3] = { 1, 1, 1 };
    if ( unscaled ) { std::stringstream ss( scales ); std::string t; int i = 0; while ( std::getline( ss, t, ',' ) && i < 3 ) { sc[i++] = std::stod( t ); 
}}
    const double k_lo = -50;
    const double k_bw = 10; const int k_nb = 205;   // fine x bins [-50, 2000)
    const int k_nr = 5600; const double k_rlo = -80;
    const double k_rhi = 200;   // delta pT histograms
    const int k_ncls = 13;
    const int cls_lo[k_ncls] = { 0, 10, 30, 50, 0, 10, 20, 30, 40, 50, 60, 70, 80 };
    const int cls_hi[k_ncls] = { 10, 30, 50, 90, 10, 20, 30, 40, 50, 60, 70, 80, 90 };
    auto fbin = [&]( double x ) { const int b = (int) std::floor( ( x - k_lo ) / k_bw ); return ( b < 0 || b >= k_nb ) ? -1 : b; };
    auto newh = [&]( const std::string & n ) { TH1D * h = new TH1D( n.c_str(), ";#delta p_{T} [GeV];cones", k_nr, k_rlo, k_rhi ); h -> Sumw2(); h -> SetDirectory( nullptr ); return h; };

    std::vector<TH1D *> hb[2];   // per fine x bin, data and sim
    for ( int s = 0; s < 2; ++s ) { for ( int b = 0; b < k_nb; ++b ) { hb[s].push_back( newh( Form( "hb_%s_%d", s ? "sim" : "data", b ) ) );
}
}
    std::vector<TH1D *> hc[2];   // per class in own centrality
    for ( int s = 0; s < 2; ++s ) { for ( int c = 0; c < k_ncls; ++c ) { hc[s].push_back( newh( Form( "h_dpt_%s_cent%d_%d", s ? "sim" : "data", cls_lo[c], cls_hi[c] ) ) );
}
}
    TH1D * hx[2];
    TH1D * hxc[2][k_ncls];
    for ( int s = 0; s < 2; ++s )
    {
        hx[s] = new TH1D( Form( "h_x_%s", s ? "sim" : "data" ), ( s && unscaled ) ? ";E'_{T} [GeV];events" : ";E_{T} [GeV];events", k_nb, k_lo, k_lo + k_nb * k_bw );
        hx[s] -> SetDirectory( nullptr );
        for ( int c = 0; c < k_ncls; ++c ) { hxc[s][c] = new TH1D( Form( "h_x_%s_cent%d_%d", s ? "sim" : "data", cls_lo[c], cls_hi[c] ), ";x [GeV];events", k_nb, k_lo, k_lo + k_nb * k_bw ); hxc[s][c] -> SetDirectory( nullptr ); }
    }
    long nout[2] = { 0, 0 };

    auto read = [&]( const std::string & fn, int s ) -> long
    {
        TFile * f = TFile::Open( fn.c_str() );
        if ( !f || f -> IsZombie() ) { std::cout << "ERROR: cannot open " << fn << std::endl; return -1; }
        TTree * t = (TTree *) f -> Get( "E" );
        if ( !t ) { std::cout << "ERROR: no tree E in " << fn << std::endl; return -1; }
        int cent = -1; float et[3] = { 0, 0, 0 }; std::vector<float> * res = nullptr;
        t -> SetBranchStatus( "*", false );
        for ( const char * b : { "cent", "res", "et_cemc", "et_ihcal", "et_ohcal" } ) { t -> SetBranchStatus( b, true );
}
        t -> SetBranchAddress( "cent", &cent ); t -> SetBranchAddress( "res", &res );
        t -> SetBranchAddress( "et_cemc", &et[0] ); t -> SetBranchAddress( "et_ihcal", &et[1] ); t -> SetBranchAddress( "et_ohcal", &et[2] );
        const Long64_t n = t -> GetEntries(); long ne = 0;
        for ( Long64_t i = 0; i < n; ++i )
        {
            t -> GetEntry( i );
            const double x = s ? sc[0] * et[0] + sc[1] * et[1] + sc[2] * et[2] : et[0] + et[1] + et[2];
            const int b = fbin( x );
            if ( b < 0 ) { ++nout[s]; continue; }
            hx[s] -> Fill( x );
            for ( int c = 0; c < k_ncls; ++c ) { if ( cent >= cls_lo[c] && cent < cls_hi[c] ) { hxc[s][c] -> Fill( x );
}
}
            for ( const float r : *res )
            {
                hb[s][b] -> Fill( r );
                for ( int c = 0; c < k_ncls; ++c ) { if ( cent >= cls_lo[c] && cent < cls_hi[c] ) { hc[s][c] -> Fill( r );
}
}
            }
            ++ne;
        }
        f -> Close();
        return ne;
    };
    const long nd_ev = read( data_file, 0 ); if ( nd_ev < 0 ) { return 1;
}
    const long ns_ev = read( sim_file, 1 ); if ( ns_ev < 0 ) { return 1;
}

    // width of a histogram: core and plain, errors from the fourth moment with the effective entries
    struct W { double core = 0, ecore = 0, plain = 0, eplain = 0, mean = 0, neff = 0; };
    auto width = [&]( const TH1D * h ) -> W
    {
        W w; w.neff = h -> GetEffectiveEntries(); if ( w.neff < 10 ) { return w;
}
        auto mom = [&]( double lo, double hi, double & m, double & s, double & m4, double & fe )
        {
            double s0 = 0;
            double s1 = 0;
            double s2 = 0;
            for ( int i = 1; i <= h -> GetNbinsX(); ++i ) { const double x = h -> GetBinCenter( i ); if ( x <= lo || x >= hi ) { continue; 
}const double y = h -> GetBinContent( i ); s0 += y; s1 += y * x; s2 += y * x * x; }
            m = s0 > 0 ? s1 / s0 : 0; s = s0 > 0 ? std::sqrt( std::max( 0.0, s2 / s0 - m * m ) ) : 0;
            m4 = 0; for ( int i = 1; i <= h -> GetNbinsX(); ++i ) { const double x = h -> GetBinCenter( i ); if ( x <= lo || x >= hi ) { continue; 
}const double d = x - m; m4 += h -> GetBinContent( i ) * d * d * d * d; }
            m4 = s0 > 0 ? m4 / s0 : 0; fe = s0 / std::max( 1e-30, h -> Integral() );   // fraction inside
        };
        double m;
        double s;
        double m4;
        double fe;
        mom( -1e9, 1e9, m, s, m4, fe ); w.plain = s; w.mean = m; w.eplain = s > 0 ? std::sqrt( std::max( 0.0, m4 - s * s * s * s ) / w.neff ) / ( 2 * s ) : 0;
        double mc = m;
        double scc = s;
        for ( int it = 0; it < 20; ++it ) { double s0; mom( mc - 3 * scc, mc + 3 * scc, mc, s0, m4, fe ); scc = s0 / 0.9866; }
        const double s0 = scc * 0.9866; w.core = scc;
        w.ecore = s0 > 0 ? std::sqrt( std::max( 0.0, m4 - s0 * s0 * s0 * s0 ) / ( w.neff * fe ) ) / ( 2 * s0 ) / 0.9866 : 0;
        return w;
    };
    auto dd = []( double a, double ea, double b, double eb ) { return std::make_pair( a * a - b * b, std::sqrt( 4 * a * a * ea * ea + 4 * b * b * eb * eb ) ); };
    auto sgn = []( std::pair<double, double> p ) { const double s = ( p.first >= 0 ? 1 : -1 ) * std::sqrt( std::fabs( p.first ) ); const double es = std::fabs( s ) > 0.05 ? p.second / ( 2 * std::fabs( s ) ) : std::sqrt( p.second ); return std::make_pair( s, es ); };

    gSystem -> Exec( Form( "mkdir -p %s", outdir ) );
    const std::string base = std::string( outdir ) + "/ue_mb_" + tag;
    TFile * fo = TFile::Open( ( base + ".root" ).c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot write " << base << ".root" << std::endl; return 1; }
    std::ofstream txt( base + ".txt" );
    auto both = [&]( const std::string & l ) { std::cout << l; txt << l; };
    both( Form( "# ue_mb_terms: data %s\n#   sim %s\n#   mode %s, sim scales %.3f,%.3f,%.3f, min_cones %d, npol %d\n", data_file, sim_file, mode, sc[0], sc[1], sc[2], min_cones, npol ) );
    both( Form( "# events in [-50, 2000) GeV: data %ld, sim %ld; outside: data %ld, sim %ld\n", nd_ev, ns_ev, nout[0], nout[1] ) );

    // (i) class term, own centrality
    both( "\n# (i) class term, each sample in its own centrality: class | data core (err) plain (err) | sim core (err) plain (err) | s_core (err) d_core | s_plain (err) d_plain | cones data sim\n" );
    std::ofstream tcls( base + "_class.txt" );
    std::ofstream tw( base + "_ppg22.txt" );
    tcls << "# (i) class term, " << tag << ": data_v002 MB cones vs MDC2 MB HIJING cones, each in its own centrality; R=0.3 rhonf; d = w_data^2 - w_sim^2 [GeV^2], s = sign(d) sqrt|d| [GeV]\n# cent_lo cent_hi s_core err d_core err s_plain err d_plain err\n";
    tw << "# (iii) PPG22 class term, " << tag << ": sim events weighted by n_data,c / n_sim in 10 GeV bins of " << ( unscaled ? "E'" : "E" ) << "_T; no sim class cut; R=0.3 rhonf\n# cent_lo cent_hi s_core err d_core err s_plain err d_plain err frac_data_unrepresented\n";
    for ( int c = 0; c < k_ncls; ++c )
    {
        const W a = width( hc[0][c] );
        const W b = width( hc[1][c] );
        const auto dc = dd( a.core, a.ecore, b.core, b.ecore );
        const auto dp = dd( a.plain, a.eplain, b.plain, b.eplain );
        const auto s1 = sgn( dc );
        const auto s2 = sgn( dp );
        both( Form( "%2d-%2d %% | %.3f (%.3f) %.3f (%.3f) | %.3f (%.3f) %.3f (%.3f) | %+.3f (%.3f) %+.3f | %+.3f (%.3f) %+.3f | %.0f %.0f\n", cls_lo[c], cls_hi[c],
                    a.core, a.ecore, a.plain, a.eplain, b.core, b.ecore, b.plain, b.eplain, s1.first, s1.second, dc.first, s2.first, s2.second, dp.first, a.neff, b.neff ) );
        tcls << Form( "%d %d %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f\n", cls_lo[c], cls_hi[c], s1.first, s1.second, dc.first, dc.second, s2.first, s2.second, dp.first, dp.second );
    }

    // (iii) PPG22 class term and the weight functions
    both( "\n# (iii) PPG22 class term (sim weighted to the class x distribution): class | data core plain | sim,w core (err) plain (err) | s_core (err) | s_plain (err) | <x> data, sim,w | data fraction in x bins without sim\n" );
    TH1D * hw[k_ncls];
    for ( int c = 0; c < k_ncls; ++c )
    {
        hw[c] = (TH1D *) hxc[0][c] -> Clone( Form( "h_w_cent%d_%d", cls_lo[c], cls_hi[c] ) );
        hw[c] -> SetTitle( ";x [GeV];w_{c} = n_{data,c} / n_{sim}" ); hw[c] -> Reset();
        TH1D * hs = newh( Form( "h_dpt_simw_cent%d_%d", cls_lo[c], cls_hi[c] ) );
        double lost = 0;
        double sx = 0;
        double sw = 0;
        for ( int b = 0; b < k_nb; ++b )
        {
            const double ndc = hxc[0][c] -> GetBinContent( b + 1 );
            const double ns = hx[1] -> GetBinContent( b + 1 );
            if ( ndc <= 0 ) { continue;
}
            if ( ns <= 0 ) { lost += ndc; continue; }
            const double w = ndc / ns; hw[c] -> SetBinContent( b + 1, w ); hw[c] -> SetBinError( b + 1, w * std::sqrt( 1.0 / ndc + 1.0 / ns ) );
            hs -> Add( hb[1][b], w );
            sx += w * ns * hx[1] -> GetBinCenter( b + 1 ); sw += w * ns;
        }
        const W a = width( hc[0][c] );
        const W b = width( hs );
        const auto dc = dd( a.core, a.ecore, b.core, b.ecore );
        const auto dp = dd( a.plain, a.eplain, b.plain, b.eplain );
        const auto s1 = sgn( dc );
        const auto s2 = sgn( dp );
        const double fl = lost / std::max( 1.0, hxc[0][c] -> Integral() );
        both( Form( "%2d-%2d %% | %.3f %.3f | %.3f (%.3f) %.3f (%.3f) | %+.3f (%.3f) | %+.3f (%.3f) | %.1f %.1f | %.2e\n", cls_lo[c], cls_hi[c], a.core, a.plain, b.core, b.ecore, b.plain, b.eplain,
                    s1.first, s1.second, s2.first, s2.second, hxc[0][c] -> GetMean(), sw > 0 ? sx / sw : 0, fl ) );
        tw << Form( "%d %d %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.3e\n", cls_lo[c], cls_hi[c], s1.first, s1.second, dc.first, dc.second, s2.first, s2.second, dp.first, dp.second, fl );
        fo -> cd(); hs -> Write(); hw[c] -> Write();
    }
    // density ratio 0-90 %
    TH1D * hwall = (TH1D *) hx[0] -> Clone( "h_w_density" ); hwall -> SetTitle( ";x [GeV];(n_{data}/N_{data}) / (n_{sim}/N_{sim})" ); hwall -> Reset();
    { std::ofstream tf( base + "_weight.txt" );
      tf << "# event weight for " << tag << " MB HIJING to data_v002 MB (0-90 %), in 10 GeV bins of the reco sum " << ( unscaled ? "E'_T = 0.99 et_cemc + 1.29 et_ihcal + 1.34 et_ohcal (sumeT_corr, towers unscaled)" : "E_T of the scaled towers" ) << "\n";
      tf << "# w = (n_data/N_data)/(n_sim/N_sim); w_<class> = n_data,class / n_sim (PPG22 per-class weights); 0 where a sample is empty\n# x_lo x_hi n_data n_sim w err w_0_10 w_10_30 w_30_50 w_50_90\n";
      const double Nd = hx[0] -> Integral();
      const double Ns = hx[1] -> Integral();
      for ( int b = 0; b < k_nb; ++b )
      {
          const double nd = hx[0] -> GetBinContent( b + 1 );
          const double ns = hx[1] -> GetBinContent( b + 1 );
          double w = 0;
          double e = 0; if ( nd > 0 && ns > 0 ) { w = ( nd / Nd ) / ( ns / Ns ); e = w * std::sqrt( 1.0 / nd + 1.0 / ns ); }
          hwall -> SetBinContent( b + 1, w ); hwall -> SetBinError( b + 1, e );
          if ( nd <= 0 && ns <= 0 ) { continue;
}
          tf << Form( "%.0f %.0f %.0f %.0f %.5g %.3g %.5g %.5g %.5g %.5g\n", k_lo + b * k_bw, k_lo + ( b + 1 ) * k_bw, nd, ns, w, e,
                      hw[0] -> GetBinContent( b + 1 ), hw[1] -> GetBinContent( b + 1 ), hw[2] -> GetBinContent( b + 1 ), hw[3] -> GetBinContent( b + 1 ) );
      } }

    // (ii) sum-E_T term: merged bins
    std::vector<std::pair<int, int>> mb;
    { int b0 = -1; double nd = 0;
    double ns = 0;
      for ( int b = 0; b < k_nb; ++b )
      {
          if ( hb[0][b] -> GetEntries() <= 0 && b0 < 0 ) { continue;
}
          if ( b0 < 0 ) { b0 = b; nd = 0; ns = 0; }
          nd += hb[0][b] -> GetEntries(); ns += hb[1][b] -> GetEntries();
          if ( nd >= min_cones && ns >= min_cones ) { mb.emplace_back( b0, b ); b0 = -1; }
      }
      if ( b0 >= 0 && !mb.empty() ) { mb.back().second = k_nb - 1; 
}}
    while ( !mb.empty() ) { double nd = 0; for ( int b = mb.back().first; b <= mb.back().second; ++b ) { nd += hb[0][b] -> GetEntries(); 
}if ( nd >= min_cones ) { break; 
}mb.pop_back(); }
    const int nm = mb.size();
    both( "\n# (ii) sum-E_T term: x_lo x_hi <x>_data <x>_sim | data core (err) plain (err) | sim core (err) plain (err) | s_core (err) s_plain (err) | cones data sim\n" );
    const char * k_g[] = { "g_wdata_core", "g_wsim_core", "g_wdata_plain", "g_wsim_plain", "g_d_core", "g_d_plain", "g_s_core", "g_s_plain" };
    TGraphErrors * g[8]; for ( int i = 0; i < 8; ++i ) { g[i] = new TGraphErrors( nm ); g[i] -> SetName( k_g[i] ); }
    std::vector<double> xlo( nm );
    std::vector<double> xhi( nm );
    for ( int i = 0; i < nm; ++i )
    {
        TH1D * h[2] = { newh( Form( "h_dpt_data_x%d", i ) ), newh( Form( "h_dpt_sim_x%d", i ) ) };
        double sx[2] = { 0, 0 };
        double nx[2] = { 0, 0 };
        for ( int b = mb[i].first; b <= mb[i].second; ++b ) { for ( int s = 0; s < 2; ++s ) { h[s] -> Add( hb[s][b] ); const double n = hx[s] -> GetBinContent( b + 1 ); nx[s] += n; sx[s] += n * hx[s] -> GetBinCenter( b + 1 ); }
}
        xlo[i] = k_lo + mb[i].first * k_bw; xhi[i] = k_lo + ( mb[i].second + 1 ) * k_bw;
        const double xm = nx[0] > 0 ? sx[0] / nx[0] : 0.5 * ( xlo[i] + xhi[i] );
        const double xs = nx[1] > 0 ? sx[1] / nx[1] : 0;
        for (auto & s : h) { s -> SetTitle( Form( "%.0f < x < %.0f GeV;#delta p_{T} [GeV];cones", xlo[i], xhi[i] ) );
}
        const W wd = width( h[0] );
        const W ws = width( h[1] );
        const auto dc = dd( wd.core, wd.ecore, ws.core, ws.ecore );
        const auto dp = dd( wd.plain, wd.eplain, ws.plain, ws.eplain );
        const auto s1 = sgn( dc );
        const auto s2 = sgn( dp );
        const double v[8][2] = { { wd.core, wd.ecore }, { ws.core, ws.ecore }, { wd.plain, wd.eplain }, { ws.plain, ws.eplain }, { dc.first, dc.second }, { dp.first, dp.second }, { s1.first, s1.second }, { s2.first, s2.second } };
        for ( int k = 0; k < 8; ++k ) { g[k] -> SetPoint( i, xm, v[k][0] ); g[k] -> SetPointError( i, 0, v[k][1] ); }
        both( Form( "%6.0f %6.0f %7.1f %7.1f | %.3f (%.3f) %.3f (%.3f) | %.3f (%.3f) %.3f (%.3f) | %+.3f (%.3f) %+.3f (%.3f) | %.0f %.0f\n", xlo[i], xhi[i], xm, xs,
                    wd.core, wd.ecore, wd.plain, wd.eplain, ws.core, ws.ecore, ws.plain, ws.eplain, s1.first, s1.second, s2.first, s2.second, wd.neff, ws.neff ) );
        fo -> cd(); h[0] -> Write(); h[1] -> Write();
    }
    const double fit_lo = nm ? xlo[0] : 0;
    const double fit_hi = nm ? xhi[nm - 1] : 1;
    TF1 * fd[2]; TFitResultPtr fr[2];
    for ( int k = 0; k < 2; ++k )
    {
        fd[k] = new TF1( Form( "f_d_%s", k ? "plain" : "core" ), Form( "pol%d", npol ), fit_lo, fit_hi );
        fr[k] = g[4 + k] -> Fit( fd[k], "SQN0" );
        both( Form( "# fit d_%s(x) = pol%d: chi2/ndf %.1f/%d, p =", k ? "plain" : "core", npol, fr[k] -> Chi2(), fr[k] -> Ndf() ) );
        for ( int p = 0; p <= npol; ++p ) { both( Form( " %.5g (%.2g)", fd[k] -> GetParameter( p ), fd[k] -> GetParError( p ) ) );
}
        both( "\n" );
    }
    auto dfit_err = [&]( int k, double x ) { const TMatrixDSym cov = fr[k] -> GetCovarianceMatrix(); double e2 = 0; for ( int i = 0; i <= npol; ++i ) { for ( int j = 0; j <= npol; ++j ) { e2 += std::pow( x, i ) * std::pow( x, j ) * cov( i, j ); 
}
}return std::sqrt( std::max( 0.0, e2 ) ); };
    // uesumet tables (core = nominal, as the 12-12 tables), knots every 25 GeV, x clamped to the fit range
    for ( int k = 0; k < 2; ++k )
    {
        std::ofstream tt( Form( "%s_uesumet_%s.txt", base.c_str(), k ? "plain" : "core" ) );
        tt << "# sum-ET dependent UE term, ppg14 lead 24 2026-12-13, " << tag << ": R=0.3 rhonf random cones, data_v002 MB vs MDC2 MB HIJING (" << mode << "), " << ( k ? "plain" : "core" ) << " width\n";
        tt << "# d = pol" << npol << " fit of sigma_data^2 - sigma_sim^2 vs event sum E_T (" << ( unscaled ? "sim: E'_T = 0.99/1.29/1.34 x layer sums" : "sim: scaled towers" ) << "), x clamped to [" << fit_lo << ", " << fit_hi << "]; s = sqrt(max(0,d)); err = fit error of d\n";
        tt << "# sumeT[GeV] s[GeV] d[GeV^2] d_err[GeV^2]\n";
        for ( double x = 0; x <= 2000 + 1e-6; x += 25 )
        {
            const double xc = std::min( std::max( x, fit_lo ), fit_hi );
            const double d = fd[k] -> Eval( xc );
            tt << Form( "%7.1f %7.4f %8.4f %7.4f\n", x, std::sqrt( std::max( 0.0, d ) ), d, dfit_err( k, xc ) );
        }
        TGraphErrors * gdb = new TGraphErrors(); gdb -> SetName( Form( "g_dfit_%s", k ? "plain" : "core" ) );
        int ip = 0; for ( double x = fit_lo; x <= fit_hi + 1e-6; x += 5.0 ) { gdb -> SetPoint( ip, x, fd[k] -> Eval( x ) ); gdb -> SetPointError( ip, 0, dfit_err( k, x ) ); ++ip; }
        fo -> cd(); gdb -> Write();
    }

    fo -> cd();
    for ( int s = 0; s < 2; ++s ) { hx[s] -> Write(); for ( int c = 0; c < k_ncls; ++c ) { hxc[s][c] -> Write(); hc[s][c] -> Write(); } }
    hwall -> Write(); for (auto & i : g) { i -> Write(); 
}fd[0] -> Write(); fd[1] -> Write();
    fo -> Close(); txt.close();
    std::cout << "Wrote " << base << ".root, .txt, _class.txt, _ppg22.txt, _weight.txt, _uesumet_{core,plain}.txt" << std::endl;
    return 0;
}
#endif
