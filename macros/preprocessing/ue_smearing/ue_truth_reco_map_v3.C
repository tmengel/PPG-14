#ifndef _UE_TRUTH_RECO_MAP_V3_C_
#define _UE_TRUTH_RECO_MAP_V3_C_
// ue_truth_reco_map_v3.C (2026-12-13, lead 24): v2 with the correct event join. In the run-31 MB HIJING production the EventHeader
// sequence restarts every 50 segments (evtseq = 200 (segment mod 50) + i + 1), so v2, which joined on evtseq alone, paired most reco
// events with a HIJING event of segments 0-49 (wrong; v2 maps are not to be used). v3 joins on (segment, evtseq): truth trees carry the
// segment (seg); a reco file mbtree_v1_<J>.root holds the DSTs on lines files_per_job * J + 1 ... + files_per_job of the DST list
// (argument dst_list = lists/sim/mdc2_ue_central/mb_central_calocluster.list, 15 DSTs per job in mdc2_mb_tree_v1.sh; the list skips
// segments, so the segment numbers are read from the file names), and among those segments evtseq fixes the one.
// v2 text: v1 with a choice of the truth definition (argument truth_def): "vtx" (default) =
// et_truth_vtx[1] of hijing_truth_sumet_v2.C, the particles that point into the tower acceptance from the production vertex (Tanner 12-13:
// "the sum eT of the particles in the towers"); "eta" = et_truth, |eta_p| < 1.1 from the origin (the v1 definition). Otherwise as v1:
// v1 text: HIJING truth sum E_T -> reco sum E_T map in minimum-bias MDC2 HIJING, in the PPG22 form
// (J. Park: "In MC, use truth-ET vs reco-ET to make a scale + gaussian smearing to all truth-ET event-by-event to reproduce the reco-ET").
// Inputs:
//   truth: hijing_truth_sumet_v1.C trees H (evtseq, et_truth = sum E/cosh(eta) of status-1 HIJING particles, no neutrinos, |eta| < 1.1);
//   reco:  mdc2_mb_tree_v1 trees T of the same run-31 MB events (evtsequence, is_minbias, zvrtx, cent, sumeT_corr_<layer>), joined on
//          evtseq == evtsequence; selection is_minbias, |zvrtx| < 60 cm (as the random-cone trees).
//   reco x = s_c sumeT_corr_cemc + s_i sumeT_corr_ihcal + s_o sumeT_corr_ohcal: mode "unscaled" uses the given flat factors (E'_T,
//          towers unscaled); mode "scaled" uses 1,1,1 (towers already scaled).
// Map: in truth slices (20 GeV, merged until >= min_ev events or 100 GeV with >= 100 events; a failed fit falls back to mean / RMS) a Gaussian fit (iterated +-2 sigma) of the reco x gives mu(t) and sigma(t);
// scale(t) = mu / <t>; sigma(t) from a second Gaussian fit of the residual x - mu_fit(t) in the slice (no spread of t inside the slice). Smooth forms fitted to the slices: mu(t) = pol2, sigma^2(t) = pol2 (a + b t + c t^2). Event-by-event smearing:
//   x_smeared = mu(t) + sigma(t) * gauss(0, 1). The closure (smeared truth vs reco) is written as histograms.
// Outputs: <outdir>/map_<tag>.root (h2_reco_vs_truth, slice graphs, f_mu, f_sigma2, closure histograms) and map_<tag>.txt (slice table
// and the fit parameters; the format lead 25 reads).
//   root -l -b -q 'ue_truth_reco_map_v3.C+("truth.list", "mbtree.list", "unscaled", "0.99,1.29,1.34", "<outdir>", "mb_unscaled", 2000, "vtx", "mb_central_calocluster.list", 15)'
#include <TChain.h>
#include <TObjString.h>
#include <TPRegexp.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TRandom3.h>
#include <TSystem.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

int ue_truth_reco_map_v3( const char * truth_list, const char * reco_list, const char * mode = "unscaled", const char * scales = "0.99,1.29,1.34",
                          const char * outdir = ".", const char * tag = "mb_unscaled", const int min_ev = 2000,
                          const char * truth_def = "vtx", const char * dst_list = "", const int files_per_job = 15 )
{
    const bool unscaled = std::string( mode ) == "unscaled";
    double sc[3] = { 1, 1, 1 };
    if ( unscaled ) { std::stringstream ss( scales ); std::string t; int i = 0; while ( std::getline( ss, t, ',' ) && i < 3 ) sc[i++] = std::stod( t ); }
    auto chain = []( const char * list, const char * name ) -> TChain *
    {
        TChain * c = new TChain( name ); std::ifstream in( list ); std::string l; int n = 0;
        while ( std::getline( in, l ) ) if ( !l.empty() && l[0] != '#' ) { c -> Add( l.c_str() ); ++n; }
        std::cout << "chain " << name << ": " << n << " files, " << c -> GetEntries() << " entries" << std::endl;
        return n ? c : nullptr;
    };
    TChain * th = chain( truth_list, "H" ), * tr = chain( reco_list, "T" );
    if ( !th || !tr ) { std::cout << "ERROR: empty list" << std::endl; return 1; }

    std::unordered_map<long, float> tmap; long ndup = 0;
    const bool use_vtx = std::string( truth_def ) == "vtx";
    if ( !use_vtx && std::string( truth_def ) != "eta" ) { std::cout << "ERROR: truth_def must be vtx or eta" << std::endl; return 1; }
    std::cout << "truth definition: " << ( use_vtx ? "et_truth_vtx[1] (vertex-projected tower acceptance)" : "et_truth (|eta_p| < 1.1)" ) << std::endl;
    auto key = []( const int seg, const int evtseq ) { return static_cast<long>( seg ) * 100000L + evtseq; };
    { int evtseq = 0, seg = -1; float et = 0, etv[3] = { 0, 0, 0 }; th -> SetBranchStatus( "*", 0 ); th -> SetBranchStatus( "evtseq", 1 ); th -> SetBranchStatus( "seg", 1 );
      th -> SetBranchAddress( "seg", &seg );
      th -> SetBranchStatus( use_vtx ? "et_truth_vtx" : "et_truth", 1 );
      th -> SetBranchAddress( "evtseq", &evtseq );
      if ( use_vtx ) th -> SetBranchAddress( "et_truth_vtx", etv ); else th -> SetBranchAddress( "et_truth", &et );
      for ( Long64_t i = 0; i < th -> GetEntries(); ++i ) { th -> GetEntry( i ); if ( !tmap.emplace( key( seg, evtseq ), use_vtx ? etv[1] : et ).second ) ++ndup; } }

    const int k_nt = 130; const double k_tlo = 0, k_thi = 2600;   // truth, 20 GeV
    TH2D * h2 = new TH2D( "h2_reco_vs_truth", unscaled ? ";E_{T}^{truth} [GeV];E'_{T}^{reco} [GeV]" : ";E_{T}^{truth} [GeV];E_{T}^{reco} [GeV]", k_nt, k_tlo, k_thi, 1050, -100, 2000 );
    h2 -> SetDirectory( nullptr );
    std::vector<float> vt, vx, vz; std::vector<int> vc;
    { int evtseq = 0, mb = 0, cent = -1; float z = 0, et[3] = { 0, 0, 0 };
      tr -> SetBranchStatus( "*", 0 );
      for ( const char * b : { "evtsequence", "is_minbias", "zvrtx", "cent", "sumeT_corr_cemc", "sumeT_corr_ihcal", "sumeT_corr_ohcal" } ) tr -> SetBranchStatus( b, 1 );
      tr -> SetBranchAddress( "evtsequence", &evtseq ); tr -> SetBranchAddress( "is_minbias", &mb ); tr -> SetBranchAddress( "zvrtx", &z ); tr -> SetBranchAddress( "cent", &cent );
      tr -> SetBranchAddress( "sumeT_corr_cemc", &et[0] ); tr -> SetBranchAddress( "sumeT_corr_ihcal", &et[1] ); tr -> SetBranchAddress( "sumeT_corr_ohcal", &et[2] );
      std::vector<int> dst_seg;   // segment number of each line of the DST list
      { std::ifstream in( dst_list ); std::string l; TPRegexp rs( "-([0-9]{6})\\.root" );
        while ( std::getline( in, l ) ) { if ( l.empty() || l[0] == '#' ) continue; TObjArray * m = rs.MatchS( l.c_str() );
            dst_seg.push_back( m -> GetEntriesFast() > 1 ? std::stoi( static_cast<TObjString *>( m -> At( 1 ) ) -> GetString().Data() ) : -1 ); delete m; } }
      if ( dst_seg.empty() ) { std::cout << "ERROR: empty DST list " << dst_list << std::endl; return 1; }
      long nsel = 0, nmiss = 0, nnoseg = 0; int tree_no = -1, line0 = -1;
      TPRegexp re( "mbtree_v1_([0-9]+)\\.root" );
      for ( Long64_t i = 0; i < tr -> GetEntries(); ++i )
      {
          tr -> GetEntry( i );
          if ( tr -> GetTreeNumber() != tree_no )
          {
              tree_no = tr -> GetTreeNumber();
              TObjArray * m = re.MatchS( tr -> GetFile() -> GetName() );
              if ( m -> GetEntriesFast() < 2 ) { std::cout << "ERROR: no job number in " << tr -> GetFile() -> GetName() << std::endl; return 1; }
              line0 = files_per_job * std::stoi( static_cast<TObjString *>( m -> At( 1 ) ) -> GetString().Data() ); delete m;
          }
          if ( !mb || std::fabs( z ) >= 60 ) continue;
          ++nsel;
          int seg = -1;
          for ( int k = line0; k < line0 + files_per_job && k < static_cast<int>( dst_seg.size() ); ++k )
              if ( dst_seg[k] >= 0 && dst_seg[k] % 50 == ( evtseq - 1 ) / 200 ) { seg = dst_seg[k]; break; }
          if ( seg < 0 ) { ++nnoseg; continue; }
          const auto it = tmap.find( key( seg, evtseq ) ); if ( it == tmap.end() ) { ++nmiss; continue; }
          const double x = sc[0] * et[0] + sc[1] * et[1] + sc[2] * et[2];
          vt.push_back( it -> second ); vx.push_back( x ); vc.push_back( cent ); h2 -> Fill( it -> second, x );
      }
      std::cout << "truth events " << tmap.size() << " (duplicate evtseq " << ndup << "), reco selected " << nsel << ", joined " << vt.size() << ", without truth " << nmiss << ", segment not found " << nnoseg << std::endl; }
    if ( vt.size() < 100 ) { std::cout << "ERROR: too few joined events" << std::endl; return 1; }

    // truth slices, merged until min_ev
    std::vector<std::pair<int, int>> sl;
    { int b0 = -1; double n = 0;
      for ( int b = 1; b <= k_nt; ++b )
      {
          const double nb = h2 -> Integral( b, b, 0, -1 ); if ( nb <= 0 && b0 < 0 ) continue; if ( b0 < 0 ) { b0 = b; n = 0; } n += nb;
          if ( n >= min_ev || ( b - b0 + 1 >= 5 && n >= 100 ) ) { sl.push_back( { b0, b } ); b0 = -1; }   // at most 100 GeV wide once 100 events are in
      }
      if ( b0 >= 0 ) { double nt = 0; for ( int b = b0; b <= k_nt; ++b ) nt += h2 -> Integral( b, b, 0, -1 ); if ( nt >= 100 || sl.empty() ) sl.push_back( { b0, k_nt } ); } }
    const int ns = sl.size();
    TGraphErrors * g_mu = new TGraphErrors( ns ), * g_sig = new TGraphErrors( ns ), * g_sig2 = new TGraphErrors( ns ), * g_scale = new TGraphErrors( ns ), * g_rel = new TGraphErrors( ns );
    g_mu -> SetName( "g_mu" ); g_sig -> SetName( "g_sigma" ); g_sig2 -> SetName( "g_sigma2" ); g_scale -> SetName( "g_scale" ); g_rel -> SetName( "g_relsigma" );
    gSystem -> Exec( Form( "mkdir -p %s", outdir ) );
    const std::string base = std::string( outdir ) + "/map_" + tag;
    TFile * fo = TFile::Open( ( base + ".root" ).c_str(), "RECREATE" );
    if ( !fo || fo -> IsZombie() ) { std::cout << "ERROR: cannot write " << base << ".root" << std::endl; return 1; }
    std::ofstream txt( base + ".txt" );
    std::vector<std::string> rows; std::vector<double> stlo, sthi, stm, smu;
    for ( int i = 0; i < ns; ++i )
    {
        TH1D * hp = h2 -> ProjectionY( Form( "h_reco_slice%d", i ), sl[i].first, sl[i].second );
        const double tlo = h2 -> GetXaxis() -> GetBinLowEdge( sl[i].first ), thi = h2 -> GetXaxis() -> GetBinUpEdge( sl[i].second );
        double st = 0, n = 0; for ( size_t k = 0; k < vt.size(); ++k ) if ( vt[k] >= tlo && vt[k] < thi ) { st += vt[k]; n += 1; }
        const double tm = st / n;
        hp -> SetTitle( Form( "%.0f < E_{T}^{truth} < %.0f GeV", tlo, thi ) );
        double m = hp -> GetMean(), s = hp -> GetRMS();
        TF1 * fg = new TF1( Form( "f_gaus_slice%d", i ), "gaus", m - 2 * s, m + 2 * s );
        for ( int it = 0; it < 5; ++it ) { fg -> SetRange( m - 2 * s, m + 2 * s ); fg -> SetParameters( hp -> GetMaximum(), m, s ); hp -> Fit( fg, "QNR0" ); m = fg -> GetParameter( 1 ); s = std::fabs( fg -> GetParameter( 2 ) ); }
        double em = fg -> GetParError( 1 ), es = fg -> GetParError( 2 );
        if ( !( s > 0.2 * hp -> GetRMS() && s < 3 * hp -> GetRMS() && std::fabs( m - hp -> GetMean() ) < 3 * hp -> GetRMS() ) )   // failed fit: moments
        { m = hp -> GetMean(); s = hp -> GetRMS(); em = s / std::sqrt( std::max( 1.0, hp -> GetEntries() ) ); es = em / std::sqrt( 2.0 ); std::cout << "slice " << i << ": fit failed, moments used" << std::endl; }
        g_mu -> SetPoint( i, tm, m ); g_mu -> SetPointError( i, 0, em );
        g_scale -> SetPoint( i, tm, m / tm ); g_scale -> SetPointError( i, 0, em / tm );
        rows.push_back( Form( "%6.0f %6.0f %8.2f %7.0f %8.2f %7.3f %8.2f %6.2f", tlo, thi, tm, n, hp -> GetMean(), hp -> GetRMS(), m, em ) );
        stlo.push_back( tlo ); sthi.push_back( thi ); stm.push_back( tm ); smu.push_back( m ); (void) s; (void) es;
        fo -> cd(); hp -> Write(); fg -> Write();
    }
    const double flo = 0, fhi = h2 -> GetXaxis() -> GetBinUpEdge( sl.back().second );
    TF1 * f_mu = new TF1( "f_mu", "pol2", flo, fhi ), * f_s2 = new TF1( "f_sigma2", "pol2", flo, fhi );
    g_mu -> Fit( f_mu, "QN0" );
    // pass 2: width of the residual x - f_mu(t) per slice (removes the spread of t inside a slice)
    for ( int i = 0; i < ns; ++i )
    {
        TH1D hr0( Form( "h_resid_slice%d", i ), Form( "%.0f < E_{T}^{truth} < %.0f GeV;x - #mu(t) [GeV];events", stlo[i], sthi[i] ), 800, -400, 400 );
        for ( size_t k = 0; k < vt.size(); ++k ) if ( vt[k] >= stlo[i] && vt[k] < sthi[i] ) hr0.Fill( vx[k] - f_mu -> Eval( vt[k] ) );
        double m = hr0.GetMean(), s = hr0.GetRMS();
        TF1 fg( Form( "f_gres_slice%d", i ), "gaus", m - 2 * s, m + 2 * s );
        for ( int it = 0; it < 5; ++it ) { fg.SetRange( m - 2 * s, m + 2 * s ); fg.SetParameters( hr0.GetMaximum(), m, s ); hr0.Fit( &fg, "QNR0" ); m = fg.GetParameter( 1 ); s = std::fabs( fg.GetParameter( 2 ) ); }
        double es = fg.GetParError( 2 );
        if ( !( s > 0.2 * hr0.GetRMS() && s < 3 * hr0.GetRMS() ) ) { s = hr0.GetRMS(); es = s / std::sqrt( 2.0 * std::max( 1.0, hr0.GetEntries() ) ); std::cout << "slice " << i << ": residual fit failed, RMS used" << std::endl; }
        g_sig -> SetPoint( i, stm[i], s ); g_sig -> SetPointError( i, 0, es );
        g_sig2 -> SetPoint( i, stm[i], s * s ); g_sig2 -> SetPointError( i, 0, 2 * s * es );
        g_rel -> SetPoint( i, stm[i], s / smu[i] ); g_rel -> SetPointError( i, 0, es / smu[i] );
        rows[i] += Form( " %7.3f %6.3f %7.4f %7.4f %7.3f\n", s, es, smu[i] / stm[i], s / smu[i], hr0.GetRMS() );
        fo -> cd(); hr0.Write(); fg.Write();
    }
    g_sig2 -> Fit( f_s2, "QN0" );
    auto sig = [&]( double t ) { return std::sqrt( std::max( 0.0, f_s2 -> Eval( std::min( t, fhi ) ) ) ); };
    auto mu = [&]( double t ) { return f_mu -> Eval( std::min( t, fhi ) ); };

    txt << "# ue_truth_reco_map_v3, " << tag << ": HIJING truth sum E_T (status 1, no neutrinos, E/cosh(eta), "
        << ( use_vtx ? "particles pointing into the towers from the production vertex: et_truth_vtx[1]" : "|eta_p| < 1.1: et_truth" ) << ") -> reco sum "
        << ( unscaled ? Form( "E'_T = %.2f et_cemc + %.2f et_ihcal + %.2f et_ohcal (sumeT_corr, towers unscaled)", sc[0], sc[1], sc[2] ) : "E_T of the scaled towers (sumeT_corr sum)" ) << "\n";
    txt << "# MDC2 run-31 MB HIJING (0-20 fm), is_minbias, |z_vtx| < 60 cm; joined events " << vt.size() << "\n";
    txt << "# smearing: x = mu(t) + sigma(t) * gauss(0,1), mu(t) = p0 + p1 t + p2 t^2, sigma(t)^2 = q0 + q1 t + q2 t^2 (t clamped to <= " << fhi << " GeV)\n";
    txt << Form( "# MU %.6g %.6g %.6g\n# SIGMA2 %.6g %.6g %.6g\n", f_mu -> GetParameter( 0 ), f_mu -> GetParameter( 1 ), f_mu -> GetParameter( 2 ), f_s2 -> GetParameter( 0 ), f_s2 -> GetParameter( 1 ), f_s2 -> GetParameter( 2 ) );
    txt << Form( "# fit chi2/ndf: mu %.1f/%d, sigma2 %.1f/%d\n", f_mu -> GetChisquare(), f_mu -> GetNDF(), f_s2 -> GetChisquare(), f_s2 -> GetNDF() );
    txt << "# slices (Gaussian fits, iterated +-2 sigma; mu from x, sigma from x - mu_fit(t)): t_lo t_hi <t> n_ev mean_reco rms_reco mu err sigma err scale=mu/<t> sigma/mu rms_resid\n";
    for ( const auto & r : rows ) txt << r;

    // closure: smeared truth vs reco, all events and per data-like class of the simulation centrality
    TRandom3 rnd( 13122026 );
    const int k_nc = 4; const int clo[k_nc] = { 0, 10, 30, 50 }, chi[k_nc] = { 10, 30, 50, 90 };
    TH1D * hr = new TH1D( "h_reco", ";sum E_{T} [GeV];events", 210, -100, 2000 ), * hs = new TH1D( "h_smeared", ";sum E_{T} [GeV];events", 210, -100, 2000 );
    TH1D * hrc[k_nc], * hsc[k_nc];
    for ( int c = 0; c < k_nc; ++c ) { hrc[c] = new TH1D( Form( "h_reco_cent%d_%d", clo[c], chi[c] ), ";sum E_{T} [GeV];events", 210, -100, 2000 ); hsc[c] = new TH1D( Form( "h_smeared_cent%d_%d", clo[c], chi[c] ), ";sum E_{T} [GeV];events", 210, -100, 2000 ); }
    TH1D * hpull = new TH1D( "h_pull", ";(x_{reco} - #mu(t)) / #sigma(t);events", 120, -6, 6 );
    for ( size_t k = 0; k < vt.size(); ++k )
    {
        const double xs = mu( vt[k] ) + sig( vt[k] ) * rnd.Gaus( 0, 1 );
        hr -> Fill( vx[k] ); hs -> Fill( xs ); if ( sig( vt[k] ) > 0 ) hpull -> Fill( ( vx[k] - mu( vt[k] ) ) / sig( vt[k] ) );
        for ( int c = 0; c < k_nc; ++c ) if ( vc[k] >= clo[c] && vc[k] < chi[c] ) { hrc[c] -> Fill( vx[k] ); hsc[c] -> Fill( xs ); }
    }
    txt << Form( "# closure: <reco> %.2f rms %.2f | <smeared> %.2f rms %.2f | pull mean %.3f rms %.3f\n", hr -> GetMean(), hr -> GetRMS(), hs -> GetMean(), hs -> GetRMS(), hpull -> GetMean(), hpull -> GetRMS() );
    fo -> cd(); h2 -> Write(); g_mu -> Write(); g_sig -> Write(); g_sig2 -> Write(); g_scale -> Write(); g_rel -> Write(); f_mu -> Write(); f_s2 -> Write();
    hr -> Write(); hs -> Write(); hpull -> Write(); for ( int c = 0; c < k_nc; ++c ) { hrc[c] -> Write(); hsc[c] -> Write(); }
    fo -> Close(); txt.close();
    std::cout << "Wrote " << base << ".root and .txt" << std::endl;
    return 0;
}
#endif
