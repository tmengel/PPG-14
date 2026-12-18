// Sigma curves against the number of Bayes iterations for one unfolded result of a run directory, in the form of the iteration scan
// (figures/xjIterationPlot_talk.C): sigma_sim (response toys), sigma_data (data toys), sigma_bin-by-bin = |x_J(i) / x_J(i-1) - 1| and
// their quadrature sum sigma_conv, yield-weighted over the x_J bins of the leading range 30.0-43.2 GeV (x_J > 0.28, bins above 5 % of
// the peak). 2026-12-04 (user): the prior target of the one-update chain is the unweighted-prior result (name "PRIMER2_nominal") at the
// number of iterations with the smallest sigma_conv; ../run_one_update.sh reads the line "CHOSEN <class> <iterations>".
//   from a run directory:  root -l -b -q '$DIJET_ANA/macros/analysis/prior/primer_iteration_sigma.C("<config>", <class 0-3, -1 = all>, "PRIMER2_nominal", "<out.txt>")'
// Needs unfolding_hists_AA_cent_<c>_r03_<name>.root and the toys uncertainties/{uncertainties,datastat}_AA_cent_<c>_r03_<name>.root.
#ifndef _PRIMER_ITERATION_SIGMA_C_
#define _PRIMER_ITERATION_SIGMA_C_

#include <dijetana/read_binning.h>
#include <dijetana/histo_opps.h>
int primer_iteration_sigma( const char * config, const int cent = -1, const char * name = "PRIMER2_nominal", const char * out = "", const int range = 1 )
{
    read_binning rb( config ); const int nbins = rb.get_nbins(); float fpt[64], fxj[64]; rb.get_pt_bins( fpt ); rb.get_xj_bins( fxj );
    std::vector<double> ptb( nbins + 1 ), xjb( nbins + 1 ); for ( int i = 0; i <= nbins; ++i ) { ptb[i] = fpt[i]; xjb[i] = fxj[i]; }
    const int sub_bin = rb.get_measure_subleading_bin(), r0 = rb.get_measure_region( range ), r1 = rb.get_measure_region( range + 1 ); const int nit = 10;
    auto get_xj = [&]( int c, int it ) -> TH1D *
    {
        TFile * f = TFile::Open( Form( "unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", c, name ) ); if ( !f || f->IsZombie() ) return nullptr;
        TH1D * hf = (TH1D *) f->Get( Form( "h_flat_unfold_pt1pt2_%d", it ) ); if ( !hf ) { f->Close(); return nullptr; }
        TH2D * h2 = new TH2D( Form( "h2_%d_%d", c, it ), "", nbins, ptb.data(), nbins, ptb.data() ); h2->SetDirectory( 0 );
        for ( int ib = 0; ib < nbins * nbins; ++ib ) h2->SetBinContent( h2->GetBin( ib / nbins + 1, ib % nbins + 1 ), hf->GetBinContent( ib + 1 ) );
        TH1D * hx = new TH1D( Form( "hx_%d_%d", c, it ), "", nbins, xjb.data() ); hx->SetDirectory( 0 ); histo_opps::project_xj( h2, hx, nbins, r0, r1, sub_bin, nbins - 2 ); f->Close(); delete h2;
        double s = 0; for ( int b = 1; b <= nbins; ++b ) s += hx->GetBinContent( b ); if ( s > 0 ) for ( int b = 1; b <= nbins; ++b ) hx->SetBinContent( b, hx->GetBinContent( b ) / ( s * hx->GetBinWidth( b ) ) ); return hx;
    };
    bool missing = false;
    auto rel = [&]( const char * fn, int c, int it, int b ) -> double
    {
        TFile * f = TFile::Open( Form( "uncertainties/%s_AA_cent_%d_r03_%s.root", fn, c, name ) ); if ( !f || f->IsZombie() ) { missing = true; return 0.; }
        TProfile * p = (TProfile *) f->Get( Form( "hp_xj_range_%d_%d", range, it ) ); if ( !p ) missing = true;
        const double v = ( p && p->GetBinContent( b ) > 0 ) ? p->GetBinError( b ) / p->GetBinContent( b ) : 0.; f->Close(); return v;
    };
    FILE * txt = ( out && out[0] ) ? fopen( out, "w" ) : nullptr;
    auto both = [&]( const char * line ) { printf( "%s\n", line ); if ( txt ) fprintf( txt, "%s\n", line ); };
    const int ce[5] = { 0, 10, 30, 50, 90 };
    for ( int c = ( cent < 0 ? 0 : cent ); c <= ( cent < 0 ? 3 : cent ); ++c )
    {
        TH1D * hprev = nullptr; double best = 1e9; int ibest = 0;
        both( Form( "%s, %d-%d %%: yield-weighted percent, leading 30.0-43.2 GeV", name, ce[c], ce[c + 1] ) ); both( "  iterations   sim    data   bin-by-bin   conv" );
        for ( int it = 0; it < nit; ++it )
        {
            TH1D * h = get_xj( c, it ); if ( !h ) { std::cerr << "missing unfolded result, class " << c << " iteration " << it + 1 << std::endl; if ( txt ) fclose( txt ); return 1; }
            double sw = 0, s[3] = { 0, 0, 0 }, peak = 0; for ( int b = 1; b <= nbins; ++b ) peak = TMath::Max( peak, h->GetBinContent( b ) );
            for ( int b = 1; b <= nbins; ++b )
            {
                const double n = h->GetBinContent( b ); if ( h->GetBinCenter( b ) < 0.281 || n < 0.05 * peak ) continue; const double w = n * h->GetBinWidth( b ); sw += w;
                s[0] += w * rel( "uncertainties", c, it, b ); s[1] += w * rel( "datastat", c, it, b ); if ( hprev && hprev->GetBinContent( b ) > 0 ) s[2] += w * std::fabs( n / hprev->GetBinContent( b ) - 1 );
            }
            if ( missing ) { std::cerr << "missing toys for " << name << ", class " << c << std::endl; if ( txt ) fclose( txt ); return 1; }
            for ( int k = 0; k < 3; ++k ) s[k] = sw > 0 ? 100 * s[k] / sw : 0; const double conv = std::sqrt( s[0] * s[0] + s[1] * s[1] + s[2] * s[2] );
            if ( it > 0 && conv < best ) { best = conv; ibest = it + 1; }
            both( it > 0 ? Form( "     %2d      %5.1f   %5.1f    %5.1f     %5.1f", it + 1, s[0], s[1], s[2], conv ) : Form( "     %2d      %5.1f   %5.1f        -         -", it + 1, s[0], s[1] ) ); hprev = h;
        }
        both( Form( "  smallest sigma_conv: %.1f %% at %d iterations", best, ibest ) ); both( Form( "CHOSEN %d %d", c, ibest ) );
    }
    if ( txt ) fclose( txt ); return 0;
}

#endif
