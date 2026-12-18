// refold_lead.C: refold cross check of the unfolding (SYS_RESPONSE_NONCLOSURE, docs/SYSTEMATICS_OPTIONS.md).
// Refolding by reco leading bin. Run from an unfolding directory:
//   root -l -b -q '$DIJET_ANA/macros/analysis/crosschecks/refold_lead.C(0, "nominal")'
// For each reco leading bin from 25 GeV: data (as unfolded), refolded / data at 1, 2, 3 and 10 iterations summed over the sub-leading
// bins, and the chi2 over the sub-leading bins (data errors) at each of those iterations. Last line: the 30.0-43.2 GeV chi2 as refold_diag.C.
// The (pT1, pT2) grid is written out here (15 bins from 7 GeV, ratio 1.19951) and must match binning_AA.config.
#ifndef _REFOLD_LEAD_C_
#define _REFOLD_LEAD_C_

void refold_lead( int c = 0, const char * sys = "nominal" )
{
    const int nb = 15, n2 = nb * nb; double ptb[nb + 1]; for ( int i = 0; i <= nb; ++i ) ptb[i] = 7. * TMath::Power( 1.19951, i );
    auto get = [&]( const char * file, const char * h ) { TFile * f = TFile::Open( file ); TH1 * o = (TH1 *) f->Get( h ); o->SetDirectory( 0 ); f->Close(); return o; };
    const TString U = Form( "unfolding_hists/unfolding_hists_AA_cent_%d_r03_%s.root", c, sys ), R = Form( "response_matrices/response_matrix_AA_cent_%d_r03_%s.root", c, sys );
    TH1D * hd = (TH1D *) get( U, "h_data_flat_pt1pt2" ), * hr = (TH1D *) get( R, "h_reco_flat_pt1pt2" ), * T = (TH1D *) get( R, "h_truth_flat_pt1pt2" ); TH2D * M = (TH2D *) get( R, "h_flat_response_pt1pt2" );
    std::vector< double > mr( n2, 0 ); for ( int r = 0; r < n2; ++r ) for ( int t = 0; t < n2; ++t ) mr[r] += M->GetBinContent( r + 1, t + 1 );
    auto lead = [&]( int k ) { return TMath::Max( k / nb, k % nb ); }; auto sub = [&]( int k ) { return TMath::Min( k / nb, k % nb ); };
    const int its[4] = { 0, 1, 2, 9 }; std::vector< std::vector< double > > F;
    for ( int it : its ) { TH1D * u = (TH1D *) get( U, Form( "h_flat_unfold_pt1pt2_%d", it ) ); std::vector< double > f( n2, 0 );
        for ( int t = 0; t < n2; ++t ) { const double tt = T->GetBinContent( t + 1 ); if ( !( tt > 0 ) ) continue; const double w = u->GetBinContent( t + 1 ) / tt; if ( w == 0 ) continue; for ( int r = 0; r < n2; ++r ) f[r] += M->GetBinContent( r + 1, t + 1 ) * w; }
        for ( int r = 0; r < n2; ++r ) { const double p = hr->GetBinContent( r + 1 ) > 0 ? mr[r] / hr->GetBinContent( r + 1 ) : 0; f[r] = p > 0 ? f[r] / p : 0; }   // divided by (1 - fake fraction)
        F.push_back( f ); }
    printf( "REFOLD cent %d %s: reco leading bin, data pairs, refolded / data at 1 / 2 / 3 / 10 iterations, chi2 over sub-leading bins at 1 / 2 / 3 / 10 (bins)\n", c, sys );
    double tot[4] = { 0, 0, 0, 0 };
    for ( int L = 7; L < 12; ++L )
    {
        double D = 0, S[4] = { 0, 0, 0, 0 }, chi[4] = { 0, 0, 0, 0 }; int n = 0;
        for ( int b = 0; b <= L; ++b ) { double d = 0, e2 = 0, v[4] = { 0, 0, 0, 0 };
            for ( int k = 0; k < n2; ++k ) if ( lead( k ) == L && sub( k ) == b ) { d += hd->GetBinContent( k + 1 ); e2 += hd->GetBinError( k + 1 ) * hd->GetBinError( k + 1 ); for ( int j = 0; j < 4; ++j ) v[j] += F[j][k]; }
            if ( !( d != 0 ) || !( e2 > 0 ) ) continue; ++n; D += d; for ( int j = 0; j < 4; ++j ) { S[j] += v[j]; chi[j] += ( v[j] - d ) * ( v[j] - d ) / e2; } }
        if ( n == 0 ) continue;
        printf( "REFOLD   %5.1f-%5.1f  %10.4g   %5.2f %5.2f %5.2f %5.2f   chi2 %7.1f %7.1f %7.1f %7.1f  (%d)\n", ptb[L], ptb[L + 1], D, S[0] / D, S[1] / D, S[2] / D, S[3] / D, chi[0], chi[1], chi[2], chi[3], n );
    }
    // 30.0-43.2 GeV summed over the two leading bins per sub-leading bin, as refold_diag.C
    double chi[4] = { 0, 0, 0, 0 }; int n = 0;
    for ( int b = 1; b < 10; ++b ) { double d = 0, e2 = 0, v[4] = { 0, 0, 0, 0 };
        for ( int k = 0; k < n2; ++k ) if ( lead( k ) >= 8 && lead( k ) < 10 && sub( k ) == b ) { d += hd->GetBinContent( k + 1 ); e2 += hd->GetBinError( k + 1 ) * hd->GetBinError( k + 1 ); for ( int j = 0; j < 4; ++j ) v[j] += F[j][k]; }
        if ( !( d != 0 ) ) continue; ++n; for ( int j = 0; j < 4; ++j ) chi[j] += ( v[j] - d ) * ( v[j] - d ) / e2; }
    printf( "REFOLD   30.0-43.2 GeV, %d sub-leading bins: chi2 at 1 / 2 / 3 / 10 iterations %.1f / %.1f / %.1f / %.1f\n", n, chi[0], chi[1], chi[2], chi[3] );
}

#endif
