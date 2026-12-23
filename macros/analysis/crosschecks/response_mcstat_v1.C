#ifndef _RESPONSE_MCSTAT_V1_C_
#define _RESPONSE_MCSTAT_V1_C_

// response_mcstat_v1.C: statistical precision of the simulated response per reco (pT1, pT2) cell, and the refold chi2 of
//   response_diag_v1 with that precision added to the data errors. Diagnostic only.
// Inputs: the PRIMER2 response file of a run (h_flat_response_pt1pt2 = matched fills, x reco, y truth; h_flat_fake_by_truth_pt1pt2 =
//   fakes, last y bin = truth outside the binning) and the response_diag_v1 output <diagdir>/<label>_c<c>.root (h_data, h_refold,
//   h_pull_refold; TH2 bin (r + 1, s + 1) for flat index r * 15 + s).
// Output: text on stdout (redirect to a file). Per cell: weighted sum of the reco row of the response (matched + fakes), its relative
//   error sqrt(sum w^2) / sum, the effective number of events sum^2 / sum w^2, and the pull with and without the simulation error.
// Approximation (stated in the output): the relative error is that of the unweighted PRIMER2 row; the prior weights of the final
//   response and the truth-bin normalization of the fold are not propagated. It shows where the simulation is thin, not an exact error.

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>

#include <cmath>
#include <iostream>
#include <string>

int response_mcstat_v1( const std::string & rundir = "."
                      , const std::string & diagdir = "."
                      , const std::string & label = "nominal" )
{
    const int nbins = 15;
    const int nb2 = nbins * nbins;
    for ( int cent = 0; cent < 4; ++cent )
    {
        auto * fr = TFile::Open( Form( "%s/response_matrices/response_matrix_AA_cent_%d_r03_PRIMER2_nominal.root", rundir.c_str(), cent ) );
        auto * fd = TFile::Open( Form( "%s/%s_c%d.root", diagdir.c_str(), label.c_str(), cent ) );
        if ( !fr || fr -> IsZombie() || !fd || fd -> IsZombie() ) { std::cout << "class " << cent << ": input missing" << std::endl; return 1; }
        auto * R = dynamic_cast< TH2D * >( fr -> Get( "h_flat_response_pt1pt2" ) );
        auto * F = dynamic_cast< TH2D * >( fr -> Get( "h_flat_fake_by_truth_pt1pt2" ) );
        auto * hd = dynamic_cast< TH2D * >( fd -> Get( "h_data" ) );
        auto * hr = dynamic_cast< TH2D * >( fd -> Get( "h_refold" ) );
        auto * hp = dynamic_cast< TH2D * >( fd -> Get( "h_pull_refold" ) );
        if ( !R || !F || !hd || !hr || !hp ) { std::cout << "class " << cent << ": histograms missing" << std::endl; return 1; }

        double chi_d = 0.0;
        double chi_dm = 0.0;
        int n = 0;
        std::cout << "MCSTAT " << label << " c" << cent << ": row col | sum_w  rel_err  N_eff | data refold | pull(data) pull(data+sim)" << std::endl;
        for ( int k = 0; k < nb2; ++k )
        {
            const int r = k / nbins;
            const int s = k % nbins;
            if ( s > r ) { continue; }
            const double d = hd -> GetBinContent( r + 1, s + 1 );
            const double ed = hd -> GetBinError( r + 1, s + 1 );
            const double rf = hr -> GetBinContent( r + 1, s + 1 );
            const double p = hp -> GetBinContent( r + 1, s + 1 );
            if ( ed <= 0.0 || p == 0.0 ) { continue; }
            double sw = 0.0;
            double sw2 = 0.0;
            for ( int j = 1; j <= nb2; ++j ) { sw += R -> GetBinContent( k + 1, j ); sw2 += std::pow( R -> GetBinError( k + 1, j ), 2 ); }
            for ( int j = 1; j <= nb2 + 1; ++j ) { sw += F -> GetBinContent( k + 1, j ); sw2 += std::pow( F -> GetBinError( k + 1, j ), 2 ); }
            const double rel = ( sw > 0.0 ? std::sqrt( sw2 ) / sw : 0.0 );
            const double neff = ( sw2 > 0.0 ? sw * sw / sw2 : 0.0 );
            const double em = rel * rf;
            const double p2 = ( d - rf ) / std::sqrt( ed * ed + em * em );
            chi_d += p * p;
            chi_dm += p2 * p2;
            ++n;
            if ( r >= 7 && r <= 10 )
            {
                std::cout << Form( "  %2d %2d | %10.4g %6.3f %8.1f | %9.4g %9.4g | %+7.2f %+7.2f", r, s, sw, rel, neff, d, rf, p, p2 ) << std::endl;
            }
        }
        std::cout << Form( "MCSUM %s c%d: refold chi2 data errors only %.1f / %d cells; with the simulation error added %.1f", label.c_str(), cent, chi_d, n, chi_dm ) << std::endl;
        fr -> Close();
        fd -> Close();
    }
    return 0;
}

#endif
