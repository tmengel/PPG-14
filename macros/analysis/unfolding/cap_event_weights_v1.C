#ifndef _CAP_EVENT_WEIGHTS_V1_C_
#define _CAP_EVENT_WEIGHTS_V1_C_
// cap_event_weights_v1.C (2026-12-24): caps an event-weight histogram of a run directory (vertex/vertex_reweight_*.root: h_mbd_reweight,
// sumeT/sumeT_reweight_*.root: h_sumeT_reweight) at <wmax>. The weights are bin-by-bin data / simulation ratios; in sparse bins (vertex
// edges, sum-E_T tails) single ratios reach 10^2-10^3 and single simulated events then carry most of a response cell. The uncapped
// histogram is kept in the same file as <hist>_raw. Used by final_v2_chain_v8.sh (cross check; the published result has no cap).
//   root -l -b -q 'cap_event_weights_v1.C("vertex/vertex_reweight_AA_cent_0_r03_nominal.root","h_mbd_reweight",3.0)'
#include <TFile.h>
#include <TH1.h>

#include <iostream>
#include <string>

int cap_event_weights_v1( const std::string & file, const std::string & hist, const double wmax )
{
    auto * f = TFile::Open( file.c_str(), "UPDATE" );
    auto * h = f && !f -> IsZombie() ? static_cast< TH1 * >( f -> Get( hist.c_str() ) ) : nullptr;
    if ( !h || f -> Get( ( hist + "_raw" ).c_str() ) )
    {
        std::cout << "ERROR: cap_event_weights_v1 " << file << ": no " << hist << " or already capped" << std::endl;
        return 1;
    }
    auto * raw = static_cast< TH1 * >( h -> Clone( ( hist + "_raw" ).c_str() ) );
    int n = 0;
    double mx = 0;
    for ( int b = 0; b <= h -> GetNbinsX() + 1; ++b )
    {
        mx = std::max( mx, h -> GetBinContent( b ) );
        if ( h -> GetBinContent( b ) > wmax )
        {
            h -> SetBinContent( b, wmax );
            ++n;
        }
    }
    raw -> Write();
    h -> Write( hist.c_str(), TObject::kOverwrite );
    f -> Close();
    std::cout << "WCAP " << file << " " << hist << ": " << n << " bins capped at " << wmax << " (largest weight " << mx << ")" << std::endl;
    return 0;
}

#endif
