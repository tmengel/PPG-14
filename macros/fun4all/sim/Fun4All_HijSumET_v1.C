#ifndef _FUN4ALL_HIJSUMET_V1_C_
#define _FUN4ALL_HIJSUMET_V1_C_

// HIJING-only reco sum E_T per embedded event from one embedded DST (Tanner's order of 12-13, step 4).
// Same tower state as the tree maker Fun4All_DijetTree_Embed_v2.C up to the retowering, without HijingTowerScale:
//   EmcalMask (data run 54424, as the embed_v002 campaign) on TOWERINFO_CALIB_CEMC -> HijStatusCopy (status of the
//   combined towers onto TOWERINFO_CALIB_HIJ_*) -> RetowerCEMC for TOWERINFO_CALIB and TOWERINFO_CALIB_HIJ with the
//   settings of HIJetReco.C (frac_cut 1, no rescale) -> HijSumETTree (calc_sumeT per layer, MBD vertex).
// Output tree "hij" (HijSumET.h). Environment: setup.sh (install/ana.589; the stored parts were made with the development build ana.589_rho6).
//   root -l -b -q 'Fun4All_HijSumET_v1.C(0, "DST_EMBEDCALO_Jet30_...root", 1, "hij.root", "emcal_mask_54424.root")'

#include "HijSumET.h"
#include <dijetana/EmcalMask.h>

#include <ffamodules/CDBInterface.h>
#include <ffamodules/FlagHandler.h>

#include <fun4all/Fun4AllDstInputManager.h>
#include <fun4all/Fun4AllRunNodeInputManager.h>
#include <fun4all/Fun4AllServer.h>

#include <jetbackground/RetowerCEMC.h>

#include <phool/recoConsts.h>

#include <TSystem.h>

#include <iostream>
#include <string>

R__LOAD_LIBRARY( libfun4all.so )
R__LOAD_LIBRARY( libffamodules.so )
R__LOAD_LIBRARY( libcalo_io.so )
R__LOAD_LIBRARY( libglobalvertex.so )
R__LOAD_LIBRARY( libjetbackground.so )
R__LOAD_LIBRARY( libmyana.so )

void Fun4All_HijSumET_v1(
    const int nEvents              = 0,
    const std::string & infile     = "DST_EMBEDCALO_Jet30_sHijing_0_20fm-0000000031-000000-0.root",
    const int segment              = 0,
    const std::string & outfile    = "hij.root",
    const std::string & emcal_mask = "" )
{
    auto * se = Fun4AllServer::instance();
    se -> Verbosity( 0 );
    auto * rc = recoConsts::instance();
    rc -> set_StringFlag( "CDB_GLOBALTAG", "MDC2" );
    rc -> set_uint64Flag( "TIMESTAMP", 31 );
    CDBInterface::instance() -> Verbosity( 0 );
    se -> registerSubsystem( new FlagHandler() );
    auto * in = new Fun4AllDstInputManager( "DSTINPUT" );
    in -> AddFile( infile );
    se -> registerInputManager( in );
    auto * ingeom = new Fun4AllRunNodeInputManager( "DST_GEO" );
    ingeom -> AddFile( CDBInterface::instance() -> getUrl( "calo_geo" ) );
    se -> registerInputManager( ingeom );

    if ( !emcal_mask.empty() )
    {
        se -> registerSubsystem( new EmcalMask( emcal_mask ) );
    }
    se -> registerSubsystem( new HijStatusCopy() );
    for ( const std::string & prefix : { "TOWERINFO_CALIB", "TOWERINFO_CALIB_HIJ" } )
    {
        auto * rcemc = new RetowerCEMC( "RetowerCEMC_" + prefix );
        rcemc -> set_towerinfo( true );
        rcemc -> set_frac_cut( 1 );
        rcemc -> set_do_rescale( false );
        rcemc -> set_towerNodePrefix( prefix );
        se -> registerSubsystem( rcemc );
    }
    se -> registerSubsystem( new HijSumETTree( outfile, segment ) );

    se -> run( nEvents );
    se -> End();
    delete se;
    std::cout << "Done4All" << std::endl;
    gSystem -> Exit( 0 );
}

#endif
