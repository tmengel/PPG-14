#ifndef _DIJETUTILS_H_
#define _DIJETUTILS_H_

// DijetUtils: small helpers shared by the preprocessing macros (data pass, centrality calibration, matching), so that
// the jet acceptance, the list reading and the neighbour-table centrality exist once.
//   accept_jet_eta        z-vertex dependent calorimeter acceptance of a jet of radius R (same numbers as
//                         AnaUtils::accept_jet_eta of the tree maker; kept in single precision exactly as the macros had it)
//   delta_phi, delta_r    angular distances
//   split, read_list      comma-separated options and list files (one entry per line, empty lines skipped)
//   AnalysisConfig        values of configs/analysis.config ($ANALYSIS_CONFIG); a missing file or key stops the macro
//   centrality_class      class index from the class edges of the config
//   InsituCorrection      in-situ JES divisor of data jets, per jet from the CDB file or a constant
//   CentNeighbourTable    centrality class of the nine late runs from the calibration of their nearest neighbour run
//                         (tables of macros/preprocessing/data/centcalib_table.C)

#include <TEnv.h>
#include <TF1.h>
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TString.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace DijetUtils
{
    // |z| edges and radii of EMCal, inner HCal, outer HCal [cm]
    inline bool accept_jet_eta( float eta, float zvrtx, float jet_R = 0.3 )
    {
        const float calo_abs_z[ 3 ] = { 130.23, 170.299, 301.683 };
        const float calo_radius[ 3 ] = { 93.5, 127.503, 225.87 };
        float lo = -999;
        float hi = 999;
        for ( int i = 0; i < 3; ++i )
        {
            lo = std::max( lo, std::asinh( ( -calo_abs_z[ i ] - zvrtx ) / calo_radius[ i ] ) );
            hi = std::min( hi, std::asinh( ( calo_abs_z[ i ] - zvrtx ) / calo_radius[ i ] ) );
        }
        return eta >= lo + jet_R && eta <= hi - jet_R;
    }

    inline float delta_phi( float phi1, float phi2 )
    {
        float dphi = std::fabs( phi1 - phi2 );
        if ( dphi > M_PI )
        {
            dphi = 2 * M_PI - dphi;
        }
        return dphi;
    }

    inline float delta_r( float eta1, float phi1, float eta2, float phi2 )
    {
        const float dphi = delta_phi( phi1, phi2 );
        return std::sqrt( ( eta1 - eta2 ) * ( eta1 - eta2 ) + dphi * dphi );
    }

    inline std::vector< std::string > split( const std::string & text, char separator = ',' )
    {
        std::vector< std::string > words;
        std::stringstream stream( text );
        std::string word;
        while ( std::getline( stream, word, separator ) )
        {
            if ( !word.empty() )
            {
                words.push_back( word );
            }
        }
        return words;
    }

    // lines of a list file; a name ending in .root is returned as the only entry
    inline std::vector< std::string > read_list( const std::string & name )
    {
        std::vector< std::string > lines;
        if ( name.size() > 5 && name.compare( name.size() - 5, 5, ".root" ) == 0 )
        {
            lines.push_back( name );
            return lines;
        }
        std::ifstream in( name );
        std::string line;
        while ( std::getline( in, line ) )
        {
            if ( !line.empty() )
            {
                lines.push_back( line );
            }
        }
        return lines;
    }

    // Values of the analysis from the file named by the environment variable ANALYSIS_CONFIG (setup.sh).
    // No defaults: a missing file or key ends the macro with exit code 9.
    // ANALYSIS_CONFIG_OVERRIDE (optional) names a second file whose keys replace those of the first one; setup.sh sets
    // it to configs/stored_result.config in the mode DIJET_MODE=stored (the settings of the stored result of 2026-12-15).
    class AnalysisConfig
    {
     public:
        AnalysisConfig()
        {
            const char * name = gSystem -> Getenv( "ANALYSIS_CONFIG" );
            if ( !name || m_env.ReadFile( name, kEnvUser ) != 0 )
            {
                std::cout << "ERROR: cannot read the analysis config (ANALYSIS_CONFIG = " << ( name ? name : "not set" ) << ")" << std::endl;
                std::exit( 9 );
            }
            std::cout << "analysis config " << name << std::endl;
            const char * override_name = gSystem -> Getenv( "ANALYSIS_CONFIG_OVERRIDE" );
            if ( override_name && override_name[ 0 ] != 0 )
            {
                if ( m_env.ReadFile( override_name, kEnvLocal ) != 0 )
                {
                    std::cout << "ERROR: cannot read the override config " << override_name << std::endl;
                    std::exit( 9 );
                }
                std::cout << "analysis config override " << override_name << std::endl;
            }
        }

        bool defined( const std::string & key ) const
        {
            return m_env.Defined( key.c_str() );
        }

        double get( const std::string & key ) const
        {
            require( key );
            const double value = m_env.GetValue( key.c_str(), 0.0 );
            std::cout << "  " << key << " = " << value << std::endl;
            return value;
        }

        std::string get_string( const std::string & key ) const
        {
            require( key );
            const std::string value = TString( m_env.GetValue( key.c_str(), "" ) ).Strip( TString::kBoth ).Data();
            std::cout << "  " << key << " = " << value << std::endl;
            return value;
        }

        // comma-separated numbers
        std::vector< double > get_list( const std::string & key ) const
        {
            std::vector< double > values;
            for ( const auto & word : split( get_string( key ) ) )
            {
                values.push_back( std::atof( word.c_str() ) );
            }
            return values;
        }

        // a file of the config: a relative name is below $DIJET_ANA
        std::string get_path( const std::string & key ) const
        {
            const std::string value = get_string( key );
            if ( value.empty() || value[ 0 ] == '/' )
            {
                return value;
            }
            const char * base = gSystem -> Getenv( "DIJET_ANA" );
            if ( !base )
            {
                std::cout << "ERROR: DIJET_ANA is not set (needed for " << key << ")" << std::endl;
                std::exit( 9 );
            }
            return std::string( base ) + "/" + value;
        }

     private:
        void require( const std::string & key ) const
        {
            if ( !m_env.Defined( key.c_str() ) )
            {
                std::cout << "ERROR: key " << key << " is not in the analysis config" << std::endl;
                std::exit( 9 );
            }
        }

        mutable TEnv m_env;
    };

    // Centrality class ( 0 .. number of classes - 1 ) of a centrality percentile from the class edges CENTRALITY_EDGES
    // of the analysis config ( lower edge included, upper edge excluded ); -1 outside
    inline int centrality_class( float centrality, const std::vector< double > & edges )
    {
        for ( size_t i = 0; i + 1 < edges.size(); ++i )
        {
            if ( centrality >= edges[ i ] && centrality < edges[ i + 1 ] )
            {
                return i;
            }
        }
        return -1;
    }

    // In-situ correction of the jet energy scale: the EM-fraction-calibrated pT of a DATA jet is DIVIDED by it.
    // Never applied to simulation and never a multiplication. Keys of the analysis config:
    //   INSITU_SOURCE   file: the function INSITU_FUNCTION ( "%02d" = 10 x JET_RADIUS ) of INSITU_FILE, evaluated
    //                   for every jet at its calibrated pT ( the pT before this step ). Outside the range of the
    //                   function the value at the nearer end is used; the number of such jets is counted.
    //                   constant: INSITU_DIVISOR for every jet ( the stored result of 2026-12-15 ).
    class InsituCorrection
    {
     public:
        explicit InsituCorrection( const AnalysisConfig & config )
        {
            const std::string source = config.get_string( "INSITU_SOURCE" );
            if ( source == "constant" )
            {
                m_constant = config.get( "INSITU_DIVISOR" );
            }
            else if ( source == "file" )
            {
                const std::string file_name = config.get_path( "INSITU_FILE" );
                const std::string function_name = Form( config.get_string( "INSITU_FUNCTION" ).c_str(), (int) std::lround( 10.0 * config.get( "JET_RADIUS" ) ) );
                TFile * file = TFile::Open( file_name.c_str(), "READ" );
                TF1 * function = ( file && !file -> IsZombie() ) ? dynamic_cast< TF1 * >( file -> Get( function_name.c_str() ) ) : nullptr;
                if ( !function )
                {
                    std::cout << "ERROR: no function " << function_name << " in " << file_name << std::endl;
                    std::exit( 9 );
                }
                m_function = (TF1 *) function -> Clone( "insitu_function" );
                m_low = m_function -> GetXmin();
                m_high = m_function -> GetXmax();
                file -> Close();
                std::cout << "  in-situ divisor " << function_name << " of " << file_name << ", range " << m_low << " - " << m_high << " GeV" << std::endl;
            }
            else
            {
                std::cout << "ERROR: INSITU_SOURCE must be file or constant, not " << source << std::endl;
                std::exit( 9 );
            }
            if ( !( divisor( 30.0 ) > 0.5 && divisor( 30.0 ) < 1.5 ) )
            {
                std::cout << "ERROR: in-situ divisor " << divisor( 30.0 ) << " at 30 GeV" << std::endl;
                std::exit( 9 );
            }
        }

        double divisor( double pt_calib ) const
        {
            if ( !m_function )
            {
                return m_constant;
            }
            return m_function -> Eval( std::min( m_high, std::max( m_low, pt_calib ) ) );
        }

        // calibrated pT -> pT after the in-situ correction
        float apply( float pt_calib ) const
        {
            if ( !m_function )
            {
                return pt_calib / m_constant;
            }
            ++m_jets;
            if ( pt_calib < m_low ) { ++m_below; }
            if ( pt_calib > m_high ) { ++m_above; }
            return pt_calib / divisor( pt_calib );
        }

        void print_summary() const
        {
            if ( m_function )
            {
                std::cout << "in-situ correction: " << m_jets << " jets, " << m_below << " below " << m_low << " GeV and " << m_above << " above " << m_high
                          << " GeV ( value at the end of the range used )" << std::endl;
            }
        }

     private:
        float m_constant { 0.0 };
        TF1 * m_function { nullptr };
        double m_low { 0.0 };
        double m_high { 0.0 };
        mutable long m_jets { 0 };
        mutable long m_below { 0 };
        mutable long m_above { 0 };
    };

    // Centrality of the runs without an own calibration. The table file holds, per calibrated run and bunch class
    // (0, 1, 2 and 3 = all classes), h_above_<run>_b<class> ( z bin, charge ): number of minimum-bias events with more
    // MBD charge, and h_fcls_<run>_b<class> ( z bin, class ): cumulative fraction of events up to that class; nn_map
    // lists "<run>:<neighbour run>". The class of an event is the smallest class whose cumulative fraction reaches the
    // fraction of neighbour events with more charge (same z bin, same bunch class).
    class CentNeighbourTable
    {
     public:
        // false if the file has no nn_map or a table is missing
        bool load( const std::string & file_name )
        {
            TFile * file = TFile::Open( file_name.c_str() );
            auto * nn_map = file ? dynamic_cast< TNamed * >( file -> Get( "nn_map" ) ) : nullptr;
            if ( !nn_map )
            {
                std::cout << "ERROR: no nn_map in " << file_name << std::endl;
                return false;
            }
            std::stringstream pairs( nn_map -> GetTitle() );
            std::string pair;
            while ( pairs >> pair )
            {
                const int run = std::stoi( pair.substr( 0, pair.find( ':' ) ) );
                const int neighbour = std::stoi( pair.substr( pair.find( ':' ) + 1 ) );
                for ( int bunch = 0; bunch < 4; ++bunch )
                {
                    auto * h_above = dynamic_cast< TH2D * >( file -> Get( Form( "h_above_%d_b%d", neighbour, bunch ) ) );
                    auto * h_fcls = dynamic_cast< TH2D * >( file -> Get( Form( "h_fcls_%d_b%d", neighbour, bunch ) ) );
                    if ( !h_above || !h_fcls )
                    {
                        std::cout << "ERROR: no table of run " << neighbour << " bunch class " << bunch << " in " << file_name << std::endl;
                        return false;
                    }
                    Table table;
                    table.above.assign( h_above -> GetNbinsX(), std::vector< double >( h_above -> GetNbinsY() ) );
                    table.fcls.assign( h_fcls -> GetNbinsX(), std::vector< double >( h_fcls -> GetNbinsY() ) );
                    for ( int iz = 0; iz < h_above -> GetNbinsX(); ++iz )
                    {
                        for ( int k = 0; k < h_above -> GetNbinsY(); ++k )
                        {
                            table.above[ iz ][ k ] = h_above -> GetBinContent( iz + 1, k + 1 );
                        }
                        for ( int k = 0; k < h_fcls -> GetNbinsY(); ++k )
                        {
                            table.fcls[ iz ][ k ] = h_fcls -> GetBinContent( iz + 1, k + 1 );
                        }
                    }
                    m_tables[ run ].push_back( table );
                }
                std::cout << "centrality of run " << run << " from the table of run " << neighbour << std::endl;
            }
            file -> Close();
            delete file;
            return true;
        }

        bool has_run( int run ) const { return m_tables.contains( run ); }

        // class (1-100 scale of the table) of an event with charge q = mbd_q_N + mbd_q_S. The table of the event's own
        // bunch class is used; the pooled one for other classes and where the bunch-class table has fewer than 1000
        // events in the z bin (outer bins: there the quantile noise exceeds the ~1 % satellite shift of the charge).
        int cent_class( int run, int bunch, float zvrtx, float charge ) const
        {
            const std::vector< Table > & tables = m_tables.at( run );
            const int n_z = tables[ 3 ].above.size();
            const int iz = std::clamp( static_cast< int >( ( zvrtx + 60 ) / ( 120.0 / n_z ) ), 0, n_z - 1 );
            const int use = ( bunch >= 0 && bunch <= 2 && tables[ bunch ].above[ iz ][ 0 ] >= k_min_events ) ? bunch : 3;
            const Table & table = tables[ use ];
            const std::vector< double > & above = table.above[ iz ];
            const int n_charge = above.size() - 1;
            double n_above = 0;
            if ( charge <= 0 )
            {
                n_above = above[ 0 ];
            }
            else if ( charge < n_charge )
            {
                const int k = static_cast< int >( charge );
                n_above = above[ k ] - ( charge - k ) * ( above[ k ] - above[ k + 1 ] );
            }
            const double fraction = above[ 0 ] > 0 ? n_above / above[ 0 ] : 1;
            const int n_class = table.fcls[ iz ].size() - 1;
            for ( int c = 1; c <= n_class; ++c )
            {
                if ( table.fcls[ iz ][ c ] >= fraction )
                {
                    return c;
                }
            }
            return n_class;
        }

     private:
        struct Table
        {
            std::vector< std::vector< double > > above;
            std::vector< std::vector< double > > fcls;
        };
        static constexpr double k_min_events { 1000 };
        std::map< int, std::vector< Table > > m_tables;   // run -> tables of its neighbour: bunch class 0, 1, 2, pooled
    };
}   // namespace DijetUtils

#endif
