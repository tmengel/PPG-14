#ifndef _ROOT_DIGEST_C_
#define _ROOT_DIGEST_C_

// root_digest.C: content record of a ROOT file, one line per object, for the benchmark of the cleanup
// (scripts/benchmark.sh). Two files with the same record have the same content; the record does not
// depend on the file's creation date, compression or key order.
//   histograms (TH1 / TH2 / TH3 / TProfile): entries, integral with under- and overflow, MD5 of the axis
//       edges, of all bin contents and of all bin errors (every cell, bit-exact doubles)
//   trees: entries and one MD5 per leaf over the values of all entries (TTreeFormula, so vectors are covered);
//       max_entries > 0 limits the entries read (the record says so)
//   TGraph, TF1, TVectorD, TMatrixD, TObjString, TNamed, TParameter: MD5 of the numbers / the text
//   RooUnfoldResponse and anything else with a dictionary: MD5 of the streamed object
// Input:  a ROOT file. Output: text on stdout, lines starting with "OBJ", sorted by the caller.
// Run:    root -l -b -q 'root_digest.C+("file.root")'      (load libRooUnfold first for response files)

#include <TAxis.h>
#include <TBufferFile.h>
#include <TClass.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TKey.h>
#include <TLeaf.h>
#include <TMD5.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TObjString.h>
#include <TProfile.h>
#include <TTree.h>
#include <TTreeFormula.h>
#include <TVectorD.h>

#include <iomanip>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

int root_digest( const std::string & infile = "", const long long max_entries = 0 )
{
    auto * f = TFile::Open( infile.c_str(), "READ" );
    if( !f || f -> IsZombie() )
    {
        std::cout << "ERROR: cannot open " << infile << std::endl;
        return 1;
    }

    const auto add_doubles = []( TMD5 & md5, const std::vector< double > & v )
    {
        if( !v.empty() )
        {
            md5.Update( reinterpret_cast< const UChar_t * >( v.data() ), v.size() * sizeof( double ) );
        }
    };
    const auto finish = []( TMD5 & md5 )
    {
        md5.Final();
        return std::string( md5.AsString() );
    };
    const auto num = []( const double x )
    {
        std::ostringstream s;
        s << std::setprecision( 12 ) << x;
        return s.str();
    };

    const auto digest_hist = [ & ]( const TH1 * h )
    {
        TMD5 md5_axes;
        TMD5 md5_val;
        TMD5 md5_err;
        std::vector< double > edges;
        for( const auto * axis : { h -> GetXaxis(), h -> GetYaxis(), h -> GetZaxis() } )
        {
            edges.push_back( axis -> GetNbins() );
            for( int i = 1; i <= axis -> GetNbins() + 1; ++i )
            {
                edges.push_back( axis -> GetBinLowEdge( i ) );
            }
        }
        add_doubles( md5_axes, edges );
        const int ncells = h -> GetNcells();
        std::vector< double > val( ncells );
        std::vector< double > err( ncells );
        double sum = 0.0;
        for( int i = 0; i < ncells; ++i )
        {
            val[ i ] = h -> GetBinContent( i );
            err[ i ] = h -> GetBinError( i );
            sum += val[ i ];
        }
        add_doubles( md5_val, val );
        add_doubles( md5_err, err );
        if( const auto * p = dynamic_cast< const TProfile * >( h ) )
        {
            std::vector< double > ent( ncells );
            for( int i = 0; i < ncells; ++i )
            {
                ent[ i ] = p -> GetBinEntries( i );
            }
            add_doubles( md5_val, ent );
        }
        return "entries=" + num( h -> GetEntries() ) + " cells=" + std::to_string( ncells ) + " sum=" + num( sum )
               + " axes=" + finish( md5_axes ) + " val=" + finish( md5_val ) + " err=" + finish( md5_err );
    };

    const auto digest_tree = [ & ]( TTree * t, const std::string & path )
    {
        const long long n_all = t -> GetEntries();
        const long long n = ( max_entries > 0 && max_entries < n_all ) ? max_entries : n_all;
        std::cout << "OBJ " << path << " TTree entries=" << n_all << " read=" << n << std::endl;
        std::vector< std::string > names;
        for( const auto * obj : *( t -> GetListOfLeaves() ) )
        {
            names.emplace_back( static_cast< const TLeaf * >( obj ) -> GetName() );
        }
        std::vector< std::unique_ptr< TTreeFormula > > formulas;
        std::vector< TMD5 > sums( names.size() );
        std::vector< double > totals( names.size(), 0.0 );
        std::vector< long long > counts( names.size(), 0 );
        for( const auto & name : names )
        {
            formulas.emplace_back( new TTreeFormula( ( "f_" + name ).c_str(), name.c_str(), t ) );
        }
        std::vector< double > buf;
        int tree_number = -1;
        for( long long i = 0; i < n; ++i )
        {
            if( t -> LoadTree( i ) < 0 )
            {
                break;
            }
            if( t -> GetTreeNumber() != tree_number )
            {
                tree_number = t -> GetTreeNumber();
                for( auto & formula : formulas )
                {
                    formula -> UpdateFormulaLeaves();
                }
            }
            for( size_t k = 0; k < formulas.size(); ++k )
            {
                if( formulas[ k ] -> GetNdim() == 0 )
                {
                    continue;
                }
                const int ndata = formulas[ k ] -> GetNdata();
                if( formulas[ k ] -> IsString() )
                {
                    // strings by content: EvalInstance would return the address of the buffer, which changes from run to run
                    for( int j = 0; j < ndata; ++j )
                    {
                        const std::string text = formulas[ k ] -> EvalStringInstance( j );
                        sums[ k ].Update( reinterpret_cast< const UChar_t * >( text.c_str() ), text.size() + 1 );
                        totals[ k ] += text.size();
                    }
                    counts[ k ] += ndata;
                    continue;
                }
                buf.assign( ndata + 1, 0.0 );
                buf[ 0 ] = ndata;
                for( int j = 0; j < ndata; ++j )
                {
                    buf[ j + 1 ] = formulas[ k ] -> EvalInstance( j );
                    totals[ k ] += buf[ j + 1 ];
                }
                counts[ k ] += ndata;
                add_doubles( sums[ k ], buf );
            }
        }
        for( size_t k = 0; k < names.size(); ++k )
        {
            if( formulas[ k ] -> GetNdim() == 0 )
            {
                std::cout << "OBJ " << path << ":" << names[ k ] << " leaf not-numeric" << std::endl;
                continue;
            }
            std::cout << "OBJ " << path << ":" << names[ k ] << " leaf values=" << counts[ k ] << " sum=" << num( totals[ k ] )
                      << " md5=" << finish( sums[ k ] ) << std::endl;
        }
    };

    const auto digest_other = [ & ]( TObject * obj )
    {
        TMD5 md5;
        std::vector< double > v;
        if( const auto * g = dynamic_cast< const TGraph * >( obj ) )
        {
            for( int i = 0; i < g -> GetN(); ++i )
            {
                v.insert( v.end(), { g -> GetX()[ i ], g -> GetY()[ i ], g -> GetErrorXlow( i ), g -> GetErrorXhigh( i ),
                                     g -> GetErrorYlow( i ), g -> GetErrorYhigh( i ) } );
            }
            add_doubles( md5, v );
            return "points=" + std::to_string( g -> GetN() ) + " md5=" + finish( md5 );
        }
        if( const auto * fn = dynamic_cast< const TF1 * >( obj ) )
        {
            for( int i = 0; i < fn -> GetNpar(); ++i )
            {
                v.insert( v.end(), { fn -> GetParameter( i ), fn -> GetParError( i ) } );
            }
            v.insert( v.end(), { fn -> GetXmin(), fn -> GetXmax() } );
            add_doubles( md5, v );
            const std::string formula = fn -> GetExpFormula().Data();
            md5.Update( reinterpret_cast< const UChar_t * >( formula.data() ), formula.size() );
            return "npar=" + std::to_string( fn -> GetNpar() ) + " md5=" + finish( md5 );
        }
        if( const auto * vec = dynamic_cast< const TVectorD * >( obj ) )
        {
            v.assign( vec -> GetMatrixArray(), vec -> GetMatrixArray() + vec -> GetNoElements() );
            add_doubles( md5, v );
            return "n=" + std::to_string( v.size() ) + " md5=" + finish( md5 );
        }
        if( const auto * mat = dynamic_cast< const TMatrixD * >( obj ) )
        {
            v.assign( mat -> GetMatrixArray(), mat -> GetMatrixArray() + mat -> GetNoElements() );
            add_doubles( md5, v );
            return "n=" + std::to_string( v.size() ) + " md5=" + finish( md5 );
        }
        if( obj -> IsA() == TObjString::Class() || obj -> IsA() == TNamed::Class() )
        {
            const std::string text = ( obj -> IsA() == TNamed::Class() ) ? obj -> GetTitle() : obj -> GetName();
            md5.Update( reinterpret_cast< const UChar_t * >( text.data() ), text.size() );
            return "text md5=" + finish( md5 );
        }
        TBufferFile buffer( TBuffer::kWrite );
        buffer.WriteObjectAny( obj, obj -> IsA() );
        md5.Update( reinterpret_cast< const UChar_t * >( buffer.Buffer() ), buffer.Length() );
        return "streamed bytes=" + std::to_string( buffer.Length() ) + " md5=" + finish( md5 );
    };

    // directories are walked iteratively; of several cycles of one name only the highest is read
    std::vector< std::pair< TDirectory *, std::string > > todo { { f, "" } };
    while( !todo.empty() )
    {
        auto * dir = todo.back().first;
        const std::string prefix = todo.back().second;
        todo.pop_back();
        std::set< std::string > seen;
        for( auto * kobj : *( dir -> GetListOfKeys() ) )
        {
            auto * key = static_cast< TKey * >( kobj );
            const std::string name = key -> GetName();
            if( !seen.insert( name ).second )
            {
                continue;
            }
            const std::string path = prefix + name;
            const auto * cl = TClass::GetClass( key -> GetClassName() );
            if( !cl || !cl -> IsLoaded() )
            {
                std::cout << "OBJ " << path << " " << key -> GetClassName() << " no-dictionary" << std::endl;
                continue;
            }
            auto * obj = dir -> Get( name.c_str() );
            if( !obj )
            {
                std::cout << "OBJ " << path << " " << key -> GetClassName() << " unreadable" << std::endl;
                continue;
            }
            if( auto * sub = dynamic_cast< TDirectory * >( obj ) )
            {
                todo.emplace_back( sub, path + "/" );
            }
            else if( auto * tree = dynamic_cast< TTree * >( obj ) )
            {
                digest_tree( tree, path );
            }
            else if( const auto * h = dynamic_cast< const TH1 * >( obj ) )
            {
                std::cout << "OBJ " << path << " " << key -> GetClassName() << " " << digest_hist( h ) << std::endl;
            }
            else
            {
                std::cout << "OBJ " << path << " " << key -> GetClassName() << " " << digest_other( obj ) << std::endl;
            }
        }
    }
    f -> Close();
    delete f;
    return 0;
}

#endif
