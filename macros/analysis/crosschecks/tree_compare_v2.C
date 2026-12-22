#ifndef _TREE_COMPARE_V2_C_
#define _TREE_COMPARE_V2_C_
// tree_compare_v2.C (2026-12-22): tree_compare_v1.C for large trees: one pass per file with RDataFrame (single thread, entry order),
// per column the sum and the sum of squares of all values (vector columns: all elements), in double precision. v1 holds every
// leaf in memory (TTree::Draw with SetEstimate(-1)) and did not finish on the 10.6 M-event unfolding input.
// Prints "TREECMP <file> entries <a> <b> columns <n> differing <k>" and one line per differing column. Returns 0 if nothing differs.
//   root -l -b -q 'tree_compare_v2.C("<file a>","<file b>","T")'
#include <ROOT/RDataFrame.hxx>

#include <iostream>
#include <string>
#include <vector>

int tree_compare_v2( const std::string & fa, const std::string & fb, const std::string & tree = "T" )
{
    struct Res { ULong64_t n; std::vector<std::string> cols; std::vector<double> s, q; };
    auto run = [&]( const std::string & file )
    {
        ROOT::RDataFrame df( tree, file );
        Res r; r.cols = df.GetColumnNames();
        ROOT::RDF::RNode node = df;
        std::vector< ROOT::RDF::RResultPtr<double> > hs, hq;
        for ( size_t i = 0; i < r.cols.size(); ++i )
        {
            const std::string c = r.cols[i], d = "cmpd_" + std::to_string( i ), q = "cmpq_" + std::to_string( i );
            const bool vec = df.GetColumnType( c ).find( "RVec" ) != std::string::npos || df.GetColumnType( c ).find( "vector" ) != std::string::npos;
            node = node.Define( d, vec ? "double s = 0; for ( auto v : " + c + " ) s += (double) v; return s;" : "(double) " + c )
                       .Define( q, vec ? "double s = 0; for ( auto v : " + c + " ) s += (double) v * (double) v; return s;" : "(double) " + c + " * (double) " + c );
        }
        for ( size_t i = 0; i < r.cols.size(); ++i ) { hs.push_back( node.Sum<double>( "cmpd_" + std::to_string( i ) ) ); hq.push_back( node.Sum<double>( "cmpq_" + std::to_string( i ) ) ); }
        auto cnt = node.Count();
        r.n = *cnt;
        for ( size_t i = 0; i < r.cols.size(); ++i ) { r.s.push_back( *hs[i] ); r.q.push_back( *hq[i] ); }
        return r;
    };
    const Res a = run( fa ), b = run( fb );
    int ndiff = ( a.n != b.n ) + ( a.cols.size() != b.cols.size() );
    std::cout.precision( 17 );
    for ( size_t i = 0; i < a.cols.size() && i < b.cols.size(); ++i )
    {
        if ( a.cols[i] != b.cols[i] ) { std::cout << "  column " << a.cols[i] << " / " << b.cols[i] << ": names differ" << std::endl; ++ndiff; continue; }
        if ( a.s[i] != b.s[i] || a.q[i] != b.q[i] ) { std::cout << "  column " << a.cols[i] << ": sum " << a.s[i] << " / " << b.s[i] << ", sum2 " << a.q[i] << " / " << b.q[i] << std::endl; ++ndiff; }
    }
    std::cout << "TREECMP " << fa.substr( fa.rfind( '/' ) + 1 ) << " entries " << a.n << " " << b.n << " columns " << a.cols.size() << " differing " << ndiff << std::endl;
    return ndiff ? 2 : 0;
}
#endif
