// Total entries of tree T in the files of a list; prints "INPUT <n>", exit code 1 if a file or tree is missing.
int count_entries( const std::string & list = "in.list" )
{
    std::ifstream in( list );
    std::string name;
    Long64_t n = 0;
    while ( in >> name )
    {
        auto * f = TFile::Open( name.c_str() );
        auto * t = ( f && !f -> IsZombie() ) ? dynamic_cast< TTree * >( f -> Get( "T" ) ) : nullptr;
        if ( !t )
        {
            std::cout << "ERROR: no tree T in " << name << std::endl;
            gSystem -> Exit( 1 );
        }
        n += t -> GetEntries();
        f -> Close();
    }
    std::cout << "INPUT " << n << std::endl;
    gSystem -> Exit( 0 );
    return 0;
}
