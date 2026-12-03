/**CFile****************************************************************

  FileName    [main.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Command-line driver: read AIGER -> rd_inv -> write AIGER.]

***********************************************************************/

#include "rdinv.h"

static void printUsage( const char * argv0 )
{
    fprintf( stderr,
        "usage: %s [-vhOG] [-i num] [--check] <in.aig> <out.aig>\n"
        "       redistributes inverters on self-dual / self-anti-dual cuts\n"
        "       (standalone port of ABC's rd_inv)\n"
        "  -v       : verbose output\n"
        "  -O       : optimal local subset policy (the paper's Algorithm 1;\n"
        "             default is the naive count-based policy)\n"
        "  -G       : global deferral -- collect all SD/SAD cuts in one pass,\n"
        "             pick the network-wide optimal subset once, apply it in\n"
        "             one guarded pass (overrides -O)\n"
        "  -i num   : number of passes [default = 1]\n"
        "  --check  : simulate input vs output on corner + random patterns\n"
        "  -h       : print this help\n"
        "  in.aig   : combinational binary/ASCII AIGER, optionally with the\n"
        "             'q' choices extension (preserved through the transform)\n"
        "  out.aig  : output network, binary AIGER; the 'q' choices extension\n"
        "             is re-emitted when present in the input\n",
        argv0 );
}

int main( int argc, char ** argv )
{
    const char * pIn = NULL, * pOut = NULL;
    int i, iVerbose = 0, nIters = 1, fCheck = 0, fOptimalSubset = 0, fGlobal = 0;
    Rdi_Ntk_t * p, * pB = NULL;

    for ( i = 1; i < argc; i++ )
    {
        if ( argv[i][0] != '-' || argv[i][1] == 0 ) { if (!pIn) pIn = argv[i]; else if (!pOut) pOut = argv[i]; else { printUsage( argv[0] ); return 1; } continue; }
        if ( !strcmp( argv[i], "-v" ) ) iVerbose ^= 1;
        else if ( !strcmp( argv[i], "-O" ) ) fOptimalSubset ^= 1;
        else if ( !strcmp( argv[i], "-G" ) ) fGlobal ^= 1;
        else if ( !strcmp( argv[i], "-h" ) || !strcmp( argv[i], "--help" ) ) { printUsage( argv[0] ); return 0; }
        else if ( !strcmp( argv[i], "--check" ) ) fCheck ^= 1;
        else if ( !strcmp( argv[i], "-i" ) && i + 1 < argc ) nIters = atoi( argv[++i] );
        else { printUsage( argv[0] ); return 1; }
    }
    if ( pIn == NULL || pOut == NULL )
    {
        printUsage( argv[0] );
        return 1;
    }

    p = Rdi_ReadAiger( pIn, iVerbose );
    if ( p == NULL )
        return 1;
    if ( fCheck )
    {
        pB = Rdi_ReadAiger( pIn, 0 );
        if ( pB == NULL ) { Rdi_NtkFree( p ); return 1; }
    }

    Rdi_NtkRdInv( p, iVerbose, nIters, fOptimalSubset, fGlobal );

    if ( Rdi_WriteAiger( p, pOut ) )
    {
        Rdi_NtkFree( p ); if ( pB ) Rdi_NtkFree( pB );
        return 1;
    }
    if ( iVerbose )
        printf( "rd_inv: wrote %s: i/o = %d/%d  and = %d  choice = %d\n",
                pOut, p->nPis, p->nPos, p->nAnds, Rdi_NtkChoiceNum( p ) );

    if ( fCheck )
    {
        Rdi_Ntk_t * pC = Rdi_ReadAiger( pOut, 0 );
        long mism;
        if ( pC == NULL ) { fprintf( stderr, "rd_inv: --check cannot re-read the output.\n" ); Rdi_NtkFree( p ); Rdi_NtkFree( pB ); return 1; }
        mism = Rdi_NtkSimCheck( pB, pC, 100000, 0x1234567u );
        if ( mism == 0 )
            printf( "rd_inv: --check passed (simulation equivalence on %d corner + 100000 random patterns).\n", 2 );
        else
            printf( "rd_inv: --check FAILED: %ld mismatching patterns.\n", mism );
        Rdi_NtkFree( pC );
        if ( mism != 0 ) { Rdi_NtkFree( p ); Rdi_NtkFree( pB ); return 2; }
    }

    Rdi_NtkFree( p );
    if ( pB ) Rdi_NtkFree( pB );
    return 0;
}
