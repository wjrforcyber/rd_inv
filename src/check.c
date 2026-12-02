/**CFile****************************************************************

  FileName    [check.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Random-pattern simulation equivalence smoke test.]

  Remark      [Compares the PO functions of two networks on the all-0,
                all-1 and nPatterns pseudo-random input patterns.  This is
                a sanity check only; the authoritative oracle is ABC's
                cec (SAT-based) on the same files.

                Simulation is bit-parallel: 32 patterns per pass, one
                topological sweep of the network per pass (node ids in
                AIGER order are topological).  Returns the number of
                patterns on which at least one PO differs.]

***********************************************************************/

#include "rdinv.h"

static int Rdi_PopCount32( unsigned x )
{
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount( x );
#else
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0F0F0F0Fu;
    return (int)((x * 0x01010101u) >> 24);
#endif
}

/* simulate one network on a PI word vector (bit b of piW[k] = PI k under
   pattern b); leaves the per-node word values in val[] */
static void Rdi_NtkSimWords( Rdi_Ntk_t * p, const unsigned * piW, unsigned * val )
{
    int i;
    val[0] = ~(unsigned)0;                     /* constant 1 */
    for ( i = 1; i <= p->nPis; i++ )
        val[i] = piW[i-1];
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
        val[i] = ( val[p->Fan0[i]] ^ ( p->C0[i] ? ~(unsigned)0 : 0u ) ) &
                 ( val[p->Fan1[i]] ^ ( p->C1[i] ? ~(unsigned)0 : 0u ) );
}

long Rdi_NtkSimCheck( Rdi_Ntk_t * pA, Rdi_Ntk_t * pB, long nPatterns, unsigned seed )
{
    long total = nPatterns + 2, mism = 0, t;
    unsigned * piW, * valA, * valB;
    unsigned state = seed ? seed : 0x13572468u;
    int k, b;

    if ( pA->nPis != pB->nPis || pA->nPos != pB->nPos )
        return -1;
    piW  = (unsigned *)calloc( pA->nPis ? pA->nPis : 1, sizeof(unsigned) );
    valA = (unsigned *)calloc( pA->nObjs, sizeof(unsigned) );
    valB = (unsigned *)calloc( pB->nObjs, sizeof(unsigned) );
    if ( !piW || !valA || !valB )
    {
        free( piW ); free( valA ); free( valB );
        return -1;
    }

    /* pattern 0 = all-0, pattern 1 = all-1, the rest pseudo-random */
    for ( t = 0; t < total; t += 32 )
    {
        int nBits = ( total - t >= 32 ) ? 32 : (int)( total - t );
        unsigned mask = ( nBits == 32 ) ? ~(unsigned)0 : ( ( 1u << nBits ) - 1u );
        unsigned diff = 0;

        for ( k = 0; k < pA->nPis; k++ )
            piW[k] = 0;
        for ( b = 0; b < nBits; b++ )
        {
            long tt = t + b;
            for ( k = 0; k < pA->nPis; k++ )
            {
                unsigned bit;
                if ( tt == 0 )
                    bit = 0;
                else if ( tt == 1 )
                    bit = 1;
                else
                {
                    state = state * 1664525u + 1013904223u;
                    bit = ( state >> 16 ) & 1u;
                }
                piW[k] |= bit << b;
            }
        }

        Rdi_NtkSimWords( pA, piW, valA );
        Rdi_NtkSimWords( pB, piW, valB );
        for ( k = 0; k < pA->nPos; k++ )
            diff |= ( valA[pA->PoDrv[k]] ^ ( pA->PoC[k] ? ~(unsigned)0 : 0u ) ) ^
                    ( valB[pB->PoDrv[k]] ^ ( pB->PoC[k] ? ~(unsigned)0 : 0u ) );
        mism += Rdi_PopCount32( diff & mask );
    }

    free( piW ); free( valA ); free( valB );
    return mism;
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
