/**CFile****************************************************************

  FileName    [check.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Random-pattern simulation equivalence smoke test.]

  Remark      [Compares the PO functions of two networks on the all-0,
                all-1 and nPatterns pseudo-random input patterns.  This is
                a sanity check only; the authoritative oracle is ABC's
                cec (SAT-based) on the same files.]

***********************************************************************/

#include "rdinv.h"

/* value of an object under the given PI assignment (bits of patterns[]) */
static unsigned Rdi_NtkEval( Rdi_Ntk_t * p, int i, const unsigned * patterns )
{
    if ( i == 0 )
        return 1;
    if ( i <= p->nPis )
        return patterns[i-1];
    {
        unsigned v0 = Rdi_NtkEval( p, p->Fan0[i], patterns ) ^ ( p->C0[i] ? 1u : 0u );
        unsigned v1 = Rdi_NtkEval( p, p->Fan1[i], patterns ) ^ ( p->C1[i] ? 1u : 0u );
        return v0 & v1;
    }
}

long Rdi_NtkSimCheck( Rdi_Ntk_t * pA, Rdi_Ntk_t * pB, long nPatterns, unsigned seed )
{
    unsigned * pat = (unsigned *)malloc( (pA->nPis > pB->nPis ? pA->nPis : pB->nPis) * sizeof(unsigned) );
    long mism = 0, t;
    int k;
    unsigned state = seed ? seed : 0x13572468u;
    if ( pA->nPis != pB->nPis || pA->nPos != pB->nPos )
    {
        free( pat );
        return -1;
    }
    for ( t = -2; t < nPatterns; t++ )
    {
        if ( t == -2 )
            for ( k = 0; k < pA->nPis; k++ ) pat[k] = 0;
        else if ( t == -1 )
            for ( k = 0; k < pA->nPis; k++ ) pat[k] = 1;
        else
        {
            for ( k = 0; k < pA->nPis; k++ )
            {
                state = state * 1664525u + 1013904223u;
                pat[k] = ( state >> 16 ) & 1;
            }
        }
        for ( k = 0; k < pA->nPos; k++ )
        {
            unsigned a = Rdi_NtkEval( pA, pA->PoDrv[k], pat ) ^ ( pA->PoC[k] ? 1u : 0u );
            unsigned b = Rdi_NtkEval( pB, pB->PoDrv[k], pat ) ^ ( pB->PoC[k] ? 1u : 0u );
            if ( a != b )
            {
                mism++;
                break;
            }
        }
    }
    free( pat );
    return mism;
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
