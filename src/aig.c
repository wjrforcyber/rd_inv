/**CFile****************************************************************

  FileName    [aig.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [AIG network: fanouts, levels, MFFC, DFS support.]

  Remark      [Ported from ABC: abcRefs.c (MFFC deref/ref/cone),
                abcDfs.c (Abc_NtkDfsSup_rec), abcTiming.c (reverse
                levels), abcUtil.c (Abc_NodeIsMuxControlType).]

***********************************************************************/

#include "rdinv.h"

unsigned Rdi_uMask[] = { 0x1, 0x3, 0xF, 0xFF, 0xFFFF, 0xFFFFFFFF };

/**Function*************************************************************

  Synopsis    [Allocates the network for the given counts.]

***********************************************************************/
Rdi_Ntk_t * Rdi_NtkAlloc( int nPis, int nAnds, int nPos )
{
    Rdi_Ntk_t * p;
    int nObjs = 1 + nPis + nAnds;
    p = (Rdi_Ntk_t *)calloc( 1, sizeof(Rdi_Ntk_t) );
    p->nPis = nPis; p->nAnds = nAnds; p->nPos = nPos; p->nObjs = nObjs;
    p->Fan0  = (int *)calloc( nObjs, sizeof(int) );
    p->Fan1  = (int *)calloc( nObjs, sizeof(int) );
    p->C0    = (uint8_t *)calloc( nObjs, 1 );
    p->C1    = (uint8_t *)calloc( nObjs, 1 );
    p->nFan  = (int *)calloc( nObjs, sizeof(int) );
    p->PoDrv = (int *)calloc( nPos ? nPos : 1, sizeof(int) );
    p->PoC   = (uint8_t *)calloc( nPos ? nPos : 1, 1 );
    p->Sibl  = (int *)malloc( nObjs * sizeof(int) );
    { int i; for ( i = 0; i < nObjs; i++ ) p->Sibl[i] = -1; }
    p->MarkA = (uint8_t *)calloc( nObjs, 1 );
    p->MarkC = (uint8_t *)calloc( nObjs, 1 );
    p->MarkB = (int *)calloc( nObjs, sizeof(int) );
    p->Level = (int *)calloc( nObjs, sizeof(int) );
    p->ReqLevel = (int *)calloc( nObjs, sizeof(int) );
    p->Phase = (int *)calloc( nObjs, sizeof(int) );
    p->SimData = (unsigned **)calloc( nObjs, sizeof(unsigned *) );
    p->Trav  = (int *)calloc( nObjs, sizeof(int) );
    p->TravId = 0;
    return p;
}

void Rdi_NtkFree( Rdi_Ntk_t * p )
{
    if ( !p ) return;
    free( p->Fan0 ); free( p->Fan1 ); free( p->C0 ); free( p->C1 );
    free( p->nFan ); free( p->FoBeg ); free( p->FoNum );
    free( p->FoNode ); free( p->FoSide );
    free( p->PoDrv ); free( p->PoC ); free( p->Sibl );
    free( p->MarkA ); free( p->MarkC ); free( p->MarkB );
    free( p->Level ); free( p->ReqLevel ); free( p->Phase );
    free( p->SimData ); free( p->Trav ); free( p->pName );
    free( p );
}

/**Function*************************************************************

  Synopsis    [Builds fanout edge lists (one entry per fanin edge / PO edge).]

  Remark      [Counts each AND fanin slot and each PO driver edge; mirrors
                the strash package's vFanouts bookkeeping.]

***********************************************************************/
void Rdi_NtkBuildFanouts( Rdi_Ntk_t * p )
{
    int i, k, nEdges = 0, pos;
    /* count edges */
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        p->nFan[p->Fan0[i]]++;  nEdges++;
        p->nFan[p->Fan1[i]]++;  nEdges++;
    }
    for ( k = 0; k < p->nPos; k++ )
    {
        p->nFan[p->PoDrv[k]]++; nEdges++;
    }
    p->FoBeg  = (int *)calloc( p->nObjs, sizeof(int) );
    p->FoNum  = (int *)calloc( p->nObjs, sizeof(int) );
    p->FoNode = (int *)calloc( nEdges ? nEdges : 1, sizeof(int) );
    p->FoSide = (uint8_t *)calloc( nEdges ? nEdges : 1, 1 );
    /* prefix layout */
    pos = 0;
    for ( i = 0; i < p->nObjs; i++ ) { p->FoBeg[i] = pos; pos += p->nFan[i]; p->FoNum[i] = 0; }
    /* append in file order: AND consumers first, then POs (as the ABC reader does) */
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        int b;
        b = p->FoBeg[p->Fan0[i]] + p->FoNum[p->Fan0[i]]++;
        p->FoNode[b] = i; p->FoSide[b] = 0;
        b = p->FoBeg[p->Fan1[i]] + p->FoNum[p->Fan1[i]]++;
        p->FoNode[b] = i; p->FoSide[b] = 1;
    }
    for ( k = 0; k < p->nPos; k++ )
    {
        int d = p->PoDrv[k];
        int b = p->FoBeg[d] + p->FoNum[d]++;
        p->FoNode[b] = p->nObjs + k; p->FoSide[b] = 0;
    }
}

/**Function*********************************************************

  Synopsis    [Computes forward levels; returns max AND level (Abc_NtkLevel).]

  Remark      [CI levels are zeroed; AND level = 1 + max of fanin levels.
                The AIGER order is topological, so one pass suffices
                (ABC recurses, same values).]

***********************************************************************/
int Rdi_NtkComputeLevels( Rdi_Ntk_t * p )
{
    int i, LevelsMax = 0;
    for ( i = 0; i <= p->nPis; i++ ) p->Level[i] = 0;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        int l0 = p->Level[p->Fan0[i]];
        int l1 = p->Level[p->Fan1[i]];
        p->Level[i] = 1 + (l0 > l1 ? l0 : l1);
        if ( LevelsMax < p->Level[i] ) LevelsMax = p->Level[i];
    }
    return LevelsMax;
}

/**Function*********************************************************

  Synopsis    [Starts required levels (Abc_NtkStartReverseLevels, incr 0).]

  Remark      [RevLevel(node) = 1 + max over fanout-edge consumers of the
                consumer's RevLevel, where POs and the constant have 0
                (ABC's reverse DFS only pushes AND nodes). RequiredLevel =
                LevelMax + 1 - RevLevel. Reverse file order is a valid
                processing order (fanouts always come later in the file).]

***********************************************************************/
void Rdi_NtkStartReverseLevels( Rdi_Ntk_t * p )
{
    int i, k, LevelMax = Rdi_NtkComputeLevels( p );
    int * Rev = (int *)calloc( p->nObjs, sizeof(int) ); /* POs/const keep 0 */
    for ( i = p->nObjs - 1; i > p->nPis; i-- )
    {
        int Level = 0;
        for ( k = 0; k < p->FoNum[i]; k++ )
        {
            int consumer = p->FoNode[p->FoBeg[i] + k];
            int LevelCur = Rdi_FanoutIsPo( p, consumer ) ? 0 : Rev[consumer];
            if ( Level < LevelCur ) Level = LevelCur;
        }
        Rev[i] = Level + 1;
    }
    for ( i = 0; i < p->nObjs; i++ )
        p->ReqLevel[i] = LevelMax + 1 - Rev[i];
    free( Rev );
}

int Rdi_NtkChoiceNum( Rdi_Ntk_t * p )
{
    int i, Counter = 0;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
        Counter += RdiNodeIsChoice( p, i );
    return Counter;
}

int RdiNodeIsChoice( Rdi_Ntk_t * p, int i )
{
    return p->Sibl[i] != -1 && p->nFan[i] > 0;
}

/**Function*********************************************************

  Synopsis    [Port of Abc_NodeIsMuxControlType (abcUtil.c).]

***********************************************************************/
int RdiNodeIsMuxControlType( Rdi_Ntk_t * p, int i )
{
    int b0, b1, c0, c1;
    if ( p->nFan[i] != 2 )
        return 0;
    b0 = p->FoBeg[i]; b1 = b0 + 1;
    if ( Rdi_FanoutIsPo( p, p->FoNode[b0] ) || Rdi_FanoutIsPo( p, p->FoNode[b1] ) )
        return 0; /* PO consumers have no fanout of their own */
    c0 = p->FoNode[b0]; c1 = p->FoNode[b1];
    /* if the fanouts have more than one fanout, we are not interested */
    if ( p->nFan[c0] != 1 || p->nFan[c1] != 1 )
        return 0;
    /* if they have the same fanout, this is MUX or EXOR (or a redundant gate) */
    if ( Rdi_FanoutIsPo( p, c0 ) || Rdi_FanoutIsPo( p, c1 ) )
        return 0;
    {
        int f0 = p->FoNode[p->FoBeg[c0]];
        int f1 = p->FoNode[p->FoBeg[c1]];
        return ( !Rdi_FanoutIsPo( p, f0 ) && !Rdi_FanoutIsPo( p, f1 ) ) ? f0 == f1 : 0;
    }
}

/**Function*********************************************************

  Synopsis    [Port of Abc_NodeDeref_rec (abcRefs.c).]

***********************************************************************/
int Rdi_NodeDeref_rec( Rdi_Ntk_t * p, int i )
{
    int Counter = 1;
    if ( i <= p->nPis ) /* CI (or const) */
        return 0;
    if ( --p->nFan[p->Fan0[i]] == 0 )
        Counter += Rdi_NodeDeref_rec( p, p->Fan0[i] );
    if ( --p->nFan[p->Fan1[i]] == 0 )
        Counter += Rdi_NodeDeref_rec( p, p->Fan1[i] );
    return Counter;
}

/**Function*********************************************************

  Synopsis    [Port of Abc_NodeRef_rec (abcRefs.c).]

***********************************************************************/
int Rdi_NodeRef_rec( Rdi_Ntk_t * p, int i )
{
    int Counter = 1;
    if ( i <= p->nPis )
        return 0;
    if ( p->nFan[p->Fan0[i]]++ == 0 )
        Counter += Rdi_NodeRef_rec( p, p->Fan0[i] );
    if ( p->nFan[p->Fan1[i]]++ == 0 )
        Counter += Rdi_NodeRef_rec( p, p->Fan1[i] );
    return Counter;
}

/**Function*********************************************************

  Synopsis    [Port of Abc_NodeMffcConeSupp_rec (abcRefs.c).]

***********************************************************************/
static void Rdi_NodeMffcConeSupp_rec( Rdi_Ntk_t * p, int i, int * vCone, int * nCone, int * vSupp, int * nSupp, int fTopmost )
{
    if ( p->Trav[i] == p->TravId )
        return;
    p->Trav[i] = p->TravId;
    if ( !fTopmost && (i <= p->nPis || p->nFan[i] > 0) )
    {
        vSupp[(*nSupp)++] = i;
        return;
    }
    Rdi_NodeMffcConeSupp_rec( p, p->Fan0[i], vCone, nCone, vSupp, nSupp, 0 );
    Rdi_NodeMffcConeSupp_rec( p, p->Fan1[i], vCone, nCone, vSupp, nSupp, 0 );
    vCone[(*nCone)++] = i;
}

void Rdi_NodeMffcConeSupp( Rdi_Ntk_t * p, int i, int * vCone, int * nCone, int * vSupp, int * nSupp )
{
    *nCone = 0; *nSupp = 0;
    p->TravId++;
    Rdi_NodeMffcConeSupp_rec( p, i, vCone, nCone, vSupp, nSupp, 1 );
}

/**Function*********************************************************

  Synopsis    [Port of Abc_NtkDfsSup_rec (abcDfs.c).]

  Remark      [Collects the cone of i stopping at CIs/const and at members
                of vSupp; a node is appended after its fanins.]

***********************************************************************/
static int Rdi_VecFind( const int * v, int n, int i )
{
    int k;
    for ( k = 0; k < n; k++ ) if ( v[k] == i ) return k;
    return -1;
}

void Rdi_NtkDfsSup_rec( Rdi_Ntk_t * p, int i, int * vNodes, int * nNodes, const int * vSupp, int nSupp, int fVerbose )
{
    (void)fVerbose;
    if ( p->Trav[i] == p->TravId )
        return;
    p->Trav[i] = p->TravId;
    if ( i <= p->nPis ) /* CI or constant */
        return;
    if ( Rdi_VecFind( vSupp, nSupp, i ) >= 0 )
        return;
    Rdi_NtkDfsSup_rec( p, p->Fan0[i], vNodes, nNodes, vSupp, nSupp, fVerbose );
    Rdi_NtkDfsSup_rec( p, p->Fan1[i], vNodes, nNodes, vSupp, nSupp, fVerbose );
    vNodes[(*nNodes)++] = i;
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
