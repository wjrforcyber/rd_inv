/**CFile****************************************************************

  FileName    [cut.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [K-feasible cut computation (port of ABC opt/cut).]

  Remark      [Ports the code paths ABC's rd_inv exercises:
                Cut_ManStart/Stop, Cut_NodeSetTriv, Cut_CutCreateTriv,
                Cut_NodeComputeCuts/DoComputeCuts, Cut_CutProcessTwo,
                Cut_CutFilterOne, Cut_CutCheckDominance, Cut_CutMergeTwo
                and the layered cut list (cutList.h), with the rd_inv
                configuration nVarsMax=5, nKeepMax=250, fFilter=1, fTree=1,
                fDag=0 (trivial cut always present), combinational only.
                One deliberate deviation (branch recons_tree_detection):
                the tree rule is STRICT -- fTree truncation triggers on
                fanout > 1 alone, without ABC's MUX/EXOR control-node
                exemption, so cut interiors contain single-fanout nodes
                only.
                Truth-table computation (fTruth) is skipped: it never
                influences which cuts are kept or their order.]

***********************************************************************/

#include "rdinv.h"

////////////////////////////////////////////////////////////////////////
///                          CUT LIST                                ///
////////////////////////////////////////////////////////////////////////

typedef struct Rdi_List_t Rdi_List_t;
struct Rdi_List_t
{
    Rdi_Cut_t *  pHead[RDI_CUT_SIZE_MAX+1];
    Rdi_Cut_t ** ppTail[RDI_CUT_SIZE_MAX+1];
};

static void Rdi_ListStart( Rdi_List_t * p )
{
    int i;
    for ( i = 1; i <= RDI_CUT_SIZE_MAX; i++ )
    {
        p->pHead[i] = 0;
        p->ppTail[i] = &p->pHead[i];
    }
}

static void Rdi_ListAdd( Rdi_List_t * p, Rdi_Cut_t * pCut )
{
    assert( pCut->nLeaves > 0 && pCut->nLeaves <= RDI_CUT_SIZE_MAX );
    *p->ppTail[pCut->nLeaves] = pCut;
    p->ppTail[pCut->nLeaves] = &pCut->pNext;
}

static Rdi_Cut_t * Rdi_ListFinish( Rdi_List_t * p )
{
    Rdi_Cut_t * pHead = NULL, ** ppTail = &pHead;
    int i;
    for ( i = 1; i <= RDI_CUT_SIZE_MAX; i++ )
    {
        if ( p->pHead[i] == NULL )
            continue;
        *ppTail = p->pHead[i];
        ppTail = p->ppTail[i];
    }
    *ppTail = NULL;
    return pHead;
}

#define Rdi_ListForEachCut( pList, pCut )            for ( pCut = pList; pCut; pCut = pCut->pNext )
#define Rdi_ListForEachCutStop( pList, pCut, pStop ) for ( pCut = pList; pCut != pStop; pCut = pCut->pNext )

////////////////////////////////////////////////////////////////////////
///                          CUT MANAGER                             ///
////////////////////////////////////////////////////////////////////////

struct Rdi_CutMan_t
{
    int          nVarsMax;
    int          nKeepMax;
    int          nIds;
    Rdi_Cut_t ** vCutsNew;      /* stored per-node lists */
    Rdi_Cut_t *  pFree;         /* recycle list */
    Rdi_Cut_t *  pReady;        /* merge scratch cut */
    int          nNodeCuts;     /* cuts of the node being computed */
    int          fCompl0, fCompl1;
    long         nCutsFilter, nCutsTriv, nCutsLimit;
};

static Rdi_Cut_t * Rdi_CutAlloc( Rdi_CutMan_t * p )
{
    Rdi_Cut_t * pCut;
    if ( p->pFree )
    {
        pCut = p->pFree;
        p->pFree = pCut->pNext;
    }
    else
        pCut = (Rdi_Cut_t *)malloc( sizeof(Rdi_Cut_t) );
    memset( pCut, 0, sizeof(Rdi_Cut_t) );
    pCut->nVarsMax = (unsigned)p->nVarsMax;
    pCut->pNext = NULL;
    return pCut;
}

static void Rdi_CutRecycle( Rdi_CutMan_t * p, Rdi_Cut_t * pCut )
{
    pCut->pNext = p->pFree;
    p->pFree = pCut;
}

static unsigned Rdi_NodeSign( int Node ) { return (unsigned)(1 << (Node % 31)); }

Rdi_CutMan_t * Rdi_CutManStart( int nVarsMax, int nKeepMax, int nIdsMax )
{
    Rdi_CutMan_t * p = (Rdi_CutMan_t *)calloc( 1, sizeof(Rdi_CutMan_t) );
    p->nVarsMax = nVarsMax;
    p->nKeepMax = nKeepMax;
    p->nIds = nIdsMax;
    p->vCutsNew = (Rdi_Cut_t **)calloc( nIdsMax, sizeof(Rdi_Cut_t *) );
    return p;
}

void Rdi_CutManStop( Rdi_CutMan_t * p )
{
    int i;
    Rdi_Cut_t * pCut, * pNext;
    for ( i = 0; i < p->nIds; i++ )
        for ( pCut = p->vCutsNew[i]; pCut; pCut = pNext )
        {
            pNext = pCut->pNext;
            free( pCut );
        }
    for ( pCut = p->pFree; pCut; pCut = pNext )
    {
        pNext = pCut->pNext;
        free( pCut );
    }
    if ( p->pReady )
        free( p->pReady );
    free( p->vCutsNew );
    free( p );
}

Rdi_Cut_t * Rdi_CutNodeReadCuts( Rdi_CutMan_t * p, int iNode )
{
    return p->vCutsNew[iNode];
}

static Rdi_Cut_t * Rdi_CutCreateTriv( Rdi_CutMan_t * p, int Node )
{
    Rdi_Cut_t * pCut = Rdi_CutAlloc( p );
    pCut->nLeaves    = 1;
    pCut->pLeaves[0] = Node;
    pCut->uSign      = Rdi_NodeSign( Node );
    p->nCutsTriv++;
    return pCut;
}

void Rdi_CutNodeSetTriv( Rdi_CutMan_t * p, int iNode )
{
    assert( p->vCutsNew[iNode] == NULL );
    p->vCutsNew[iNode] = Rdi_CutCreateTriv( p, iNode );
}

////////////////////////////////////////////////////////////////////////
///                          FILTERING                               ///
////////////////////////////////////////////////////////////////////////

static int Rdi_CutCheckDominance( Rdi_Cut_t * pDom, Rdi_Cut_t * pCut )
{
    int i, k;
    for ( i = 0; i < (int)pDom->nLeaves; i++ )
    {
        for ( k = 0; k < (int)pCut->nLeaves; k++ )
            if ( pDom->pLeaves[i] == pCut->pLeaves[k] )
                break;
        if ( k == (int)pCut->nLeaves )
            return 0;
    }
    return 1;
}

/**Function*************************************************************

  Synopsis    [Checks containment for one cut (Cut_CutFilterOne).]

  Remark      [Returns 1 if the cut is removed; may remove other cuts.]

***********************************************************************/
static int Rdi_CutFilterOne( Rdi_CutMan_t * p, Rdi_List_t * pSuperList, Rdi_Cut_t * pCut )
{
    Rdi_Cut_t * pTemp, * pTemp2, ** ppTail;
    int a;

    /* check if this cut is filtered out by smaller cuts */
    for ( a = 2; a <= (int)pCut->nLeaves; a++ )
    {
        Rdi_ListForEachCut( pSuperList->pHead[a], pTemp )
        {
            if ( (pTemp->uSign & pCut->uSign) != pTemp->uSign )
                continue;
            if ( Rdi_CutCheckDominance( pTemp, pCut ) )
            {
                p->nCutsFilter++;
                Rdi_CutRecycle( p, pCut );
                return 1;
            }
        }
    }

    /* filter out other cuts using this one */
    for ( a = pCut->nLeaves + 1; a <= (int)pCut->nVarsMax; a++ )
    {
        ppTail = pSuperList->pHead + a;
        for ( pTemp = pSuperList->pHead[a]; pTemp; pTemp = pTemp2 )
        {
            pTemp2 = pTemp->pNext;
            if ( (pTemp->uSign & pCut->uSign) != pCut->uSign )
            {
                ppTail = &pTemp->pNext;
                continue;
            }
            if ( Rdi_CutCheckDominance( pCut, pTemp ) )
            {
                p->nCutsFilter++;
                p->nNodeCuts--;
                /* move the head */
                if ( pSuperList->pHead[a] == pTemp )
                    pSuperList->pHead[a] = pTemp->pNext;
                /* move the tail */
                if ( pSuperList->ppTail[a] == &pTemp->pNext )
                    pSuperList->ppTail[a] = ppTail;
                /* skip the given cut in the list */
                *ppTail = pTemp->pNext;
                /* recycle pTemp */
                Rdi_CutRecycle( p, pTemp );
            }
            else
                ppTail = &pTemp->pNext;
        }
        assert( ppTail == pSuperList->ppTail[a] );
        assert( *ppTail == NULL );
    }

    return 0;
}

////////////////////////////////////////////////////////////////////////
///                          MERGING                                 ///
////////////////////////////////////////////////////////////////////////

/**Function*************************************************************

  Synopsis    [Merges two cuts (Cut_CutMergeTwo).]

***********************************************************************/
static Rdi_Cut_t * Rdi_CutMergeTwo( Rdi_CutMan_t * p, Rdi_Cut_t * pCut0, Rdi_Cut_t * pCut1 )
{
    Rdi_Cut_t * pRes;
    int * pLeaves;
    int Limit, nLeaves0, nLeaves1;
    int i, k, c;

    assert( pCut0->nLeaves >= pCut1->nLeaves );

    nLeaves0 = (int)pCut0->nLeaves;
    nLeaves1 = (int)pCut1->nLeaves;

    /* the case of the largest cut sizes */
    Limit = p->nVarsMax;
    if ( nLeaves0 == Limit && nLeaves1 == Limit )
    {
        for ( i = 0; i < nLeaves0; i++ )
            if ( pCut0->pLeaves[i] != pCut1->pLeaves[i] )
                return NULL;
        pRes = Rdi_CutAlloc( p );
        for ( i = 0; i < nLeaves0; i++ )
            pRes->pLeaves[i] = pCut0->pLeaves[i];
        pRes->nLeaves = pCut0->nLeaves;
        return pRes;
    }
    /* the case when one of the cuts is the largest */
    if ( nLeaves0 == Limit )
    {
        for ( i = 0; i < nLeaves1; i++ )
        {
            for ( k = nLeaves0 - 1; k >= 0; k-- )
                if ( pCut0->pLeaves[k] == pCut1->pLeaves[i] )
                    break;
            if ( k == -1 )
                return NULL;
        }
        pRes = Rdi_CutAlloc( p );
        for ( i = 0; i < nLeaves0; i++ )
            pRes->pLeaves[i] = pCut0->pLeaves[i];
        pRes->nLeaves = pCut0->nLeaves;
        return pRes;
    }

    /* prepare the cut */
    if ( p->pReady == NULL )
        p->pReady = Rdi_CutAlloc( p );
    pLeaves = p->pReady->pLeaves;

    /* compare two cuts with different numbers */
    i = k = 0;
    for ( c = 0; c < Limit; c++ )
    {
        if ( k == nLeaves1 )
        {
            if ( i == nLeaves0 )
            {
                p->pReady->nLeaves = (unsigned)c;
                pRes = p->pReady;  p->pReady = NULL;
                return pRes;
            }
            pLeaves[c] = pCut0->pLeaves[i++];
            continue;
        }
        if ( i == nLeaves0 )
        {
            if ( k == nLeaves1 )
            {
                p->pReady->nLeaves = (unsigned)c;
                pRes = p->pReady;  p->pReady = NULL;
                return pRes;
            }
            pLeaves[c] = pCut1->pLeaves[k++];
            continue;
        }
        if ( pCut0->pLeaves[i] < pCut1->pLeaves[k] )
        {
            pLeaves[c] = pCut0->pLeaves[i++];
            continue;
        }
        if ( pCut0->pLeaves[i] > pCut1->pLeaves[k] )
        {
            pLeaves[c] = pCut1->pLeaves[k++];
            continue;
        }
        pLeaves[c] = pCut0->pLeaves[i++];
        k++;
    }
    if ( i < nLeaves0 || k < nLeaves1 )
        return NULL;
    p->pReady->nLeaves = (unsigned)c;
    pRes = p->pReady;  p->pReady = NULL;
    return pRes;
}

////////////////////////////////////////////////////////////////////////
///                          COMPUTATION                             ///
////////////////////////////////////////////////////////////////////////

static int Rdi_CutProcessTwo( Rdi_CutMan_t * p, Rdi_Cut_t * pCut0, Rdi_Cut_t * pCut1, Rdi_List_t * pSuperList )
{
    Rdi_Cut_t * pCut;
    /* merge the cuts */
    if ( pCut0->nLeaves >= pCut1->nLeaves )
        pCut = Rdi_CutMergeTwo( p, pCut0, pCut1 );
    else
        pCut = Rdi_CutMergeTwo( p, pCut1, pCut0 );
    if ( pCut == NULL )
        return 0;
    assert( pCut->nLeaves > 1 );
    /* set the signature */
    pCut->uSign = pCut0->uSign | pCut1->uSign;
    /* check containment (fFilter = 1) */
    if ( Rdi_CutFilterOne( p, pSuperList, pCut ) )
        return 0;
    /* add to the list */
    Rdi_ListAdd( pSuperList, pCut );
    /* return status (0 if okay; 1 if exceeded the limit) */
    return ++p->nNodeCuts == p->nKeepMax;
}

static void Rdi_NodeDoComputeCuts( Rdi_CutMan_t * p, Rdi_List_t * pSuper, int Node,
    Rdi_Cut_t * pList0, Rdi_Cut_t * pList1, int fTriv, int TreeCode )
{
    Rdi_Cut_t * pStop0, * pStop1, * pTemp0, * pTemp1;
    Rdi_Cut_t * pStore0 = NULL, * pStore1 = NULL;
    int i, Limit;

    /* start with the elementary cut */
    if ( fTriv )
    {
        pTemp0 = Rdi_CutCreateTriv( p, Node );
        Rdi_ListAdd( pSuper, pTemp0 );
        p->nNodeCuts++;
    }
    /* get the cut lists of children */
    if ( pList0 == NULL || pList1 == NULL )
        return;

    Limit = p->nVarsMax;
    /* if tree cuts are computed, only unit cuts propagate over DAG nodes */
    if ( TreeCode & 1 )
    {
        assert( pList0->nLeaves == 1 );
        pStore0 = pList0->pNext;
        pList0->pNext = NULL;
    }
    if ( TreeCode & 2 )
    {
        assert( pList1->nLeaves == 1 );
        pStore1 = pList1->pNext;
        pList1->pNext = NULL;
    }
    /* find the point in the list where the max-var cuts begin */
    for ( pStop0 = pList0; pStop0; pStop0 = pStop0->pNext )
        if ( pStop0->nLeaves == (unsigned)Limit )
            break;
    for ( pStop1 = pList1; pStop1; pStop1 = pStop1->pNext )
        if ( pStop1->nLeaves == (unsigned)Limit )
            break;

    /* small by small */
    for ( pTemp0 = pList0; pTemp0 != pStop0; pTemp0 = pTemp0->pNext )
        for ( pTemp1 = pList1; pTemp1 != pStop1; pTemp1 = pTemp1->pNext )
        {
            if ( Rdi_CutProcessTwo( p, pTemp0, pTemp1, pSuper ) )
                goto Quits;
        }
    /* small by large */
    for ( pTemp0 = pList0; pTemp0 != pStop0; pTemp0 = pTemp0->pNext )
        for ( pTemp1 = pStop1; pTemp1; pTemp1 = pTemp1->pNext )
        {
            if ( (pTemp0->uSign & pTemp1->uSign) != pTemp0->uSign )
                continue;
            if ( Rdi_CutProcessTwo( p, pTemp0, pTemp1, pSuper ) )
                goto Quits;
        }
    /* small by large */
    for ( pTemp1 = pList1; pTemp1 != pStop1; pTemp1 = pTemp1->pNext )
        for ( pTemp0 = pStop0; pTemp0; pTemp0 = pTemp0->pNext )
        {
            if ( (pTemp0->uSign & pTemp1->uSign) != pTemp1->uSign )
                continue;
            if ( Rdi_CutProcessTwo( p, pTemp0, pTemp1, pSuper ) )
                goto Quits;
        }
    /* large by large */
    for ( pTemp0 = pStop0; pTemp0; pTemp0 = pTemp0->pNext )
        for ( pTemp1 = pStop1; pTemp1; pTemp1 = pTemp1->pNext )
        {
            assert( pTemp0->nLeaves == (unsigned)Limit && pTemp1->nLeaves == (unsigned)Limit );
            if ( pTemp0->uSign != pTemp1->uSign )
                continue;
            for ( i = 0; i < Limit; i++ )
                if ( pTemp0->pLeaves[i] != pTemp1->pLeaves[i] )
                    break;
            if ( i < Limit )
                continue;
            if ( Rdi_CutProcessTwo( p, pTemp0, pTemp1, pSuper ) )
                goto Quits;
        }
Quits:
    if ( TreeCode & 1 )
        pList0->pNext = pStore0;
    if ( TreeCode & 2 )
        pList1->pNext = pStore1;
}

static Rdi_Cut_t * Rdi_NodeComputeCuts( Rdi_CutMan_t * p, int Node, int Node0, int Node1,
    int fCompl0, int fCompl1, int fTriv, int TreeCode )
{
    Rdi_List_t Super, * pSuper = &Super;
    Rdi_Cut_t * pList;

    p->nNodeCuts = 0;
    Rdi_ListStart( pSuper );
    Rdi_NodeDoComputeCuts( p, pSuper, Node, p->vCutsNew[Node0], p->vCutsNew[Node1], fTriv, TreeCode );
    pList = Rdi_ListFinish( pSuper );
    if ( p->nNodeCuts == p->nKeepMax )
        p->nCutsLimit++;
    assert( p->vCutsNew[Node] == NULL );
    p->vCutsNew[Node] = pList;
    (void)fCompl0; (void)fCompl1;
    return pList;
}

/**Function*********************************************************

  Synopsis    [Adapter: Abc_NodeGetCutsRecursive / Abc_NodeGetCuts.]

  Remark      [fDag = 0 and fTree = 1, as called by rd_inv, but with the
                STRICT tree rule (branch recons_tree_detection): every node
                with more than one fanout is a DAG node and may appear in a
                cut only as a LEAF.  ABC's fTree=1 additionally exempts
                MUX/EXOR control nodes (fanout 2 whose two consumers have
                fanout 1 and reconverge), which lets cuts descend through
                them -- the one way an interior node could have a fanout
                outside the cut.  With the strict rule every cut interior
                consists of single-fanout nodes and is therefore closed by
                construction: an interior node's only consumer lies on the
                DFS path toward the root.  fTriv = fDagNode || !fDag = 1.]

***********************************************************************/
static Rdi_Cut_t * Rdi_NodeGetCuts( Rdi_CutMan_t * p, Rdi_Ntk_t * pNtk, int iNode )
{
    int fTriv, TreeCode = 0;
    assert( iNode > pNtk->nPis );

    fTriv = 1; /* !fDag */
    {
        int f0 = pNtk->Fan0[iNode], f1 = pNtk->Fan1[iNode];
        TreeCode  = ( pNtk->nFan[f0] > 1 );
        TreeCode |= ( pNtk->nFan[f1] > 1 ) << 1;
    }
    return Rdi_NodeComputeCuts( p, iNode, pNtk->Fan0[iNode], pNtk->Fan1[iNode],
        pNtk->C0[iNode], pNtk->C1[iNode], fTriv, TreeCode );
}

Rdi_Cut_t * Rdi_CutNodeGetCutsRecursive( Rdi_CutMan_t * p, Rdi_Ntk_t * pNtk, int iNode )
{
    Rdi_Cut_t * pList;
    if ( ( pList = p->vCutsNew[iNode] ) )
        return pList;
    if ( iNode <= pNtk->nPis )
        return NULL; /* CI without a stored trivial cut (dangling PI) */
    Rdi_CutNodeGetCutsRecursive( p, pNtk, pNtk->Fan0[iNode] );
    Rdi_CutNodeGetCutsRecursive( p, pNtk, pNtk->Fan1[iNode] );
    return Rdi_NodeGetCuts( p, pNtk, iNode );
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
