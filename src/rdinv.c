/**CFile****************************************************************

  FileName    [rdinv.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Inverter redistribution on self-dual / self-anti-dual cuts.]

  Remark      [Direct port of the legacy path of ABC's Abc_NtkRmInverter
                (src/base/abci/abcRmInverters.c, fork main line), i.e. what
                the bare "rd_inv" command runs:
                  Abc_NtkRmInverter( pNtk, v, 1, iters, -1e30, NULL, 0, 0 ).
                Library-derived parameters, the -O/-b/-g oracle modes and
                logging are ABC-side features and are not ported. The
                even-SD flag is a dead parameter on this line and is
                omitted. Choice chains are respected exactly as in ABC:
                cones touching choice members are skipped, and choice
                marks propagate from representatives to members.]

***********************************************************************/

#include "rdinv.h"

////////////////////////////////////////////////////////////////////////
///                    SD/SAD DETECTION                              ///
////////////////////////////////////////////////////////////////////////

/* Bit-reverse the low 2^n bits of a truth table (Abc_RdInvBitReverse). */
static unsigned Rdi_BitReverse( unsigned v, unsigned uMsk )
{
    int width;
    unsigned tmp;
    v = ((v >> 1) & 0x55555555) | ((v & 0x55555555) << 1);
    v = ((v >> 2) & 0x33333333) | ((v & 0x33333333) << 2);
    v = ((v >> 4) & 0x0F0F0F0F) | ((v & 0x0F0F0F0F) << 4);
    v = ((v >> 8) & 0x00FF00FF) | ((v & 0x00FF00FF) << 8);
    v = (v >> 16) | (v << 16);
    width = 0;
    tmp = uMsk;
    while ( tmp ) { width += (tmp & 1); tmp >>= 1; }
    return (v >> (32 - width)) & uMsk;
}

/* f self-dual      <=> f(x~) = ~f(x) <=> bitReverse(f) == ~f & mask */
static int Rdi_HasSelfDual( unsigned uTruth, unsigned uMsk )
{
    unsigned reversed = Rdi_BitReverse( uTruth & uMsk, uMsk );
    unsigned dual     = ~uTruth & uMsk;
    return reversed == dual;
}

/* f self-anti-dual <=> f(x~) =  f(x)  <=> bitReverse(f) ==  f & mask */
static int Rdi_HasSelfAntiDual( unsigned uTruth, unsigned uMsk )
{
    unsigned reversed = Rdi_BitReverse( uTruth & uMsk, uMsk );
    return reversed == ( uTruth & uMsk );
}

////////////////////////////////////////////////////////////////////////
///                    CUT CONE SIMULATION                           ///
////////////////////////////////////////////////////////////////////////

/* Simulate the cone (leaves first, then internal nodes in DFS order) with
   the given leaf patterns; normalizes every cone node to phase 0.
   (Port of Abc_ManResubSimulateComp.) */
static void Rdi_SimulateCone( Rdi_Ntk_t * p, const int * vCone, int nCone, int nLeaves,
                              unsigned ** block, int nLeavesMax, int nWords )
{
    int i, k, node;
    for ( i = 0; i < nCone; i++ )
    {
        node = vCone[i];
        p->SimData[node] = ( i < nLeaves ) ? block[i] : block[i - nLeaves + nLeavesMax];
    }
    for ( i = nLeaves; i < nCone; i++ )
    {
        unsigned * puData  = p->SimData[vCone[i]];
        unsigned * puData0 = p->SimData[p->Fan0[vCone[i]]];
        unsigned * puData1 = p->SimData[p->Fan1[vCone[i]]];
        if ( p->C0[vCone[i]] && p->C1[vCone[i]] )
            for ( k = 0; k < nWords; k++ ) puData[k] = ~puData0[k] & ~puData1[k];
        else if ( p->C0[vCone[i]] )
            for ( k = 0; k < nWords; k++ ) puData[k] = ~puData0[k] & puData1[k];
        else if ( p->C1[vCone[i]] )
            for ( k = 0; k < nWords; k++ ) puData[k] = puData0[k] & ~puData1[k];
        else
            for ( k = 0; k < nWords; k++ ) puData[k] = puData0[k] & puData1[k];
    }
    for ( i = 0; i < nCone; i++ )
    {
        unsigned * puData = p->SimData[vCone[i]];
        node = vCone[i];
        p->Phase[node] = ( puData[0] & 1 );
        if ( p->Phase[node] )
            for ( k = 0; k < nWords; k++ )
                puData[k] = ~puData[k];
    }
}

/* Port of AbcRmInvSimCuts for one leaf polarity; returns the node word. */
static unsigned Rdi_SimCut( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                            int * vCone, int * nConeRet, int * vPh, int fFlip,
                            unsigned ** block, int nWords )
{
    int nVar = (int)pCut->nLeaves;
    int nBits  = (1 << nVar);
    int nCone = 0, i, in, k;
    unsigned uNode;

    for ( i = 0; i < nVar; i++ )
        vCone[nCone++] = pCut->pLeaves[i];
    p->TravId++;
    Rdi_NtkDfsSup_rec( p, iNode, vCone, &nCone, pCut->pLeaves, nVar, 0 );
    assert( nCone > nVar );

    /* save the phases of the cone nodes */
    for ( i = 0; i < nCone; i++ )
        vPh[i] = p->Phase[vCone[i]];

    /* fill the leaf patterns (clear first: blocks are shared between polarities) */
    for ( k = 0; k < nVar; k++ )
    {
        block[k][0] = 0;
        for ( in = 0; in < nBits; in++ )
            if ( fFlip ? !( in & (1 << k) ) : ( in & (1 << k) ) )
                block[k][in >> 5] |= (unsigned)(1 << (in & 31));
    }

    Rdi_SimulateCone( p, vCone, nCone, nVar, block, 5, nWords );
    uNode = p->SimData[iNode][0];

    /* clean the simulation data and restore the phases */
    for ( i = 0; i < nCone; i++ )
    {
        p->SimData[vCone[i]] = NULL;
        p->Phase[vCone[i]] = vPh[i];
    }
    *nConeRet = nCone;
    return uNode;
}

/* Port of Abc_RdInvComputeTruthPair: original + input-flipped truth. */
static void Rdi_ComputeTruthPair( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                                  unsigned * uTruthOri, unsigned * uTruthFlipped,
                                  int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    int nVar = (int)pCut->nLeaves;
    int b;
    *uTruthOri     = Rdi_SimCut( p, iNode, pCut, vCone, &b, vPh, 0, block, 1 ) & Rdi_uMask[nVar];
    *uTruthFlipped = Rdi_SimCut( p, iNode, pCut, vCone, &b, vPh, 1, block, 1 ) & Rdi_uMask[nVar];
}

static int Rdi_CutIsSelfDual( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                              int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    unsigned uT0, uT1;
    Rdi_ComputeTruthPair( p, iNode, pCut, &uT0, &uT1, vCone, vPh, block, nBlocks );
    return Rdi_HasSelfDual( uT0, Rdi_uMask[pCut->nLeaves] );
}

static int Rdi_CutIsSelfAntiDual( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                                  int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    unsigned uT0, uT1;
    Rdi_ComputeTruthPair( p, iNode, pCut, &uT0, &uT1, vCone, vPh, block, nBlocks );
    return Rdi_HasSelfAntiDual( uT0, Rdi_uMask[pCut->nLeaves] );
}

////////////////////////////////////////////////////////////////////////
///                    COUNT / FLIP PRIMITIVES                       ///
////////////////////////////////////////////////////////////////////////

static int Rdi_VecIntFind( const int * v, int n, int i )
{
    int k;
    for ( k = 0; k < n; k++ ) if ( v[k] == i ) return k;
    return -1;
}

/* Port of Abc_NtkRmInverterCountInvRatioSelfAntiDual. */
static void Rdi_CountInvRatioSAD( Rdi_Ntk_t * p, const int * vCone, int nCone,
                                  const int * vSup, int nSup,
                                  int * nLocalInv, int * nLocalInvOnCritical,
                                  int * nLocalNonInvOnCritical, int * nLocalSup )
{
    int i_cone, i_fanin, e;
    for ( i_cone = 0; i_cone < nCone; i_cone++ )
    {
        e = vCone[i_cone];
        for ( i_fanin = 0; i_fanin < 2; i_fanin++ )
        {
            int f = i_fanin ? p->Fan1[e] : p->Fan0[e];
            int c = i_fanin ? p->C1[e] : p->C0[e];
            if ( Rdi_VecIntFind( vSup, nSup, f ) < 0 )
                continue;
            if ( c )
                (*nLocalInv)++;
            if ( c && p->MarkA[f] )
                (*nLocalInvOnCritical)++;
            if ( !c && p->MarkA[f] )
                (*nLocalNonInvOnCritical)++;
            (*nLocalSup)++;
        }
    }
}

/* Port of Abc_NtkRmInverterCountInvRatioSelfDual (adds root fanouts). */
static void Rdi_CountInvRatioSD( Rdi_Ntk_t * p, int iNode, const int * vCone, int nCone,
                                 const int * vSup, int nSup,
                                 int * nLocalInv, int * nLocalInvOnCritical,
                                 int * nLocalNonInvOnCritical, int * nLocalSup )
{
    int k, consumer;
    Rdi_CountInvRatioSAD( p, vCone, nCone, vSup, nSup,
                          nLocalInv, nLocalInvOnCritical, nLocalNonInvOnCritical, nLocalSup );
    for ( k = 0; k < p->FoNum[iNode]; k++ )
    {
        int fCompl;
        consumer = p->FoNode[p->FoBeg[iNode] + k];
        if ( Rdi_FanoutIsPo( p, consumer ) )
            fCompl = p->PoC[Rdi_FanoutPo( p, consumer )];
        else
            fCompl = p->FoSide[p->FoBeg[iNode] + k] ? p->C1[consumer] : p->C0[consumer];
        *nLocalInv += fCompl;
        if ( fCompl && p->MarkA[iNode] )
            (*nLocalInvOnCritical)++;
        else if ( !fCompl && p->MarkA[iNode] )
            (*nLocalNonInvOnCritical)++;
        (*nLocalSup)++;
    }
}

/* Port of Abc_NtkRmInverterFlipInvSelfAntiDual. */
static void Rdi_FlipInvSAD( Rdi_Ntk_t * p, const int * vCone, int nCone,
                            const int * vSup, int nSup )
{
    int i_cone, i_fanin, e;
    for ( i_cone = 0; i_cone < nCone; i_cone++ )
    {
        e = vCone[i_cone];
        for ( i_fanin = 0; i_fanin < 2; i_fanin++ )
        {
            int f = i_fanin ? p->Fan1[e] : p->Fan0[e];
            if ( Rdi_VecIntFind( vSup, nSup, f ) < 0 )
                continue;
            if ( i_fanin == 0 )
                p->C0[e] ^= 1;
            else
                p->C1[e] ^= 1;
        }
    }
}

/* Port of Abc_NtkRmInverterFlipInvSelfDual (adds root fanouts). */
static void Rdi_FlipInvSD( Rdi_Ntk_t * p, int iNode, const int * vCone, int nCone,
                           const int * vSup, int nSup )
{
    int k, consumer;
    Rdi_FlipInvSAD( p, vCone, nCone, vSup, nSup );
    for ( k = 0; k < p->FoNum[iNode]; k++ )
    {
        consumer = p->FoNode[p->FoBeg[iNode] + k];
        if ( Rdi_FanoutIsPo( p, consumer ) )
            p->PoC[Rdi_FanoutPo( p, consumer )] ^= 1;
        else if ( p->FoSide[p->FoBeg[iNode] + k] == 0 )
            p->C0[consumer] ^= 1;
        else
            p->C1[consumer] ^= 1;
    }
}

////////////////////////////////////////////////////////////////////////
///                    THE GREEDY POLICY (LEGACY)                    ///
////////////////////////////////////////////////////////////////////////

/* Port of Abc_RdInvProcessCuts restricted to the legacy count policy. */
static void Rdi_ProcessCuts( Rdi_Ntk_t * p, int iNode, const int * vCone, int nCone,
                             Rdi_Cut_t ** vCuts, int nCuts, int fIsSelfDual,
                             int * nCountCritical, int * nCountNonCritical, int * nCount )
{
    int i;
    for ( i = 0; i < nCuts; i++ )
    {
        Rdi_Cut_t * pCut = vCuts[i];
        int nLocalInv = 0, nLocalSup = 0, nLocalInvOnCritical = 0, nLocalNonInvOnCritical = 0;
        int fCheckCritical, fCheckNonCritical, fDoFlip, fTimingDriven;

        if ( fIsSelfDual )
            Rdi_CountInvRatioSD( p, iNode, vCone, nCone, pCut->pLeaves, (int)pCut->nLeaves,
                                 &nLocalInv, &nLocalInvOnCritical, &nLocalNonInvOnCritical, &nLocalSup );
        else
            Rdi_CountInvRatioSAD( p, vCone, nCone, pCut->pLeaves, (int)pCut->nLeaves,
                                  &nLocalInv, &nLocalInvOnCritical, &nLocalNonInvOnCritical, &nLocalSup );

        fCheckCritical    = ( nLocalInvOnCritical > nLocalNonInvOnCritical );
        fCheckNonCritical = ( nLocalInvOnCritical == 0 && nLocalNonInvOnCritical == 0 &&
                              nLocalSup > 0 && (float)nLocalInv / nLocalSup >= 0.5f );

        fDoFlip = ( fCheckCritical || fCheckNonCritical );
        fTimingDriven = fCheckCritical;

        if ( fDoFlip )
        {
            if ( fTimingDriven )
                (*nCountCritical)++;
            else
                (*nCountNonCritical)++;
            if ( fIsSelfDual )
                Rdi_FlipInvSD( p, iNode, vCone, nCone, pCut->pLeaves, (int)pCut->nLeaves );
            else
                Rdi_FlipInvSAD( p, vCone, nCone, pCut->pLeaves, (int)pCut->nLeaves );
            (*nCount)++;
        }
    }
}

////////////////////////////////////////////////////////////////////////
///                    AVAILABLE CUTS (SD / SAD)                     ///
////////////////////////////////////////////////////////////////////////

static void Rdi_AvaCuts( Rdi_Ntk_t * p, int iNode, Rdi_CutMan_t * pCutMan,
                         Rdi_Cut_t ** vASDCuts, int * nASD,
                         Rdi_Cut_t ** vASADCuts, int * nASAD,
                         int * vCone, int * vPh, unsigned ** block, int nBlocks, int iVerbose )
{
    Rdi_Cut_t * pCut;
    int nCuts = 0;
    *nASD = 0; *nASAD = 0;
    pCut = Rdi_CutNodeGetCutsRecursive( pCutMan, p, iNode );
    if ( pCut == NULL )
    {
        printf( "Warning: cut computation returned NULL for node %d\n", iNode );
        return;
    }
    for ( pCut = pCut->pNext; pCut; pCut = pCut->pNext )
    {
        if ( Rdi_CutIsSelfDual( p, iNode, pCut, vCone, vPh, block, nBlocks ) )
            vASDCuts[(*nASD)++] = pCut;
        if ( Rdi_CutIsSelfAntiDual( p, iNode, pCut, vCone, vPh, block, nBlocks ) )
            vASADCuts[(*nASAD)++] = pCut;
        nCuts++;
    }
    if ( iVerbose )
    {
        printf("    %d cuts have been found and processed.\n", nCuts);
        printf("    Retrieved %d(%d) of cuts in self-anti-dual and %d(%d) of cuts in self-dual.\n",
               *nASAD, *nASAD, *nASD, *nASD);
    }
}

////////////////////////////////////////////////////////////////////////
///                    CRITICALITY / STATISTICS                      ///
////////////////////////////////////////////////////////////////////////

/* Port of Abc_NtkMarkCriticalNodesScale. */
static void Rdi_MarkCriticalNodesScale( Rdi_Ntk_t * p )
{
    int i, Counter = 0;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        if ( p->ReqLevel[i] - p->Level[i] <= 1 )
        {
            p->MarkA[i] = 1;
            p->MarkB[i] = p->ReqLevel[i] - p->Level[i];
            p->MarkC[i] = 1;
            Counter++;
        }
    }
    printf( "The number of nodes on the critical paths = %6d  (%5.2f %%)\n",
            Counter, 100.0 * Counter / p->nAnds );
}

static int Rdi_IntCmpDesc( const void * a, const void * b )
{
    return *(const int *)b - *(const int *)a;
}

/* Port of AbcRmInvFetchMaxLSlack. */
static void Rdi_FetchMaxLSlack( Rdi_Ntk_t * p, int * iLSM )
{
    int i, n = 0;
    int * vLS = (int *)malloc( (p->nAnds ? p->nAnds : 1) * sizeof(int) );
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
        vLS[n++] = p->ReqLevel[i] - p->Level[i];
    if ( n == 0 ) { *iLSM = 0; free( vLS ); return; }
    qsort( vLS, n, sizeof(int), Rdi_IntCmpDesc );
    *iLSM = vLS[0];
    free( vLS );
}

/* Port of AbcRmInvCollectNCE. */
static void Rdi_CollectNCE( Rdi_Ntk_t * p, int iThreshold, int * iCount )
{
    int i, k;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        if ( p->ReqLevel[i] - p->Level[i] <= iThreshold )
        {
            *iCount += p->C0[i];
            *iCount += p->C1[i];
        }
    }
    for ( k = 0; k < p->nPos; k++ )
    {
        int d = p->PoDrv[k];
        if ( p->PoC[k] && d > p->nPis && ( p->ReqLevel[d] - p->Level[d] <= iThreshold ) )
            (*iCount)++;
    }
}

/* Port of Abc_NtkCollectInvRelatedSlack. */
static void Rdi_CollectInvRelatedSlack( Rdi_Ntk_t * p, int * invSlack )
{
    int i;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        if ( p->C0[i] == 1 )
            (*invSlack) += p->MarkB[p->Fan0[i]];
        if ( p->C1[i] == 1 )
            (*invSlack) += p->MarkB[p->Fan1[i]];
    }
}

////////////////////////////////////////////////////////////////////////
///                    TOP LEVEL                                     ///
////////////////////////////////////////////////////////////////////////

void Rdi_NtkRdInv( Rdi_Ntk_t * p, int iVerbose, int nIters )
{
    int i, iIter;
    int nCountCriticalSAD = 0, nCountNonCriticalSAD = 0, nCountSAD = 0;
    int nCountCriticalSD = 0, nCountNonCriticalSD = 0, nCountSD = 0;
    int nTotalNodes = p->nAnds, nProcessed = 0;
    int nTotalFlips = 0;
    Rdi_CutMan_t * pCutMan;
    int * vCone, * vSupp, * vConeF, * vConeSim, * vPh;
    Rdi_Cut_t ** vASDCuts, ** vASADCuts;
    unsigned ** block;
    int nBlocks, b;

    if ( iVerbose )
    {
        int LevelMax = Rdi_NtkComputeLevels( p );
        printf( "Processing strashed AIG network with %d nodes, %d PIs, %d POs\n",
                p->nAnds, p->nPis, p->nPos );
        printf( "Network level: %d\n", LevelMax );
    }

    Rdi_NtkStartReverseLevels( p );
    Rdi_MarkCriticalNodesScale( p );

    /* propagate the choice representatives' marks down their chains */
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        if ( RdiNodeIsChoice( p, i ) )
        {
            int cur = p->Sibl[i];
            while ( cur != -1 )
            {
                p->MarkA[cur] = 1;
                p->MarkB[cur] = p->MarkB[i];
                p->MarkC[cur] = p->MarkC[i];
                cur = p->Sibl[cur];
            }
        }
    }

    pCutMan = Rdi_CutManStart( 5, 250, p->nObjs );
    for ( i = 1; i <= p->nPis; i++ )
        if ( p->nFan[i] > 0 )
            Rdi_CutNodeSetTriv( pCutMan, i );

    /* scratch buffers */
    vCone  = (int *)malloc( p->nObjs * sizeof(int) );
    vSupp  = (int *)malloc( p->nObjs * sizeof(int) );
    vConeF = (int *)malloc( p->nObjs * sizeof(int) );
    vConeSim = (int *)malloc( p->nObjs * sizeof(int) );
    vPh    = (int *)malloc( p->nObjs * sizeof(int) );
    vASDCuts  = (Rdi_Cut_t **)malloc( 300 * sizeof(Rdi_Cut_t *) );
    vASADCuts = (Rdi_Cut_t **)malloc( 300 * sizeof(Rdi_Cut_t *) );
    nBlocks = RDI_SIM_SIZE + p->nAnds; /* >= any cone's internal count + 5 */
    block = (unsigned **)malloc( nBlocks * sizeof(unsigned *) );
    {
        unsigned * mem = (unsigned *)calloc( nBlocks, sizeof(unsigned) );
        for ( b = 0; b < nBlocks; b++ )
            block[b] = mem + b;
    }

    for ( iIter = 0; iIter < nIters; iIter++ )
    {
        int nFlipsThisPass = 0;
        int iNode;
        for ( iNode = p->nPis + 1; iNode < p->nObjs; iNode++ )
        {
            int nCone = 0, nSupp = 0, nConeFull, i_sup, i_check;
            int nASD = 0, nASAD = 0;
            int nSADBefore, nSDBefore;
            int fSkipNode = 0;

            if ( p->nFan[iNode] == 1 && p->Sibl[iNode] != -1 )
                continue;

            /* deref -> collect -> ref (Abc_NodeMffcConeSuppCollect) */
            Rdi_NodeDeref_rec( p, iNode );
            Rdi_NodeMffcConeSupp( p, iNode, vCone, &nCone, vSupp, &nSupp );
            Rdi_NodeRef_rec( p, iNode );
            /* combined cone = support leaves first, then internal nodes
               (the net effect of ABC's reverse front-insert loop) */
            for ( i_sup = 0; i_sup < nSupp; i_sup++ )
                vConeF[i_sup] = vSupp[i_sup];
            memcpy( vConeF + nSupp, vCone, nCone * sizeof(int) );
            nConeFull = nSupp + nCone;

            /* skip if any cone-internal node (root included) is a choice member */
            for ( i_check = nSupp; i_check < nConeFull; i_check++ )
            {
                if ( p->Sibl[vConeF[i_check]] != -1 )
                {
                    fSkipNode = 1;
                    break;
                }
            }
            if ( fSkipNode )
                continue;

            Rdi_AvaCuts( p, iNode, pCutMan, vASDCuts, &nASD, vASADCuts, &nASAD,
                         vConeSim, vPh, block, nBlocks, iVerbose );

            nSADBefore = nCountSAD;
            nSDBefore  = nCountSD;

            Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASADCuts, nASAD, 0,
                             &nCountCriticalSAD, &nCountNonCriticalSAD, &nCountSAD );
            Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASDCuts, nASD, 1,
                             &nCountCriticalSD, &nCountNonCriticalSD, &nCountSD );

            if ( nCountSAD > nSADBefore || nCountSD > nSDBefore )
            {
                nProcessed++;
                nFlipsThisPass++;
            }
        }
        nTotalFlips += nFlipsThisPass;
        if ( iVerbose )
            printf( "[rd_inv] pass %d/%d: %d flips this pass (%d cumulative)\n",
                    iIter + 1, nIters, nFlipsThisPass, nTotalFlips );
        if ( nFlipsThisPass == 0 )
            break;
    }

    if ( iVerbose )
    {
        int iNCEBefore = 0, iNCEAfter = 0, invSlackBefore = 0, invSlackAfter = 0, iLSM = 0;
        Rdi_FetchMaxLSlack( p, &iLSM );
        Rdi_CollectNCE( p, iLSM, &iNCEBefore );
        Rdi_CollectInvRelatedSlack( p, &invSlackBefore );
        Rdi_CollectNCE( p, iLSM, &iNCEAfter );
        Rdi_CollectInvRelatedSlack( p, &invSlackAfter );
        printf( "=====Statistics about invNum with Threshold %d=====\n", iLSM );
        printf( "Before %d   After %d    Gain %d \n", iNCEBefore, iNCEAfter, iNCEBefore - iNCEAfter );
        if ( iNCEAfter > 0 || iNCEBefore > 0 )
            printf( "=====Statistics about edges that ease on slack=====\n"
                    "Ease Gain %f \n", (float)invSlackAfter / (iNCEAfter ? iNCEAfter : 1) - (float)invSlackBefore / (iNCEBefore ? iNCEBefore : 1) );
    }

    Rdi_CutManStop( pCutMan );

    /* clean the marks (Abc_NtkCleanMarkABC) */
    for ( i = 0; i < p->nObjs; i++ )
    {
        p->MarkA[i] = 0;
        p->MarkB[i] = 0;
        p->MarkC[i] = 0;
    }

    printf( "Total %d self-anti-dual functions", nCountSAD );
    if ( nCountSAD > 0 )
        printf( ", Critical(%f), Non-critical(%f)", (float)nCountCriticalSAD / nCountSAD, (float)nCountNonCriticalSAD / nCountSAD );
    printf( " / %d self-dual are modified", nCountSD );
    if ( nCountSD > 0 )
        printf( ", Critical(%f), Non-critical(%f)", (float)nCountCriticalSD / nCountSD, (float)nCountNonCriticalSD / nCountSD );
    printf( ". Total process rate %f\n", nTotalNodes > 0 ? (float)nProcessed / nTotalNodes : 0.0f );

    free( vCone ); free( vSupp ); free( vConeF ); free( vConeSim ); free( vPh );
    free( vASDCuts ); free( vASADCuts );
    free( block[0] ); free( block );
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
