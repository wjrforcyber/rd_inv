/**CFile****************************************************************

  FileName    [rdinv.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Inverter redistribution on self-dual / self-anti-dual cuts.]

  Remark      [Port of ABC's Abc_NtkRmInverter and its two policies
                (src/base/abci/abcRmInverters.c, fork main line):
                  - default: the legacy count-based policy, what the bare
                    "rd_inv" command runs
                    Abc_NtkRmInverter( pNtk, v, 1, iters, -1e30, NULL, 0, 0 );
                  - fOptimalSubset: the optimal local subset policy of
                    "rd_inv -O" (Algorithm 1 of the paper), with the
                    larger-subset tie-break always enabled, i.e. ABC's
                    behaviour when no library is loaded.
                Library-derived parameters (including the library-aware
                tie-break on the XOR/XNOR delay delta), the -b/-g oracle
                modes and logging are ABC-side features and are not ported.
                The even-SD flag is a dead parameter and is omitted.
                Choice chains are respected exactly as in ABC: cones
                touching choice members are skipped, and choice marks
                propagate from representatives to members.]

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
static unsigned Rdi_SimCut( Rdi_Ntk_t * p, int iNode, const int * pLeaves, int nLeaves,
                            int * vCone, int * nConeRet, int * vPh, int fFlip,
                            unsigned ** block, int nWords )
{
    int nVar = nLeaves;
    int nBits  = (1 << nVar);
    int nCone = 0, i, in, k;
    unsigned uNode;

    for ( i = 0; i < nVar; i++ )
        vCone[nCone++] = pLeaves[i];
    p->TravId++;
    Rdi_NtkDfsSup_rec( p, iNode, vCone, &nCone, pLeaves, nVar, 0 );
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
                block[k][in >> 5] |= (1u << (in & 31));   /* unsigned: may shift by 31 */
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
static void Rdi_ComputeTruthPair( Rdi_Ntk_t * p, int iNode, const int * pLeaves, int nLeaves,
                                  unsigned * uTruthOri, unsigned * uTruthFlipped,
                                  int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    int b;
    *uTruthOri     = Rdi_SimCut( p, iNode, pLeaves, nLeaves, vCone, &b, vPh, 0, block, 1 ) & Rdi_uMask[nLeaves];
    *uTruthFlipped = Rdi_SimCut( p, iNode, pLeaves, nLeaves, vCone, &b, vPh, 1, block, 1 ) & Rdi_uMask[nLeaves];
}

static int Rdi_CutIsSelfDual( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                              int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    unsigned uT0, uT1;
    Rdi_ComputeTruthPair( p, iNode, pCut->pLeaves, (int)pCut->nLeaves, &uT0, &uT1, vCone, vPh, block, nBlocks );
    return Rdi_HasSelfDual( uT0, Rdi_uMask[pCut->nLeaves] );
}

static int Rdi_CutIsSelfAntiDual( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut,
                                  int * vCone, int * vPh, unsigned ** block, int nBlocks )
{
    unsigned uT0, uT1;
    Rdi_ComputeTruthPair( p, iNode, pCut->pLeaves, (int)pCut->nLeaves, &uT0, &uT1, vCone, vPh, block, nBlocks );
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
/* Toggle the cut's boundary edges into nodes of the cut's INTERIOR (vInt,
   the DFS cone from the root stopping at the cut's leaves) -- NOT into
   nodes of the whole MFFC cone.  The SAD/SD certificate covers exactly
   this scope, PROVIDED the interior is closed: every interior node other
   than the root has all of its fanouts inside the interior, so a flipped
   value can only travel up to the root, where the SAD/SD property absorbs
   it (SD: the root complements and its fanout edges are toggled in
   compensation).  Under the STRICT tree rule (branch recons_tree_detection)
   every interior node has exactly one fanout, whose consumer lies on the
   DFS path toward the root, so closure holds by construction;
   Rdi_CutIsFlippable is kept as a defensive check of it. */
static void Rdi_FlipInvSAD( Rdi_Ntk_t * p, const int * vInt, int nInt,
                            const int * vSup, int nSup )
{
    int i_x, i_fanin, e;
    for ( i_x = 0; i_x < nInt; i_x++ )
    {
        e = vInt[i_x];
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
static void Rdi_FlipInvSD( Rdi_Ntk_t * p, int iNode, const int * vInt, int nInt,
                           const int * vSup, int nSup )
{
    int k, consumer;
    Rdi_FlipInvSAD( p, vInt, nInt, vSup, nSup );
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

/* Re-check the cut's SD/SAD property on the CURRENT complement bits.
   Cuts are certified once at collection time, but earlier flips of the
   same node may have changed the cone since; a flip whose certificate no
   longer holds must be skipped (soundness). */
static int Rdi_CutRecert( Rdi_Ntk_t * p, int iNode, const int * pLeaves, int nLeaves, int fSelfDual,
                          int * vConeSim, int * vPh, unsigned ** block, int nBlocks )
{
    unsigned uT0, uT1;
    Rdi_ComputeTruthPair( p, iNode, pLeaves, nLeaves, &uT0, &uT1, vConeSim, vPh, block, nBlocks );
    return fSelfDual ? Rdi_HasSelfDual( uT0, Rdi_uMask[nLeaves] )
                     : Rdi_HasSelfAntiDual( uT0, Rdi_uMask[nLeaves] );
}

/* A certified cut is FLIPPABLE only if its interior is closed: every
   interior node other than the root has all of its fanouts inside the
   interior.

   ABC's cut engine lets cuts run through MUX/EXOR control nodes (a node
   with two fanouts that reconverge at one node), so with ABC's tree rule
   an interior node could have a fanout OUTSIDE the interior -- a leaf of
   the same cut, or a node of the sibling branch -- and flipping would
   change a function that nothing compensates for.  The STRICT tree rule
   of branch recons_tree_detection (fanout > 1 alone truncates, no
   exemption) makes this impossible by construction: every interior node
   has exactly one fanout, on the DFS path toward the root.  This check
   is kept as a defensive verification of that invariant; it must never
   reject.

   A closed interior is also contained in the root's MFFC cone, which
   keeps the trial flips of the -O subset search inside the saved state
   that is restored afterwards.

   Returns 1 and leaves the interior in vInt when the cut is flippable. */
static int Rdi_CutIsFlippable( Rdi_Ntk_t * p, int iNode, const Rdi_Cut_t * pCut, int * vInt )
{
    int nInt = 0, i, k, x;
    p->TravId++;
    Rdi_NtkDfsSup_rec( p, iNode, vInt, &nInt, pCut->pLeaves, (int)pCut->nLeaves, 0 );
    p->TravId++;                              /* fresh stamp: interior only */
    for ( i = 0; i < nInt; i++ )
        p->Trav[vInt[i]] = p->TravId;
    for ( i = 0; i < nInt; i++ )
    {
        x = vInt[i];
        if ( x == iNode )                     /* the root's fanouts are compensated (SD) or untouched (SAD) */
            continue;
        for ( k = 0; k < p->FoNum[x]; k++ )
        {
            int fo = p->FoNode[p->FoBeg[x] + k];
            if ( Rdi_FanoutIsPo( p, fo ) || p->Trav[fo] != p->TravId )
                return 0;
        }
    }
    return 1;
}

/* Returns 1 iff the flip just applied turned some node into a structural
   duplicate: an interior node whose complement bits were toggled, or -- for
   a self-dual flip, which also toggles the root's fanout edges -- a fanout
   of the root (e.g. R*z became ~R*z, which may already exist elsewhere).
   Such a flip is reverted, because ABC's reader merges duplicate ANDs and
   that shifts the node numbers the choice extension refers to. */
static int Rdi_FlipMakesDuplicate( Rdi_Ntk_t * p, int iNode, int fSelfDual,
                                   const int * vInt, int nInt )
{
    int i;
    for ( i = 0; i < nInt; i++ )
        if ( Rdi_GroupHasTwin( p, vInt[i] ) )
            return 1;
    if ( fSelfDual )
        for ( i = 0; i < p->FoNum[iNode]; i++ )
        {
            int consumer = p->FoNode[p->FoBeg[iNode] + i];
            if ( !Rdi_FanoutIsPo( p, consumer ) && Rdi_GroupHasTwin( p, consumer ) )
                return 1;
        }
    return 0;
}

////////////////////////////////////////////////////////////////////////
///                    THE GREEDY POLICY (LEGACY)                    ///
////////////////////////////////////////////////////////////////////////

/* Port of Abc_RdInvProcessCuts restricted to the legacy count policy.
   vCone/nCone (the MFFC cone) drive the fire-decision counts, exactly as
   in ABC.  The flip itself is applied only after RE-CERTIFYING the cut
   on the current complement bits, and only to the cut's interior. */
static void Rdi_ProcessCuts( Rdi_Ntk_t * p, int iNode, const int * vCone, int nCone,
                             Rdi_Cut_t ** vCuts, int nCuts, int fIsSelfDual,
                             int * nCountCritical, int * nCountNonCritical, int * nCount,
                             int * vInt, int * vConeSim, int * vPh, unsigned ** block, int nBlocks )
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
            /* re-certify on the CURRENT complement bits: earlier flips at
               this node may have invalidated this cut's certificate */
            if ( !Rdi_CutRecert( p, iNode, pCut->pLeaves, (int)pCut->nLeaves, fIsSelfDual, vConeSim, vPh, block, nBlocks ) )
                continue;
            /* compute the cut's interior (DFS from the root, stopping at
               the cut's leaves) and flip only its boundary edges */
            int nInt = 0;
            p->TravId++;
            Rdi_NtkDfsSup_rec( p, iNode, vInt, &nInt, pCut->pLeaves, (int)pCut->nLeaves, 0 );
            if ( fIsSelfDual )
                Rdi_FlipInvSD( p, iNode, vInt, nInt, pCut->pLeaves, (int)pCut->nLeaves );
            else
                Rdi_FlipInvSAD( p, vInt, nInt, pCut->pLeaves, (int)pCut->nLeaves );
            {   /* revert flips that created a structural duplicate */
                if ( Rdi_FlipMakesDuplicate( p, iNode, fIsSelfDual, vInt, nInt ) )
                {
                    if ( fIsSelfDual )
                        Rdi_FlipInvSD( p, iNode, vInt, nInt, pCut->pLeaves, (int)pCut->nLeaves );
                    else
                        Rdi_FlipInvSAD( p, vInt, nInt, pCut->pLeaves, (int)pCut->nLeaves );
                    continue;
                }
            }
            if ( fTimingDriven )
                (*nCountCritical)++;
            else
                (*nCountNonCritical)++;
            (*nCount)++;
        }
    }
}

////////////////////////////////////////////////////////////////////////
///               OPTIMAL LOCAL SUBSET POLICY (-O)                   ///
////////////////////////////////////////////////////////////////////////

static int Rdi_PopCount( unsigned x )
{
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount( x );
#else
    x = x - ((x >> 1) & 0x55555555);
    x = (x & 0x33333333) + ((x >> 2) & 0x33333333);
    x = (x + (x >> 4)) & 0x0F0F0F0F;
    return (int)((x * 0x01010101) >> 24);
#endif
}

/* Port of Abc_RdInvCountWeightedInv: weighted complemented-edge count on
   the cut boundary.  vCone is the combined cone (support first), and an
   edge counts only when its fanin is in the cost-support set (union of
   all cut leaf sets plus the MFFC support).  Critical destinations
   (MarkC: slack <= 1) weigh double; the root's fanout edges are weighted
   by the root's own criticality.  Returns cost x 1000. */
static int Rdi_CountWeightedInv( Rdi_Ntk_t * p, int iNode,
                                 const int * vCone, int nCone,
                                 const int * vCostSupp, int nCostSupp )
{
    float cost = 0.0f;
    int i, j, k, e;

    for ( i = 0; i < nCone; i++ )
    {
        e = vCone[i];
        for ( j = 0; j < 2; j++ )
        {
            int f = j ? p->Fan1[e] : p->Fan0[e];
            int c = j ? p->C1[e]  : p->C0[e];
            if ( Rdi_VecIntFind( vCostSupp, nCostSupp, f ) < 0 )
                continue;
            if ( c )
                cost += p->MarkC[e] ? 2.0f : 1.0f;
        }
    }
    /* root fanout edges (PO consumers included, as in ABC) */
    for ( k = 0; k < p->FoNum[iNode]; k++ )
    {
        int consumer = p->FoNode[p->FoBeg[iNode] + k];
        int c;
        if ( Rdi_FanoutIsPo( p, consumer ) )
            c = p->PoC[Rdi_FanoutPo( p, consumer )];
        else
            c = p->FoSide[p->FoBeg[iNode] + k] ? p->C1[consumer] : p->C0[consumer];
        if ( c )
            cost += p->MarkC[iNode] ? 2.0f : 1.0f;
    }
    return (int)(cost * 1000.0f);
}

/* undo helper for the subset search: cone complement bits + root fanout
   edge complement bits (one saved bit per fanout edge, in edge order) */
static void Rdi_OptRestore( Rdi_Ntk_t * p, int iNode,
                            const int * vConeF, int nConeFull,
                            const int * pSaveC0, const int * pSaveC1,
                            const int * pSaveFoC )
{
    int i, k;
    for ( i = 0; i < nConeFull; i++ )
    {
        int e = vConeF[i];
        p->C0[e] = (uint8_t)pSaveC0[i];
        p->C1[e] = (uint8_t)pSaveC1[i];
    }
    for ( k = 0; k < p->FoNum[iNode]; k++ )
    {
        int consumer = p->FoNode[p->FoBeg[iNode] + k];
        if ( Rdi_FanoutIsPo( p, consumer ) )
            p->PoC[Rdi_FanoutPo( p, consumer )] = (uint8_t)pSaveFoC[k];
        else if ( p->FoSide[p->FoBeg[iNode] + k] == 0 )
            p->C0[consumer] = (uint8_t)pSaveFoC[k];
        else
            p->C1[consumer] = (uint8_t)pSaveFoC[k];
    }
}

/* Port of Abc_RdInvProcessNodeOptimal: enumerate all 2^nCuts subsets of
   the node's {SAD, SD} cuts (nCuts <= 20, greedy fallback above that),
   evaluate each on a saved copy of the complement bits, keep the subset
   minimizing the weighted complemented-edge count; on equal cost prefer
   the larger subset (the tie-break; always enabled here because no
   library is loaded -- ABC's no-library default). */
static void Rdi_ProcessNodeOptimal(
    Rdi_Ntk_t * p, int iNode,
    const int * vConeF, int nConeFull, const int * vSupp, int nSupp,
    Rdi_Cut_t ** vASADCuts, int nSAD,
    Rdi_Cut_t ** vASDCuts, int nSD,
    int * pnCountCritical, int * pnCountNonCritical, int * pnCount,
    int iVerbose, int * pnFallback,
    int * vInt, int * vConeSim, int * vPh, unsigned ** block, int nBlocks )
{
    int j, i, k, e;
    int nCuts = nSAD + nSD;
    int nSubset, bestSubset, bestCost, cost, initCost;
    int nTotalSubsets, nFlipsApplied = 0;
    int * pSaveC0, * pSaveC1, * pSaveFoC;
    int * vCostSupp;
    int * pUsable = NULL;           /* cut j may be flipped (inside the cone) */
    int nCostSupp = 0;
    /* per-cut interior lists (DFS from the root stopping at the cut's
       leaves), back to back in one arena; flips toggle ONLY these nodes */
    int ** ppInt = NULL;            /* ppInt[j] = interior list of cut j */
    int * pIntN = NULL;             /* pIntN[j] = its size */
    int * pArena = NULL;            /* backs all the lists */
    int nArena = 0, nArenaUsed = 0;

    if ( nCuts == 0 )
        return;

    /* too many cuts -- fall back to the greedy count-based policy, exactly
       as ABC does: the SAD cuts with fIsSelfDual = 0, then the SD cuts with
       fIsSelfDual = 1 */
    if ( nCuts > 20 )
    {
        (*pnFallback)++;
        Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASADCuts, nSAD, 0,
                         pnCountCritical, pnCountNonCritical, pnCount,
                         vInt, vConeSim, vPh, block, nBlocks );
        Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASDCuts, nSD, 1,
                         pnCountCritical, pnCountNonCritical, pnCount,
                         vInt, vConeSim, vPh, block, nBlocks );
        return;
    }

    /* precompute each cut's interior: two passes (count, then fill) */
    {
        int * pTmpN = (int *)calloc( nCuts, sizeof(int) );
        for ( j = 0; j < nCuts; j++ )
        {
            Rdi_Cut_t * pc = ( j < nSAD ) ? vASADCuts[j] : vASDCuts[j - nSAD];
            int n = 0;
            p->TravId++;
            Rdi_NtkDfsSup_rec( p, iNode, vConeSim, &n, pc->pLeaves, (int)pc->nLeaves, 0 );
            pTmpN[j] = n;
            nArena += n;
        }
        pArena   = (int *)malloc( (nArena ? nArena : 1) * sizeof(int) );
        pIntN    = (int *)malloc( nCuts * sizeof(int) );
        ppInt    = (int **)malloc( nCuts * sizeof(int *) );
        for ( j = 0; j < nCuts; j++ )
        {
            Rdi_Cut_t * pc = ( j < nSAD ) ? vASADCuts[j] : vASDCuts[j - nSAD];
            int n = 0;
            p->TravId++;
            Rdi_NtkDfsSup_rec( p, iNode, pArena + nArenaUsed, &n, pc->pLeaves, (int)pc->nLeaves, 0 );
            ppInt[j] = pArena + nArenaUsed;
            pIntN[j] = n;
            nArenaUsed += n;
        }
        assert( nArenaUsed == nArena );
        free( pTmpN );
    }

    /* defensive: a cut's interior must lie inside the root's cone, otherwise
       the subset search could not restore its trial flips.  A closed interior
       always is (see Rdi_CutIsFlippable), so this never triggers; it merely
       makes the restore airtight. */
    pUsable = (int *)calloc( nCuts, sizeof(int) );
    p->TravId++;
    for ( i = 0; i < nConeFull; i++ )
        p->Trav[vConeF[i]] = p->TravId;
    for ( j = 0; j < nCuts; j++ )
    {
        int inside = 1;
        for ( i = 0; i < pIntN[j]; i++ )
            if ( p->Trav[ppInt[j][i]] != p->TravId ) { inside = 0; break; }
        pUsable[j] = inside;
    }

    /* save initial complement bits: every cone entry (support leaves
       included, as in ABC) and every root fanout edge */
    pSaveC0 = (int *)malloc( nConeFull * sizeof(int) );
    pSaveC1 = (int *)malloc( nConeFull * sizeof(int) );
    pSaveFoC = (int *)malloc( (p->FoNum[iNode] ? p->FoNum[iNode] : 1) * sizeof(int) );
    for ( i = 0; i < nConeFull; i++ )
    {
        e = vConeF[i];
        pSaveC0[i] = p->C0[e];
        pSaveC1[i] = p->C1[e];
    }
    for ( k = 0; k < p->FoNum[iNode]; k++ )
    {
        int consumer = p->FoNode[p->FoBeg[iNode] + k];
        pSaveFoC[k] = Rdi_FanoutIsPo( p, consumer )
            ? p->PoC[Rdi_FanoutPo( p, consumer )]
            : ( p->FoSide[p->FoBeg[iNode] + k] ? p->C1[consumer] : p->C0[consumer] );
    }

    /* cost support = union of all cut leaf sets, then the MFFC support;
       these are all the nodes whose fanin edges any flip could toggle */
    vCostSupp = (int *)malloc( p->nObjs * sizeof(int) );
    for ( j = 0; j < nSAD; j++ )
        for ( i = 0; i < (int)vASADCuts[j]->nLeaves; i++ )
            if ( Rdi_VecIntFind( vCostSupp, nCostSupp, vASADCuts[j]->pLeaves[i] ) < 0 )
                vCostSupp[nCostSupp++] = vASADCuts[j]->pLeaves[i];
    for ( j = 0; j < nSD; j++ )
        for ( i = 0; i < (int)vASDCuts[j]->nLeaves; i++ )
            if ( Rdi_VecIntFind( vCostSupp, nCostSupp, vASDCuts[j]->pLeaves[i] ) < 0 )
                vCostSupp[nCostSupp++] = vASDCuts[j]->pLeaves[i];
    for ( i = 0; i < nSupp; i++ )
        if ( Rdi_VecIntFind( vCostSupp, nCostSupp, vSupp[i] ) < 0 )
            vCostSupp[nCostSupp++] = vSupp[i];

    /* enumerate all subsets; pick lowest cost, larger subset on ties */
    bestSubset = 0;
    bestCost   = 0x7FFFFFFF;
    nTotalSubsets = 1 << nCuts;
    for ( nSubset = 0; nSubset < nTotalSubsets; nSubset++ )
    {
        Rdi_OptRestore( p, iNode, vConeF, nConeFull, pSaveC0, pSaveC1, pSaveFoC );
        for ( j = 0; j < nCuts; j++ )
        {
            if ( !( nSubset & (1 << j) ) || !pUsable[j] )
                continue;
            if ( j >= nSAD )
                Rdi_FlipInvSD( p, iNode, ppInt[j], pIntN[j],
                               vASDCuts[j - nSAD]->pLeaves, (int)vASDCuts[j - nSAD]->nLeaves );
            else
                Rdi_FlipInvSAD( p, ppInt[j], pIntN[j],
                                vASADCuts[j]->pLeaves, (int)vASADCuts[j]->nLeaves );
        }
        cost = Rdi_CountWeightedInv( p, iNode, vConeF, nConeFull, vCostSupp, nCostSupp );
        if ( cost < bestCost ||
             ( cost == bestCost && Rdi_PopCount( (unsigned)nSubset ) > Rdi_PopCount( (unsigned)bestSubset ) ) )
        {
            bestCost   = cost;
            bestSubset = nSubset;
        }
    }

    /* restore and apply the best subset for real: each cut is re-certified
       on the current complement bits (earlier flips of the subset may have
       invalidated later certificates) and applied to its interior only */
    Rdi_OptRestore( p, iNode, vConeF, nConeFull, pSaveC0, pSaveC1, pSaveFoC );
    for ( j = 0; j < nCuts; j++ )
    {
        int fSD;
        if ( !( bestSubset & (1 << j) ) || !pUsable[j] )
            continue;
        fSD = ( j >= nSAD );
        if ( !Rdi_CutRecert( p, iNode, fSD ? vASDCuts[j - nSAD]->pLeaves : vASADCuts[j]->pLeaves,
                             fSD ? (int)vASDCuts[j - nSAD]->nLeaves : (int)vASADCuts[j]->nLeaves,
                             fSD, vConeSim, vPh, block, nBlocks ) )
            continue;   /* stale certificate -- skip (soundness) */
        if ( fSD )
            Rdi_FlipInvSD( p, iNode, ppInt[j], pIntN[j],
                           vASDCuts[j - nSAD]->pLeaves, (int)vASDCuts[j - nSAD]->nLeaves );
        else
            Rdi_FlipInvSAD( p, ppInt[j], pIntN[j],
                            vASADCuts[j]->pLeaves, (int)vASADCuts[j]->nLeaves );
        {   /* revert flips that created a structural duplicate */
            if ( Rdi_FlipMakesDuplicate( p, iNode, fSD, ppInt[j], pIntN[j] ) )
            {
                if ( fSD )
                    Rdi_FlipInvSD( p, iNode, ppInt[j], pIntN[j],
                                   vASDCuts[j - nSAD]->pLeaves, (int)vASDCuts[j - nSAD]->nLeaves );
                else
                    Rdi_FlipInvSAD( p, ppInt[j], pIntN[j],
                                    vASADCuts[j]->pLeaves, (int)vASADCuts[j]->nLeaves );
                continue;
            }
        }
        if ( fSD )
            (*pnCountCritical)++;
        else
            (*pnCountNonCritical)++;
        nFlipsApplied++;
        (*pnCount)++;
    }

    if ( iVerbose && nFlipsApplied > 0 )
    {
        /* price the node's initial state WITHOUT disturbing the final,
           guarded result: snapshot the result, restore the initial state,
           compute its cost, then put the result back.  (The result may
           differ from the enumerated best subset, because cuts rejected by
           the re-certification or duplicate guard are not in it.) */
        int * pFinC0  = (int *)malloc( nConeFull * sizeof(int) );
        int * pFinC1  = (int *)malloc( nConeFull * sizeof(int) );
        int * pFinFoC = (int *)malloc( (p->FoNum[iNode] ? p->FoNum[iNode] : 1) * sizeof(int) );
        int finCost;
        for ( i = 0; i < nConeFull; i++ )
        {
            e = vConeF[i];
            pFinC0[i] = p->C0[e];
            pFinC1[i] = p->C1[e];
        }
        for ( k = 0; k < p->FoNum[iNode]; k++ )
        {
            int consumer = p->FoNode[p->FoBeg[iNode] + k];
            pFinFoC[k] = Rdi_FanoutIsPo( p, consumer )
                ? p->PoC[Rdi_FanoutPo( p, consumer )]
                : ( p->FoSide[p->FoBeg[iNode] + k] ? p->C1[consumer] : p->C0[consumer] );
        }
        finCost = Rdi_CountWeightedInv( p, iNode, vConeF, nConeFull, vCostSupp, nCostSupp );
        Rdi_OptRestore( p, iNode, vConeF, nConeFull, pSaveC0, pSaveC1, pSaveFoC );
        initCost = Rdi_CountWeightedInv( p, iNode, vConeF, nConeFull, vCostSupp, nCostSupp );
        Rdi_OptRestore( p, iNode, vConeF, nConeFull, pFinC0, pFinC1, pFinFoC );
        free( pFinC0 ); free( pFinC1 ); free( pFinFoC );
        printf( "  [optimal] node %d: %d cuts, %d flips, cost %d -> %d\n",
                iNode, nCuts, nFlipsApplied, initCost, finCost );
    }

    free( ppInt ); free( pIntN ); free( pArena );
    free( vCostSupp );
    free( pUsable );
    free( pSaveC0 ); free( pSaveC1 ); free( pSaveFoC );
}

////////////////////////////////////////////////////////////////////////
///                    GLOBAL DEFERRAL POLICY (-G)                   ///
////////////////////////////////////////////////////////////////////////

/* One collected SD/SAD cut: recorded during the traversal, decided at the
   end.  No flip is applied while collecting.  Under the strict tree rule
   a flip is a pure GF(2) toggle set -- the leaf-fanin edges of the cut's
   interior, plus the root's fanout edges for SD -- so the final network
   bits depend only on the PARITY of the selected cuts covering each
   edge, and the network-wide weighted cost decomposes over the connected
   components of the cut-overlap graph (two cuts interact iff they toggle
   a common edge).  One optimization over all collected cuts picks the
   single network-wide subset with the smallest total cost; the final
   apply pass runs only the safety guards (re-certification, duplicate
   check), which may drop a flip but never add or choose one. */
typedef struct Rdi_GCut_t
{
    int iNode;                      /* root */
    int fSelfDual;
    int nLeaves;
    int pLeaves[RDI_CUT_SIZE_MAX];
} Rdi_GCut_t;

typedef struct Rdi_GVec_t
{
    Rdi_GCut_t * p;
    int n, Cap;
} Rdi_GVec_t;

static void Rdi_GPush( Rdi_GVec_t * v, int iNode, int fSelfDual, const Rdi_Cut_t * pCut )
{
    Rdi_GCut_t * g;
    if ( v->n == v->Cap )
    {
        v->Cap = v->Cap ? 2 * v->Cap : 256;
        v->p = (Rdi_GCut_t *)realloc( v->p, v->Cap * sizeof(Rdi_GCut_t) );
    }
    g = &v->p[v->n++];
    g->iNode = iNode;
    g->fSelfDual = fSelfDual;
    g->nLeaves = (int)pCut->nLeaves;
    memcpy( g->pLeaves, pCut->pLeaves, (int)pCut->nLeaves * sizeof(int) );
}

/* Position of one togglable edge: AND fanin edges are (consumer, slot);
   the PO complement bits sit after all AND edges. */
static int Rdi_PosAnd( Rdi_Ntk_t * p, int v, int slot )
{
    return 2 * (v - p->nPis - 1) + slot;
}

/* The cut's toggle set, in position encoding.  Mirrors Rdi_FlipInvSAD /
   Rdi_FlipInvSD exactly: the leaf-fanin edges of every interior node
   (root included), plus ALL of the root's fanout edges for SD. */
static int Rdi_GCutToggleList( Rdi_Ntk_t * p, const Rdi_GCut_t * g, int * vInt, int * pOut )
{
    int nInt = 0, n = 0, i, k;
    p->TravId++;
    Rdi_NtkDfsSup_rec( p, g->iNode, vInt, &nInt, g->pLeaves, g->nLeaves, 0 );
    for ( i = 0; i < nInt; i++ )
    {
        int e = vInt[i];
        if ( Rdi_VecIntFind( g->pLeaves, g->nLeaves, p->Fan0[e] ) >= 0 )
            pOut[n++] = Rdi_PosAnd( p, e, 0 );
        if ( Rdi_VecIntFind( g->pLeaves, g->nLeaves, p->Fan1[e] ) >= 0 )
            pOut[n++] = Rdi_PosAnd( p, e, 1 );
    }
    if ( g->fSelfDual )
        for ( k = 0; k < p->FoNum[g->iNode]; k++ )
        {
            int consumer = p->FoNode[ p->FoBeg[g->iNode] + k ];
            pOut[n++] = Rdi_FanoutIsPo( p, consumer )
                ? 2 * p->nAnds + Rdi_FanoutPo( p, consumer )
                : Rdi_PosAnd( p, consumer, p->FoSide[ p->FoBeg[g->iNode] + k ] );
        }
    return n;
}

/* Network-wide weighted complemented-edge count: every AND fanin edge
   weighs 2 when its consumer is critical (MarkC, slack <= 1), else 1;
   a PO's complement bit weighs by its driver's criticality (ABC weights
   a cone's outgoing fanout edges by the source node the same way). */
static long long Rdi_NtkWeightedInv( Rdi_Ntk_t * p )
{
    long long cost = 0;
    int i, k;
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
        cost += (long long)( p->MarkC[i] ? 2 : 1 ) * ( p->C0[i] + p->C1[i] );
    for ( k = 0; k < p->nPos; k++ )
        if ( p->PoC[k] )
            cost += p->MarkC[ p->PoDrv[k] ] ? 2 : 1;
    return cost;
}

static int Rdi_UfFind( int * pUf, int x )
{
    while ( pUf[x] != x ) { pUf[x] = pUf[pUf[x]]; x = pUf[x]; }
    return x;
}

/* Solve one component.  Cuts are locally indexed 0..nMem-1 with local
   toggle lists (pOffL/pTogL, positions 0..nPosL-1, weights pWl[]).
   pCur[] holds the current bits and *pSum the running local cost; both
   are restored to the input state (exhaustive) or advanced to the chosen
   state (greedy).  Returns the best local cost and writes the selection
   into pSelL.  Exhaustive up to 20 cuts (as the per-node -O search),
   greedy above that: repeatedly add the cut with the most negative cost
   delta until no single addition improves. */
static long long Rdi_CompSolve( int nMem, const int * pOffL, const int * pTogL,
                                const int * pWl, unsigned char * pCur, long long sum,
                                unsigned char * pSelL )
{
    long long best = sum;
    if ( nMem <= 20 )
    {
        unsigned mask = 0, bestMask = 0;
        int * pState = (int *)calloc( nMem + 1, sizeof(int) );
        int i = 0;
        pState[0] = 0;
        while ( i >= 0 )
        {
            if ( i == nMem )
            {
                if ( sum < best || ( sum == best && Rdi_PopCount( mask ) > Rdi_PopCount( bestMask ) ) )
                {
                    best = sum;
                    bestMask = mask;
                }
                i--;
                continue;
            }
            if ( pState[i] == 0 )
            {
                int k;
                pState[i] = 1;
                for ( k = pOffL[i]; k < pOffL[i+1]; k++ )
                {
                    int q = pTogL[k];
                    sum += pCur[q] ? -pWl[q] : pWl[q];
                    pCur[q] ^= 1;
                }
                mask |= 1u << i;
                pState[i+1] = 0;
                i++;
            }
            else
            {
                int k;
                for ( k = pOffL[i]; k < pOffL[i+1]; k++ )
                {
                    int q = pTogL[k];
                    sum += pCur[q] ? -pWl[q] : pWl[q];
                    pCur[q] ^= 1;
                }
                mask &= ~(1u << i);
                pState[i] = 0;
                i--;
            }
        }
        for ( i = 0; i < nMem; i++ )
            pSelL[i] = (char)(( bestMask >> i ) & 1);
        free( pState );
        return best;
    }
    else
    {
        unsigned char * pTaken = (unsigned char *)calloc( nMem, 1 );
        int round, j, k;
        for ( round = 0; round < nMem; round++ )
        {
            int bestJ = -1;
            long long bestDelta = 0, base = sum;
            for ( j = 0; j < nMem; j++ )
            {
                long long after;
                if ( pTaken[j] ) continue;
                for ( k = pOffL[j]; k < pOffL[j+1]; k++ )
                {
                    int q = pTogL[k];
                    sum += pCur[q] ? -pWl[q] : pWl[q];
                    pCur[q] ^= 1;
                }
                after = sum;
                for ( k = pOffL[j]; k < pOffL[j+1]; k++ )
                {
                    int q = pTogL[k];
                    sum += pCur[q] ? -pWl[q] : pWl[q];
                    pCur[q] ^= 1;
                }
                sum = base;
                if ( after < base && ( bestJ == -1 || after - base < bestDelta ) )
                {
                    bestDelta = after - base;
                    bestJ = j;
                }
            }
            if ( bestJ == -1 )
                break;
            pTaken[bestJ] = 1;
            pSelL[bestJ] = 1;
            for ( k = pOffL[bestJ]; k < pOffL[bestJ+1]; k++ )
            {
                int q = pTogL[k];
                sum += pCur[q] ? -pWl[q] : pWl[q];
                pCur[q] ^= 1;
            }
        }
        free( pTaken );
        return sum;
    }
}

/* One global optimization: build every cut's toggle set, split the cuts
   into independent components, solve each exactly (<= 20 cuts) or
   greedily, and return the selected subset (pSel[j], caller frees). */
static void Rdi_GlobalOptimize( Rdi_Ntk_t * p, Rdi_GCut_t * pCuts, int nCuts, int * vInt,
                                unsigned char ** ppSel, long long * pCostBefore, long long * pCostPlanned,
                                int * pnComp, int * pnMaxComp, int * pnGreedyComps, int * pnSelected )
{
    int P = 2 * p->nAnds + p->nPos;
    int * pOff = (int *)malloc( (nCuts + 1) * sizeof(int) );
    int * pTog = NULL;
    int * pW   = (int *)malloc( P * sizeof(int) );
    unsigned char * pInit = (unsigned char *)malloc( P );
    int * pAdjBeg = (int *)calloc( P + 1, sizeof(int) );
    int * pAdj = NULL;
    int * pUf = (int *)malloc( nCuts * sizeof(int) );
    int * pCompOf = (int *)malloc( nCuts * sizeof(int) );
    int * pLocalOf = (int *)malloc( P * sizeof(int) );
    int * pPosL = (int *)malloc( P * sizeof(int) );
    int * pMembers = (int *)malloc( nCuts * sizeof(int) );
    unsigned char * pSelOut = (unsigned char *)calloc( nCuts, 1 );
    unsigned char * pCur = (unsigned char *)malloc( P );
    int i, j, k, m, c, nComp = 0, nMaxComp = 0, nGreedy = 0, nSel = 0, nTogTot = 0;
    long long cost = 0, gain = 0;

    /* initial bits + weights + initial network cost */
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        int w = p->MarkC[i] ? 2 : 1;
        pInit[ Rdi_PosAnd( p, i, 0 ) ] = p->C0[i];
        pInit[ Rdi_PosAnd( p, i, 1 ) ] = p->C1[i];
        pW[ Rdi_PosAnd( p, i, 0 ) ] = w;
        pW[ Rdi_PosAnd( p, i, 1 ) ] = w;
    }
    for ( k = 0; k < p->nPos; k++ )
    {
        pInit[ 2 * p->nAnds + k ] = p->PoC[k];
        pW[ 2 * p->nAnds + k ] = p->MarkC[ p->PoDrv[k] ] ? 2 : 1;
    }
    for ( i = 0; i < P; i++ )
        cost += (long long)pInit[i] * pW[i];
    *pCostBefore = cost;

    /* every cut's toggle list, back to back in one arena (sizes known:
       <= 2 positions per interior node + one per root fanout edge) */
    {
        int nTot = 0;
        for ( j = 0; j < nCuts; j++ )
        {
            int nInt = 0;
            p->TravId++;
            Rdi_NtkDfsSup_rec( p, pCuts[j].iNode, vInt, &nInt, pCuts[j].pLeaves, pCuts[j].nLeaves, 0 );
            nTot += 2 * nInt + p->FoNum[ pCuts[j].iNode ];
        }
        pTog = (int *)malloc( (nTot ? nTot : 1) * sizeof(int) );
        for ( j = 0; j < nCuts; j++ )
        {
            pOff[j] = nTogTot;
            nTogTot += Rdi_GCutToggleList( p, &pCuts[j], vInt, pTog + nTogTot );
        }
        pOff[nCuts] = nTogTot;
    }

    /* position -> covering cuts adjacency (counting sort) */
    for ( j = 0; j < nTogTot; j++ )
        pAdjBeg[ pTog[j] + 1 ]++;
    for ( i = 0; i < P; i++ )
        pAdjBeg[i + 1] += pAdjBeg[i];
    pAdj = (int *)malloc( (nTogTot ? nTogTot : 1) * sizeof(int) );
    {
        int * pFill = (int *)malloc( P * sizeof(int) );
        memcpy( pFill, pAdjBeg, P * sizeof(int) );
        for ( j = 0; j < nCuts; j++ )
            for ( k = pOff[j]; k < pOff[j+1]; k++ )
                pAdj[ pFill[ pTog[k] ]++ ] = j;
        free( pFill );
    }

    /* union-find: connect cuts sharing a position */
    for ( j = 0; j < nCuts; j++ )
        pUf[j] = j;
    for ( i = 0; i < P; i++ )
    {
        int nHere = pAdjBeg[i+1] - pAdjBeg[i], m;
        if ( nHere < 2 ) continue;
        for ( m = 1; m < nHere; m++ )
        {
            int r1 = Rdi_UfFind( pUf, pAdj[ pAdjBeg[i] ] );
            int r2 = Rdi_UfFind( pUf, pAdj[ pAdjBeg[i] + m ] );
            if ( r1 != r2 ) pUf[r2] = r1;
        }
    }
    for ( j = 0; j < nCuts; j++ )
        pCompOf[j] = Rdi_UfFind( pUf, j );
    /* normalize component ids to 0..nComp-1 (reusing pCompOf as id map) */
    for ( j = 0; j < nCuts; j++ )
        if ( pCompOf[j] == j )
            pCompOf[j] = nComp++;
    for ( j = 0; j < nCuts; j++ )
        pCompOf[j] = pCompOf[ pCompOf[j] ];

    /* solve each component independently */
    for ( i = 0; i < P; i++ )
        pLocalOf[i] = -1;
    for ( c = 0; c < nComp; c++ )
    {
        int nMem = 0, nPosC = 0;
        long long sumLocal = 0, best, initLocal;
        unsigned char * pSelL;
        int * pOffL, * pTogL, * pWl;
        int nTogL = 0;
        for ( j = 0; j < nCuts; j++ )
            if ( pCompOf[j] == c )
                pMembers[nMem++] = j;
        for ( m = 0; m < nMem; m++ )
            for ( k = pOff[pMembers[m]]; k < pOff[pMembers[m]+1]; k++ )
            {
                int pos = pTog[k];
                if ( pLocalOf[pos] == -1 )
                {
                    pLocalOf[pos] = nPosC;
                    pPosL[nPosC++] = pos;
                }
            }
        pWl = (int *)malloc( nPosC * sizeof(int) );
        for ( m = 0; m < nPosC; m++ )
        {
            int pos = pPosL[m];
            pCur[m] = pInit[pos];
            pWl[m] = pW[pos];
            if ( pInit[pos] ) sumLocal += pWl[m];
        }
        for ( m = 0; m < nMem; m++ )
            nTogL += pOff[pMembers[m]+1] - pOff[pMembers[m]];
        pOffL = (int *)malloc( (nMem + 1) * sizeof(int) );
        pTogL = (int *)malloc( (nTogL ? nTogL : 1) * sizeof(int) );
        nTogL = 0;
        for ( m = 0; m < nMem; m++ )
        {
            pOffL[m] = nTogL;
            for ( k = pOff[pMembers[m]]; k < pOff[pMembers[m]+1]; k++ )
                pTogL[nTogL++] = pLocalOf[ pTog[k] ];
        }
        pOffL[nMem] = nTogL;
        pSelL = (unsigned char *)calloc( nMem, 1 );
        initLocal = sumLocal;
        best = Rdi_CompSolve( nMem, pOffL, pTogL, pWl, pCur, sumLocal, pSelL );
        gain += initLocal - best;
        for ( m = 0; m < nMem; m++ )
            if ( pSelL[m] )
            {
                pSelOut[ pMembers[m] ] = 1;
                nSel++;
            }
        if ( nMem > nMaxComp ) nMaxComp = nMem;
        if ( nMem > 20 ) nGreedy++;
        free( pOffL ); free( pTogL ); free( pWl ); free( pSelL );
        for ( m = 0; m < nPosC; m++ )
            pLocalOf[ pPosL[m] ] = -1;
    }

    *ppSel = pSelOut;
    *pCostPlanned = cost - gain;   /* network total if every selection is applied */
    *pnComp = nComp;
    *pnMaxComp = nMaxComp;
    *pnGreedyComps = nGreedy;
    *pnSelected = nSel;
    free( pOff ); free( pTog ); free( pW ); free( pInit );
    free( pAdjBeg ); free( pAdj ); free( pUf ); free( pCompOf );
    free( pLocalOf ); free( pPosL ); free( pMembers ); free( pCur );
}

/* The final pass: apply the selected cuts in collection order.  Only the
   safety guards run here -- re-certification on the current bits and the
   duplicate check -- and they may drop a flip but never add or choose
   one.  Returns the number of applied flips; pRootMark[iNode] is set for
   every root with at least one applied flip. */
static int Rdi_GlobalApply( Rdi_Ntk_t * p, Rdi_GCut_t * pCuts, int nCuts, const unsigned char * pSel,
                            int * vInt, int * vConeSim, int * vPh, unsigned ** block, int nBlocks,
                            unsigned char * pRootMark,
                            int * pnDropRecert, int * pnDropDup, int * pnAppliedSD, int * pnAppliedSAD )
{
    int j, nApplied = 0;
    for ( j = 0; j < nCuts; j++ )
    {
        Rdi_GCut_t * g = &pCuts[j];
        int nInt = 0;
        if ( !pSel[j] ) continue;
        if ( !Rdi_CutRecert( p, g->iNode, g->pLeaves, g->nLeaves, g->fSelfDual,
                             vConeSim, vPh, block, nBlocks ) )
        {
            (*pnDropRecert)++;
            continue;
        }
        p->TravId++;
        Rdi_NtkDfsSup_rec( p, g->iNode, vInt, &nInt, g->pLeaves, g->nLeaves, 0 );
        if ( g->fSelfDual )
            Rdi_FlipInvSD( p, g->iNode, vInt, nInt, g->pLeaves, g->nLeaves );
        else
            Rdi_FlipInvSAD( p, vInt, nInt, g->pLeaves, g->nLeaves );
        if ( Rdi_FlipMakesDuplicate( p, g->iNode, g->fSelfDual, vInt, nInt ) )
        {
            if ( g->fSelfDual )
                Rdi_FlipInvSD( p, g->iNode, vInt, nInt, g->pLeaves, g->nLeaves );
            else
                Rdi_FlipInvSAD( p, vInt, nInt, g->pLeaves, g->nLeaves );
            (*pnDropDup)++;
            continue;
        }
        pRootMark[g->iNode] = 1;
        if ( g->fSelfDual ) (*pnAppliedSD)++; else (*pnAppliedSAD)++;
        nApplied++;
    }
    return nApplied;
}

///                    AVAILABLE CUTS (SD / SAD)                     ///
////////////////////////////////////////////////////////////////////////

static void Rdi_AvaCuts( Rdi_Ntk_t * p, int iNode, Rdi_CutMan_t * pCutMan,
                         Rdi_Cut_t ** vASDCuts, int * nASD,
                         Rdi_Cut_t ** vASADCuts, int * nASAD,
                         int * vInt, int * vCone, int * vPh, unsigned ** block, int nBlocks, int iVerbose )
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
        /* a cut is a candidate only if it is SD/SAD AND flippable (closed
           interior); non-flippable cuts are never enumerated or applied */
        int fSD, fSAD, fFlip = 0;
        fSD  = Rdi_CutIsSelfDual( p, iNode, pCut, vCone, vPh, block, nBlocks );
        fSAD = Rdi_CutIsSelfAntiDual( p, iNode, pCut, vCone, vPh, block, nBlocks );
        if ( fSD || fSAD )
            fFlip = Rdi_CutIsFlippable( p, iNode, pCut, vInt );
        if ( fFlip && fSD )
            vASDCuts[(*nASD)++] = pCut;
        if ( fFlip && fSAD )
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

void Rdi_NtkRdInv( Rdi_Ntk_t * p, int iVerbose, int nIters, int fOptimalSubset, int fGlobal )
{
    int i, iIter;
    int nCountCriticalSAD = 0, nCountNonCriticalSAD = 0, nCountSAD = 0;
    int nCountCriticalSD = 0, nCountNonCriticalSD = 0, nCountSD = 0;
    int nTotalNodes = p->nAnds, nProcessed = 0;
    int nTotalFlips = 0;
    int nFallback = 0;
    unsigned char * pRootMark = (unsigned char *)calloc( p->nObjs, 1 );
    long long cAll0 = 0, cAllN = 0;
    Rdi_CutMan_t * pCutMan;
    int * vCone, * vSupp, * vConeF, * vConeSim, * vPh, * vInt;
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

    /* mark every member of every choice chain: the choice-skip must see
       heads AND dangling end-members (whose Sibl is -1, pData-style tests
       cannot see them) */
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
        if ( p->Sibl[i] != -1 )
        {
            p->Cand[i] = 1;
            p->Cand[p->Sibl[i]] = 1;
        }

    /* group ANDs by fanin-variable pair (for the flip-time duplicate guard) */
    Rdi_NtkBuildGroups( p );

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
    vInt = (int *)malloc( p->nObjs * sizeof(int) );  /* cut-interior scratch */
    nBlocks = RDI_SIM_SIZE + p->nAnds; /* >= any cone's internal count + 5 */
    block = (unsigned **)malloc( nBlocks * sizeof(unsigned *) );
    {
        unsigned * mem = (unsigned *)calloc( nBlocks, sizeof(unsigned) );
        for ( b = 0; b < nBlocks; b++ )
            block[b] = mem + b;
    }

    if ( fGlobal )
        cAll0 = Rdi_NtkWeightedInv( p );

    for ( iIter = 0; iIter < nIters; iIter++ )
    {
        int nFlipsThisPass = 0;
        int iNode;
        Rdi_GVec_t G = { NULL, 0, 0 };
        for ( iNode = p->nPis + 1; iNode < p->nObjs; iNode++ )
        {
            int nCone = 0, nSupp = 0, nConeFull, i_sup, i_check;
            int nASD = 0, nASAD = 0;
            int nSADBefore, nSDBefore;
            int fSkipNode = 0;

            /* skip every node that belongs to a choice chain (head or
               dangling end): flipping any of them would break the class */
            if ( p->Cand[iNode] )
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

            /* skip if any cone-internal node (root included) belongs to a
               choice chain -- Cand covers heads AND dangling ends */
            for ( i_check = nSupp; i_check < nConeFull; i_check++ )
            {
                if ( p->Cand[vConeF[i_check]] )
                {
                    fSkipNode = 1;
                    break;
                }
            }
            if ( fSkipNode )
                continue;

            Rdi_AvaCuts( p, iNode, pCutMan, vASDCuts, &nASD, vASADCuts, &nASAD,
                         vInt, vConeSim, vPh, block, nBlocks, iVerbose );

            /* -G: record every certified cut, flip nothing here */
            if ( fGlobal )
            {
                int ci;
                for ( ci = 0; ci < nASAD; ci++ )
                    Rdi_GPush( &G, iNode, 0, vASADCuts[ci] );
                for ( ci = 0; ci < nASD; ci++ )
                    Rdi_GPush( &G, iNode, 1, vASDCuts[ci] );
                continue;
            }

            nSADBefore = nCountSAD;
            nSDBefore  = nCountSD;

            if ( fOptimalSubset )
            {
                /* Optimal local subset: pick the subset of all cuts that
                   jointly minimizes weighted complemented edges (paper's
                   Algorithm 1).  SD flips count as critical, SAD as
                   non-critical, as in ABC. */
                Rdi_ProcessNodeOptimal( p, iNode, vConeF, nConeFull, vSupp, nSupp,
                    vASADCuts, nASAD, vASDCuts, nASD,
                    &nCountCriticalSD, &nCountNonCriticalSAD, &nCountSAD,
                    iVerbose, &nFallback, vInt, vConeSim, vPh, block, nBlocks );
                nCountSAD = nCountNonCriticalSAD;  /* mirror for total line */
                nCountSD  = nCountCriticalSD;
            }
            else
            {
                Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASADCuts, nASAD, 0,
                                 &nCountCriticalSAD, &nCountNonCriticalSAD, &nCountSAD,
                                 vInt, vConeSim, vPh, block, nBlocks );
                Rdi_ProcessCuts( p, iNode, vConeF, nConeFull, vASDCuts, nASD, 1,
                                 &nCountCriticalSD, &nCountNonCriticalSD, &nCountSD,
                                 vInt, vConeSim, vPh, block, nBlocks );
            }

            if ( nCountSAD > nSADBefore || nCountSD > nSDBefore )
            {
                nProcessed++;
                nFlipsThisPass++;
            }
        }

        /* -G: one optimization over all collected cuts, then one guarded
           apply pass (re-certification + duplicate check may drop a flip
           but never add or choose one) */
        if ( fGlobal )
        {
            unsigned char * pSel = NULL;
            long long cB = 0, cP = 0, cR = 0;
            int nComp = 0, nMaxComp = 0, nGreedy = 0, nSel = 0, nApplied = 0;
            int nDropRecert = 0, nDropDup = 0, nSDap = 0, nSADap = 0;
            if ( G.n > 0 )
            {
                Rdi_GlobalOptimize( p, G.p, G.n, vInt, &pSel, &cB, &cP,
                                    &nComp, &nMaxComp, &nGreedy, &nSel );
                nApplied = Rdi_GlobalApply( p, G.p, G.n, pSel, vInt, vConeSim, vPh, block, nBlocks,
                                            pRootMark, &nDropRecert, &nDropDup, &nSDap, &nSADap );
                cR = Rdi_NtkWeightedInv( p );
                nCountCriticalSD += nSDap;
                nCountNonCriticalSAD += nSADap;
                nCountSAD = nCountNonCriticalSAD;
                nCountSD = nCountCriticalSD;
                for ( i = 0; i < p->nObjs; i++ )
                    if ( pRootMark[i] ) { nProcessed++; pRootMark[i] = 0; }
                nFlipsThisPass = nApplied;
                free( pSel );
            }
            if ( iVerbose )
                printf( "[global] pass %d/%d: %d cut(s) collected, %d component(s) (max %d, %d greedy), %d selected, %d applied (%d recert-drop, %d dup-drop), cost %lld -> %lld (planned %lld)\n",
                        iIter + 1, nIters, G.n, nComp, nMaxComp, nGreedy, nSel,
                        nApplied, nDropRecert, nDropDup, cB, cR, cP );
            free( G.p );
            G.p = NULL; G.n = G.Cap = 0;
        }

        nTotalFlips += nFlipsThisPass;
        if ( iVerbose )
            printf( "[rd_inv] pass %d/%d: %d flips this pass (%d cumulative)\n",
                    iIter + 1, nIters, nFlipsThisPass, nTotalFlips );
        if ( nFlipsThisPass == 0 )
            break;
    }

    if ( fGlobal )
    {
        cAllN = Rdi_NtkWeightedInv( p );
        printf( "  [global] %d flip(s) applied over %d pass(es); network-wide weighted inv %lld -> %lld\n",
                nTotalFlips, iIter, cAll0, cAllN );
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
    if ( fOptimalSubset && nFallback > 0 )
        printf( "  [optimal] %d node(s) used the greedy fallback (>20 cuts)\n", nFallback );

    free( vCone ); free( vSupp ); free( vConeF ); free( vInt ); free( vConeSim ); free( vPh );
    free( pRootMark );
    free( vASDCuts ); free( vASADCuts );
    free( block[0] ); free( block );
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
