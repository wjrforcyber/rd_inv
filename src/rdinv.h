/**CFile****************************************************************

  FileName    [rdinv.h]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [Shared declarations.]

  Synopsis    [Compact port of ABC's rd_inv (legacy policy) with AIGER
                read/write incl. the 'q' choices extension.]

  Remark      [Ported from Berkeley ABC, research fork wjrforcyber/abc:
                - algorithm: src/base/abci/abcRmInverters.c (main line)
                - cut engine: src/opt/cut/{cutNode,cutMerge,cutList,cutApi}.c
                - MFFC/DFS: src/base/abc/{abcRefs,abcDfs}.c
                - levels: src/base/abci/abcTiming.c
                - AIGER 'q' IO: src/base/io/{ioReadAiger,ioWriteAiger}.c
                  (fork branch abc_io_ch, commit 12b8adb)]

***********************************************************************/

#ifndef RD_INV_STANDALONE_H
#define RD_INV_STANDALONE_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdint.h>

////////////////////////////////////////////////////////////////////////
///                          PARAMETERS                              ///
////////////////////////////////////////////////////////////////////////

#define RDI_CUT_SIZE_MAX 12     /* Cut_Cut_t leaf capacity (ABC CUT_SIZE_MAX) */
#define RDI_SIM_SIZE     100    /* simulation blocks (ABC RDINV_SIM_SIZE) */

/* ABC's static mask table used by the truth-pair simulation */
extern unsigned Rdi_uMask[];    /* {0x1,0x3,0xF,0xFF,0xFFFF,0xFFFFFFFF} */

////////////////////////////////////////////////////////////////////////
///                          NETWORK                                 ///
////////////////////////////////////////////////////////////////////////

/* Combinational AIG with choice chains, read verbatim from an AIGER file.
   Object ids: 0 = const1, 1..nPis = PIs, then ANDs in file order.
   POs are stored separately (driver id + complement bit). */

typedef struct Rdi_Ntk_t Rdi_Ntk_t;

struct Rdi_Ntk_t
{
    int         nPis, nAnds, nPos;
    int         nObjs;              /* 1 + nPis + nAnds */
    char *      pName;              /* model name (may be NULL) */
    /* AND node fanins (valid for id > nPis) */
    int *       Fan0, * Fan1;       /* fanin node ids */
    uint8_t *   C0, * C1;           /* complement attribute of the fanin edge */
    int *       nFan;               /* fanout edge count (fanin edges + PO edges) */
    /* fanout edge lists (mirrors Abc_ObjForEachFanout) */
    int *       FoBeg, * FoNum;
    int *       FoNode;             /* consumer id; >= nObjs encodes PO #(id-nObjs) */
    uint8_t *   FoSide;             /* 0/1: which fanin slot of the consumer */
    /* POs */
    int *       PoDrv;              /* driver node id */
    uint8_t *   PoC;                /* complement bit on the PO edge */
    /* choices: Sibl[h] = next member of the class whose head is h; -1 = end.
       (mirrors Abc_Obj_t.pData chains of the strash package) */
    int *       Sibl;
    /* scratch state used by rd_inv */
    uint8_t *   MarkA, * MarkC;     /* fMarkA, fMarkC */
    int *       MarkB;              /* fMarkB (slack levels) */
    uint8_t *   Cand;               /* member of a choice chain (head OR end) */
    int *       Level;              /* forward level (Abc_Obj_t.Level) */
    int *       GroupOf;            /* AND node -> structural-duplicate group */
    int *       GroupStart;         /* per group: start in GroupList */
    int *       GroupCnt;           /* per group: member count */
    int *       GroupList;          /* group members (node ids) */
    int         nGroups;
    int *       ReqLevel;           /* required level (active only during rd_inv) */
    int *       Phase;              /* fPhase scratch (simulation) */
    unsigned ** SimData;            /* pDataComp scratch (simulation) */
    /* traversal id machinery (Abc_NodeIsTravIdCurrent &co) */
    int         TravId;
    int *       Trav;
};

/* aig.c */
Rdi_Ntk_t *  Rdi_NtkAlloc( int nPis, int nAnds, int nPos );
void         Rdi_NtkFree( Rdi_Ntk_t * p );
void         Rdi_NtkBuildFanouts( Rdi_Ntk_t * p );
int          Rdi_NtkComputeLevels( Rdi_Ntk_t * p );       /* returns LevelMax (nodes only) */
void         Rdi_NtkStartReverseLevels( Rdi_Ntk_t * p );  /* fills ReqLevel */
int          Rdi_NtkChoiceNum( Rdi_Ntk_t * p );
int          RdiNodeIsChoice( Rdi_Ntk_t * p, int i );     /* pData != NULL && nFan > 0 */
void         Rdi_NtkBuildGroups( Rdi_Ntk_t * p );         /* group ANDs by fanin-var pair */
int          Rdi_GroupHasTwin( Rdi_Ntk_t * p, int x );    /* flip created a duplicate of x? */
/* fanout-edge iteration */
static inline int Rdi_FanoutIsPo( Rdi_Ntk_t * p, int consumer ) { return consumer >= p->nObjs; }
static inline int Rdi_FanoutPo( Rdi_Ntk_t * p, int consumer )   { return consumer - p->nObjs; }
/* MFFC (abcRefs.c) */
int          Rdi_NodeDeref_rec( Rdi_Ntk_t * p, int i );
int          Rdi_NodeRef_rec( Rdi_Ntk_t * p, int i );
void         Rdi_NodeMffcConeSupp( Rdi_Ntk_t * p, int i, int * vCone, int * nCone, int * vSupp, int * nSupp );
/* DFS (abcDfs.c): collect cone of i stopping at support set/leaves */
void         Rdi_NtkDfsSup_rec( Rdi_Ntk_t * p, int i, int * vNodes, int * nNodes, const int * vSupp, int nSupp, int fVerbose );

////////////////////////////////////////////////////////////////////////
///                          AIGER IO                                ///
////////////////////////////////////////////////////////////////////////

/* aiger.c */
Rdi_Ntk_t *  Rdi_ReadAiger( const char * pFileName, int fVerbose );   /* NULL on error */
int          Rdi_WriteAiger( Rdi_Ntk_t * p, const char * pFileName ); /* 0 = ok; writes 'q' when choices exist */

////////////////////////////////////////////////////////////////////////
///                          CUT ENGINE                              ///
////////////////////////////////////////////////////////////////////////

/* cut.c -- faithful port of ABC's opt/cut for the rd_inv configuration:
   nVarsMax=5, nKeepMax=250, fFilter=1, fTree=1, combinational only. */

typedef struct Rdi_Cut_t Rdi_Cut_t;
struct Rdi_Cut_t
{
    unsigned    nLeaves  : 4;
    unsigned    nVarsMax : 4;
    unsigned    uSign;
    Rdi_Cut_t * pNext;
    int         pLeaves[RDI_CUT_SIZE_MAX];
};

typedef struct Rdi_CutMan_t Rdi_CutMan_t;

Rdi_CutMan_t * Rdi_CutManStart( int nVarsMax, int nKeepMax, int nIdsMax );
void           Rdi_CutManStop( Rdi_CutMan_t * p );
Rdi_Cut_t *    Rdi_CutNodeGetCutsRecursive( Rdi_CutMan_t * p, Rdi_Ntk_t * pNtk, int iNode );
Rdi_Cut_t *    Rdi_CutNodeReadCuts( Rdi_CutMan_t * p, int iNode );
void           Rdi_CutNodeSetTriv( Rdi_CutMan_t * p, int iNode );

////////////////////////////////////////////////////////////////////////
///                          ALGORITHM                               ///
////////////////////////////////////////////////////////////////////////

/* rdinv.c -- port of Abc_NtkRmInverter (legacy count policy; fOptimalSubset
   selects the optimal local subset policy, i.e. ABC's "rd_inv -O" without
   a library: 2^nCuts subset enumeration with the criticality-weighted
   cost and the larger-subset tie-break always enabled; fGlobal selects
   the global deferral policy: collect all SD/SAD cuts in one traversal,
   pick the network-wide optimal subset once, apply it in one guarded
   pass) */
void Rdi_NtkRdInv( Rdi_Ntk_t * p, int iVerbose, int nIters, int fOptimalSubset, int fGlobal );

/* check.c -- pattern simulation equivalence smoke test (returns mismatches) */
long Rdi_NtkSimCheck( Rdi_Ntk_t * pA, Rdi_Ntk_t * pB, long nPatterns, unsigned seed );

#endif

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
