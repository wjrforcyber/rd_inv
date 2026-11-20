/**CFile****************************************************************

  FileName    [aiger.c]

  SystemName  [rd_inv: standalone inverter redistribution.]

  PackageName [AIGER reader/writer incl. the 'q' choices extension.]

  Remark      [Ported from ABC ioReadAiger.c / ioWriteAiger.c as of the
                fork's abc_io_ch branch (commit 12b8adb): choice chains are
                serialized after the 'c' marker as
                  'q' <BE32 size = 4*(2n+1)> <BE32 n> <n x (BE32 iRepr, BE32 iNode)>
                with iRepr > iNode and multi-member classes written as
                sorted decreasing chains. Unknown extensions (letters
                "abdefghijkmotuvwy") are skipped by their BE32 size.]

***********************************************************************/

#include "rdinv.h"

////////////////////////////////////////////////////////////////////////
///                          READER                                  ///
////////////////////////////////////////////////////////////////////////

static unsigned Rdi_ReadAigerDecode( char ** ppPos )
{
    unsigned x = 0, i = 0;
    char ch;
    while ( (ch = (*ppPos)[0]) & 0x80 )
    {
        x |= (unsigned)(ch & 0x7f) << (7 * i++);
        (*ppPos)++;
    }
    return x | ((unsigned)ch << (7 * i));
}

static unsigned Rdi_ReadAigerInt( char ** ppPos )
{
    unsigned Result = (unsigned char)(*ppPos)[0];
    Result = (Result << 8) | (unsigned char)(*ppPos)[1];
    Result = (Result << 8) | (unsigned char)(*ppPos)[2];
    Result = (Result << 8) | (unsigned char)(*ppPos)[3];
    (*ppPos) += 4;
    return Result;
}

/**Function*************************************************************

  Synopsis    [Reads a combinational AIGER file (binary or ASCII).]

  Remark      [The network is read verbatim (no structural hashing, no
                cleanup), so node ids equal the file's AIGER variable
                numbers -- exactly the state ABC's q-aware reader produces
                for files written by write_aiger.  Sequential AIGs and
                degenerate ANDs (constant fanins) are rejected.]

***********************************************************************/
Rdi_Ntk_t * Rdi_ReadAiger( const char * pFileName, int fVerbose )
{
    FILE * pFile = fopen( pFileName, "rb" );
    char * pContents, * pCur, * pName;
    long nFileSize;
    unsigned M, I, L, O, A;
    int i, k, nBadExt = 0, fAscii;
    Rdi_Ntk_t * p;
    int * vChoices = NULL, * vMarks = NULL, nChoiceEnts = 0;

    if ( pFile == NULL )
    {
        fprintf( stderr, "rd_inv: cannot open input file \"%s\".\n", pFileName );
        return NULL;
    }
    fseek( pFile, 0, SEEK_END );
    nFileSize = ftell( pFile );
    rewind( pFile );
    pContents = (char *)malloc( nFileSize + 1 );
    if ( fread( pContents, nFileSize, 1, pFile ) != 1 )
    {
        fprintf( stderr, "rd_inv: cannot read input file \"%s\".\n", pFileName );
        fclose( pFile ); free( pContents );
        return NULL;
    }
    fclose( pFile );

    /* header */
    if ( nFileSize < 12 || strncmp( pContents, "a", 1 ) != 0 )
    {
        fprintf( stderr, "rd_inv: wrong AIGER header.\n" );
        free( pContents );
        return NULL;
    }
    fAscii = ( pContents[1] == 'a' );
    pCur = pContents + (fAscii ? 4 : 3);
    {
        unsigned Values[5]; int nRead = 0;
        char * pTemp = pCur;
        for ( ; nRead < 5; nRead++ )
        {
            Values[nRead] = (unsigned)strtol( pTemp, &pTemp, 10 );
            if ( nRead < 4 && *pTemp != ' ' )
            {
                fprintf( stderr, "rd_inv: wrong AIGER header.\n" );
                free( pContents );
                return NULL;
            }
        }
        M = Values[0]; I = Values[1]; L = Values[2]; O = Values[3]; A = Values[4];
        pCur = 1 + strchr( pTemp, '\n' ); /* skip to the end of the header line */
        (void)M;
    }
    if ( L != 0 )
    {
        fprintf( stderr, "rd_inv: sequential AIGs are not supported (latches = %d). Run \"logic\" in ABC first.\n", L );
        free( pContents );
        return NULL;
    }
    p = Rdi_NtkAlloc( (int)I, (int)A, (int)O );

    /* read the POs (ASCII decimal lines in both formats; only the AND
       table is varint-delta encoded in the binary format) */
    for ( k = 0; k < (int)O; k++ )
    {
        unsigned Lit = (unsigned)strtol( pCur, &pCur, 10 );
        char * pEol = strchr( pCur, '\n' );
        if ( pEol == NULL ) pEol = pContents + nFileSize - 1;
        pCur = pEol + 1;
        p->PoDrv[k] = (int)(Lit >> 1);
        p->PoC[k]   = (uint8_t)(Lit & 1);
    }

    /* read the ANDs */
    for ( i = p->nPis + 1, k = 0; k < (int)A; i++, k++ )
    {
        unsigned Lit0, Lit1;
        if ( fAscii )
        {
            unsigned LitLhs;
            char * pEol;
            LitLhs = (unsigned)strtol( pCur, &pCur, 10 );
            Lit0 = (unsigned)strtol( pCur, &pCur, 10 );
            Lit1 = (unsigned)strtol( pCur, &pCur, 10 );
            pEol = strchr( pCur, '\n' );
            pCur = ( pEol ? pEol + 1 : pContents + nFileSize );
            if ( LitLhs != (unsigned)(i << 1) )
            {
                fprintf( stderr, "rd_inv: ASCII AND line %d has wrong lhs (%u).\n", i, LitLhs );
                Rdi_NtkFree( p ); free( pContents );
                return NULL;
            }
        }
        else
        {
            unsigned Lit = (unsigned)(i << 1);
            Lit1 = Lit - Rdi_ReadAigerDecode( &pCur );
            pCur++;                                   /* consume the last varint byte */
            Lit0 = Lit1 - Rdi_ReadAigerDecode( &pCur );
            pCur++;
        }
        if ( (Lit0 >> 1) == 0 || (Lit1 >> 1) == 0 || (Lit0 >> 1) >= (unsigned)i || (Lit1 >> 1) >= (unsigned)i )
        {
            fprintf( stderr, "rd_inv: node %d has a degenerate or forward fanin (%u %u).\n"
                             "rd_inv: rewrite the file with ABC's write_aiger and retry.\n", i, Lit0, Lit1 );
            Rdi_NtkFree( p ); free( pContents );
            return NULL;
        }
        if ( Lit0 == Lit1 || (Lit0 ^ Lit1) == 1 )
        {
            /* AND(x,x)/AND(x,~x): ABC's strash simplifies these away at read;
               a verbatim port would diverge (and the cut engine asserts) */
            fprintf( stderr, "rd_inv: node %d has a duplicated fanin (%u %u).\n"
                             "rd_inv: rewrite the file with ABC's write_aiger and retry.\n", i, Lit0, Lit1 );
            Rdi_NtkFree( p ); free( pContents );
            return NULL;
        }
        p->Fan0[i] = (int)(Lit0 >> 1);  p->C0[i] = (uint8_t)(Lit0 & 1);
        p->Fan1[i] = (int)(Lit1 >> 1);  p->C1[i] = (uint8_t)(Lit1 & 1);
    }

    /* skip the symbol table (i/o/l/b/c/j lines) */
    while ( pCur < pContents + nFileSize )
    {
        char c0 = pCur[0];
        if ( c0 == 'i' || c0 == 'o' || c0 == 'l' || c0 == 'b' || c0 == 'c' || c0 == 'j' || c0 == 'f' )
        {
            char * pEol = strchr( pCur, '\n' );
            /* a bare "c" (possibly followed by extensions) is the comment marker */
            if ( c0 == 'c' && ( pEol == NULL || pEol == pCur + 1 ) )
                break;
            if ( c0 == 'c' )
                break; /* constraint table line "c%d ..." still ends the symbols */
            if ( pEol == NULL ) { pCur = pContents + nFileSize; break; }
            pCur = pEol + 1;
        }
        else
            break;
    }

    /* comment marker and extensions */
    if ( pCur < pContents + nFileSize && pCur[0] == 'c' )
    {
        pCur++;
        while ( pCur + 8 < pContents + nFileSize )
        {
            if ( pCur[0] == 'q' ) /* choices */
            {
                char * pCurTemp;
                unsigned nSize, nPairs, e;
                pCur++;
                nSize  = Rdi_ReadAigerInt( &pCur );
                nPairs = Rdi_ReadAigerInt( &pCur );
                pCurTemp = pCur - 4 + nSize;
                if ( pCurTemp > pContents + nFileSize || pCur + 8 * (size_t)nPairs != pCurTemp )
                {
                    printf( "rd_inv: Extension \"q\" is corrupted. Choices are ignored.\n" );
                    free( vChoices ); vChoices = NULL; nChoiceEnts = 0;
                    nBadExt = 1;
                    break;
                }
                if ( vChoices == NULL )
                    vChoices = (int *)malloc( 2 * nPairs * sizeof(int) );
                for ( e = 0; e < nPairs; e++ )
                {
                    unsigned iRepr = Rdi_ReadAigerInt( &pCur );
                    unsigned iNode = Rdi_ReadAigerInt( &pCur );
                    if ( iRepr <= iNode || iNode == 0 || iRepr >= (unsigned)p->nObjs )
                    {
                        printf( "rd_inv: Extension \"q\" contains an invalid pair (%d, %d). Choices are ignored.\n", (int)iRepr, (int)iNode );
                        free( vChoices ); vChoices = NULL; nChoiceEnts = 0;
                        nBadExt = 1;
                        break;
                    }
                    vChoices[nChoiceEnts++] = (int)iRepr;
                    vChoices[nChoiceEnts++] = (int)iNode;
                }
                if ( nBadExt )
                    break;
                continue;
            }
            if ( pCur[0] && strchr( "abdefghijkmotuvwy", pCur[0] ) )
            {
                unsigned nSize;
                pCur++;
                nSize = Rdi_ReadAigerInt( &pCur );
                if ( pContents + nFileSize - pCur < (long)nSize )
                {
                    nBadExt = 1;
                    break;
                }
                pCur += nSize;
                continue;
            }
            break;
        }
        if ( !nBadExt && pCur < pContents + nFileSize && pCur[0] == 'n' )
        {
            pCur++;
            if ( strlen( pCur ) > 0 )
            {
                pName = pCur;
                while ( *pName && *pName != '\n' ) pName++;
                p->pName = (char *)malloc( pName - pCur + 1 );
                strncpy( p->pName, pCur, pName - pCur );
                p->pName[pName - pCur] = 0;
            }
        }
    }

    /* rebuild choice chains (no cleanup is needed in the verbatim tool).
       fanout counts must exist first: the representative of a class is
       found as its only member with fanouts */
    Rdi_NtkBuildFanouts( p );
    if ( vChoices != NULL && nChoiceEnts > 0 )
    {
        int e, w = 0;
        /* filter pairs to those referencing AND nodes */
        for ( e = 0; e < nChoiceEnts; e += 2 )
        {
            int hi = vChoices[e], lo = vChoices[e+1];
            if ( hi > p->nPis && lo > p->nPis )
            {
                vChoices[w++] = hi;
                vChoices[w++] = lo;
            }
        }
        vMarks = (int *)calloc( p->nObjs, sizeof(int) );
        /* set the decreasing links given by the pairs */
        for ( e = 0; e < w; e += 2 )
        {
            p->Sibl[vChoices[e]] = vChoices[e+1];
            vMarks[vChoices[e+1]] = 1;
        }
        /* rechain each class starting from its representative (the only
           member with fanouts), preserving the original chain order */
        {
            int * vClass = (int *)malloc( p->nObjs * sizeof(int) );
            for ( i = 1; i < p->nObjs; i++ )
            {
                int m, nClass = 0, iReprNode = -1, pObj;
                if ( p->Sibl[i] == -1 || vMarks[i] )
                    continue;
                for ( pObj = i; pObj != -1; pObj = p->Sibl[pObj] )
                    vClass[nClass++] = pObj;
                for ( m = 0; m < nClass; m++ )
                    if ( p->nFan[vClass[m]] > 0 )
                        iReprNode = vClass[m];
                if ( iReprNode == -1 )
                    continue;
                pObj = iReprNode;
                for ( m = 0; m < nClass; m++ )
                {
                    if ( vClass[m] == iReprNode )
                        continue;
                    p->Sibl[pObj] = vClass[m];
                    pObj = vClass[m];
                }
                p->Sibl[pObj] = -1;
            }
            free( vClass );
        }
        free( vMarks );
    }
    free( vChoices );

    if ( fVerbose )
        printf( "rd_inv: read %s: i/o = %d/%d  and = %d  choice = %d\n",
                pFileName, p->nPis, p->nPos, p->nAnds, Rdi_NtkChoiceNum( p ) );
    free( pContents );
    return p;
}

////////////////////////////////////////////////////////////////////////
///                          WRITER                                  ///
////////////////////////////////////////////////////////////////////////

static int Rdi_WriteAigerEncode( unsigned char * pBuffer, int Pos, unsigned x )
{
    while ( x & ~0x7f )
    {
        pBuffer[Pos++] = (unsigned char)((x & 0x7f) | 0x80);
        x >>= 7;
    }
    pBuffer[Pos++] = (unsigned char)x;
    return Pos;
}

static void Rdi_WriteAigerInt( unsigned char * p, unsigned v )
{
    p[0] = (unsigned char)(v >> 24); p[1] = (unsigned char)(v >> 16);
    p[2] = (unsigned char)(v >> 8);  p[3] = (unsigned char)v;
}

static int Rdi_IntSortCmp( const void * a, const void * b )
{
    return *(const int *)a - *(const int *)b;
}

/**Function*************************************************************

  Synopsis    [Writes binary AIGER with the 'q' choices extension.]

  Remark      [Layout mirrors ABC's Io_WriteAiger: header, PO literals,
                varint AND body, "c", 'q' extension (sorted decreasing
                pairs per class), optional "\n<model>\0", trailer.]

***********************************************************************/
int Rdi_WriteAiger( Rdi_Ntk_t * p, const char * pFileName )
{
    FILE * pFile = fopen( pFileName, "wb" );
    unsigned char * pBuffer, * pQ = NULL;
    int i, k, Pos = 0, nBufferSize;
    int nChoice = Rdi_NtkChoiceNum( p );

    if ( pFile == NULL )
    {
        fprintf( stderr, "rd_inv: cannot open output file \"%s\".\n", pFileName );
        return 1;
    }
    fprintf( pFile, "aig %d %d 0 %d %d\n", p->nPis + p->nAnds, p->nPis, p->nPos, p->nAnds );
    for ( k = 0; k < p->nPos; k++ )
    {
        int d = p->PoDrv[k];
        /* PoC is the complement relative to the driver node; for the
           constant driver (id 0) it equals the literal's complement bit */
        unsigned uLit = ( d == 0 ) ? (unsigned)p->PoC[k]
                                   : ( ((unsigned)(d << 1)) | p->PoC[k] );
        fprintf( pFile, "%u\n", uLit );
    }
    nBufferSize = 6 * p->nAnds + 100;
    pBuffer = (unsigned char *)malloc( nBufferSize );
    for ( i = p->nPis + 1; i < p->nObjs; i++ )
    {
        unsigned uLit  = (unsigned)(i << 1);
        unsigned uLit0 = ((unsigned)(p->Fan0[i] << 1)) | p->C0[i];
        unsigned uLit1 = ((unsigned)(p->Fan1[i] << 1)) | p->C1[i];
        if ( uLit0 > uLit1 )
        {
            unsigned Temp = uLit0; uLit0 = uLit1; uLit1 = Temp;
        }
        Pos = Rdi_WriteAigerEncode( pBuffer, Pos, uLit  - uLit1 );
        Pos = Rdi_WriteAigerEncode( pBuffer, Pos, uLit1 - uLit0 );
    }
    fwrite( pBuffer, 1, Pos, pFile );
    free( pBuffer );

    fprintf( pFile, "c" );
    if ( nChoice > 0 )
    {
        int nPairs = 0, * vClass = (int *)malloc( p->nObjs * sizeof(int) );
        for ( i = p->nPis + 1; i < p->nObjs; i++ )
            if ( RdiNodeIsChoice( p, i ) )
                for ( k = p->Sibl[i]; k != -1; k = p->Sibl[k] )
                    nPairs++;
        pQ = (unsigned char *)malloc( 9 + 8 * (size_t)nPairs );
        pQ[0] = 'q';
        Rdi_WriteAigerInt( pQ + 1, 4 * (2 * nPairs + 1) );
        Rdi_WriteAigerInt( pQ + 5, nPairs );
        Pos = 9;
        for ( i = p->nPis + 1; i < p->nObjs; i++ )
            if ( RdiNodeIsChoice( p, i ) )
            {
                int nClass = 0, m;
                vClass[nClass++] = i;
                for ( k = p->Sibl[i]; k != -1; k = p->Sibl[k] )
                    vClass[nClass++] = k;
                qsort( vClass, nClass, sizeof(int), Rdi_IntSortCmp );
                for ( m = nClass - 1; m > 0; m-- )
                {
                    Rdi_WriteAigerInt( pQ + Pos, (unsigned)vClass[m] );
                    Rdi_WriteAigerInt( pQ + Pos + 4, (unsigned)vClass[m-1] );
                    Pos += 8;
                }
            }
        fwrite( pQ, 1, Pos, pFile );
        free( pQ ); free( vClass );
    }
    if ( p->pName && p->pName[0] )
        fprintf( pFile, "\n%s", p->pName );
    fprintf( pFile, "\nThis file was written by rd_inv (standalone) on %s\n", __DATE__ );
    fprintf( pFile, "For information about AIGER format, refer to %s\n", "http://fmv.jku.at/aiger" );
    fclose( pFile );
    return 0;
}

////////////////////////////////////////////////////////////////////////
///                       END OF FILE                                ///
////////////////////////////////////////////////////////////////////////
