
/*
 *      File:   pdbFile2.c
 *
 ************************************************************************
 *                                                                      *
 *     Designed by:    Christian Schafmeister                           *
 *     Author:         Christian Schafmeister                           *
 *                                                                      *
 *     VERSION: 1.0                                                     *
 *     Programmers:                                                     *
 *             Christian Schafmeister                                   *
 *             David Rivkin                                             *
 *                                                                      *
 *     Principal Investigator: Peter A. Kollman                         *
 *                                                                      *
 ************************************************************************
 *
 *      Description:
 *              Read a PDB file, resolving problems of duplicate atoms
 *              and missing atoms.
 */

#include        <assert.h>
#ifdef WIN32
#define strcasecmp _stricmp
#else
#include         <strings.h>
#endif

#include        "basics.h"
#include        "classes.h"
#include        "dictionary.h"
#include        "database.h"
#include        "sort.h"
#include        "matrix.h"
#include        "model.h"
#include        "minimizer.h"
#include        "leap.h"
#include        "defaults.h"
#include        "build.h"
#include        "atom.h"
#include        "elements.h"
#include        "hybrid36.h"
#include        "pdbFile.h"
#include        "library.h"
#include        "parser.h"
#include        "symmetry.h"
#include        "tools.h" // we should put more into symmetry.c/h
#include        "unitio.h"
#include        "../cifparse/cifparse.h" // for ndb_close_cif()

_Static_assert(IX_DEFAULTKEYLEN >= CONTAINERNAMELEN, "IX_DEFAULTKEYLEN < CONTAINERNAMELEN");


/*
----------------------------------------------------------------------

        Static variables

*/

static DICTIONARY      SdResidueNameMap;
static  DICTIONARY      SdAtomNameMap;

#define MAX_BOND_LENGTH 2.21 // P-P bond, but Si-Si can be 2.33Å
// Based on fe-toolkit/ndfes/src/python/lib/ndfes/constants/PeriodicTable.py
static float dCovalentRadius[] = { 0.73,// use this for default radius
   0.00,                                                                                        0.00,
   0.00, 0.00,                                                    0.82, 0.77, 0.75, 0.73, 0.71, 0.00,
   0.00, 0.00,                                                    0.00, 1.11, 1.06, 1.02, 0.99, 0.00,
   0.00, 0.00, 0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00, 0.00, 1.22, 1.19, 1.16, 1.14, 0.00,
   0.00, 0.00, 0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00, 0.00, 0.00, 1.38, 1.35, 1.33, 0.00 };
static int iMaxCovalentElement = sizeof(dCovalentRadius) / sizeof(float);

static float dVdWRadius[] = { 1.53,
   1.10,                                                                                        1.40,
   1.81, 1.53,                                                    1.92, 1.70, 1.55, 1.52, 1.47, 1.54,
   2.27, 1.73,                                                    1.84, 2.10, 1.80, 1.80, 1.75, 1.88,
   2.75, 2.31, 0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00, 1.87, 2.11, 1.85, 1.90, 1.83, 2.02,
   3.03, 2.49, 0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00, 1.93, 2.17, 2.06, 2.06, 1.98, 2.16};

// Possible chainID from best to worst.
// Note that AMBER Mask parsers don't support escape sequences
// with 2-char chainId, and upper+digits+lower we get (26+10+26)*(26+10+26) = 3844 chainId
// If we add special char at column 1 only, we get another 31*(26+10+26) = 1922
const char *GsChainIdList="ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                          "012346789"
                          "abcdefghijklmnopqrstuvwxyz"
                          "!\"#$%&()*+,-./:;<=>?[\\]^_`{|}~";

/*
 *----------------------------------------------------------------------
 *
 *        Private routines
 */
static void PrintMatrix(MATRIX M) {

  for (int r=0;r<4;r++) {
     VP0("%10.6f, %10.6f, %10.6f, %10.3f\n", M[0][r],
                        M[1][r],M[2][r],M[3][r]);
  }
  VP0("---------------------------------------\n");
}

// compute if two atoms are within bonding distance by covalent radii
// versus distance squared (dist2) and a relative bond-length rejection cutoff
static bool
bAtomsBondedDist(int iElem1, int iElem2, float dist2, float cutoff, float *dPCutoff_return) {
    if (iElem1 <= 0 || iElem1 >= iMaxCovalentElement) iElem1 = 0;
    if (iElem2 <= 0 || iElem2 >= iMaxCovalentElement) iElem2 = 0;

    float r1 = dCovalentRadius[iElem1];
    float r2 = dCovalentRadius[iElem2];
    if (!r1 || !r2) return false;

    float cd = (r1 + r2) * cutoff;
    if (dPCutoff_return) *dPCutoff_return = cd;
    return dist2 < cd * cd;
}

// compute if two atoms are within bonding distance by covalent radii
// versus distance squared (dist2) and a relative bond-length rejection cutoff
static float
dAtomsVdWOverlap(int iElem1, int iElem2, float dist) {
    if (iElem1 <= 0 || iElem1 >= iMaxCovalentElement) iElem1 = 0;
    if (iElem2 <= 0 || iElem2 >= iMaxCovalentElement) iElem2 = 0;

    float r1 = dVdWRadius[iElem1];
    float r2 = dVdWRadius[iElem2];
    if (!r1) r1 = dVdWRadius[0];
    if (!r2) r2 = dVdWRadius[0];
    return r1 + r2 - dist;
}


/*
 *      zcPPdbTerminationCode
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Return a string that represents the termination
 *      type.  This is only for display purposes.
 */
static char *
zcPPdbTerminationCode( int iCode )
{
    switch ( iCode ) {
        case NOEND:
            return "Nonterminal";
            break;
        case FIRSTEND:
            return "Terminal/beginning";
            break;
        case LASTEND:
            return "Terminal/last";
            break;
        default:
            DFATAL("Invalid termination type" );
            break;
    }
    return NULL;       /* for lint */
}


/*
 *      zPdbToNameMapKey
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Build a Name Map DICTIONARY key from a termination type
 *      and name string.
 *
 *      Juno Krahn (2026)
 *      Added resName key for residue-specific atom renaming.
 *      And COMPID_HETID=2 type for COMP_ID to 3-letter HetID
 *      This maps input COMP_ID to AMBER/USER choice of 3-letter HetID code.
 *      HetID to COMP_ID is stored in UNIT.dHeterogens substring COMP_ID:<name>
 */
#define COMPID_HETID  0x10
#define HETID_COMPID  0x11
static void
zPdbToNameMapKey( int iPart, const char *sPart, char *sKey, const char *sResName )
{
    switch ( iPart ) {
        case NOEND:
            if (sResName)  sprintf( sKey, "%.8s:%.8s", sResName, sPart );
            else strcpy( sKey, sPart );
            break;
        case FIRSTEND:
            sprintf( sKey, "0:%.8s", sPart );
            break;
        case LASTEND:
            sprintf( sKey, "1:%.8s", sPart );
            break;
        case COMPID_HETID:
            sprintf( sKey, "H:%.8s", sPart );
            break;
        case HETID_COMPID:
            sprintf( sKey, "C:%.8s", sPart );
            break;
        default:
            DFATAL("Invalid termination type" );
            break;
    }
}


/*
 *      zPdbFromNameMapKey
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Build a Name Map DICTIONARY key from a termination type
 *      and name string.
 */
static void
zPdbFromNameMapKey( char *sKey, int *iPPart, char *sPart )
{
    if (sKey[0]=='0' && sKey[1]==':') {
        strcpy( sPart, &(sKey[2]) );
        *iPPart = FIRSTEND;
    } else if (sKey[0]=='1' && sKey[1]==':') {
        strcpy( sPart, &(sKey[2]) );
        *iPPart = LASTEND;
    } else if (sKey[0]=='H' && sKey[1]==':') {
        strcpy( sPart, &(sKey[2]) );
        *iPPart = COMPID_HETID;
    } else if (sKey[0]=='C' && sKey[1]==':') {
        strcpy( sPart, &(sKey[2]) );
        *iPPart = HETID_COMPID;
    } else {
        strcpy( sPart, sKey );
        *iPPart = NOEND;
    }
}



/*
 *      zPdbNameMapAdd
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Add the name mapping to the Name Map DICTIONARY.
 */
static void
zPdbNameMapAdd( DICTIONARY *PSdNameMap, char *sKey, char *sData )
{
char    *cPOld;

                /* If there is no DICTIONARY then create one */

    if ( !*PSdNameMap )
        *PSdNameMap = dDictionaryCreate();

    MESSAGE("Adding %s:%s to name list.\n", sKey, sData );
                /* Delete the old entry if it exists */
    cPOld = (char*)yPDictionaryDelete( *PSdNameMap, sKey );
    if ( cPOld != NULL ) {
        VP0("Substituting map %s -> %s  for  %s -> %s\n",
                sKey, sData, sKey, cPOld );
        FREE(cPOld);
    }

                /* Create the new entry */
    DictionaryAdd( *PSdNameMap, sKey, (GENP)strdup(sData) );

}



/*
 *      zPdbNameMapDestroy
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Empty the Name Map.
 */
static void
zPdbNameMapDestroy( DICTIONARY *PSdNameMap )
{
DICTLOOP        dlEntries;
char            *cPData;

    VP0("Clearing name map.\n" );
    if ( *PSdNameMap == NULL ) return;
    dlEntries = ydlDictionaryLoop(*PSdNameMap);
    while ( (cPData = (char*)yPDictionaryNext(*PSdNameMap,&dlEntries))
                                != NULL ) {
        FREE(cPData);
    }
    DictionaryDestroy(PSdNameMap);
    *PSdNameMap = NULL;
}



/*
 *      zbPdbBuildResidueNameMapEntry
 *      zbPdbBuildAtomNameMapEntry
 *
 *      Author: Christian Schafmeister (1991)
 *      Author: Bill Ross (1993) - Added Atom name map
 *
 *      The NameMap is a DICTIONARY that either maps residue names
 *      from PDB files to variable names of UNITs within LEaP
 *      or maps atom names to other possible atom names.
 *      This is used when the PDB file itself is used to
 *      construct the sequence of UNITs to concatenate together.
 *
 *      Parse the LIST and convert it into a key/data
 *      pair for entry into a DICTIONARY.
 *
 *      The LIST can have two or three entries.
 *
 *      Two entries:    { OSTRING_FROM OSTRING_TO }
 *
 *              OSTRING_FROM is the key.
 *              OSTRING_TO is the map.
 *
 *      For the residue map, this form designates a main chain residue type.
 *      For the atom map, this is the only allowed form.
 *
 *      Three entries:  { ODOUBLE_TERMINATE OSTRING_FROM OSTRING_TO }
 *
 *      For the residue map,
 *
 *              ODOUBLE_TERMINATE can be 0 or 1 for connect0 terminator
 *                      residues or connect1 terminator residues.
 *                      (First residue or last residue respectively).
 *              OSTRING_FROM is the residue name read from the PDB file.
 *              OSTRING_TO is the name of the variable within LEaP.
 *
 *      Print errors if the entries are not the right type.
 */
static bool
zbPdbBuildResidueNameMapEntry( LIST lEntry, int iMap, char *sKey, char *sData )
{
STRING          sTempKey;
ASSOC           aA, aB, aC, aD;
OBJEKT          oA, oB, oC;
LISTLOOP        llEntry;
int             iInt;

    if ( iObjectType(lEntry) != LISTid ) {
        VPWARN("Map entry %d is not a list. Ignored.\n", iMap );
        return false;
    }
    aA = NULL;
    aB = NULL;
    aC = NULL;
    aD = NULL;
    llEntry = llListLoop(lEntry);
    aA = (ASSOC)oListNext(&llEntry);
    if ( aA != NULL ) {
        aB = (ASSOC)oListNext(&llEntry);
        if ( aB != NULL ) {
            aC = (ASSOC)oListNext(&llEntry);
            if ( aC != NULL ) {
                aD = (ASSOC)oListNext(&llEntry);
                if ( aD != NULL ) goto BADTYPE;
            }
        }
    }

    if ( aA == NULL || aB == NULL ) goto BADTYPE;
    oA = (OBJEKT)oAssocObject(aA);
    if ( iObjectType(oA) == ODOUBLEid ) {

        if ( aC == NULL ) goto BADTYPE;
        oB = (OBJEKT)oAssocObject(aB);
        oC = (OBJEKT)oAssocObject(aC);
        if ( iObjectType(oB) != OSTRINGid ||
                iObjectType(oC) != OSTRINGid ) goto BADTYPE;
        iInt = (int)dODouble(oA);
        strcpy( sTempKey, sOString(oB) );
        strcpy( sData, sOString(oC) );
        if ( (iInt != 0 && iInt != 1 && iInt != 2) ||
                strlen(sTempKey) == 0 ||
                strlen(sData) == 0 ) goto BADTYPE;
        if ( iInt == 0 ) iInt = FIRSTEND;
        else if ( iInt == 1 ) iInt = LASTEND;
        else if ( iInt == 3 ) iInt = COMPID_HETID;
        else if ( iInt == 5 ) iInt = HETID_COMPID;
        zPdbToNameMapKey( iInt, sTempKey, sKey, NULL );
    } else {
        if ( aC != NULL ) goto BADTYPE;
        oB = (OBJEKT)oAssocObject(aB);
        if ( iObjectType(oA) != OSTRINGid ||
                iObjectType(oB) != OSTRINGid ) goto BADTYPE;
        strcpy( sTempKey, sOString(oA) );
        strcpy( sData, sOString(oB) );
        if ( strlen(sTempKey) == 0 ||
                strlen(sData) == 0 ) goto BADTYPE;
        zPdbToNameMapKey( NOEND, sTempKey, sKey, NULL );
    }

    return true;

BADTYPE:
    VPWARN("Residue Map entry %d must have the form %s. Ignored\n",
                iMap,
                "{ [0 or 1] string string }" );
    return false;
}

static bool
zbPdbBuildAtomNameMapEntry( LIST lEntry, int iMap, char *sKey, char *sData )
{
STRING          sTempKey;
ASSOC           aA, aB, aC, aD;
OBJEKT          oA, oB;
char            *sResName = NULL;
LISTLOOP        llEntry;

    if ( iObjectType(lEntry) != LISTid ) {
        VPWARN("Map entry %d is not a list. Ignored.\n", iMap );
        return false;
    }
    aA = NULL;
    aB = NULL;
    aC = NULL;
    llEntry = llListLoop(lEntry);
    aA = (ASSOC)oListNext(&llEntry);
    if ( aA != NULL ) {
        aB = (ASSOC)oListNext(&llEntry);
        if ( aB != NULL ) {
            aC = (ASSOC)oListNext(&llEntry);
                if ( aC != NULL ) {
                    aD = (ASSOC)oListNext(&llEntry);
                    if ( aD != NULL ) {
                    goto BADTYPE;
                }
            }
        }
    }

    if ( aA == NULL || aB == NULL ) goto BADTYPE;
    oA = (OBJEKT)oAssocObject(aA);
    oB = (OBJEKT)oAssocObject(aB);
    if ( aC != NULL ) {
        if ( iObjectType(oA) != OSTRINGid ) goto BADTYPE;
        sResName = sOString(oA);
        oA = oB;
        oB = (OBJEKT)oAssocObject(aC);
    }
    if ( iObjectType(oA) != OSTRINGid || iObjectType(oB) != OSTRINGid )
        goto BADTYPE;
    strcpy( sTempKey, sOString(oA) );
    strcpy( sData, sOString(oB) );
    if ( strlen(sTempKey) == 0 || strlen(sData) == 0 )
        goto BADTYPE;

    zPdbToNameMapKey( NOEND, sTempKey, sKey, sResName);

    return true;

BADTYPE:
    VPWARN("Atom Map entry %d must have the form %s. Ignored\n",
                iMap, "{ string string }" );
    return false;
}





/*
 *      zcPPdbMapName
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Lookup the variable name mapped to the residue or atom
 *      name, termination type.
 *      Return NULL if none was found.
 */
static char *
zcPPdbMapName( DICTIONARY SdNameMap, int iType, const char *sName, const RESIDUE rRes )
{
char            *cPData;
STRING          sKey;

    if ( SdNameMap == NULL ) return NULL;
    if (rRes) {
        zPdbToNameMapKey( iType, sName, sKey, sContainerName(rRes));
        cPData = (char*)yPDictionaryFind( SdNameMap, sKey );
        if (cPData) return cPData;
        zPdbToNameMapKey( iType, sName, sKey, sResidueTypeNameFromChar(cResidueType(rRes)));
        cPData = (char*)yPDictionaryFind( SdNameMap, sKey );
        if (cPData) return cPData;
    }
    zPdbToNameMapKey( iType, sName, sKey, NULL );
    cPData = (char*)yPDictionaryFind( SdNameMap, sKey );
    return cPData;
}






/*
 *      zPdbConvertNamesAndSequenceNumbers
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      If (vaUnits) is NULL then try to find UNITs within
 *      the parsers variable space that have names that can be
 *      mapped to by names from (vaResidues).
 *      If (vaUnits) is not NULL then
 *      check that the (vaUnits) VARARRAY has the same number
 *      of entries as the (vaResidues) VARARRAY.  If it does then
 *      just return.  If it does not, then if there are too few entries
 *      try to find UNITs from the parser variable space the can be
 *      mapped to from residue names within (vaResidues).
 *
 *      Also renumber the sequence numbers so that
 *      Each TER card raises the sequence number by 10000
 *      if GDefaults.iPdbLoadSequential == 0
 */
static void
zPdbConvertNamesAndSequenceNumbers( PDBREADt *prPPdb )
{
UNIT            uUnit;
int             i;
STRING          sName;
RESIDUENAMEt    *rnPName;

    VP1("Matching PDB residue names to LEaP variables.\n" );

                /* If there is no vaUnits VARARRAY then create one */

    if ( !(prPPdb->vaUnits) ) {
        prPPdb->vaUnits = vaVarArrayCreate(sizeof(UNIT));
    }

                /* Now check to see if there are enough */
                /* UNITs in the vaUnits VARARRAY */

    else if ( iVarArrayElementCount(prPPdb->vaUnits) ==
                iVarArrayElementCount(prPPdb->vaResidues) )
        return;

    if ( iVarArrayElementCount(prPPdb->vaUnits) <
                iVarArrayElementCount(prPPdb->vaResidues) ) {

        int iStart = iVarArrayElementCount(prPPdb->vaUnits);
        int iEnd = iVarArrayElementCount(prPPdb->vaResidues);

        VarArraySetSize( prPPdb->vaUnits, iEnd );

        rnPName = PVAI( prPPdb->vaResidues, RESIDUENAMEt, iStart );
        for ( i=iStart; i<iEnd; i++, rnPName++ ) {

            char *cPName = zcPPdbMapName( SdResidueNameMap,
                        rnPName->iTerminator, rnPName->sName, NULL );

            if ( cPName ) {
                strcpy( sName, cPName );
                VP1("Mapped residue %s, term: %s, seq. number: %d to: %s.\n",
                        rnPName->sName,
                        zcPPdbTerminationCode( rnPName->iTerminator), i,sName);
            } else {
                strcpy( sName, rnPName->sName );
                MESSAGE("(Residue %d: %s, %s, was not found in name map.)\n",
                    i, sName, zcPPdbTerminationCode( rnPName->iTerminator));
            }
            uUnit = (UNIT)oVariable(sName);
            if ( uUnit == NULL) {
                VPWARN("Unknown residue: %s   number: %d   type: %s\n",
                        sName, i, zcPPdbTerminationCode(rnPName->iTerminator));
                if ( rnPName->iTerminator != NOEND ) {
                    VP0("..relaxing end constraints to try for a dbase match\n");
                    cPName = zcPPdbMapName( SdResidueNameMap, NOEND,
                                                        rnPName->sName, NULL );
                    if ( cPName ) {
                        strcpy( sName, cPName );
                        uUnit = (UNIT)oVariable(sName);
                    }

                    if ( uUnit == NULL )
                        VPWARN("  -no luck\n" );
                    else
                        VP0("  -matched to non-end type residue %s\n",
                                                        sName );
                }
            } else if ( iObjectType(uUnit) != UNITid ) {
                VPWARN("Invalid unit: %s   sequence number: %d\n", sName, i );
            }
            *PVAI(prPPdb->vaUnits,UNIT,i) = uUnit;
        }
    } else {
        VP0("There are %d units specified in the command,\n",
                iVarArrayElementCount(prPPdb->vaUnits) );
        VP0("and only %d residues within the PDB file.\n",
                iVarArrayElementCount(prPPdb->vaResidues) );
        VPWARN("The extra units will be ignored.\n" );
    }

}



/*
 *      zuPdbGetNextUnit
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Return the next UNIT that will be connected into the UNIT
 *      being constructed from the PDB file.
 *      Make a copy of UNIT from the (vaUnits) VARARRAY unless
 *      it is not a valid UNIT when we print a message and create
 *      a UNIT with a single RESIDUE.
 *      Return true in *bPStart if this new RESIDUE starts
 *      a new chain.
 */
static UNIT
zuPdbGetNextUnit( PDBREADt *prPPdb, bool *bPStart, int iResNum )
{
int             iCurUnit, iTerm;
UNIT            uOrig, uUnit;
RESIDUE         rRes;

    iCurUnit = prPPdb->iNextUnit;
    prPPdb->iNextUnit++;
    uOrig = (UNIT)*PVAI( prPPdb->vaUnits, UNIT, iCurUnit );
    if ( iCurUnit == 0 ) {
        iTerm = LASTEND;
    } else {
        iTerm =
            PVAI( prPPdb->vaResidues, RESIDUENAMEt, iCurUnit-1 )->iTerminator;
    }
    if ( iTerm == LASTEND )
        *bPStart = true;
    else
        *bPStart = false;

    if ( iObjectType(uOrig) != UNITid ) {
        VP0("Creating new UNIT for residue: %s sequence: %d\n", // FIXME set RESIDUE created flag?
                PVAI(prPPdb->vaResidues,RESIDUENAMEt,iCurUnit)->sName, iResNum);
        uUnit = (UNIT)oCreate(UNITid);
        rRes = (RESIDUE)oCreate(RESIDUEid);
        ContainerSetName( (CONTAINER)rRes,
                PVAI(prPPdb->vaResidues,RESIDUENAMEt,iCurUnit)->sName );
        ContainerAdd( (CONTAINER)uUnit, (OBJEKT)rRes );
        DEREF(rRes);
    } else {
        MESSAGE("Getting UNIT: %s\n", sContainerName((CONTAINER)uOrig) );
        uUnit = (UNIT)oCopy((OBJEKT)uOrig);
    }

    return uUnit;
}



// dist cutoff positive = distance, negative = VdW radius overlap
static float
zPdbClashCheck( PDBREADt *prPPdb, RESIDUE rRes, float dDistCutoff ) {
    RESIDUENAMEt *rnTo, *rnClash = NULL;
    ATOMNAMEt *anTo, *anClash = NULL;
    ATOM aAtom, aClashFrom = NULL;
    float dMaxOverlap = 0, dMaxDist = 0;
    if (!prPPdb->ngBondGrid) return 0;
    LOOPOVERALL(rRes,ATOMS,aAtom,lAtoms) {
        if (!bAtomFlagsSet( aAtom, ATOMPOSITIONBUILT ) ) continue;
        if (sContainerName(aAtom)[0]=='H' && (sContainerName(aAtom)[1]==0 || sContainerName(aAtom)[1]=='A')) continue;
        const Pair *pairs;
        size_t count;
        int n = neighbor_grid_query_point(prPPdb->ngBondGrid,
                dVX(&vAtomPosition(aAtom)), dVY(&vAtomPosition(aAtom)),
                dVZ(&vAtomPosition(aAtom)), -1, rRes->iTemp, &pairs, &count);
        if (n) {
            VPWARN("%s: neighbor_grid_query_point() failed\n",__func__);
            return 0;
        }
        if (!count) continue;
        for (int i=0;i<(int)count;i++) {
            if (pairs[i].to_group == rRes->iTemp) continue;
            anTo = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, pairs[i].to_member);
            rnTo = PVAI(prPPdb->vaResidues, RESIDUENAMEt, pairs[i].to_group);
            float dDist = sqrt(pairs[i].d2);
            float dOverlap;
            if (dDistCutoff < 0) dOverlap = dAtomsVdWOverlap(iAtomElement(aAtom), anTo->iElement, dDist);
            else dOverlap = dDistCutoff - dDist;
            if (dOverlap > dMaxOverlap) {
                 dMaxOverlap = dOverlap;
                 dMaxDist = dDist;
                 aClashFrom = aAtom;
                 anClash = anTo;
                 rnClash = rnTo;
            }
        }
    }
    if (dMaxOverlap > ( (dDistCutoff < 0) ? -dDistCutoff : 0.0)) {
        VP0("Built atom %s %s:%d%c.%s clashes with %s.%s:%d%c.%s, dist=%.1fÅ",
                sContainerName(rRes), sResidueChainId(rRes), iResiduePdbSequence(rRes),
                rRes->cICode, sContainerName(aClashFrom), rnClash->sName, rnClash->sChainId,
                rnClash->iPdbSequence, rnClash->cICode, anClash->sName, dMaxDist);
        if (dDistCutoff < 0) VP0(", overlap=%.1fÅ\n",dMaxOverlap);
        else VP0("\n");
        return dMaxOverlap;
    }
    return 0.0;
}




/*
 *      zPdbCreateSymmetryRelatedMonomers
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Use the transform matrices to build symmetry related
 *      monomers of the UNIT in (uUnit).
 *      Combine all of the monomers into a single UNIT.
 * -----------------------------------------------------------------------
 *              Juno Krahn (2026)
 * If crystal spacegroup symmetry expansion: For each symmetry transform,
 * compute the transformed center-of-mass, wrap it into the primary cell
 * (frac [0,1)) and apply the resulting Cartesian translation to all atoms
 * so the molecule center lands inside the unit cell.
 * --------------------------------------------------------------------- */
static void
zPdbCreateSymmetryRelatedMonomers( PDBREADt *prPPdb )
{
int             iTransforms, iLast;
VECTOR          vPos, vCenOrig = {0,0,0}, vCen, vCenFrac, vCenWrap, vShift = {0,0,0};
MATRIX          mTransform, M, Mi;
UNIT            uOrig, uCopy;
ATOM            aAtom;

    if (prPPdb->bSymmOps) {
        VP0("Building transforms from spacegroup info\n");

        /* --- build fractional transforms from the unit cell --- */
        BuildFractionalTransforms( prPPdb->uUnit, M, Mi );
        if (iVerbosity()>2) {
            VP0("Fractionalize=\n"); PrintMatrix(M);
            VP0("Inverse=\n"); PrintMatrix(Mi);
        }

        /* --- get center of original monomer once, before any transforms --- */
        vCenOrig = vContainerGeometricCenter( (CONTAINER)prPPdb->uUnit );

        MatrixCopy( mTransform,
                    PVAI(prPPdb->vaMatrices,PDBMATRIXt,0)->mTransform );

        MatrixTimesVector( vCen, mTransform, vCenOrig );
        vCenFrac.dX = Mi[0][0]*vCen.dX + Mi[1][0]*vCen.dY + Mi[2][0]*vCen.dZ;
        vCenFrac.dY = Mi[0][1]*vCen.dX + Mi[1][1]*vCen.dY + Mi[2][1]*vCen.dZ;
        vCenFrac.dZ = Mi[0][2]*vCen.dX + Mi[1][2]*vCen.dY + Mi[2][2]*vCen.dZ;

        vCenWrap.dX = vCenFrac.dX - floor(vCenFrac.dX);
        vCenWrap.dY = vCenFrac.dY - floor(vCenFrac.dY);
        vCenWrap.dZ = vCenFrac.dZ - floor(vCenFrac.dZ);

        vShift.dX = M[0][0]*vCenWrap.dX + M[1][0]*vCenWrap.dY + M[2][0]*vCenWrap.dZ - vCen.dX;
        vShift.dY = M[0][1]*vCenWrap.dX + M[1][1]*vCenWrap.dY + M[2][1]*vCenWrap.dZ - vCen.dY;
        vShift.dZ = M[0][2]*vCenWrap.dX + M[1][2]*vCenWrap.dY + M[2][2]*vCenWrap.dZ - vCen.dZ;

        /* --- apply wrapping shift to original */
        LOOPOVERALL(prPPdb->uUnit,ATOMS,aAtom,lAtoms) {
            VECTOR vNewPosition = {
                vAtomPosition(aAtom).dX + vShift.dX,
                vAtomPosition(aAtom).dY + vShift.dY,
                vAtomPosition(aAtom).dZ + vShift.dZ
            };
            AtomSetPosition(aAtom, vNewPosition);
        }
        vCenOrig.dX += vShift.dX;
        vCenOrig.dY += vShift.dY;
        vCenOrig.dZ += vShift.dZ;
    }

    iTransforms = iVarArrayElementCount( prPPdb->vaMatrices );
    VP1("Number of tansforms defined: %d\n",iTransforms);
    iLast = -1;
    for (int i = 0; i < iTransforms; i++ ) {
        if ( PVAI(prPPdb->vaMatrices,PDBMATRIXt,i)->bUsed )
            iLast = i;
    }
    if ( iLast == -1 ) return;

    uOrig = (UNIT)oCopy((OBJEKT)prPPdb->uUnit);

    for (int i = 0; i < iTransforms; i++ ) {
        if (iVerbosity()>3) {
            VP0("Symmetry operation %d\n",i);
            PrintMatrix(mTransform);
        }
        if ( !PVAI(prPPdb->vaMatrices,PDBMATRIXt,i)->bUsed ) continue;
        VP1("Building symmetry related monomer %d.\n", i+1);

        MatrixCopy( mTransform,
                    PVAI(prPPdb->vaMatrices,PDBMATRIXt,i)->mTransform );

        if ( i != iLast )
            uCopy = (UNIT)oCopy((OBJEKT)uOrig);
        else
            uCopy = uOrig;

        if (prPPdb->bSymmOps) {
            // --- Compute shift to get center closest to primary cell center:
            // transform center, wrap into primary cell
            // difference from start = shift to apply
            MatrixTimesVector( vCen, mTransform, vCenOrig );
            vCenFrac.dX = Mi[0][0]*vCen.dX + Mi[1][0]*vCen.dY + Mi[2][0]*vCen.dZ;
            vCenFrac.dY = Mi[0][1]*vCen.dX + Mi[1][1]*vCen.dY + Mi[2][1]*vCen.dZ;
            vCenFrac.dZ = Mi[0][2]*vCen.dX + Mi[1][2]*vCen.dY + Mi[2][2]*vCen.dZ;

            vCenWrap.dX = vCenFrac.dX - floor(vCenFrac.dX);
            vCenWrap.dY = vCenFrac.dY - floor(vCenFrac.dY);
            vCenWrap.dZ = vCenFrac.dZ - floor(vCenFrac.dZ);

            vShift.dX = M[0][0]*vCenWrap.dX + M[1][0]*vCenWrap.dY + M[2][0]*vCenWrap.dZ - vCen.dX;
            vShift.dY = M[0][1]*vCenWrap.dX + M[1][1]*vCenWrap.dY + M[2][1]*vCenWrap.dZ - vCen.dY;
            vShift.dZ = M[0][2]*vCenWrap.dX + M[1][2]*vCenWrap.dY + M[2][2]*vCenWrap.dZ - vCen.dZ;
        }
        /* --- transform all atoms and apply wrapping shift in one pass --- */
        LOOPOVERALL(uCopy,ATOMS,aAtom,lAtoms) {
            MatrixTimesVector( vPos, mTransform, vAtomPosition(aAtom) );
            vPos.dX += vShift.dX;
            vPos.dY += vShift.dY;
            vPos.dZ += vShift.dZ;
            AtomSetPosition( aAtom, vPos );
        }

        UnitJoin( prPPdb->uUnit, uCopy );
    }
}




/*
 *      zPdbFileBegin
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Initialize variables for writing a PDB file.
 */
static void
zPdbFileBegin( PDBWRITEt *pwPFile, FILE *fOut )
{
    pwPFile->fPdbFile = fOut;
    pwPFile->iRecordNumber= 1;
    pwPFile->iResidueSeq = 1;
    pwPFile->sResidueName[0]=0;
}



/*
 *      zPdbFileWriteAtomRecord
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Write an ATOM record to the PDB file.
 *
 *      rRes argument added to copy ChainId (TODO: should also replace pwPFile->sResidueName)
 */
static void
zPdbFileWriteAtomRecord( PDBWRITEt *pwPFile, ATOM aAtom, RESIDUE rRes)
{
pdb_record      p;
const char      *sElement="";
char            *sPName;
int             iElement;
STRING          sTemp;

    p.pdb.atom.serial_num = pwPFile->iRecordNumber++;
    strcpy( p.pdb.atom.residue.name, pwPFile->sResidueName );

    sTemp[0]=' ';
    sPName = &sTemp[1];
    strcpy( sPName, sContainerName((CONTAINER)aAtom) );
    iElement = iAtomElement(aAtom);
    if (!bElementLegalNumber(iElement)) {
        iElement = iElementNumberFromName(sPName);
        if (iElement == HELIUM || iElement == HOLMIUM || iElement == HAFNIUM ||  iElement == MERCURY) iElement = HYDROGEN;
    }
    if (iElement != NOELEMENT) sElement=GeaElements[iElement].sName;

    // Include leading space in atom name if it is a single letter element symbol *and* the name is not 4 characters
    if (strlen(sElement)<2 && strlen(sPName) <4) sPName--;
    strcpy( p.pdb.atom.name, sPName );
    MESSAGE("Element: |%s|   pdb_name=|%s|\n", sElement, sPName );

    if (rRes) {
        memcpy(p.pdb.atom.residue.chain_id,rRes->sChainId,2);
        p.pdb.atom.residue.chain_id[2]=0;
        p.pdb.atom.residue.seq_num = rRes->iPdbResSeq;
        p.pdb.atom.residue.insert_code = rRes->cICode;
    } else {
        strcpy(p.pdb.atom.residue.chain_id,"");
        p.pdb.atom.residue.seq_num = pwPFile->iResidueSeq;
        p.pdb.atom.residue.insert_code=' ';
    }
    p.pdb.atom.alt_loc = ' ';
    p.pdb.atom.x = dVX(&vAtomPosition(aAtom));
    p.pdb.atom.y = dVY(&vAtomPosition(aAtom));
    p.pdb.atom.z = dVZ(&vAtomPosition(aAtom));
    p.pdb.atom.occupancy = bAtomFlagsSet(aAtom,ATOMBULKSOLVENT) ? GDefaults.dPdbBulkQ : 1.0;
    double chg = dAtomCharge(aAtom);
    p.pdb.atom.temp_factor = GDefaults.pdbwritecharges ? chg : 0.0;
    strcpy(p.pdb.atom.element,sElement);
    if (floor(chg)==chg && chg != 0.0 && fabs(chg)<10.0) {
        p.pdb.atom.fcharge[0] = '0' + abs((int)chg);
        p.pdb.atom.fcharge[1] = chg > 0 ? '+' : '-';
        p.pdb.atom.fcharge[2] = '\0';
    } else
        strcpy(p.pdb.atom.fcharge,"  ");
    p.record_type = PDB_ATOM;
    pdb_write_record( pwPFile->fPdbFile, &p);

}



/*
 *      zPdbFileWriteTermination
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Write a termination record.
 */
static void
zPdbFileWriteTermination( PDBWRITEt *pwPFile )
{
pdb_record      p;

    p.pdb.ter.serial_num = pwPFile->iRecordNumber;

    strcpy( p.pdb.ter.residue.name, pwPFile->sResidueName );

    strcpy(p.pdb.ter.residue.chain_id,"");
    p.pdb.ter.residue.seq_num = pwPFile->iResidueSeq;
    p.pdb.ter.residue.insert_code=' ';
    p.record_type = PDB_TER;
    pdb_write_record( pwPFile->fPdbFile, &p);
}




/*
 *      zPdbFileEnd
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Write the END record.
 */
static void
zPdbFileEnd( PDBWRITEt *pwPFile )
{
pdb_record      p;

    p.record_type = PDB_END;
    pdb_write_record( pwPFile->fPdbFile, &p);
}




/*
 *      zPdbFileWriteContainer
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Write the ATOM records for the ATOMs within the
 *      CONTAINER.
 */
static void
zPdbFileWriteContainer( PDBWRITEt *pwPFile, CONTAINER cCont )
{
const char      C_TERMINAL_PREFIX = 'C';
const char      N_TERMINAL_PREFIX = 'N';
const int       RESIDUE_NAME_LENGTH = 3;
ATOM            aAtom;
char            *cPTemp;

    cPTemp = sContainerName(cCont);
    char *cPHetID = zcPPdbMapName( SdResidueNameMap, COMPID_HETID, cPTemp, NULL );
    if (cPHetID) {
        VP2("Mapped Residue Comp_ID %s to HetID %s\n",cPTemp,cPHetID);
        cPTemp = cPHetID;
    }
    int iLen = strlen(cPTemp);
    if ( iLen <= RESIDUE_NAME_LENGTH ) {
        strcpy( pwPFile->sResidueName, cPTemp);
    } else {
        // Truncate long names by removing leading characters
        strcpy( pwPFile->sResidueName, cPTemp + iLen-RESIDUE_NAME_LENGTH);
        if ( isalpha( *(cPTemp + 3) ) &&
                isalpha( *(cPTemp + 2) ) && isalpha( *(cPTemp + 1) ) &&
                (*cPTemp == N_TERMINAL_PREFIX || *cPTemp == C_TERMINAL_PREFIX) ) {
            /* Probable N-terminal or C-terminal amino acid name */
            VPWARN(" Converting %c-terminal residue name to PDB format: %s -> %s\n",
                        *cPTemp, sContainerName(cCont), pwPFile->sResidueName );
        } else {
            // Left-truncate optimal for long COMP_ID name.
            // Also works for N-, C- prefix form of terminal naming scheme
            VPWARN(" Truncating residue name for PDB format: %s -> %s\n",
                        sContainerName(cCont), pwPFile->sResidueName );
        }
    }

    if ( iObjectType(cCont) == ATOMid ) {
        zPdbFileWriteAtomRecord( pwPFile, (ATOM)cCont, NULL );
        pwPFile->iResidueSeq++;
    } else if ( iObjectType(cCont) == RESIDUEid ) {
        RESIDUE rRes = (RESIDUE) cCont;
        if (GDefaults.bPdbKeepChainId) {
            LOOPOVERALL(cCont,DIRECTCONTENTSBYSEQNUM,aAtom,lContents) {
                zPdbFileWriteAtomRecord( pwPFile, aAtom, rRes);
            }
        } else {
            pwPFile->iResidueSeq = rRes->iTemp;
            if ( pwPFile->iResidueSeq == 0 ) // FIXME: This looks like an ugly work-around
                    pwPFile->iResidueSeq = 1;
            LOOPOVERALL(cCont,DIRECTCONTENTSBYSEQNUM,aAtom,lContents) {
                zPdbFileWriteAtomRecord( pwPFile, aAtom, NULL);
            }
        }
    } else if ( iObjectType(cCont) == MOLECULEid ) {
        LOOPOVERALL(cCont,ATOMS,aAtom,lContents) {
            zPdbFileWriteAtomRecord( pwPFile, aAtom, NULL );
        }
        pwPFile->iResidueSeq++;
    }
}



// Search for a bond to the next residue. Return 1 if none found.
static int
writeTER( RESIDUE rRes, int iRes )
{
        int     i, iNextRes = iRes + 1;
        ATOM    aAtom = (ATOM) rRes->aaConnect[CONNECT1];

        if (aAtom == NULL)
                return 1;

        for (i = 0; i < iAtomCoordination(aAtom); i++) {
                ATOM    aChildAtom = aAtomBondedNeighbor(aAtom,i);
                int     iCRes = aChildAtom->iSeenId;
                if (iCRes == iNextRes)
                        return 0;
        }
        return 1;
}

/*
==========================================================================

        Public routines
*/


void
PdbWrite( FILE *fOut, UNIT uUnit )
{
        int             iResidueCount;
        SAVERESIDUEt    *srPResidue;
        PDBWRITEt       pwFile;
        ATOM            aAtom;
        ATOM            aNeighbor;
        RESIDUE         rNeighbor;
        int             iSSBOND;
        DICTLOOP        dlHeterogens;
        pdb_record      p;
        IX_REC          recResCount = { NULL }; // recptr is unused
        int             status;
        IX_DESC         ixResCount; // Count unique residues

        // Allocates unit->vaResidues
        iResidueCount = iUnitIOAmberOrderResidues( uUnit );
        if ( iResidueCount == 0 ) {
                VP0(" no residues\n" );
                if (uUnit->vaResidues) VarArrayDestroy(&uUnit->vaResidues);
                return;
        }

        /*
        **  mark residues and atoms atoms with sequential residue numbers
        **  used for TER detection (atom->iSeenId), and for default resSeq (res->iTemp)
        */

        create_index( &ixResCount, IX_DUPKEY, IX_DEFAULTKEYLEN);

        srPResidue = PVAI(uUnit->vaResidues, SAVERESIDUEt, 0);
        for (int i = 0; i < iResidueCount; srPResidue++, i++) {
                RESIDUE rRes = srPResidue->rResidue;
                strcpy(recResCount.key,sContainerName(rRes));
                add_key(&recResCount, &ixResCount);
                rRes->iTemp = i + 1;
                LOOPOVERALL(rRes,DIRECTCONTENTSBYSEQNUM,aAtom,lContents) aAtom->iSeenId = i;
        }

        first_key(&ixResCount);
        status = next_key(&recResCount, &ixResCount);
        while (status == IX_OK ) {
            int ilen = strlen(recResCount.key);
            char *cPTemp = recResCount.key;
            if ( isalpha( *(cPTemp + 3) ) &&
                isalpha( *(cPTemp + 2) ) && isalpha( *(cPTemp + 1) ) &&
                (*cPTemp == 'N' || *cPTemp == 'C' ) ) {
                // pass
            } else {
                IX_REC recHetID = { NULL };
                char *cPHetID = zcPPdbMapName( SdResidueNameMap, COMPID_HETID, recResCount.key, NULL );
                if (cPHetID) {
                    strcpy(recHetID.key,cPHetID);
                    if (has_key(&recHetID, &ixResCount)) {
                        VPFATAL("HetID=%s for CompID=%s conflicts with other residue(s)\n",
                                "Define PDB ResName with: addPdbResMap { 3 \"%s\" \"<resName>\" }\n",
                                recHetID.key, recResCount.key, recHetID.key);
                    }
                } else if (ilen>3) {
                    // Default to left-truncated resName
                    strcpy(recHetID.key,recResCount.key+ilen-3);
                    if (has_key(&recHetID, &ixResCount)) {
                        VPFATAL("Default HetID=%s for CompID=%s conflicts with existing residue\n"
                                "Define PDB ResName with: addPdbResMap { 3 \"%s\" \"<resName>\" }\n",
                                recHetID.key, recResCount.key, recHetID.key);
                    }
                }
            }
            status = next_key(&recResCount, &ixResCount);
        }
        destroy_index( &ixResCount);

        zPdbFileBegin( &pwFile, fOut );

        if (iDictionaryElementCount(uUnit->dHeterogens) != 0 ) {

            dlHeterogens = ydlDictionaryLoop( uUnit->dHeterogens );
            while ( yPDictionaryNext( uUnit->dHeterogens, &dlHeterogens ) ) {
                p.pdb.hetnam.serial_num=0;
                STRING sDesc;
                if (strlen((char*)PDictLoopData(dlHeterogens))==0) continue;
                strcpy(sDesc, (char*)PDictLoopData(dlHeterogens));

                char *cPHetID = sDictLoopKey(dlHeterogens);
                printf("HET: id=%s len=%d \"%s\"\n",cPHetID,(int)strlen(sDesc),sDesc);
                char *cPCompID = zcPPdbMapName( SdResidueNameMap, HETID_COMPID, cPHetID, NULL );
                //VP2("HETNAM: HETID=%s COMPID=%s\n",cPHetID,cPCompID); //FIXME verify that this is working as expected
                if (cPCompID && !strstr(sDesc,"COMP_ID:")) {
                    strcat(sDesc,"; COMP_ID:");
                    strcat(sDesc,cPCompID);
                }
                char *cPSep=strchr(sDesc,';');
                if (cPSep) *cPSep =0;
                if (cPCompID) strcpy(p.pdb.hetnam.extra,cPCompID);
                else p.pdb.hetnam.extra[0]=0;
                p.record_type = PDB_HETNAM;
                p.pdb.hetsyn.serial_num=0;
                assert(strlen(cPHetID)<=3); // FIXME: shouldn't happen?
                strcpy(p.pdb.hetnam.het_id,cPHetID);
                pdb_write_multiline(pwFile.fPdbFile, &p, &p.pdb.hetnam.serial_num,
                        p.pdb.hetnam.desc, sizeof(p.pdb.hetnam.desc), sDesc);
                if (cPSep) {
                    p.record_type = PDB_HETSYN;
                    p.pdb.hetsyn.serial_num=0;
                    if (*(++cPSep) == ' ') cPSep++;
                    pdb_write_multiline(pwFile.fPdbFile, &p, &p.pdb.hetsyn.serial_num,
                            p.pdb.hetsyn.desc, sizeof(p.pdb.hetsyn.desc), cPSep);
                }
            }
        }

        // Determine and write LINK, SSBOND records
        if (GDefaults.bPdbKeepChainId) {
            iSSBOND = 0;
            LOOPOVERALL(uUnit,ATOMS,aAtom,lAtoms) {
                RESIDUE rResidue = (RESIDUE)cContainerWithin((CONTAINER) aAtom);
                int iResSeq = iContainerSequence((CONTAINER) rResidue);
                for ( int i=0; i<iAtomCoordination(aAtom); i++ ) {
                    aNeighbor = aAtomBondedNeighbor( aAtom, i );
                    rNeighbor = (RESIDUE)cContainerWithin((CONTAINER) aNeighbor);
                    int diff = iContainerSequence(rNeighbor) - iResSeq;
                    if (diff > 1 || (diff == 1 && aAtom !=aResidueConnectAtom(rResidue, CONNECT1)) ) {
                        // forward LINK or SSBOND
                        //
                        // Include leading space in atom name as for ATOM/HETAM
                        int iElement, pad1 = 1, pad2 = 1;
                        if (strlen(sContainerName(aAtom))>3) pad1=0;
                        else {
                            iElement = iAtomElement(aAtom);
                            if (iElement != NOELEMENT) pad1 = GeaElements[iElement].sName[1] == 0;
                        }
                        if (strlen(sContainerName(aNeighbor))>3) pad2=false;
                        else {
                            iElement = iAtomElement(aNeighbor);
                            if (iElement != NOELEMENT) pad2 = GeaElements[iElement].sName[1] == 0;
                        }

                        strcpy(p.pdb.link.residues[0].name,sContainerName(rResidue));
                        strcpy(p.pdb.link.residues[0].chain_id,sResidueChainId(rResidue));
                        p.pdb.link.residues[0].seq_num=iResiduePdbSequence(rResidue);
                        p.pdb.link.residues[0].insert_code=' ';
                        strcpy(p.pdb.link.symop[0],"1555");

                        strcpy(p.pdb.link.residues[1].name,sContainerName(rNeighbor));
                        strcpy(p.pdb.link.residues[1].chain_id,sResidueChainId(rNeighbor));
                        p.pdb.link.residues[1].seq_num=iResiduePdbSequence(rNeighbor);
                        p.pdb.link.residues[1].insert_code=' ';
                        strcpy(p.pdb.link.symop[1],"1555");

                        double dX = vAtomPosition(aAtom).dX - vAtomPosition(aNeighbor).dX;
                        double dY = vAtomPosition(aAtom).dY - vAtomPosition(aNeighbor).dY;
                        double dZ = vAtomPosition(aAtom).dZ - vAtomPosition(aNeighbor).dZ;
                        p.pdb.link.distance = sqrt(dX*dX + dY*dY + dZ*dZ);

                        if (!strcmp(p.pdb.link.residues[0].name,"CYS") && !strcmp(p.pdb.link.residues[1].name,"CYS") &&
                            !strcmp(p.pdb.link.name[0],"SG") && !strcmp(p.pdb.link.name[1],"SG") ) {
                            p.pdb.ssbond.seq_num = ++iSSBOND;
                            p.record_type = PDB_SSBOND;
                        } else {
                            p.pdb.link.name[0][0]=' ';
                            strcpy(&p.pdb.link.name[0][pad1],sContainerName(aAtom));
                            p.pdb.link.alt_loc[0]=' ';
                            p.pdb.link.name[1][0]=' ';
                            strcpy(&p.pdb.link.name[1][pad2],sContainerName(aNeighbor));
                            p.pdb.link.alt_loc[1]=' ';
                            p.record_type = PDB_LINK;
                        }

                        pdb_write_record(pwFile.fPdbFile, &p);
                    }
                }
            }
        }
        /*
         * If we use periodic boundary conditions, write the CRYST1 record
         */
        if (bUnitUseBox(uUnit)) {
            VP0("   writing CRYST1 record to PDB file with box info\n" );
            double a, b, c;
            UnitGetBox(uUnit, &a, &b, &c);
            p.pdb.cryst1.a = a;
            p.pdb.cryst1.b = b;
            p.pdb.cryst1.c = c;
            p.pdb.cryst1.alpha = uUnit->dAlpha * RADTODEG;
            p.pdb.cryst1.beta = dUnitBeta(uUnit) * RADTODEG;
            p.pdb.cryst1.gamma = uUnit->dGamma * RADTODEG;
            strcpy(p.pdb.cryst1.space_grp, "P 1");
            p.pdb.cryst1.z = 1;
            p.record_type = PDB_CRYST1;
            pdb_write_record(pwFile.fPdbFile, &p);
        }

        if ( GDefaults.pdbwritecharges ) {
                p.record_type = PDB_REMARK;
                p.pdb.remark.num = 1;
                sprintf( p.pdb.remark.text,
                                "LEAP: TEMPERATURE FACTORS ARE CHARGES" );
                pdb_write_record( pwFile.fPdbFile, &p);
        }
        srPResidue = PVAI(uUnit->vaResidues, SAVERESIDUEt, 0);
        for (int i = 0; i < iResidueCount; srPResidue++, i++) {
                RESIDUE rRes = srPResidue->rResidue;
                zPdbFileWriteContainer( &pwFile, (CONTAINER) rRes);
                if ( writeTER(rRes, i) )
                        zPdbFileWriteTermination( &pwFile );
        }
        zPdbFileEnd( &pwFile );
        UnitIODestroyTables( uUnit );
}


/*
 *      PdbAppendToNameMap
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Append the map entries to the Residue or Atom NameMap.
 *      (lEntries) is a LIST of LISTs where each
 *      sub-LIST contains two or three elements
 *      See zbPdbBuildNameMapEntry.
 *
 *      Print errors if the types are not correct.
 */
static void
PdbAppendToNameMap( DICTIONARY *PSdNameMap, LIST lEntries )
{
LIST            lEntry;
LISTLOOP        llEntries;
ASSOC           aEntry;
int             iMap;
STRING          sKey, sData;
bool            bOk;

    if ( iObjectType(lEntries) != LISTid ) {
        DFATAL("Need LIST" );
    }
                /* Loop over all entries in the LIST */
                /* Parse the entries */
    iMap = 0;
    llEntries = llListLoop(lEntries);
    while ( (aEntry = (ASSOC)oListNext(&llEntries)) ) {
        iMap++;
        lEntry = (LIST)oAssocObject(aEntry);
        if ( PSdNameMap == &SdAtomNameMap )
            bOk = zbPdbBuildAtomNameMapEntry( lEntry, iMap, sKey, sData );
        else if ( PSdNameMap == &SdResidueNameMap ) {
            bOk = zbPdbBuildResidueNameMapEntry( lEntry, iMap, sKey, sData );
        } else {
            VPWARN("Programming error; skipping map %d %s %s\n" ,
                                        iMap, sKey, sData );
            VP0(" map is %d, Res %d Atom %d\n",
                                PSdNameMap, &SdResidueNameMap, &SdAtomNameMap);
            bOk = false;
        }
        if ( bOk ) /* Add the name map entry */
                zPdbNameMapAdd( PSdNameMap, sKey, sData );
    }
}

void
PdbAppendToResMap( LIST lEntries )
{
        PdbAppendToNameMap( &SdResidueNameMap, lEntries );
}

void
PdbAppendToAtomMap( LIST lEntries )
{
        PdbAppendToNameMap( &SdAtomNameMap, lEntries );
}



/*
 *      PdbClearResMap
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Clear the residue name map.
 */
void
PdbClearResMap(void)
{
    zPdbNameMapDestroy( &SdResidueNameMap );
}

void
PdbClearAtomMap(void)
{
    zPdbNameMapDestroy( &SdAtomNameMap );
}

// Given a PdbMap target name, get FIRST,LAST,NO END flags
int
fGetPdbResMapped(char *sResName) {
    int fResult=0;
    if (!SdResidueNameMap) return 0;
    DICTLOOP dlLoop = ydlDictionaryLoop( SdResidueNameMap );
    while ( yPDictionaryNext( SdResidueNameMap, &dlLoop )) {
        char *cPData = (char*)PDictLoopData(dlLoop);
        if ( strcmp(cPData,sResName) ) continue;
        UNIT uTemplate = (UNIT)oVariable(cPData);
        // Residue maps to undefined string
        if ( uTemplate == NULL) continue;
        char *cPKey = sDictLoopKey(dlLoop);
        int iTerm;
        STRING sKey;
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if (iTerm == FIRSTEND) fResult |= RESIDUEFIRSTEND;
        else if (iTerm == LASTEND) fResult |= RESIDUELASTEND;
        else if (iTerm != COMPID_HETID && iTerm != HETID_COMPID) fResult |= RESIDUENOEND;
    }
    return fResult;
}



/*
 *      PdbDisplayResMap
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Display the Name Map.
 */
void
PdbDisplayResMap(void)
{
DICTLOOP        dlEntries;
char            *cPData;
char            *cPKey;
STRING          sKey;
int             iTerm;

    if ( SdResidueNameMap == NULL ) {
        VP0("The residue name map is empty.\n" );
        return;
    }

    BasicsResetInterrupt();

                /* Print the main chain definitions */
    dlEntries = ydlDictionaryLoop( SdResidueNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdResidueNameMap, &dlEntries )) ) {
        cPKey = sDictLoopKey(dlEntries);
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if ( bBasicsInterrupt() ) goto CANCEL;
        if ( iTerm == NOEND ) {
            VP0("   %-8s --> %-8s\n", sKey, cPData );
        }
    }
                /* Print the FIRSTEND chain definitions */
    dlEntries = ydlDictionaryLoop( SdResidueNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdResidueNameMap, &dlEntries )) ) {
        cPKey = sDictLoopKey(dlEntries);
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if ( bBasicsInterrupt() ) goto CANCEL;
        if ( iTerm == FIRSTEND ) {
            VP0(" 0 %-8s --> %-8s\n", sKey, cPData );
        }
    }
                /* Print the LASTEND chain definitions */
    dlEntries = ydlDictionaryLoop( SdResidueNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdResidueNameMap, &dlEntries )) ) {
        cPKey = sDictLoopKey(dlEntries);
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if ( bBasicsInterrupt() ) goto CANCEL;
        if ( iTerm == LASTEND ) {
            VP0(" 1 %-8s --> %-8s\n", sKey, cPData );
        }
    }
                /* Print the COMPID_HETID definitions */
    dlEntries = ydlDictionaryLoop( SdResidueNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdResidueNameMap, &dlEntries )) ) {
        cPKey = sDictLoopKey(dlEntries);
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if ( bBasicsInterrupt() ) goto CANCEL;
        if ( iTerm == COMPID_HETID ) {
            VP0(" COMPID %-8s --> HETID %-8s\n", sKey, cPData );
        }
    }
    dlEntries = ydlDictionaryLoop( SdResidueNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdResidueNameMap, &dlEntries )) ) {
        cPKey = sDictLoopKey(dlEntries);
        zPdbFromNameMapKey( cPKey, &iTerm, sKey );
        if ( bBasicsInterrupt() ) goto CANCEL;
        if ( iTerm == HETID_COMPID ) {
            VP0(" HETID %-8s --> COMPID %-8s\n", sKey, cPData );
        }
    }
    return;
CANCEL:
    VP0("Interrupted.\n" );
    return;
}


/*
 *      PdbDisplayAtomMap
 *
 *      Author: Bill Ross (1994)
 *
 *      Display the atom name map.
 */

void
PdbDisplayAtomMap(void)
{
DICTLOOP        dlEntries;
char            *cPData;
char            *cPKey;

    if ( SdAtomNameMap == NULL ) {
        VP0("The name map is empty.\n" );
        return;
    }

    BasicsResetInterrupt();

    dlEntries = ydlDictionaryLoop( SdAtomNameMap );
    while ( (cPData = (char*)yPDictionaryNext( SdAtomNameMap, &dlEntries)) ) {
        cPKey = sDictLoopKey(dlEntries);
        if ( bBasicsInterrupt() ) goto CANCEL;
        VP0("   %-8s --> %-8s\n", cPKey, cPData );
    }
    return;
CANCEL:
    VP0("Interrupted.\n" );
    return;
}



///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/*
 *      zPdbReadFile (from zPdbReadScan)
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Scan through the PDB file and build a highlevel description
 *      of the contents that will be used later to read the PDB file.
 *      The things that are read from the PDB file are:
 *              Residue names are read into vaResidues, and
 *                      for each residue a value is kept that
 *                      says whether the residue is a starting residue,
 *                      a stopping residue, or a mainchain residue.
 *                      This is all stored in the vaResidues VARARRAY.
 *              Transformation matrices are stored in the vaMatrices VARARRAY.
 */
static void
zPdbReadFile( PDBREADt *prPRead )
{
pdb_record      p;
int             iPdbSequence=0; // previous resSeq
bool            bLastReadPdbRecordWasTer = false;
bool            bNewChain, bNewRes;
RESIDUENAMEt    rnName;
ATOMNAMEt       anAtom;
struct pdb_link pdbLink;
int             iSerial, iStart, iRow;
MATRIX          *mPMatrix;
int             iTerm, iLast, iSerialNum, iSerialNumMax;
char            sCurrChain[3]={0}, cInsertionCode= ' ';
int             iMultipleResName = 0;
int             iResIdMax, iAtomSerialMax;
int             iPdbResSeqOffset=0, iAtomSerialOffset=0;
int             iCurrentModel=0;
int             iCurrentBioMT=0;
    VPTRACEENTER("zPdbReadFile" );

    bNewChain = true;
    iSerialNum = 0, iSerialNumMax = 0; // Tracks previous and maximum atomSerial in FILE
    iAtomSerialMax = HY36_WIDTH_5_MAX; // MAX allowed in PDB format
    iResIdMax = HY36_WIDTH_4_MAX;

    do {
        p = pdb_read_record(prPRead->fPdbFile);

        // Skip MTRIXn records if we are doing NCS or Spacegroup expansion
        // (currently cannot be combined)
        if (p.record_type == PDB_MTRIX && !prPRead->bNCS) continue;

                /* Process the records */
        switch ( p.record_type ) {
            case PDB_CONECT:
                if (GDefaults.bPdbUseConect)
                    VarArrayAdd( prPRead->vaConectRecs, (GENP)&p.pdb.conect );
                break;

            case PDB_TITLE:
                strcpy(prPRead->uUnit->sDescription,p.pdb.title.title);
                StringTrim(prPRead->uUnit->sDescription);
                break;

            case PDB_HETNAM:
                {
                    StringTrim(p.pdb.hetnam.het_id);
                    STRING *desc = yPDictionaryFind(prPRead->uUnit->dHeterogens,p.pdb.hetnam.het_id);
                    if (!desc) {
                         desc = (STRING *)MALLOC(sizeof(STRING) );
                         DictionaryAdd(prPRead->uUnit->dHeterogens, p.pdb.hetnam.het_id, desc);
                    }
                    if (!p.pdb.hetnam.serial_num) {
                        StringTrim(p.pdb.hetnam.desc);
                        strcpy(*desc,p.pdb.hetnam.desc);
                    } else {
                        StringRTrim(p.pdb.hetnam.desc);
                        strcat(*desc,p.pdb.hetnam.desc);
                    }
                }
                if (p.pdb.hetnam.extra[0] != 0 && p.pdb.hetnam.extra[0] != ' ') {
                    // COMP_ID stuck in the string overflow region of HETNAM
                    char sKey[32];
                    // Long to short name mapping: addPdbResMap { 3 COMP_ID HetID }
                    zPdbToNameMapKey(COMPID_HETID, p.pdb.hetnam.het_id, sKey, NULL);
                    zPdbNameMapAdd( &SdResidueNameMap, sKey, p.pdb.hetnam.extra);
                    zPdbToNameMapKey(HETID_COMPID, p.pdb.hetnam.het_id, sKey, NULL);
                    zPdbNameMapAdd( &SdResidueNameMap, sKey, p.pdb.hetnam.het_id);
                }
                break;

            case PDB_HETSYN:
                {
                    StringTrim(p.pdb.hetsyn.het_id);
                    STRING *desc = yPDictionaryFind(prPRead->uUnit->dHeterogens,p.pdb.hetsyn.het_id);
                    // There should ALWAYS be a HETNAM before HETSYN
                    if (!desc) {
                        VPWARN("HETSYN without matching HETNAME will be ignored: %s\n",p.pdb.hetsyn.het_id);
                        break;
                    }
                    // Add a ; seperator if it's the first HETSYN to append onto HETNAM
                    if (!p.pdb.hetsyn.serial_num) {
                        StringTrim(p.pdb.hetsyn.desc);
                        strcat(*desc,"; ");
                        strcat(*desc,p.pdb.hetsyn.desc);
                    } else {
                        StringRTrim(p.pdb.hetsyn.desc);
                        strcpy(*desc,p.pdb.hetsyn.desc);
                    }
                    char *pCompId = strstr(*desc,"COMP_ID:");
                    if (pCompId) {
                    // COMP_ID in HETSYN with COMP_ID:<HetID>
                        char sCompId[32], sKey[32];
                        StringCopyMax(sCompId,pCompId+8, sizeof(sCompId));
                        pCompId = strtok(sCompId,"; \n\r");
                        VP0("Found COMP_ID=%s for HetID=%s\n",pCompId,p.pdb.hetsyn.het_id);
                        if ( strlen(pCompId) < 3 || strlen(pCompId) > 5 ) {
                            VPWARN("COMP_ID length unexpected size: \"%s\"\n",pCompId);
                        } else {
                            zPdbToNameMapKey(HETID_COMPID, p.pdb.hetsyn.het_id, sKey, NULL);
                            zPdbNameMapAdd( &SdResidueNameMap, sKey, pCompId);
                            zPdbToNameMapKey(COMPID_HETID, pCompId, sKey, NULL);
                            zPdbNameMapAdd( &SdResidueNameMap, sKey, p.pdb.hetsyn.het_id);
                        }
                    }
                }
                break;

            case PDB_ATOM:
            case PDB_HETATM:

                if (p.pdb.atom.alt_loc != ' ' && p.pdb.atom.alt_loc != GDefaults.cPdbAltLocSelect) break;
                // left-justify 2-letter chainId
                if (p.pdb.atom.residue.chain_id[0]==' ') memmove(p.pdb.atom.residue.chain_id,p.pdb.atom.residue.chain_id+1,2);

                if (iCurrentModel) {
                    if (!GDefaults.iPdbReadModel) GDefaults.iPdbReadModel = iCurrentModel;
                    if (GDefaults.iPdbReadModel > 0 && GDefaults.iPdbReadModel != iCurrentModel) break;
                    if (GDefaults.iPdbReadModel < 0 && strlen(p.pdb.atom.residue.chain_id)<2) {
                        int i = iCurrentModel-1;
                        if (i < CHAINID_LIST_LEN) {
                            char c = (p.pdb.atom.residue.chain_id[0] == 0) ? '_':p.pdb.atom.residue.chain_id[0];
                            p.pdb.atom.residue.chain_id[0] = GsChainIdList[i];
                            p.pdb.atom.residue.chain_id[1] = c;
                            p.pdb.atom.residue.chain_id[2] = 0;
                        } else VPFATAL("ChainID overflow for iPDB_Read_Model < 0:"
                                       " Unable to relabel MODEL=%d ChainID='%s'\n",iCurrentModel, p.pdb.atom.residue.chain_id);
                    }
                }
                if (p.pdb.atom.leap_expanded) {
                    iAtomSerialMax = 99999;
                    iResIdMax = 9999;
                }
                if (p.pdb.atom.serial_num == 0 && iSerialNum == iAtomSerialMax)
                    iAtomSerialOffset += iAtomSerialMax+1; // atomSerial overflow unwrapping
                iSerialNum = p.pdb.atom.serial_num;
                p.pdb.atom.serial_num += iAtomSerialOffset;
                if ( p.pdb.atom.serial_num > iSerialNumMax )
                    iSerialNumMax = p.pdb.atom.serial_num;

                VPTRACE("Read PDB_ATOM or PDB_HETATM record.\n" );
                VPTRACE("bNewChain = %d; Chain = %.2s; iPdbSequence = %d; "
                          "iSerialNum = %d\n", bNewChain, p.pdb.atom.residue.chain_id,
                          iPdbSequence, p.pdb.atom.serial_num );
                /*
                 *  allow for right-shifted resnames XXX right justified is standard
                 */
                char *cPResName = p.pdb.atom.residue.name;
                while (*cPResName == ' ') cPResName++;

                // Convert 3-letter HetID to global CompID if defined
                char *cPCompID = zcPPdbMapName( SdResidueNameMap, COMPID_HETID, cPResName, NULL );
                if (cPCompID) {
                    VP2("Mapped hetID %s to CompId %s\n", cPResName, cPCompID);
                    cPResName = cPCompID;
                }

                iTerm = NOEND;
                bNewChain = bNewChain || strcmp(sCurrChain,p.pdb.atom.residue.chain_id);
                if ( bNewChain ) {
                    VP2(" (starting new molecule for chain \"%.2s\")\n", p.pdb.atom.residue.chain_id );
                    iTerm = FIRSTEND;
                    iLast = iVarArrayElementCount( prPRead->vaResidues );
                    if (iLast > 0) PVAI( (prPRead->vaResidues), RESIDUENAMEt,iLast-1)->iTerminator = LASTEND;
                    strcpy(sCurrChain,p.pdb.atom.residue.chain_id);
                    iPdbResSeqOffset = 0;
                }
                bNewRes = (bNewChain || p.pdb.atom.residue.seq_num != iPdbSequence ||
                            p.pdb.atom.residue.insert_code != cInsertionCode ||
                            bLastReadPdbRecordWasTer );
                if (!bNewRes && strcmp(rnName.sName, cPResName) ) {
                    /* First detection of a residue with the same sequence
                     * number and insertion code but a different name.
                     */
                    VPWARN("Name change in pdb file residue %.2s %d%c;\n"
                        "this residue is split into %s and %s.\n",
                        sCurrChain, iPdbSequence, cInsertionCode, rnName.sName, cPResName);
                    bNewRes = true;
                    iMultipleResName++;
                }
                if (bNewRes) {
                    VPTRACE("Detected a new residue.\n" );
                    if (p.pdb.atom.residue.seq_num == 0 && iPdbSequence == iResIdMax)
                         iPdbResSeqOffset += iResIdMax + 1;
                    rnName.iPdbSequence = p.pdb.atom.residue.seq_num + iPdbResSeqOffset; // ResSeq overflow unwrapping
                    rnName.cICode = p.pdb.atom.residue.insert_code;
                    rnName.iTerminator = iTerm;
                    strcpy( rnName.sChainId, p.pdb.atom.residue.chain_id);
                    strcpy( rnName.sName, cPResName );
                    rnName.iFirstAtom = iVarArrayElementCount(prPRead->vaAtomRecs); // zero based array

                    anAtom.iResNameIndex = iVarArrayElementCount( prPRead->vaResidues );
                    VarArrayAdd( prPRead->vaResidues, (GENP)&rnName );
                    bLastReadPdbRecordWasTer = false;

                    MESSAGE("Reading residue: <%s>\n", rnName.sName );
                    iPdbSequence = p.pdb.atom.residue.seq_num;
                    cInsertionCode = p.pdb.atom.residue.insert_code;

                }
                bNewChain = false;

                // Un-wrap old style names
                if (isdigit(p.pdb.atom.name[0])) {
                    strcpy(anAtom.sName, p.pdb.atom.name+1);
                    anAtom.sName[3]=p.pdb.atom.name[0];
                    anAtom.sName[4]=0;
                } else if (p.pdb.atom.name[0]== ' ')
                    strcpy(anAtom.sName, p.pdb.atom.name+1);
                else
                    strcpy(anAtom.sName, p.pdb.atom.name);
                if (p.pdb.atom.element[1]!=0)
                    anAtom.iElement = iPdbElementNumber(p.pdb.atom.element);
                else {
                    int elem = iElementNumberFromName(anAtom.sName);
                    anAtom.iElement = (elem == NOELEMENT) ? 0 : elem;
                }
                anAtom.iAtomSerial = p.pdb.atom.serial_num;
                anAtom.x = p.pdb.atom.x;
                anAtom.y = p.pdb.atom.y;
                anAtom.z = p.pdb.atom.z;
                anAtom.b = p.pdb.atom.temp_factor;
                anAtom.q = p.pdb.atom.occupancy;
                VarArrayAdd( prPRead->vaAtomRecs, (GENP)&anAtom );

                break;

            case PDB_TER:
                VPTRACE("Read PDB_TER record.\n" );
                bLastReadPdbRecordWasTer = true;
                        /* If you read a TER card then make the */
                        /* last RESIDUE read a terminating RESIDUE */
                iLast = iVarArrayElementCount( prPRead->vaResidues );
                if (iLast > 0) PVAI( (prPRead->vaResidues), RESIDUENAMEt,iLast-1)->iTerminator = LASTEND;
                bNewChain = true;
                break;

            case PDB_CRYST1:
                UnitSetBox(prPRead->uUnit,p.pdb.cryst1.a, p.pdb.cryst1.b, p.pdb.cryst1.c);
                UnitSetFlags(prPRead->uUnit, UNITBOXCRYST1);
                prPRead->uUnit->dAlpha = p.pdb.cryst1.alpha * DEGTORAD;
                prPRead->uUnit->dBeta = p.pdb.cryst1.beta * DEGTORAD;
                prPRead->uUnit->dGamma = p.pdb.cryst1.gamma * DEGTORAD;
                sprintf(sUnitDescription(prPRead->uUnit),"SG: %s;",p.pdb.cryst1.space_grp);
                // In order to preserve old behavior, we save the dimensions but do not set UNITUSEBOUNDINGBOX
                // We set UNITBOXCRYST1 to indicate the dimensions come from CRYST1, but these will be
                // ignored unless activated by solvateCell, or setCell
                VP1("Box dimensions set from CRYST1; use solvateCell or setCell to use as AMBER BOX");
                if (!prPRead->bSymmOps) break;

                SPACEGROUPt sg;
                if (parse_spacegroup_file(-1,p.pdb.cryst1.space_grp, &sg)) {
                    VPWARN("Failed to find spacegroup info\n");
                    break;
                }
                VP0("Parsed spacegroup info for \"%s\"\n",p.pdb.cryst1.space_grp);
                VP0("Number of symmetry ops = %d\n",sg.n_symops);
                STRING sDesc;
                sprintf(sDesc," PG: %s;",sg.pgrp);
                strcat(sUnitDescription(prPRead->uUnit),sDesc);
                VarArraySetSize( prPRead->vaMatrices, sg.n_symops );
                MATRIX  M, Mi, mFrac, mTmp;
                PDBMATRIXt  *maPSymops = PVAI(prPRead->vaMatrices,PDBMATRIXt,0);
                BuildFractionalTransforms( prPRead->uUnit, M, Mi );
                for (int i = 0; i < sg.n_symops; i++ ) {
                    /* --- build fractional symop as 4x4 combined ---
                     * NOTE: LEAP uses column-major for math ops (OpenGL style)
                     * PDB uses row-major math notation (standard in structural biology)
                     * rotation in upper-left 3x3, translation in column 3
                     * Last row is 0,0,0,1 */
                    for (int r = 0; r < 3; r++ )
                        for (int c = 0; c < 3; c++ )
                            mFrac[c][r] = (double)sg.symops[i].rot[r][c];  /* col-major */
                    mFrac[3][0] = (double)sg.symops[i].trans[0] / 12.0;
                    mFrac[3][1] = (double)sg.symops[i].trans[1] / 12.0;
                    mFrac[3][2] = (double)sg.symops[i].trans[2] / 12.0;
                    mFrac[0][3] = mFrac[1][3] = mFrac[2][3] = 0.0;
                    mFrac[3][3] = 1.0;
                    if (iVerbosity()>3) {
                        VP0("Fractional symmetry operation # %d\n",i+1);
                        PrintMatrix(mFrac);
                    }
                    /* Convert fractional symmop transform to cartesian matrix */
                    /* Mcart = M * Mfrac * Mi  where M,Mi are the frac<->cart conversions */
                    MatrixMultiply( mTmp, M, mFrac );
                    MatrixMultiply( maPSymops[i].mTransform, mTmp, Mi);
                    maPSymops[i].bUsed = (i != 0);
                }
                break;

            case PDB_REMARK:
                // Currently only REMARK 350 is parsed for BIOMT
                if ( p.pdb.remark.num != 350) break;
                //if (prPRead->bBIOMT || p.pdb.remark.num != 350) break;
                if (!strncmp(p.pdb.remark.text,"BIOMOLECULE:",12)) {
                    iCurrentBioMT = atoi(p.pdb.remark.text+12);
                    VP0("Found Biomolecule definition # %d.\n",iCurrentBioMT);
                    if (iCurrentBioMT != 1) {
                         VPWARN("ReadBioMT currently only works correctly "
                                "with a single biomolecule definition\n");
                    }
                    break;
                }
                if (strncmp(p.pdb.remark.text,"  BIOMT",6)) break;
                if (iCurrentBioMT != GDefaults.iPdbReadBioMT) break;
/*
rrrrrr iii sss...  columns 12-70 = 59 chars                 -------->|
REMARK nnn text...
REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B, C, D, E, F, G, H, I, J,
REMARK 350                    AND CHAINS: K, L, M, N
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350   BIOMT1   2  0.309017 -0.809017  0.500000      542.20813
REMARK 350   BIOMT2   2  0.809017  0.500000  0.309017     -335.10305
REMARK 350   BIOMT3   2 -0.500000  0.309017  0.809017      207.10519
REMARK 350   BIOMT1   3 -0.809017 -0.500000  0.309017     1084.41630
...
*/
                double m1, m2, m3, v;
                int n = sscanf(p.pdb.remark.text,
                       "  BIOMT%1d %3d %lf %lf %lf %lf",
                       &iRow, &iSerial, &m1, &m2, &m3, &v);
                if (iRow==1) VP2("Read PDB_REMARK 350 BIOMT1 record %d\n", iSerial );
                if(n<6 || iRow<1 || iRow>3 || iSerial<=0) break; //error
                p.pdb.mtrix.serial_num = iSerial;
                p.pdb.mtrix.row_num = iRow;
                p.pdb.mtrix.m1 = m1;
                p.pdb.mtrix.m2 = m2;
                p.pdb.mtrix.m3 = m3;
                p.pdb.mtrix.v = v;
                // First unit is identity, does not need replication
                p.pdb.mtrix.given = (iSerial == 1);
                // Now drop through to PDB_MTRIX processing of our BIOMT copied matix
                /* fall through */

            case PDB_MTRIX:
                VPTRACE("Read PDB_MTRIX record.\n" );
                iStart = iVarArrayElementCount(prPRead->vaMatrices);
                iSerial = p.pdb.mtrix.serial_num;
                if ( iSerial>iStart ) {
                    VarArraySetSize( (prPRead->vaMatrices), iSerial );
                    for (int i=iStart; i<iSerial; i++ ) {
                        PVAI(prPRead->vaMatrices,PDBMATRIXt,i)->bUsed = false;
                        MatrixDiagonal(
                            PVAI(prPRead->vaMatrices,PDBMATRIXt,i)->mTransform,
                            0.0, 0.0, 0.0 );
                    }
                }
                PVAI(prPRead->vaMatrices,PDBMATRIXt,iSerial-1)->bUsed =
                    (p.pdb.mtrix.given != 1);
                iRow = p.pdb.mtrix.row_num-1;
                mPMatrix = (MATRIX*)
                    PVAI(prPRead->vaMatrices,PDBMATRIXt,iSerial-1)->mTransform;
                (*mPMatrix)[0][iRow] = p.pdb.mtrix.m1;
                (*mPMatrix)[1][iRow] = p.pdb.mtrix.m2;
                (*mPMatrix)[2][iRow] = p.pdb.mtrix.m3;
                (*mPMatrix)[3][iRow] = p.pdb.mtrix.v;
                break;

            case PDB_MODEL:
                iCurrentModel = p.pdb.model.num;
                break;

            case PDB_LINK:
                if (GDefaults.bPdbUseLinkRecords) {
                    for (int r=0;r<2;r++) {
                        if (p.pdb.link.residues[r].chain_id[0]==' ')
                            memmove(p.pdb.link.residues[r].chain_id,p.pdb.link.residues[r].chain_id+1,2);
                    }
                    VarArrayAdd( prPRead->vaLinkRecs, (GENP)&p.pdb.link );
                }
                break;

            case PDB_SSBOND:
                if (GDefaults.bPdbUseLinkRecords) {
                    strcpy(pdbLink.name[0],"SG");
                    strcpy(pdbLink.name[1],"SG");
                    pdbLink.alt_loc[0] = ' ';
                    pdbLink.alt_loc[1] = ' ';
                    pdbLink.residues[0] = p.pdb.link.residues[0];
                    pdbLink.residues[1] = p.pdb.link.residues[1];
                    strcpy(pdbLink.symop[0], p.pdb.link.symop[0]);
                    strcpy(pdbLink.symop[1], p.pdb.link.symop[1]);
                    pdbLink.distance = p.pdb.link.distance;
                    VarArrayAdd( prPRead->vaLinkRecs, (GENP)&pdbLink );
                }
                break;

            default:
                break;
        }
    } while ( !feof(prPRead->fPdbFile) );

                /* Make the last residue a LASTEND */

    if ( (iLast = iVarArrayElementCount( prPRead->vaResidues )) ) {
        iLast--;        /* could be 0th element */
        PVAI( (prPRead->vaResidues), RESIDUENAMEt,iLast)->iTerminator = LASTEND;
        prPRead->iMaxSerialNum = iSerialNumMax+1;
    }

    if ( iMultipleResName ) {
        // another place conflation of PDB ResId and residue Sequence #
        VPNOTE("%d residues had naming warnings.\n"
            "Thus, there are split residues;\n"
            "residue sequence numbers will not correspond to those in the pdb.\n",
            iMultipleResName );
    }

    VPTRACEEXIT(__func__);
}

extern OBJEKT oCmd_loadAmberParams( int iArgCount, ASSOC aaArgs[] );
extern OBJEKT oCmd_loadAmberPrep( int iArgCount, ASSOC aaArgs[] );
extern OBJEKT oCmd_loadMol2( int iArgCount, ASSOC aaArgs[] );
extern OBJEKT oCmd_loadOff( int iArgCount, ASSOC aaArgs[] );

static bool
zbFileReadable(char *sFilename)
{
    FILE *fp = FOPENNOCOMPLAIN(sFilename, "r");
    if (fp) { fclose(fp); return true; }
    return false;
}

static void
zDetectResidueType(UNIT uTemplate) {
    RESIDUE rRes = (RESIDUE)oContainerFirstObject(uTemplate);
    if (cResidueType(rRes) != RESTYPEUNDEFINED) return;
    ATOM aHead = aUnitHead(uTemplate);
    ATOM aTail = aUnitTail(uTemplate);
    if (!aHead && !aTail) return;
    char *cPHead = aHead ? sContainerName(aHead) : NULL;
    char *cPTail = aTail ? sContainerName(aTail) : NULL;
    char cResType = RESTYPEUNDEFINED;
    if ( (!cPHead || !strcmp(cPHead,"N")) && (!cPTail || !strcmp(cPTail,"C"))
            && cContainerFindName((CONTAINER)rRes,ATOMid,"CA")
            && cContainerFindName((CONTAINER)rRes,ATOMid,"O")) {
        cResType = RESTYPEPROTEIN;
    } else if ( (!cPHead || !strcmp(cPHead,"P")) && (!cPTail || !strcmp(cPTail,"O3'"))
            && cContainerFindName((CONTAINER)rRes,ATOMid,"O5'")
            && cContainerFindName((CONTAINER)rRes,ATOMid,"C3'")) {
        cResType = RESTYPENUCLEIC;
    } else if ( (!cPHead || !strcmp(cPHead,"C1"))
            && (!cPTail || cPTail[0]=='O' || !strcmp(cPTail,"C1"))
            && cContainerFindName((CONTAINER)rRes,ATOMid,"C2")
            && cContainerFindName((CONTAINER)rRes,ATOMid,"C3")
            && cContainerFindName((CONTAINER)rRes,ATOMid,"C4")) {
        cResType = RESTYPESACCHARIDE;
    }
    VP0("ResidueType for Template RESIDUE %s set to %s\n",
           sContainerName(uTemplate),sResidueTypeNameFromChar(cResType));
    ResidueSetType(rRes,cResType);
}

// Attempt to load a residue/ligand parameter definition.
// Note that we cannot load a leaprc/command file, because the parser
// state is waiting for use to return and is not re-entrant.
static UNIT
zLoadUnit(char *name) {
    STRING sFilename;
#define FORMAT_MOL2 0
#define FORMAT_PREPC 1
#define FORMAT_PREPI 2
#define FORMAT_LIB 3
#define NFORMATS 4
    char *format_ext[NFORMATS] = {"mol2","prepc","prepi","lib"};
    int i;
    if (!GDefaults.bPdbAutoLoadRes) {
       VP2("Not searching for topology (PDB_Auto_Load=off)\n");
       return NULL;
    }
    for (i=0;i<NFORMATS;i++) {
        sprintf(sFilename,"%s.%s",name,format_ext[i]);
        VP2("Searching for residue parameter file: %s\n", sFilename);
        if (zbFileReadable(sFilename)) break;
        sprintf(sFilename,"%c/%s.%s",cLower(name[0]),name,format_ext[i]);
        VP2("Searching for residue parameter file: %s\n", sFilename);
        if (zbFileReadable(sFilename)) break;
    }
    if (i==NFORMATS) {
        VP2(" ... not found.\n", sFilename);
        return NULL;
    }

    ASSOC aAssoc = (ASSOC)oCreate(ASSOCid);
    AssocSetName( aAssoc, "" );
    OBJEKT oFilename = oCreate(OSTRINGid);
    OStringDefine( (OSTRING) oFilename, sFilename );
    AssocSetObject( aAssoc, oFilename );
    DEREF( oFilename );	/* keeps count = 1 */
    UNIT uTemplate;
    RESIDUE rRes;

    // loadOff and loadAmberPrep define parser variables for all UNITs read in,
    // but we must look up uTemplate for these.
    // For Mol2, we already have uTemplate and must define the matching variable.

    // HEAD, TAIL, ResidueType defined in the library
    if (i==FORMAT_LIB) {
        oCmd_loadOff( 1, &aAssoc );
        uTemplate = (UNIT)oVariable(name);

    // PREPC and PREPI automatically get HEAD = first main atom, TAIL = last main atom
    // and these can be the same atom (happens some terminal residues)
    } else if (i==FORMAT_PREPC || i==FORMAT_PREPI ) {
        oCmd_loadAmberPrep(1, &aAssoc );
        uTemplate = (UNIT)oVariable(name);

    } else { // FORMAT_MOL2
        // Mol2 has no default head/tail; normally used for ligands.
        uTemplate = (UNIT)oCmd_loadMol2(1, &aAssoc );
        if (uTemplate) {
            VariableSet( name, (OBJEKT)uTemplate ); /* adds 1 REF */
            DEREF(uTemplate);
        }
    }

    if (!(uTemplate &&
            iObjectType(uTemplate) == UNITid &&
            iContainerNumberOfChildren(uTemplate) == 1 &&
            (rRes = (RESIDUE)oContainerFirstObject(uTemplate)) &&
            iObjectType(rRes) == RESIDUEid )) {
        VPFATAL("Loaded object is not a Template Residue\n");
        return NULL;
    }

    ATOM aAtom;
    int nH=0;
    LOOPOVERALL(rRes,ATOMS,aAtom,lAtoms)
        if (iAtomElement(aAtom) == HYDROGEN) nH++;
    ContainerSetTempInt(uTemplate,nH);

    if (i==FORMAT_PREPC || i==FORMAT_PREPI ) zDetectResidueType(uTemplate);
    else if (i==FORMAT_MOL2) ResidueSetType(rRes,RESTYPELIGAND);

    sprintf(sFilename,"%s.frcmod",name);
    VP2("Searching for FRCMOD file: %s\n", sFilename);
    bool bFound = zbFileReadable(sFilename);
    if (!bFound ) {
        sprintf(sFilename,"%c/%s.frcmod",cLower(name[0]),name);
        bFound = zbFileReadable(sFilename);
    }
    if (bFound) {
        OStringDefine( (OSTRING) oFilename, sFilename );
        oCmd_loadAmberParams( 1, &aAssoc );
        VP2("Loading FRCMOD file: %s\n", GsBasicsFullName);
    } else VP2(" ... not found.\n", sFilename);
    Destroy((OBJEKT*)&aAssoc);
    return uTemplate;
}

// Candidate matches.
// Standard mechanism = only match by name, nothing else matters
// But if we use "ResMap { [01] A B }" converts to "UNIT=A, RES=B, HEAD/TAIL definitions"
// Then we map resName = B AND HEAD/TAIL = T,F or F,T and this should be only one match
// But, in the case of not FIRST or LAST, it can mean both HEAD and TAIL (residue) or neither (ligand)
// These can be differentiated by ResidueType, except that property is not consistently set!
// Generally, UNIT head tail are both set, even in non-polymer.
// polymer residue middle: will match name and head, tail
// non-polymer molecule: will match name and generally match HEAD+TAIL and get linked even though it should not
//
// Here both map to LYS, HEAD/TAIL decides:
// UNIT NLYS RESIDUE LYS
// UNIT LYS RESIDUE LYS
//
// If we have ResMap { A B } in existing system.
// and both residue A and B already exist:
// All A get converted to B
//
// With auto-match protocol, ResMap gives a duplicate lookup entry key:
//  key A, RESIDUE B  <- renamed, B residue keyed by A
//  key A, RESIDUE A  <- this original A must be hidden for standard behavior to work
//  key B, RESIDUE B
//
// ResMap does not modify residue, just add lookup key by renamed value
// If we match, and key != RESIDUE name, this gets priority over head/tail match (mapping forced by ResMap)
//
// ResMap { 0 LYS NLYS }
// UNIT NLYS RESIDUE NLYS index=LYS   NLYS->NLYS  LYS=>NLYS if head/tail match
//
// or
//
// #no ResMap
// UNIT NLYS RESIDUE LYS index=NLYS+LYS  NLYS->LYS,  LYS->LYS
//
// if both, we do not double index, we note that NLYS->LYS is already in the system and skip that ResMap
// ResMap { 0 LYS NLYS }
// UNIT NLYS RESIDUE LYS index=NLYS+LYS -- NLYS->LYS as it is now

#define MAXATOMS       512   // max atoms in a single residue (max in PDB = 439)
#define MAXCANDIDATES   40   // sanity cap
#define MAX_UNMATCHED_CONNECT 2  // spurious contact limit per residue
#define MAX_PATCH_ADD_ATOMS   5  // max atom names for _add_<name>,<name>... patch

// -- Scoring (least tolerable -> most tolerable) ------------------------------
#define MAXCONNECTPAIRS 32
typedef struct {
    bool bAliasMatch;                // Flag: variable name not UNIT name -> forced mapping
    int mismatched_head_restype;
    int extra_connect;
    int missing_head_tail;
    int extra_head_tail;
    int missing_atoms;
    int missing_connect;
    int extra_h_atoms;   // patch logic checks == 1 for deprotonation (only single deprotonation supported)
                         // rank scoring also requires extra_h_atoms == 1 *unless* match_exact flag is set
    int extra_nonh_atoms;   //
    int pdb_seq;
} MatchScore;

char sMatchResNames[MAXCANDIDATES][64];

typedef struct MatchCandidate_ {
    UNIT        uTemplate;
    const Pair *pairPMatched[MAXCONNECT];   // detected bonds matching CONNECT
    const Pair *pairPUnmatched[MAXCONNECTPAIRS]; // detected bonds not matching CONNECT
    bool        atomMatched[MAXATOMS];      // true if this PDB atom matched the template
    bool        bHeadIsCrossLink;           // Flag: HEAD bond to non-TAIL
    bool        bTailIsCrossLink;           // Flag: TAIL bonds to non-HEAD
    bool        bHasPendingForwardLinks;    // Flag: CONNECT links to forward atoms
                                            // (CONNECT status of forward atom is unknown)
    bool        bMatchedHydrogens;          // flag to keep track of whether PDB residue had hydrogens
    MatchScore  score;
    char        sUnmatchedNames[80];        // List of PDB names not matched
    char        sExtraNonHNames[80];        // List of Template names not matched, excluding hydrogen, EP
    char        sExtraHNames[80];           // List of Template names not matched, only hydrogen, EP
} MatchCandidate;

// -- Comparator --------------------------------------------------------------

static int
ziCompareCandidates(const MatchCandidate *A, const MatchCandidate *B)
{
    const MatchScore *a = &A->score;
    const MatchScore *b = &B->score;
    #define CMP(field) if (a->field < b->field) return -1; if (a->field > b->field) return 1;
    CMP(bAliasMatch)
    CMP(mismatched_head_restype)
    CMP(extra_connect)
    CMP(missing_head_tail)
    if (GDefaults.bPdbExactMatch) {
        CMP(missing_atoms)
        CMP(extra_nonh_atoms)
        CMP(extra_h_atoms)
        CMP(extra_head_tail)
        CMP(missing_connect)
    } else {
        CMP(extra_head_tail)
        CMP(missing_atoms)
        CMP(missing_connect)
        CMP(extra_nonh_atoms)
        if (A->bMatchedHydrogens && a->extra_h_atoms <= 2 && b->extra_h_atoms <= 2) { CMP(extra_h_atoms) }
    }
    CMP(pdb_seq)
    return 0;
    #undef CMP
}

static void
zAppendStringList(char *sString, size_t iLen, const char *sAppend) {
    if (strlen(sString) > iLen-4) return;
    if (strlen(sString)+strlen(sAppend) <= iLen-6) {
         if (sString[0]) strcat(sString, ",");
         strcat(sString,sAppend);
    } else strcat(sString, "...");
}

// -- Running-best ------------------------------------------------------------

static void
zLogCandidateLoss(const MatchCandidate *winner, const MatchCandidate *loser)
{
    if (iVerbosity() < 3) return;
    RESIDUE rW = (RESIDUE)oContainerFirstObject(winner->uTemplate);
    RESIDUE rL = (RESIDUE)oContainerFirstObject(loser->uTemplate);
    #define EXPLAIN(field,name,extra) \
        if (winner->score.field < loser->score.field) { \
            VP2("  CANDIDATE DROP: %s.%s loses to %s.%s on " name " (%d > %d)\n", \
                   sContainerName(loser->uTemplate), sContainerName(rL), \
                   sContainerName(winner->uTemplate), sContainerName(rW), \
                   loser->score.field, winner->score.field); \
            extra \
            return; \
        }
    EXPLAIN(bAliasMatch,"Variable alias, forced match by resName",)
    EXPLAIN(mismatched_head_restype,"mismatch HEAD ResidueType",)
    EXPLAIN(extra_connect,"extra CONNECT",)
    EXPLAIN(missing_head_tail,"missing HEAD/TAIL",)
    if (!GDefaults.bPdbExactMatch) EXPLAIN(extra_head_tail,"extra HEAD/TAIL",)
    EXPLAIN(missing_atoms,"missing ATOMs", if (loser->sUnmatchedNames[0])
            VP2("        missing: %s\n", loser->sUnmatchedNames););
    if (!GDefaults.bPdbExactMatch) EXPLAIN(missing_connect,"missing CONNECT",)
    EXPLAIN(extra_nonh_atoms,"extra non-H atoms", if (loser->sExtraNonHNames[0])
            VP2("        extra: %s\n", loser->sExtraNonHNames);)
    if (winner->bMatchedHydrogens && winner->score.extra_h_atoms <= 2
                                  && loser->score.extra_h_atoms <= 2) {
        EXPLAIN(extra_h_atoms,"extra H/EP atoms", if (loser->sExtraHNames[0])
            VP2("        extra: %s\n", loser->sExtraHNames);)
    }
    if (GDefaults.bPdbExactMatch) {
        EXPLAIN(extra_head_tail,"extra HEAD/TAIL",)
        EXPLAIN(missing_connect,"missing CONNECT",)
    }
    EXPLAIN(pdb_seq,"tie-breaker ranking (pdbseq)",)
    #undef EXPLAIN
    VP2("  CANDIDATE TIE: %s.%s with %s.%s (retains first encountered)\n",
                   sContainerName(loser->uTemplate), sContainerName(rL),
                   sContainerName(winner->uTemplate), sContainerName(rW));
}

// -- Helpers -----------------------------------------------------------------

static int
zCountTemplateConnects(ATOM *aPConnect)
{
    int i;
    for (i=2; i < MAXCONNECT; i++) { if (!aPConnect[i]) break; }
    return i-2;
}

static int qsort_strcmp(const void *a, const void *b)
    { return strcmp(*(const char *const *)a, *(const char *const *)b); }

static int
zBuildLinkPatchName(char *key_out, size_t key_max, bool bSort,
                    const char *res1, const char *atom1,
                    const char *res2, const char *atom2)
{
    char left[256], right[256];
    snprintf(left,  sizeof(left),  "%s@%s", res1, atom1);
    snprintf(right, sizeof(right), "%s@%s", res2, atom2);
    if (bSort && strcmp(left, right) > 0) {
        snprintf(key_out, key_max, "%s_link_%s", right, left); return 1;
    }
    snprintf(key_out, key_max, "%s_link_%s", left, right);
    return 0;
}

// -- Patch dispatch ----------------------------------------------------------

static bool
zProcessPatches(PDBREADt *prPPdb, STRING sPatchName[], int iNumPatchNames)
{
    STRING sFilename;
    int i;
    for (i = 0; i < iNumPatchNames; i++) {
        sprintf(sFilename, "%s.patch", sPatchName[i]);
        VP2("Search for patch file: %s\n", sFilename);
        if (zbFileReadable(sFilename)) break;
    }
    if (i == iNumPatchNames) { VP2(" ... not found\n"); return false; }
    VP2("Found patch file: %s\n", GsBasicsFullName);
    VP2("# Patch %s\n",   sPatchName[i]);
    VP2("RESIDUE = %d\n", prPPdb->iSubstRes1);
    VP2("source %s\n",    GsBasicsFullName);
    if (prPPdb->fpPatchFileOut) {
        fprintf(prPPdb->fpPatchFileOut, "# Patch %s\n",   sPatchName[i]);
        fprintf(prPPdb->fpPatchFileOut, "RESIDUE = %d\n", prPPdb->iSubstRes1);
        fprintf(prPPdb->fpPatchFileOut, "source %s\n",    GsBasicsFullName);
    }
    return true;
}

static bool
zProcessPatches2(PDBREADt *prPPdb,
                 STRING sPatchName[], bool bPatchReversed[], int iNumPatchNames)
{
    STRING sFilename;
    int i;
    for (i = 0; i < iNumPatchNames; i++) {
        sprintf(sFilename, "%.1024s.patch", sPatchName[i]);
        VP2("Search for patch file: %s\n", sFilename);
        if (zbFileReadable(sFilename)) break;
    }
    if (i == iNumPatchNames) { VP2(" ... not found\n"); return false; }
    VP2("Found patch file: %s\n", GsBasicsFullName);
    VP2("# Patch %s\n",    sPatchName[i]);
    VP2("RESIDUE1 = %d\n", bPatchReversed[i] ? prPPdb->iSubstRes2 : prPPdb->iSubstRes1);
    VP2("ATOM1 =    %s\n", bPatchReversed[i] ? prPPdb->sSubstAtom2 : prPPdb->sSubstAtom1);
    VP2("RESIDUE2 = %d\n", bPatchReversed[i] ? prPPdb->iSubstRes1 : prPPdb->iSubstRes2);
    VP2("ATOM2 =    %s\n", bPatchReversed[i] ? prPPdb->sSubstAtom1 : prPPdb->sSubstAtom2);
    VP2("source %s\n",     GsBasicsFullName);
    if (prPPdb->fpPatchFileOut) {
        fprintf(prPPdb->fpPatchFileOut, "# Patch %s\n", sPatchName[i]);
        if (bPatchReversed[i]) {
            fprintf(prPPdb->fpPatchFileOut, "RESIDUE1 = %d\n", prPPdb->iSubstRes2);
            fprintf(prPPdb->fpPatchFileOut, "ATOM1 =    %s\n", prPPdb->sSubstAtom2);
            fprintf(prPPdb->fpPatchFileOut, "RESIDUE2 = %d\n", prPPdb->iSubstRes1);
            fprintf(prPPdb->fpPatchFileOut, "ATOM2 =    %s\n", prPPdb->sSubstAtom1);
        } else {
            fprintf(prPPdb->fpPatchFileOut, "RESIDUE1 = %d\n", prPPdb->iSubstRes1);
            fprintf(prPPdb->fpPatchFileOut, "ATOM1 =    %s\n", prPPdb->sSubstAtom1);
            fprintf(prPPdb->fpPatchFileOut, "RESIDUE2 = %d\n", prPPdb->iSubstRes2);
            fprintf(prPPdb->fpPatchFileOut, "ATOM2 =    %s\n", prPPdb->sSubstAtom2);
        }
        fprintf(prPPdb->fpPatchFileOut, "source %s\n", GsBasicsFullName);
    }
    return true;
}

// -- Bond emission + link patch search ---------------------------------------

static void
zMakeBond(PDBREADt *prPPdb, const Pair *p, bool bFromIsConnect,
          const char *cPResName, const char *cPResType, int iResGlobal)
{
    RESIDUENAMEt *rnPResidues  = PVAI(prPPdb->vaResidues, RESIDUENAMEt, 0);
    RESIDUENAMEt *rnTo         = &rnPResidues[p->to_group];
    ATOMNAMEt    *anFrom       = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, p->from_member);
    ATOMNAMEt    *anTo         = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, p->to_member);
    int           iNumPatchNames = 0;

    bool bToIsConnect = false;
    if (rnTo->rResidue) {
        ATOM *aPToConnect = (ATOM*)rnTo->rResidue->aaConnect;
        for (int jc = 2; jc < MAXCONNECT && aPToConnect[jc]; jc++) {
            if (!strcmp(anTo->sName, sContainerName(aPToConnect[jc])))
                { bToIsConnect = true; break; }
        }
        if (!bToIsConnect && aPToConnect[0] && !strcmp(anTo->sName, sContainerName(aPToConnect[0]))) bToIsConnect = true;
        if (!bToIsConnect && aPToConnect[1] && !strcmp(anTo->sName, sContainerName(aPToConnect[1]))) bToIsConnect = true;
    }

    ATOM    aFrom = (ATOM)cContainerFindName((CONTAINER)prPPdb->rRes, ATOMid, anFrom->sName);
    ATOM    aTo   = (ATOM)cContainerFindName((CONTAINER)rnTo->rResidue, ATOMid, anTo->sName);
    RESIDUE rFrom = prPPdb->rRes;
    RESIDUE rTo   = rnTo->rResidue;

    int iNonConnectSides = !bFromIsConnect + !bToIsConnect;
    if (iNonConnectSides > GDefaults.iPdbAllowNonConnect){
        if (bToIsConnect)
            VPWARN("Filtered out bond from %s.%s:%d.%s to %s.%s:%d.%s\n"
                   "   from_connect = %s, to_connect = %s\n"
                   "   with pdb_allow_nonconnect = %d\n"
                   "   but earlier residue (from) match was based on this pending bond.\n",
                   sContainerName(rTo),   sResidueChainId(rTo),   iResiduePdbSequence(rTo),   sContainerName(aTo),
                   sContainerName(rFrom), sResidueChainId(rFrom), iResiduePdbSequence(rFrom), sContainerName(aFrom),
                   bFromIsConnect?"true":"false", bToIsConnect?"true":"false",
                   GDefaults.iPdbAllowNonConnect);
        return;
    }

    if (aFrom && aTo) {
        VP0("%s bond from %s.%s:%d.%s to %s.%s:%d.%s\n",
            GDefaults.bPdbAutoLink ? "Created" : "Detected",
            sContainerName(rFrom), sResidueChainId(rFrom), iResiduePdbSequence(rFrom), sContainerName(aFrom),
            sContainerName(rTo),   sResidueChainId(rTo),   iResiduePdbSequence(rTo),   sContainerName(aTo));
    } else {
        VP0("Warning: could not resolve atoms for bond %d.%s -> %d.%s\n",
            p->from_group, anFrom->sName, p->to_group, anTo->sName);
    }

    /* Both connect: patch optional -- autolink makes the bond if patch didn't.
     * Any non-connect: patch mandatory -- patch is responsible for bonding. */
    bool bPatchMandatory = !(bFromIsConnect && bToIsConnect);

    STRING sPatchName[4];
    bool   bPatchReversed[4];
    char   cResType2  = cResidueType(rnTo->rResidue);
    char  *cPRes2Type = strchr(RESTYPECLASSPOLYMER, cResType2)
                        ? sResidueTypeNameFromChar(cResType2) : NULL;

    prPPdb->iSubstRes1 = iResGlobal;
    strncpy(prPPdb->sSubstAtom1, anFrom->sName, sizeof(prPPdb->sSubstAtom1) - 1);
    prPPdb->iSubstRes2 = iContainerSequence(rnTo->rResidue);
    strncpy(prPPdb->sSubstAtom2, anTo->sName,   sizeof(prPPdb->sSubstAtom2) - 1);

    /* name/name sorted -- most specific */
    bPatchReversed[iNumPatchNames] = zBuildLinkPatchName(sPatchName[iNumPatchNames],
                            sizeof(STRING), true, cPResName, anFrom->sName, rnTo->sName, anTo->sName);
    iNumPatchNames++;
    if (cPResType) {
        bPatchReversed[iNumPatchNames] = 0;
        zBuildLinkPatchName(sPatchName[iNumPatchNames], sizeof(STRING), false,
                            cPResType, anFrom->sName, rnTo->sName, anTo->sName);
        iNumPatchNames++;
    }
    if (cPRes2Type) {
        bPatchReversed[iNumPatchNames] = 1;
        zBuildLinkPatchName(sPatchName[iNumPatchNames], sizeof(STRING), false,
                            cPRes2Type, anTo->sName, cPResName, anFrom->sName);
        iNumPatchNames++;
    }
    if (cPResType && cPRes2Type) {
        bPatchReversed[iNumPatchNames] = zBuildLinkPatchName(sPatchName[iNumPatchNames],
                            sizeof(STRING), true, cPResType, anFrom->sName, cPRes2Type, anTo->sName);
        iNumPatchNames++;
    }

    bool bPatchFound = zProcessPatches2(prPPdb, sPatchName, bPatchReversed, iNumPatchNames);

    if (!bPatchMandatory) {
        /* Optional (connect->connect): autolink makes the bond if patch didn't */
        if (aFrom && aTo && GDefaults.bPdbAutoLink && !bAtomBondedTo(aFrom, aTo))
            AtomBondTo(aFrom, aTo);
    } else if (!bPatchFound) {
        /* Mandatory (non-connect) and no patch: error, do not bond */
        VPERROR("Mandatory patch file was not found for non-CONNECT bond formation"
                " from %s.%s:%d.%s to %s.%s:%d.%s\n",
                sContainerName(rFrom), sResidueChainId(rFrom), iResiduePdbSequence(rFrom), sContainerName(aFrom),
                sContainerName(rTo),   sResidueChainId(rTo),   iResiduePdbSequence(rTo),   sContainerName(aTo));
    }
}

// -- Post-match modification / patch generation ------------------------------

static void
zProcessModifications(PDBREADt *prPPdb, MatchCandidate *match,
                      int iFirstAtom, int iLastAtom)
{
    if (!match->uTemplate) return;

    RESIDUE rResidue   = prPPdb->rRes;
    char   *cPResName  = sContainerName(rResidue);
    char    cResType   = cResidueType(rResidue);
    char   *cPResType  = strchr(RESTYPECLASSPOLYMER, cResType)
                         ? sResidueTypeNameFromChar(cResType) : NULL;
    int     iResGlobal = iContainerSequence(rResidue);

    if (GDefaults.bPdbAutoLink) {
        if (match->pairPMatched[0] && match->bHeadIsCrossLink &&
                match->pairPMatched[0]->to_group < match->pairPMatched[0]->from_group)
            zMakeBond(prPPdb, match->pairPMatched[0], true, cPResName, cPResType, iResGlobal);
        if (match->pairPMatched[1] && match->bTailIsCrossLink &&
                match->pairPMatched[1]->to_group < match->pairPMatched[1]->from_group)
            zMakeBond(prPPdb, match->pairPMatched[1], true, cPResName, cPResType, iResGlobal);
        for (int i = 2; i < MAXCONNECT; i++) {
            if (match->pairPMatched[i] &&
                    match->pairPMatched[i]->to_group < match->pairPMatched[i]->from_group)
                zMakeBond(prPPdb, match->pairPMatched[i], true, cPResName, cPResType, iResGlobal);
        }
    }

    if (!GDefaults.bPdbAutoMatch) return;
    if (!(match->score.mismatched_head_restype ||
          match->score.extra_head_tail         ||
          match->score.missing_head_tail        ||
          match->score.extra_connect            ||
          match->score.missing_atoms            ||
          match->score.missing_connect          ||
          (match->score.extra_nonh_atoms==0 && match->score.extra_h_atoms==1)  // Only allow single proton for missing atom patch searching
        )) return;

    if (match->bHasPendingForwardLinks)
        VP0("PATCH MAY BE REQUIRED (unresolved forward links pending):\n");
    else
        VP0("PATCH REQUIRED:\n");
    if (match->uTemplate) VP0(" UNIT=%s, RESIDUE=%s\n", sContainerName(match->uTemplate), cPResName);
    else VP0(" RESIDUE=%s\n", cPResName);

    if (match->score.extra_connect)
        VPFATAL("Template residue with extra connects should never happen. A residue version\n"
                "without CONNECT atoms is expected to exist. Check your residue library.\n");

    if (match->score.mismatched_head_restype) {
        match->pairPUnmatched[match->score.missing_connect++] = match->pairPMatched[0];
        match->pairPMatched[0] = NULL;
    }

    bool bStructuralPatchEmitted = false;
    STRING sPatchName[10];

    if (match->score.missing_head_tail) {
        if (match->pairPMatched[0] && !aUnitHead(match->uTemplate)) {
            ATOMNAMEt *an = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt,
                                 match->pairPMatched[0]->from_member);
            prPPdb->iSubstRes1 = iResGlobal;
            sprintf(sPatchName[0], "%s@%s_head", cPResName, an->sName);
            if (cPResType) sprintf(sPatchName[1], "%s@%s_head", cPResType, an->sName);
            if (zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1)) bStructuralPatchEmitted = true;
        }
        if (match->pairPMatched[1] && !aUnitTail(match->uTemplate)) {
            ATOMNAMEt *an = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt,
                                 match->pairPMatched[1]->from_member);
            prPPdb->iSubstRes1 = iResGlobal;
            sprintf(sPatchName[0], "%s@%s_tail", cPResName, an->sName);
            if (cPResType) sprintf(sPatchName[1], "%s@%s_tail", cPResType, an->sName);
            if (zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1)) bStructuralPatchEmitted = true;
        }
    }

    if (match->score.extra_head_tail) {
        ATOM aHead = aUnitHead(match->uTemplate);
        ATOM aTail = aUnitTail(match->uTemplate);
        if (!match->pairPMatched[0] && aHead) {
            prPPdb->iSubstRes1 = iResGlobal;
            sprintf(sPatchName[0], "%s@%s_cap", cPResName, sContainerName(aHead));
            if (cPResType) sprintf(sPatchName[1], "%s@%s_cap", cPResType, sContainerName(aHead));
            if (zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1)) bStructuralPatchEmitted = true;
        }
        if (!match->pairPMatched[1] && aTail) {
            prPPdb->iSubstRes1 = iResGlobal;
            sprintf(sPatchName[0], "%s@%s_cap", cPResName, sContainerName(aTail));
            if (cPResType) sprintf(sPatchName[1], "%s@%s_cap", cPResType, sContainerName(aTail));
            if (zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1)) bStructuralPatchEmitted = true;
        }
    }

    if (!bStructuralPatchEmitted) {
        if (match->score.extra_nonh_atoms == 0 && match->score.extra_h_atoms == 1) {
            ATOM aExtraAtom = NULL;
            ATOM aCand;
            LOOPOVERALL(rResidue,ATOMS,aCand,lAtoms) {
                bool found = false;
                for (int i = iFirstAtom; i <= iLastAtom; i++) {
                    if (!strcmp(sContainerName(aCand),
                                PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, i)->sName))
                        { found = true; break; }
                }
                if (!found) { aExtraAtom = aCand; break; }
            }
            if (!aExtraAtom)
                VPFATAL("Programming error looking for extra template atom in %s, %s:%d\n",
                         __func__, __FILE__, __LINE__);
            else {
                sprintf(sPatchName[0], "%s_del_%s", cPResName, sContainerName(aExtraAtom));
                if (cPResType) sprintf(sPatchName[1], "%s_del_%s", cPResType, sContainerName(aExtraAtom));
                prPPdb->iSubstRes1 = iResGlobal;
                zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1);
            }
        }

        if (match->score.missing_atoms) {
            if (match->score.missing_atoms > MAX_PATCH_ADD_ATOMS) {
                VPWARN("Too many missing atoms (%d) for atom addition patch.\n", match->score.missing_atoms);
            } else {
                char *names[MAXATOMS];
                int   nNames = 0;
                for (int i = iFirstAtom, n = 0; i <= iLastAtom; i++, n++) {
                    if (!match->atomMatched[n])
                        names[nNames++] = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, i)->sName;
                }
                qsort(names, nNames, sizeof(char *), qsort_strcmp);
                sprintf(sPatchName[0], "%s_add_%s", cPResName, names[0]);
                if (cPResType) sprintf(sPatchName[1], "%s_add_%s", cPResType, names[0]);
                for (int i = 1; i < nNames; i++) {
                    strcat(sPatchName[0], ","); strcat(sPatchName[0], names[i]);
                    if (cPResType) { strcat(sPatchName[1], ","); strcat(sPatchName[1], names[i]); }
                }
                prPPdb->iSubstRes1 = iResGlobal;
                zProcessPatches(prPPdb, sPatchName, cPResType ? 2 : 1);
            }
        }
    }

    if (match->score.missing_connect) {
        for (int i = 0; i < match->score.missing_connect && i < MAXCONNECTPAIRS; i++) {
            if (!match->pairPUnmatched[i]) continue;
            if (match->pairPUnmatched[i]->from_member <
                    match->pairPUnmatched[i]->to_member) continue;
            zMakeBond(prPPdb, match->pairPUnmatched[i], false,
                      cPResName, cPResType, iResGlobal);
        }
    }
}

static void
zMatchResidueCandidate(PDBREADt *prPPdb, int iResIndex,
        int iFirstAtom, int iLastAtom,
        const Pair *pairPDetected[], int iNumDetected,     // bonding info
        char *key, UNIT uTemplate,                         // template info
        MatchCandidate *cnPCandidate)                      // result
{
    RESIDUENAMEt *rnPResidues  = PVAI(prPPdb->vaResidues, RESIDUENAMEt, 0);
    ATOMNAMEt *anPAtoms = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, 0);
    RESIDUE rTemplateRes = (RESIDUE)oContainerFirstObject(uTemplate);
    ATOM aHead = aUnitHead(uTemplate);
    ATOM aTail = aUnitTail(uTemplate);
    ATOM *aPTemplateConnect      = (ATOM *)rTemplateRes->aaConnect;
    int   numTemplateConnections = zCountTemplateConnects(aPTemplateConnect);

    if (iVerbosity() > 6) {
        VP2("key=%s, unitName=%s, resName=%s, typ=%c, iNumDetected=%d, "
            "head=%s, tail=%s, conn=[%s,%s,%s]\n",
            key, sContainerName(uTemplate),
            sContainerName(rTemplateRes), cResidueType(rTemplateRes), iNumDetected,
            aHead ? sContainerName(aHead) : "None",
            aTail ? sContainerName(aTail) : "None",
            aPTemplateConnect[2] ? sContainerName(aPTemplateConnect[2]) : "None",
            aPTemplateConnect[3] ? sContainerName(aPTemplateConnect[3]) : "None",
            aPTemplateConnect[4] ? sContainerName(aPTemplateConnect[4]) : "None");
    }

    memset(cnPCandidate, 0, sizeof(*cnPCandidate));
    cnPCandidate->uTemplate = uTemplate;
    int matched_conn = 0, unmatched_conn = 0;

    cnPCandidate->score.bAliasMatch = strcmp(key,sContainerName(uTemplate))
                             && strcmp(key,sContainerName(rTemplateRes));

    // -- CONNECT Atom matching ---------------------------------------------------
    for (int id = 0; id < iNumDetected; id++) {
        const Pair *p         = pairPDetected[id];
        const char *sFromAtom = anPAtoms[p->from_member].sName;
        bool isBackward    = (p->to_group <  iResIndex);
        bool isAdjacentBack= (p->to_group == iResIndex - 1);
        bool isAdjacentFwd = (p->to_group == iResIndex + 1);
        bool isForward     = (p->to_group >  iResIndex);

        /* -- HEAD -- */
        if (aHead && !strcmp(sFromAtom, sContainerName(aHead))) {
            if (cnPCandidate->pairPMatched[0]) {
                bool bCurrentIsAdj = cnPCandidate->pairPMatched[0] &&
                                     cnPCandidate->pairPMatched[0]->to_group == iResIndex - 1;
                if (bCurrentIsAdj || !isAdjacentBack) continue;
            }
            cnPCandidate->pairPMatched[0] = p;
            // additional checks for TAIL(prev) -> HEAD(curr) because TAIL(prev) has already been mapped to a template
            bool partnerIsTail = isAdjacentBack && prPPdb->rRes && aUnitTail(prPPdb->uUnit) &&
                             !strcmp(anPAtoms[p->to_member].sName, sContainerName(aUnitTail(prPPdb->uUnit)));
            cnPCandidate->bHeadIsCrossLink = !partnerIsTail;
            if (!cnPCandidate->bHeadIsCrossLink &&
                    cResidueType(prPPdb->rRes) != RESTYPEUNDEFINED &&
                    cResidueType(rTemplateRes) != RESTYPEUNDEFINED &&
                    cResidueType(prPPdb->rRes) != cResidueType(rTemplateRes)) {
                VP0("HEAD/TAIL ResidueType mismatch (%s=%s,[%s:%s]%s=%s)"
                    "   marking TAIL-HEAD connection as crosslink\n",
                    sContainerName(prPPdb->rRes), sResidueTypeNameFromChar(cResidueType(prPPdb->rRes)),
                    key, sContainerName(uTemplate),
                    sContainerName(rTemplateRes), sResidueTypeNameFromChar(cResidueType(rTemplateRes)));
                cnPCandidate->score.mismatched_head_restype = 1;
                cnPCandidate->bHeadIsCrossLink = true;
            }
            continue;
        }
        /* -- TAIL -- */
        if (aTail && !strcmp(sFromAtom, sContainerName(aTail))) {
            if (cnPCandidate->pairPMatched[1]) {
                bool bCurrentIsAdj = cnPCandidate->pairPMatched[1] &&
                                  cnPCandidate->pairPMatched[1]->to_group == iResIndex + 1;
                if (bCurrentIsAdj || !isAdjacentFwd) continue;
            }
            cnPCandidate->pairPMatched[1]  = p;
            cnPCandidate->bTailIsCrossLink = isBackward || (isForward && !isAdjacentFwd);
            continue;
        }
        /* -- CONNECT2 ... CONNECT5 -- */
        bool match=false;
        for (int jc = 2; jc < MAXCONNECT && aPTemplateConnect[jc]; jc++) {
            if (!strcmp(sFromAtom, sContainerName(aPTemplateConnect[jc]))) {
                cnPCandidate->pairPMatched[jc] = p;
                matched_conn++;
                match=true;
                break;
            }
        }
        if (match) continue;

        if (!GDefaults.iPdbAllowNonConnect) continue;
        // Analyze non-CONNECT atom bonding contacts
        bool bToIsConnect = false;
        bool bForwardLink = (pairPDetected[id]->to_group > iResIndex);
        if (!bForwardLink && GDefaults.iPdbAllowNonConnect == 1) {
            RESIDUENAMEt *rnTo = &rnPResidues[pairPDetected[id]->to_group];
            if (rnTo->rResidue) {
                ATOMNAMEt *anTo        = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt,
                                              pairPDetected[id]->to_member);
                ATOM      *aPToConnect = (ATOM *)rnTo->rResidue->aaConnect;
                for (int jc = 0; jc < MAXCONNECT && aPToConnect[jc]; jc++) {
                    if (!strcmp(anTo->sName, sContainerName(aPToConnect[jc])))
                        { bToIsConnect = true; break; }
                }
            }
            if (!bToIsConnect) continue;
        }
        if (bForwardLink) cnPCandidate->bHasPendingForwardLinks = true;
        if (unmatched_conn < MAXCONNECTPAIRS)
                cnPCandidate->pairPUnmatched[unmatched_conn++] = p;
    }

    cnPCandidate->score.extra_head_tail =
        ((!cnPCandidate->pairPMatched[0] && aHead) ? 1 : 0) +
        ((!cnPCandidate->pairPMatched[1] && aTail) ? 1 : 0);
    cnPCandidate->score.missing_head_tail =
        ((cnPCandidate->pairPMatched[0] && !aHead) ? 1 : 0) +
        ((cnPCandidate->pairPMatched[1] && !aTail) ? 1 : 0);

    cnPCandidate->score.missing_connect = unmatched_conn;
    cnPCandidate->score.extra_connect   = numTemplateConnections - matched_conn;

    // -- Atom matching ---------------------------------------------------

    int  num_unmatched = 0; // Number of atoms in residue not found in template
    cnPCandidate->sUnmatchedNames[0] = 0; // String list
    // number of atoms in template
    int na_h_template = iContainerTempInt(uTemplate);
    int na_nonh_template = iContainerNumberOfChildren(rTemplateRes) - na_h_template;

    // int na_residue = iLastAtom - iFirstAtom + 1;
    int num_h_matched = 0;
    int num_nonh_matched = 0;
    for (int i = iFirstAtom, n = 0; i <= iLastAtom; i++, n++) {
        cnPCandidate->atomMatched[n] = true;
        const char *name = anPAtoms[i].sName;
        CONTAINER found = cContainerFindName((CONTAINER)rTemplateRes, ATOMid, name);
        if (!found) {
            // Try atom name aliases
            char *cPAtomName = zcPPdbMapName(SdAtomNameMap, NOEND, name, rTemplateRes);
            if (cPAtomName)
                found = cContainerFindName((CONTAINER)rTemplateRes, ATOMid, cPAtomName);
        }
        if (!found) {
            // Atom not in template, mark and append to string list
            cnPCandidate->atomMatched[n] = false;
            if (iVerbosity() > 3)
                zAppendStringList(cnPCandidate->sUnmatchedNames,
                        sizeof(cnPCandidate->sUnmatchedNames), name);
            num_unmatched++;
        } else if (iAtomElement(ATOM_from(found)) == HYDROGEN ||
                   iAtomElement(ATOM_from(found)) == LONEPAIR) {
            num_h_matched++;
        } else {
            num_nonh_matched++;
        }
    }
    cnPCandidate->score.missing_atoms = num_unmatched;
    cnPCandidate->score.extra_h_atoms = na_h_template - num_h_matched;
    cnPCandidate->score.extra_nonh_atoms = na_nonh_template - num_nonh_matched;
    cnPCandidate->score.pdb_seq = iResiduePdbSequence(oContainerFirstObject(uTemplate));
    cnPCandidate->bMatchedHydrogens = num_h_matched;
    cnPCandidate->sExtraHNames[0] = 0;
    cnPCandidate->sExtraNonHNames[0] = 0;
    if (iVerbosity() > 3 && cnPCandidate->score.extra_nonh_atoms) {
        ATOM aAtom;
        FOR_ATOMS_IN_RESIDUE(aAtom,RESIDUE_from(oContainerFirstObject(uTemplate))) {
            bool bHydrogen = iAtomElement(aAtom) == HYDROGEN || iAtomElement(aAtom) == LONEPAIR;
            if (bHydrogen && !num_h_matched) continue;
            bool bFound = false;
            for (int i = iFirstAtom; i <= iLastAtom; i++) {
                if (!strcmp(anPAtoms[i].sName,sContainerName(aAtom))) {
                    bFound = true;
                    break;
                }
            }
            if (!bFound) {
                if (bHydrogen) {
                    zAppendStringList(cnPCandidate->sExtraHNames, sizeof(cnPCandidate->sExtraHNames),
                            sContainerName(aAtom));
                } else {
                    zAppendStringList(cnPCandidate->sExtraNonHNames, sizeof(cnPCandidate->sExtraNonHNames),
                            sContainerName(aAtom));
                }
            }
        }
    }
}

// -- Link detection ------------------------------------------------------
static int
ziDetectLinks(PDBREADt *prPPdb, int iResIndex, const Pair **pairPDetected_return)
{
    int iCloseContacts = 0, iNumDetected = 0;
    const Pair *ptPPairs = NULL;
    unsigned int iNumPairs;
    ATOMNAMEt *anPAtoms = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, 0);
    if (neighbor_grid_query_group(prPPdb->ngBondGrid, iResIndex,
                                  &ptPPairs, &iNumPairs) != 0) {
        VPFATAL("neighbor_grid_query_group(%d) failed\n", iResIndex);
        return -1;
    }
    for (unsigned int i = 0; i < iNumPairs; i++) {
        const Pair *p = &ptPPairs[i];
        if ( p->d2 < (MINBONDLEN*MINBONDLEN) ) {
             iCloseContacts++;
             continue;
        }
        if (!bAtomsBondedDist(anPAtoms[p->from_member].iElement,
                              anPAtoms[p->to_member].iElement, p->d2,
                              (abs(p->to_group - p->from_group) <= 1)
                                  ? GDefaults.dPdbLinkCovalentCutoff
                                  : GDefaults.dPdbCrosslinkCovalentCutoff,NULL) )
            continue;
        if (iNumDetected >= MAXCONNECTPAIRS) {
            VPFATAL("Too many detected bonding contacts in residue %d\n", iResIndex);
            return -1;
        }
        pairPDetected_return[iNumDetected++] = p;
    }
    if (iCloseContacts>0) {
        VPWARN("%d close contacts (< %g Å) encountered\n", iCloseContacts, MINBONDLEN);
    }
    return iNumDetected;
}

// -- Primary residue template matching function ------------------------------
static UNIT
zPdbMatchResidueTemplate(PDBREADt *prPPdb, int iResIndex, MatchCandidate *cnPMatchReturn)
{
    IX_REC          ix_record;
    UNIT            uTemplate, uResult;
    int             status;
    int             iNumCandidates = 0;
    MatchCandidate  cnMatch, cnCandidate;
    memset(&cnMatch, 0, sizeof(cnMatch));
    RESIDUENAMEt   *rnPResidues   = PVAI(prPPdb->vaResidues, RESIDUENAMEt, 0);
    ATOMNAMEt      *anPAtoms      = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt, 0);
    RESIDUENAMEt   *rnPName       = &rnPResidues[iResIndex];
    const int       iResidueCount = iVarArrayElementCount(prPPdb->vaResidues);
    const int       iFirstAtom    = rnPName->iFirstAtom;
    const int       iLastAtom     = (iResIndex < iResidueCount - 1)
                                    ? ((rnPName+1)->iFirstAtom - 1)
                                    : (iVarArrayElementCount(prPPdb->vaAtomRecs) - 1);
    const Pair     *pairPDetected[MAXCONNECTPAIRS] = { NULL };
    int             iNumDetected;

    VPTRACEENTER(__func__);

    // -- Link detection ------------------------------------------------------

    iNumDetected = ziDetectLinks(prPPdb, iResIndex, pairPDetected);
    if (iNumDetected < 0) return NULL;

    // -- Template lookup -----------------------------------------------------

    // check 3-letter HetID to 3-5 letter CompID mapping
    // Lookup by 5 letter COMP_ID code first if found, then by 3 letter resName code
    char *cPResName, *cPResNames[2];
    int n=1;
    cPResNames[0] = zcPPdbMapName( SdResidueNameMap,
                        HETID_COMPID, rnPName->sName, NULL );
    if (cPResNames[0]) {
        VP0("HetID %s -> COMP_ID %s\n",rnPName->sName,cPResNames[0]);
        n=2;
    }
    cPResNames[n-1] = rnPName->sName;

    for (int i=0;i<n;i++) {
        cPResName = cPResNames[i];
        strcpy(ix_record.key, cPResName);
        ix_record.recptr = NULL;
        // First lookup always fails with data=NULL and mode=IX_DUPKEY
        // and NULL is always before the first match to non-NULL data
        status = locate_key(&ix_record, &(prPPdb->ixResMap), 0);
        status = next_key(&ix_record, &(prPPdb->ixResMap));
        if (!strcmp(cPResName, ix_record.key)) break;
        VP0("Template Residue not found for: %s\n", cPResName);
        uTemplate = zLoadUnit(cPResName);
        // If template was loaded from a file, add record to the index
        if (uTemplate) {
            strcpy(ix_record.key, cPResName);
            ix_record.recptr = uTemplate;
            add_key(&ix_record, &(prPPdb->ixResMap));
            break;
        }
    }

    // -- Candidate scoring loop ----------------------------------------------

    if (status != IX_END && !strcmp(cPResName, ix_record.key)) do {
        uTemplate = (UNIT)ix_record.recptr;

        zMatchResidueCandidate(prPPdb, iResIndex,
                iFirstAtom, iLastAtom,
                pairPDetected, iNumDetected,
                ix_record.key, uTemplate,
                &cnCandidate);

        if (!cnMatch.uTemplate) {
            cnMatch = cnCandidate;
            if (cnMatch.score.bAliasMatch) {
                VP2("  FORCED MATCH: %s -> %s.%s\n", cPResName,
                   sContainerName(cnMatch.uTemplate),
                   sContainerName(oContainerFirstObject(uTemplate)));
            }
        } else if (ziCompareCandidates(&cnCandidate, &cnMatch) < 0) {
            zLogCandidateLoss(&cnCandidate, &cnMatch);
            cnMatch = cnCandidate;
        } else zLogCandidateLoss(&cnMatch, &cnCandidate);

        if (iVerbosity() > 2) {
            sprintf(sMatchResNames[iNumCandidates],
                     "%.30s.%.30s", sContainerName(uTemplate),
                     sContainerName(oContainerFirstObject(uTemplate)));
        }
        if (++iNumCandidates >= MAXCANDIDATES) break;
        status = next_key(&ix_record, &(prPPdb->ixResMap));

    } while (status != IX_END && !strcmp(cPResName, ix_record.key)
            && !cnMatch.score.bAliasMatch); // forced match

    // -- Report and return ---------------------------------------------------

    if (cnMatch.score.missing_atoms > 0.75 * (iLastAtom - iFirstAtom + 1)) {
        VPWARN("Rejecting template residue %s.%s due to excessive atom mismatches\n",
                   sContainerName(cnMatch.uTemplate),
                   sContainerName(oContainerFirstObject(cnMatch.uTemplate)));
        iNumCandidates = 0;
    }
    if (iNumCandidates > 0) {
        uTemplate = cnMatch.uTemplate;
        RESIDUE rTemplateRes = (RESIDUE)oContainerFirstObject(uTemplate);

        if (iVerbosity() > 2) {
            VP2("%s.%s:%d Candidates: %s", cPResName,
                rnPName->sChainId, rnPName->iPdbSequence, sMatchResNames[0]);
            for (int i = 1; i < iNumCandidates; i++) VP2(", %s", sMatchResNames[i]);
            VP2(" Match: %s.%s%s\n", sContainerName(uTemplate),sContainerName(rTemplateRes),
                cnMatch.bMatchedHydrogens ? "" : " [non-H match]");
        }

        if (cnMatch.score.extra_connect        ||
                cnMatch.score.mismatched_head_restype ||
                cnMatch.score.missing_head_tail       ||
                cnMatch.score.extra_head_tail         ||
                cnMatch.score.missing_atoms           ||
                cnMatch.score.missing_connect         ||
                cnMatch.score.extra_nonh_atoms        ||
                (GDefaults.bPdbExactMatch && cnMatch.score.extra_h_atoms) ) {
            // Always print imprecise match because either something is odd
            // or missing side chain and build.c always prints heavy atom building
            VP0("Imprecise match for residue: %3s %2.2s%4d%c\n",
                cPResName, rnPName->sChainId,
                rnPName->iPdbSequence, rnPName->cICode);
            VP0(" Template: UNIT=%s, RESIDUE=%s\n",
                sContainerName(cnMatch.uTemplate), sContainerName(rTemplateRes));
            if (cnMatch.score.mismatched_head_restype)
                VP0(" Previous-Head link ResidueType mismatch: %s,%s\n",
                    sResidueTypeNameFromChar(cResidueType(prPPdb->rRes)),
                    sResidueTypeNameFromChar(cResidueType(rTemplateRes)));
            if (cnMatch.score.extra_connect)
                VP0(" Unused connect: %d\n", cnMatch.score.extra_connect);
            if (cnMatch.score.missing_head_tail)
                VP0(" Head/Tail missing: %d\n", cnMatch.score.missing_head_tail);
            if (cnMatch.score.extra_head_tail)
                VP0(" Head/Tail unused: %d\n", cnMatch.score.extra_head_tail);
            if (cnMatch.score.missing_atoms) {
                VP0(" Missing atoms in template: %d", cnMatch.score.missing_atoms);
                if (cnMatch.sUnmatchedNames[0]) VP0(" (%s)", cnMatch.sUnmatchedNames);
                VP0("\n");
            }
            if (cnMatch.score.missing_connect) {
                VP0(" Missing connects: %d = ", cnMatch.score.missing_connect);
                for (int i = 0; i < cnMatch.score.missing_connect && i < MAXCONNECT; i++) {
                    const Pair *p = cnMatch.pairPUnmatched[i];
                    if (!p) continue;
                    RESIDUENAMEt *rnTo = &rnPResidues[p->to_group];
                    VP0(" %s.%s:%d.%s->%s.%s:%d.%s",
                        cPResName, rnPName->sChainId, rnPName->iPdbSequence,
                        anPAtoms[p->from_member].sName,
                        rnTo->sName, rnTo->sChainId, rnTo->iPdbSequence,
                        anPAtoms[p->to_member].sName);
                }
                VP0("\n");
            }
            if ( (iVerbosity()>3 && cnMatch.score.extra_h_atoms)
                      || cnMatch.score.extra_h_atoms==1 || cnMatch.score.extra_h_atoms==2
                      || cnMatch.score.extra_nonh_atoms ) {
                VP0(" Extra atoms in template: %d(non-H) + %d(H/EP)",
                        cnMatch.score.extra_nonh_atoms,cnMatch.score.extra_h_atoms);
                if ( iVerbosity()>3 ) {
                    VP0("  (%s;%s)\n", cnMatch.sExtraNonHNames, cnMatch.sExtraHNames);
                } else VP0("\n");
            }
            if (cnMatch.score.missing_connect > MAX_UNMATCHED_CONNECT) {
                VP0("Warning: %s.%s:%d has %d unmatched cross-link contacts"
                    " -- excess likely spurious collisions:\n",
                    cPResName, rnPName->sChainId, rnPName->iPdbSequence,
                    cnMatch.score.missing_connect);
                for (int i = 0; i < cnMatch.score.missing_connect && i < MAXCONNECT; i++) {
                    const Pair *p = cnMatch.pairPUnmatched[i];
                    if (!p) continue;
                    RESIDUENAMEt *rnTo = &rnPResidues[p->to_group];
                    VP0("  %s.%s:%d.%s -> %s.%s:%d.%s\n",
                        cPResName, rnPName->sChainId, rnPName->iPdbSequence,
                        anPAtoms[p->from_member].sName,
                        rnTo->sName, rnTo->sChainId, rnTo->iPdbSequence,
                        anPAtoms[p->to_member].sName);
                }
            }
        }

        if (cnMatch.bHeadIsCrossLink) {
            RESIDUENAMEt *rnTo = &rnPResidues[cnMatch.pairPMatched[0]->to_group];
            ATOMNAMEt    *anTo = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt,
                                      cnMatch.pairPMatched[0]->to_member);
            VPNOTE("Head atom %s.%s:%d.%s is cross-linked to %s.%s:%d.%s%s\n",
                   cPResName, rnPName->sChainId, rnPName->iPdbSequence,
                   sContainerName(aUnitHead(cnMatch.uTemplate)),
                   rnTo->sName, rnTo->sChainId, rnTo->iPdbSequence, anTo->sName,
                   ((cnMatch.pairPMatched[0]->to_group >  iResIndex) ? " (forward link deferred)":""));
        }
        if (cnMatch.bTailIsCrossLink) {
            RESIDUENAMEt *rnTo = &rnPResidues[cnMatch.pairPMatched[1]->to_group];
            ATOMNAMEt    *anTo = PVAI(prPPdb->vaAtomRecs, ATOMNAMEt,
                                      cnMatch.pairPMatched[1]->to_member);
            VPNOTE("Tail atom %s.%s:%d.%s is cross-linked to %s.%s:%d.%s%s\n",
                   cPResName, rnPName->sChainId, rnPName->iPdbSequence,
                   sContainerName(aUnitTail(cnMatch.uTemplate)),
                   rnTo->sName, rnTo->sChainId, rnTo->iPdbSequence, anTo->sName,
                   ((cnMatch.pairPMatched[1]->to_group >  iResIndex) ? " (forward link deferred)":""));
        }
        MESSAGE("Getting UNIT: %s\n", sContainerName(uTemplate));
        uResult = (UNIT)oCopy((OBJEKT)uTemplate);
        *cnPMatchReturn = cnMatch;

    } else {

        VP0("Creating new UNIT for residue: %3s %2.2s%4d%c\n",
            cPResName, rnPName->sChainId,
            rnPName->iPdbSequence, rnPName->cICode);
        uResult = (UNIT)oCreate(UNITid);
        RESIDUE rRes = (RESIDUE)oCreate(RESIDUEid);
        ResidueSetFlags(rRes, RESIDUECREATED);
        ContainerSetName(rRes, cPResName);
        ContainerAdd((CONTAINER)uResult, (OBJEKT)rRes);
        DEREF(rRes);
        memset(cnPMatchReturn, 0, sizeof(*cnPMatchReturn));
        for (int i = 0; i < iNumDetected; i++)
            cnPMatchReturn->pairPMatched[i] = pairPDetected[i];
    }

    VPTRACEEXIT(__func__);
    return uResult;
}


// Technically we should increment reference counts, but this is a temporary dictionary.
// Each variable that is a template (UNIT containing  asingle RESIDUE) is indexed
// by the RESIDUE name (property matching variants) and by the VARIABLE name (direct
// traditional matching)
//
// There is also a LEAP command naming scheme for direct access of CONNECT attributes,
// which is currently not used. (Get pure property rank matching, then reconsider this.)
//
// Next, index all ResMap entries. These can be FIRSTEND or LASTEND which are validated
// for TAIL-only or HEAD-only. They can also be unlabelled, in which case they could be
// polymer or non-polymer aliases and therefore HEAD+TAIL correctness cannot be verified.
static void
zPdbIndexResidueTemplates(  PDBREADt *prPPdb )
{
DICTLOOP        dlLoop;
DICTIONARY      dVariables;
    VPTRACEENTER(__func__);

    create_index(&(prPPdb->ixResMap), IX_DUPKEY, IX_LEN_CSTRING);
    dVariables = dVariablesDictionary();
    dlLoop = ydlDictionaryLoop(dVariables);
    while ( yPDictionaryNext(dVariables, &dlLoop ) ) {
        UNIT uTemplate = (UNIT)PDictLoopData(dlLoop);
        if ( iObjectType(uTemplate) != UNITid ) continue;
        if ( iContainerNumberOfChildren(uTemplate) > 1 ) continue;
        RESIDUE rRes = (RESIDUE)oContainerFirstObject(uTemplate);
        if ( iObjectType(rRes) != RESIDUEid ) continue; // unlikely
        // VARIABLE is a UNIT containing a single RESIDUE
        // => Residue Template signature
        // * Index it by VARIABLE name and RESIDUE name
        // * Set UNIT iTempInt with number of hydrogen atoms
        // * Use iCapTempInt to flag variable alias (name does not match UNIT name)
        ATOM aAtom;
        int nH=0;
        LOOPOVERALL(rRes,ATOMS,aAtom,lAtoms)
            if (iAtomElement(aAtom) == HYDROGEN) nH++;
        ContainerSetTempInt(uTemplate,nH);
        char *sVarName = sDictLoopKey(dlLoop);
        char *sUnitName = sContainerName(uTemplate);
        char *sResName = sContainerName(rRes);
        IX_REC ix_record;
        ix_record.recptr = (IX_RECPOS) uTemplate;
        char *key = ix_record.key;
        strcpy(key, sResName);
        // Add both RESIDUE and VARIABLE indices
        MESSAGE("Index residue %s (%s,%s,%s)\n", sResName, sVarName, sUnitName, sResName);
        add_key(&ix_record,&(prPPdb->ixResMap));
        // Index by variable name if it differs from UNIT (is var alias) or from RESIDUE (is a variant name)
        if (strcmp(sVarName,sResName) || strcmp(sVarName,sUnitName)) {
            strcpy(key, sVarName);
            add_key(&ix_record,&(prPPdb->ixResMap));
        }
    }
    // Insert PdbResMap match entries
    if (SdResidueNameMap && GDefaults.bPdbMatchUseResMap) {
        dlLoop = ydlDictionaryLoop( SdResidueNameMap );
        while ( yPDictionaryNext( SdResidueNameMap, &dlLoop )) {
            char *cPData = (char*)PDictLoopData(dlLoop);
            UNIT uTemplate = (UNIT)oVariable(cPData);
            // Residue maps to undefined string
            if ( uTemplate == NULL) continue;
            char *cPKey = sDictLoopKey(dlLoop);
            IX_REC ix_record;
            int iTerm;
            zPdbFromNameMapKey( cPKey, &iTerm, ix_record.key );
            if (iTerm == FIRSTEND && bUnitHeadUsed(uTemplate)) {
                VPNOTE("PdbResMap FIRSTEND template %s contains Head atom\n",cPData);
                UnitSetHead(uTemplate,NULL);
            } else if (iTerm == LASTEND && bUnitTailUsed(uTemplate)) {
                VPNOTE("PdbResMap LASTEND template %s contains Tail atom\n",cPData);
                UnitSetTail(uTemplate,NULL);
            } else if (iTerm == NOEND && bUnitHeadUsed(uTemplate)!=bUnitTailUsed(uTemplate)) {
                VPNOTE("PdbResMap NOEND template %s has mismatched Head/Tail linkage\n",cPData);
            }
            // TODO: enforce HEAD,TAIL presence matches iTerm flag
            ix_record.recptr = (IX_RECPOS) uTemplate;
            MESSAGE("Index ResMap residue %s (%s,%s,%s)\n", ix_record.key, sDictLoopKey(dlLoop),
                    sContainerName(uTemplate), sContainerName(oContainerFirstObject(uTemplate)));
            add_key(&ix_record,&(prPPdb->ixResMap));
        }
    }
    VPTRACEEXIT(__func__ );
}


/*
 *      zPdbCreateUnit (From zPdbReadAndCreateUnit)
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Read the PDB file records and create a UNIT that has all ATOM
 *      coordinates defined.  For each new residue in the PDB file, get the
 *      next UNIT out of the (vaUnits) VARARRAY and pick the RESIDUE out of it
 *      with the lowest sequence number, this is the RESIDUE which is used to
 *      find ATOMs whose coordinates are read from the PDB file.
 *
 *      Added use of PDB TER records for new residue detection;
 *      Scott R. Brozell (2021).
 *
 */
static void
zPdbCreateUnit( PDBREADt *prPPdb )
{
int             iAdd, iAddH = 0, iAddHeavy = 0, iAddUnk = 0, iCreate = 0, nAtoms;
ATOM            aA, aB, *aPa, aHead=NULL, aTail=NULL;
MatchCandidate  cnMatch;
UNIT            uNew;
bool            bStartChain;
int             iChainCount=0;

    VPTRACEENTER("zPdbCreateUnit" );

    nAtoms = iVarArrayElementCount(prPPdb->vaAtomRecs);
    if ( !nAtoms ) {
        VPFATALEXIT("\tNo atoms!\n" );
        return;
    }
    // This array is an atom pointer array indexed by atomSerial; only used for CONECT, LINK lookups
    if ( GDefaults.bPdbUseLinkRecords || GDefaults.bPdbUseConect) {
        VarArraySetSize( prPPdb->vaAtoms, prPPdb->iMaxSerialNum );
        aPa = PVAI( prPPdb->vaAtoms, ATOM, 0 );
        for (int i=0; i < prPPdb->iMaxSerialNum; i++, aPa++ ) *aPa = NULL;
    }

    // Main loop over residues and atoms:
    int iResidueCount = iVarArrayElementCount( prPPdb->vaResidues );
    //int iAtomCount = iVarArrayElementCount( prPPdb->vaAtomRecs );
    for (int iRes = 0; iRes < iResidueCount; iRes++) {
        RESIDUENAMEt *rnPName = PVAI( prPPdb->vaResidues, RESIDUENAMEt, iRes);
        int iFirstAtom = rnPName->iFirstAtom;
        int iLastAtom = (iRes < iResidueCount - 1) ? ((rnPName + 1)->iFirstAtom - 1)
                                 : iVarArrayElementCount(prPPdb->vaAtomRecs) - 1;

        if (GDefaults.bPdbAutoMatch) {
            uNew = zPdbMatchResidueTemplate(prPPdb, iRes, &cnMatch );
            bStartChain = !cnMatch.pairPMatched[0] || cnMatch.bHeadIsCrossLink;
        } else {
            uNew = zuPdbGetNextUnit( prPPdb, &bStartChain, rnPName->iPdbSequence );
            if (GDefaults.bPdbAutoLink) {
                const Pair *pairPDetected[MAXCONNECTPAIRS];
                int iNumDetected = ziDetectLinks(prPPdb, iRes, pairPDetected);
                zMatchResidueCandidate(prPPdb, iRes,
                      iFirstAtom, iLastAtom,
                      pairPDetected, iNumDetected,
                      "", uNew, &cnMatch);
            }
        }

        RESIDUE rRes = (RESIDUE) oContainerFirstObject(uNew);

        if (GDefaults.iPdbConvertResName) {
            if (GDefaults.iPdbConvertResName==PDB_RESNAME_KEEP) // keep: Copy PDB file input resName
                strcpy(sContainerName(rRes),rnPName->sName);
            else if (GDefaults.iPdbConvertResName==PDB_RESNAME_VARIANT
                      && strlen(sContainerName(uNew)) <= 3) // variant: Copy Template UNIT variant name
                // This will do nothing in traditional libraries where Unit name == Res name
                strcpy(sContainerName(rRes),sContainerName(uNew));
        }

        prPPdb->rRes = rRes;
        rnPName->rResidue = rRes;

        BuildInternalsForContainer( &(uNew->cHeader), 0, ATOMPOSITIONKNOWN );
        //FIXME: don't need this?  ContainerSetNextChildsSequence( prPPdb->uUnit, iRes);

                /* If the new UNIT is the first UNIT in a chain or non-polymer, */
                /* then don't sequence it to the last UNIT, just join them */
        if ( bStartChain ) {

            UnitJoin( prPPdb->uUnit, uNew );

        } else {

            // Save Head, Tail before join so we can check distances
            aTail = aUnitTail(prPPdb->uUnit);
            aHead = aUnitHead(uNew);

                /* Build INTERNAL coordinates for the linkage between the */
                /* UNITs that are about to be formed */
                /* Sequence the new UNIT into the PDB UNIT */
            // bUnitHeadUsed(uNew)==0 means the new residue does not have HEAD available!

            BuildInternalsBetweenUnitsUsingFlags( prPPdb->uUnit, uNew, 0, 0 );
            UnitSequence( prPPdb->uUnit, uNew );
        }
            /* Define the PDB chainID, resSeq, iCode */

        if ( bStartChain && GDefaults.bPdbResetChainID) {
            if (iChainCount < CHAINID_LIST_LEN ) {
                rRes->sChainId[0]=GsChainIdList[iChainCount];
                rRes->sChainId[1]=0;
            } else {
                int i1 = iChainCount/CHAINID_LIST_LEN;
                int i2 = iChainCount%CHAINID_LIST_LEN;
                if (i1==CHAINID_LIST_LEN && i2==0) {
                    VPWARN("2-char ChainID overflowing to special chars\n");
                } else if (i1==CHAINID_LIST_LEN_EXTRA) {
                    VPFATAL("2-char ChainID overflow\n");
                    i1=0; iChainCount=0;
                }
                rRes->sChainId[0]=GsChainIdList[i1];
                rRes->sChainId[1]=GsChainIdList[i2];
                rRes->sChainId[2]=0;
            }
        } else strcpy( rRes->sChainId, rnPName->sChainId);
        rRes->iPdbResSeq = rnPName->iPdbSequence;
        rRes->cICode = rnPName->cICode;

                /* Apply ATOM information into the new residue */
        for (int iAtom = iFirstAtom; iAtom <= iLastAtom; iAtom++) {
            // ATOM processing part from AddAtom() // TODO: use already matched index? (faster)
            ATOMNAMEt *anAtom = PVAI( prPPdb->vaAtomRecs, ATOMNAMEt, iAtom);
            ATOM aAtom = (ATOM)cContainerFindName( (CONTAINER)rRes, ATOMid, anAtom->sName );

            /*
             *  If atom name doesn't match, try aliases
             */
            if ( aAtom == NULL ) {
                char *cPAtomName = zcPPdbMapName(SdAtomNameMap, NOEND, anAtom->sName, rRes);
                if (cPAtomName )
                        aAtom = (ATOM)cContainerFindName( (CONTAINER)rRes, ATOMid, cPAtomName);
            }

                        /* If the ATOM was not within the RESIDUE report */
                        /* that you are going to create it */
            if ( aAtom == NULL ) {
                aAtom = (ATOM)oCreate(ATOMid);
                ContainerAdd( (CONTAINER)rRes, (OBJEKT)aAtom ); DEREF(aAtom);
                ContainerSetName( (CONTAINER)aAtom, anAtom->sName );
                AtomSetElement( aAtom, anAtom->iElement );
                AtomSetFlags(aAtom, ATOMCREATED);
                MESSAGE("Read atom: %s and adding it to: %s\n", anAtom->sName,
                                sContainerName((CONTAINER)rRes) );
                STRING sTemp;
                VP0("Created a new ATOM named: %s within residue: %s\n", // FIXME set ATOM created flag?
                        anAtom->sName, sContainerFullDescriptor((CONTAINER)rRes,sTemp) );
                iCreate ++;
            } else {
                MESSAGE("Read atom: %s and found it in the RESIDUE\n", anAtom->sName );
                if (iAtomElement(aAtom)==NOELEMENT) AtomSetElement( aAtom, anAtom->iElement );
            }

            if ((GDefaults.bPdbUseLinkRecords || GDefaults.bPdbUseConect)
                    // Leap-built atoms get -1 in parmed, ignore them
                    && anAtom->iAtomSerial >= 0 ) {
                *PVAI( prPPdb->vaAtoms, ATOM, anAtom->iAtomSerial ) = aAtom;
            }

                                /* Define its position */
            VECTOR vPos;
            VectorDef( &vPos, anAtom->x, anAtom->y, anAtom->z );
            AtomSetPosition( aAtom, vPos );
            aAtom->iAtomSerial = anAtom->iAtomSerial;
            aAtom->dOccupancy = anAtom->q;
            aAtom->dBFactor = anAtom->b;
            anAtom->aAtom = aAtom;
        }

        if (!bStartChain && !GDefaults.bPdbAutoMatch &&
                    GDefaults.dPdbLinkCovalentCutoff > 0 && aHead && aTail) {
            double dX = vAtomPosition(aTail).dX - vAtomPosition(aHead).dX;
            double dY = vAtomPosition(aTail).dY - vAtomPosition(aHead).dY;
            double dZ = vAtomPosition(aTail).dZ - vAtomPosition(aHead).dZ;
            float d2 = dX*dX + dY*dY + dZ*dZ;
            float dCut = 0.0;
            if (!bAtomsBondedDist(iAtomElement(aTail),iAtomElement(aHead), d2,
                                  GDefaults.dPdbLinkCovalentCutoff, &dCut )) {
                VP1("Starting new chain because dist %.2fÅ > %.2fÅ\n", sqrt(d2), dCut);
	        AtomRemoveBond( aTail, aHead );
            }
        }

        if (GDefaults.bPdbAutoMatch || GDefaults.bPdbAutoLink) {
            zProcessModifications(prPPdb, &cnMatch, iFirstAtom, iLastAtom);
        }

        /* Fix the INTERNAL coordinates in the RESIDUE*/
        BuildFixInternals((UNIT)rRes);

        int iAddHeavyStart = iAddHeavy;
        BuildCoordinatesForContainer((CONTAINER)rRes, &iAddH, &iAddHeavy, &iAddUnk );

        if (GDefaults.dPdbBuildRotamers != 0.0 && iAddHeavyStart != iAddHeavy
                && (GDefaults.bPdbAutoLink || GDefaults.bPdbAutoMatch )) { // otherwise no grid
            rRes->iTemp = iRes;
            float dDistCutoff = GDefaults.dPdbBuildRotamers; // negative = overlap cutoff
            float dDist = zPdbClashCheck(prPPdb, rRes, dDistCutoff);
            if (dDist > 0) {
                int iBest = 0;
                float dBest = 999;
                const char *sName = NULL, *sBest = NULL;
                int iVerbosity0 = iVerbosity();
                VerbositySet(-1);
                // Keep the first rotamer that fits based on simple element covalent radius
                int iRotamer = 0;
                for (;;) {
                    bool bBuilt = BuildRotamer(rRes, iRotamer, true, &sName);
                    if (!bBuilt) break;
                    dDist = zPdbClashCheck(prPPdb, rRes, dDistCutoff);
                    if (dDist == 0.0) break;
                    if (dDist < dBest) {
                        dBest = dDist;
                        iBest = iRotamer;
                        sBest = sName;
                    }
                    iRotamer++;
                }
                if (dDist) {
                    BuildRotamer(rRes, iBest, true, NULL);
                    VerbositySet(iVerbosity0);
                    VP0("Rebuild with best rotamer %s:%d (%s)\n", sContainerName(rRes), iBest+1, sBest);
                } else {
                    VerbositySet(iVerbosity0);
                    VP0("Rebuilt with rotamer %s:%d (%s)\n", sContainerName(rRes), iRotamer+1, sName);
                }
            }
        }

        /* Destroy the INTERNALs in the RESIDUE */
        LOOP lTemp = lLoop( (OBJEKT)rRes, ATOMS );
        BuildDestroyInternals( &lTemp );

    }

    if (GDefaults.bPdbUseConect) {
        for (int i=0; i<iVarArrayElementCount(prPPdb->vaConectRecs); i++) {
            struct pdb_conect *conect = PVAI( prPPdb->vaConectRecs, struct pdb_conect, i );
            VPTRACE("Process PDB_CONECT record for atom %i.\n",
                    conect->serial_num );
                /*
                 * prPPdb->iMaxSerialNum is the size of prPPdb->vaAtoms and is
                 * 1 more than the last inputted atom's iSerialNum; thus, since
                 * serial numbers start at 1 and prPPdb->vaAtoms is zero based,
                 * it has wasted space at the start but none at the end.
                 * So guard against out of bounds high indexing.  srb 5-2022.
                 */
            if (conect->serial_num >= prPPdb->iMaxSerialNum || conect->serial_num < 0) {
                VPWARN("Ignoring CONECT record for atom serial number "
                    "(%i) that is greater than\nthe maximum serial"
                    " number inputted (%i) from the pdb file.\n",
                    conect->serial_num, prPPdb->iMaxSerialNum - 1 );
                continue;
            }
            aA = *PVAI( prPPdb->vaAtoms, ATOM, conect->serial_num );
            if ( aA == NULL ) {
                VPWARN("Invalid CONECT record (atomSerial=%d) in pdb file.\n", conect->serial_num );
                continue;
            }
            for (int j=0; j<4; j++ ) {
                if ( conect->covalent[j] == 0 ) continue;
                if ( conect->covalent[j] >= prPPdb->iMaxSerialNum || conect->serial_num < 0) {
                    VPWARN("In CONECT record for atom serial number (%i)\n"
                        "ignoring bonded atom serial number (%i) that is "
                        "greater than\nthe maximum serial"
                        " number inputted (%i) from the pdb file.\n",
                        conect->serial_num, conect->covalent[j],
                        prPPdb->iMaxSerialNum - 1 );
                    continue;
                }
                aB = *PVAI(prPPdb->vaAtoms,ATOM, conect->covalent[j]);
                if ( aB == NULL ) {
                    VPWARN("Invalid CONECT record (atomSerial=%d) in pdb file.\n", conect->covalent[j] );
                    continue;
                }
                if ( !bAtomBondedTo( aA, aB ) ) {
                    // check if atoms bond at 1A. bAtomsBondedDist excluudes ions and nobel gasses. All others will bond
                    if (GDefaults.bPdbLinkIons || bAtomsBondedDist(iAtomElement(aA),iAtomElement(aB),1.0,1.0,NULL) )
                        AtomBondTo( aA, aB );
                    else {
                        RESIDUE rA = (RESIDUE)cContainerWithin(aA);
                        RESIDUE rB = (RESIDUE)cContainerWithin(aB);
                        VP2("PDB CONECT %s %s %s%d to %s %s %s%d excluded (ionic)\n",
                               sContainerName(aA),sContainerName(rA),
                               sResidueChainId(rA),iResiduePdbSequence(rA),
                               sContainerName(aB),sContainerName(rB),
                               sResidueChainId(rB),iResiduePdbSequence(rB));
                    }
                }
            }
        }
    }
    if (GDefaults.bPdbUseLinkRecords) {
        VP0("Number LINK+SSBOND records parsed: %d\n",iVarArrayElementCount(prPPdb->vaLinkRecs));
        for (int i=0; i<iVarArrayElementCount(prPPdb->vaLinkRecs); i++) {
            struct pdb_link *link = PVAI( prPPdb->vaLinkRecs, struct pdb_link, i );
            VPTRACE("Process LINK/SSBOND record %i.\n", i );
            ATOM aAtom[2]={NULL,NULL};
            for (int j=0;j<2;j++) {
                IX_REC rec = { NULL };
                ATOMKEYt *key = (ATOMKEYt *)rec.key;
                key->resSeq = link->residues[j].seq_num;
                if (link->residues[j].chain_id[0] != 0) {
                    // char+NUL or 2 chars
                    memcpy(key->chainID,link->residues[j].chain_id,2);
                } else {
                    // double NUL for blank chain
                    key->chainID[0]=0;
                    key->chainID[1]=0;
                }

                key->cICode = link->residues[j].insert_code;
                memset(key->name,0,sizeof(key->name));
                if (link->name[j][0]==' ') strcpy(key->name,link->name[j]+1);
                else strcpy(key->name,link->name[j]);
                if ( locate_key( &rec,  &prPPdb->ixAtomIndex, 1 ) != IX_OK ) {
                    VPWARN("Unable to locate atom %d of link record %d: %s.%s:%d.%s\n",j+1,i+1,
                            link->residues[j].name,link->residues[j].chain_id,
                            link->residues[j].seq_num,link->name[j]);
                } else {
                    ATOMNAMEt *anAtom = (ATOMNAMEt *)rec.recptr;
                    aAtom[j] = *PVAI( prPPdb->vaAtoms, ATOM, anAtom->iAtomSerial );
                }
            }
            if ( aAtom[0] && aAtom[1] &&!bAtomBondedTo( aAtom[0], aAtom[1] ) ) {
                // check if atoms bond at 1A. bAtomsBondedDist excluudes ions and nobel gasses. All others will bond
                if (GDefaults.bPdbLinkIons || bAtomsBondedDist(iAtomElement(aAtom[0]),iAtomElement(aAtom[1]),1.0,1.0,NULL) ) {
                    AtomBondTo( aAtom[0], aAtom[1] );
                } else {
                    RESIDUE rA1 = (RESIDUE)cContainerWithin(aAtom[0]);
                    RESIDUE rA2 = (RESIDUE)cContainerWithin(aAtom[1]);
                    VP2("PDB LINK %s.%s:%d.%s to %s.%s:%d.%s excluded (ionic)\n",
                           sContainerName(rA1), sResidueChainId(rA1),
                           iResiduePdbSequence(rA1), sContainerName(aAtom[0]),
                           sContainerName(rA2), sResidueChainId(rA2),
                           iResiduePdbSequence(rA2), sContainerName(aAtom[1]) );
                }
            }
        }
    }

                /* Fix the internal coordinates */
    BuildFixInternals( prPPdb->uUnit );

                /* Build geometry for everything that has not */
                /* been built */
    BuildCoordinatesForContainer((CONTAINER)prPPdb->uUnit,
                                &iAddH, &iAddHeavy, &iAddUnk );

                /* Destroy the INTERNALs in the CONTAINER */
    LOOP lTemp = lLoop( (OBJEKT)prPPdb->uUnit, ATOMS );
    BuildDestroyInternals( &lTemp );

    VP0("  total atoms in file: %d\n", nAtoms );
    if ( (iAdd = iAddH + iAddHeavy + iAddUnk) ) {
        VP0("  Leap added %d missing atom%s according to residue templates:\n",
                                iAdd, (iAdd > 1 ? "s" : "") );
        if ( iAddHeavy )
                VP0("       %d Heavy\n", iAddHeavy );
        if ( iAddH )
                VP0("       %d H / lone pairs\n", iAddH );
        if ( iAddUnk )
                VP0("       %d unknown element\n", iAddUnk );
    }
    if ( iCreate )
        VP0("  The file contained %d atoms not in residue templates\n",
                                                        iCreate );
    if ( iAdd  &&  iAdd == iCreate ) {
        VPWARN("Since the number of added atoms equals the number of missing "
                "atoms, it is likely\n" "that some atoms had incorrect names; "
                "you may want to use addPdbAtomMap to map\n"
                "these names, or change the names in the PDB file.\n\n" );
    }
    VPTRACEEXIT("zPdbCreateUnit" );
}


/*
==========================================================================

        Public routines
*/

/*
 *      uPdbRead
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Read the PDB file using the UNITs in lUnits.
 *      For each successive residue within the PDB file, take the next
 *      UNIT out of the list of UNITs in (vaUnits).
 *      If (vaUnits) is NULL then an attempt is made to
 *      find UNITs within the parser variable space that
 *      are mapped to by residue names read from the PDB file.
 *
 */

UNIT
uPdbRead( FILE *fPdb, VARARRAY vaUnits, bool bFormatCIF )
{
PDBREADt        prPdb = {0};
int             i;
    VPTRACEENTER("uPdbRead" );

    prPdb.fPdbFile = fPdb;
    prPdb.vaUnits = vaUnits;

    if (bFormatCIF) {
        VP0("CifRead:   Importing CIF format coordinate file\n");
        VP0("CifRead:   Prefer %s CIF columns\n",
            GDefaults.bCIFReadAuth ? "Author" : "Standardized");
    }
    if (GDefaults.bPdbAutoMatch) VP2("PdbRead:   AutoMatch enabled, crosslink cutoff=%.3f\n",
                   GDefaults.dPdbCrosslinkCovalentCutoff);
    else VP2("PdbRead:   AutoMatch disabled\n" );
    if (GDefaults.sPdbPatchFilename[0]) {
        VP2("PdbRead:   AutoMatch patch file = %s\n",GDefaults.sPdbPatchFilename);
        prPdb.fpPatchFileOut = fopen(GDefaults.sPdbPatchFilename,"w");
        if (!prPdb.fpPatchFileOut) {
            VPWARN("Cannot open autolink Patch file\n");
        } //TODO: header comment? we don't have the matching PDB filename
    }
    VP2("PdbRead:   Tail-Head link cutoff=%.3f\n",GDefaults.dPdbLinkCovalentCutoff);
    if (GDefaults.bPdbAutoLoadRes)
        VP2("PdbRead:   AutoLoad enabled (attempt to load residue parameter files)\n" );
    if (!bFormatCIF)
        VP2("PdbRead:   CONECT processing %sabled\n", GDefaults.bPdbUseConect ? "en":"dis");
    VP2("PdbRead:   LINK,SSBOND processing %sabled\n", GDefaults.bPdbUseLinkRecords ? "en":"dis");
    if ( (!bFormatCIF && GDefaults.bPdbUseConect) || GDefaults.bPdbUseLinkRecords )
        VP2("PdbRead:   LINK/CONECT to metal ions will be %scluded\n", GDefaults.bPdbLinkIons ? "in":"ex");
    if ( GDefaults.iPdbReadModel == -2)
        VP2("PdbRead:   All MODELs retained with 2-char ChainId assignment\n");
    if ( GDefaults.iPdbReadModel == -1)
        VP2("PdbRead:   All MODELs retained with default ChainId assignment\n");
    else if ( GDefaults.iPdbReadModel == 0)
        VP2("PdbRead:   First MODEL will be retained, if MODEL is present\n");
    else
        VP2("PdbRead:   MODEL %d will be retained\n", GDefaults.iPdbReadModel);
    if (GDefaults.bPdbExpandSymm) {
        VP2("PdbRead:   CRYST1 Spacegroup symmetry will be expanded, MTRIXn will be ignored\n" );
        prPdb.bSymmOps = true;
    } else if (GDefaults.iPdbReadBioMT) {
        VP2("PdbRead:   REMARK BIOMT #%d will be read and processed, MTRIXn will be ignored\n",
                GDefaults.iPdbReadBioMT );
        prPdb.bBIOMT = true;
    } else if (GDefaults.bPdbExpandNCSMt) {
        VP2("PdbRead:   MTRIXn records will be processed, if present\n" );
        prPdb.bNCS = true;
    } else
        VP2("PdbRead:   MTRIXn records will not be processed\n" );

    prPdb.uUnit = (UNIT)oCreate(UNITid);
    ContainerSetName(prPdb.uUnit, "PDB_UNIT");
    prPdb.vaResidues = vaVarArrayCreate( sizeof(RESIDUENAMEt) );
    prPdb.vaAtomRecs  = vaVarArrayCreate( sizeof(ATOMNAMEt) );
    create_index( &prPdb.ixAtomIndex, IX_NODUPKEY, sizeof(ATOMKEYt));
    prPdb.vaMatrices = vaVarArrayCreate( sizeof(PDBMATRIXt) );
    if ( GDefaults.bPdbUseLinkRecords || GDefaults.bPdbUseConect)
        prPdb.vaAtoms = vaVarArrayCreate( sizeof(ATOM) );
    if (GDefaults.bPdbUseConect) prPdb.vaConectRecs = vaVarArrayCreate( sizeof(struct pdb_conect) );
    if (GDefaults.bPdbUseLinkRecords) prPdb.vaLinkRecs = vaVarArrayCreate( sizeof(struct pdb_link) );
    //create_index(&(prPdb.ixPatchFilenames), IX_NODUPKEY, IX_LEN_CSTRING);

                /* Scan the PDB file looking for residue names, */
                /* residue termination status, and matrices */

    if (bFormatCIF) CifReadFile( &prPdb );
    else zPdbReadFile( &prPdb );

    if (GDefaults.bPdbAutoMatch) {
        // Generate an index into all defined Residue Templates
        zPdbIndexResidueTemplates( &prPdb );
        // TODO: generate solvent residue list for solvent match below?
    }

    RESIDUENAMEt *rnRes = PVAI( prPdb.vaResidues, RESIDUENAMEt, 0);
    int iNumPdbResidues = iVarArrayElementCount(prPdb.vaResidues);
    if (GDefaults.bPdbAutoMatch || GDefaults.bPdbAutoLink) {
        prPdb.vaPoints = vaVarArrayCreate( sizeof(Point) );
        prPdb.iPGroupStart = (unsigned int *)MALLOC(sizeof(int)*( iNumPdbResidues + 1) );
        prPdb.iPGroupStart[0] = 0;
    }
    int iDuplicates = 0;
    int iResIndex = -1;
    for (int iAtom=0; iAtom<iVarArrayElementCount(prPdb.vaAtomRecs); iAtom++) {
        ATOMNAMEt *anAtom = PVAI( prPdb.vaAtomRecs, ATOMNAMEt, iAtom);
        if (anAtom->iResNameIndex != iResIndex) {
            iResIndex = anAtom->iResNameIndex;
            rnRes = PVAI( prPdb.vaResidues, RESIDUENAMEt, anAtom->iResNameIndex);
            if (GDefaults.bPdbAutoMatch || GDefaults.bPdbAutoLink) {
                prPdb.iPGroupStart[iResIndex] = iVarArrayElementCount(prPdb.vaPoints);
            }
        }
        // Exclude ions (atom name = resName), water, and hydrogen in crosslink analysis
        if ((GDefaults.bPdbAutoMatch || GDefaults.bPdbAutoLink)
                && anAtom->iElement != HYDROGEN
                && strcmp(anAtom->sName, rnRes->sName)
                && strcmp("HOH", rnRes->sName) // FIXME: better water matching, use SOLVENT template names!
                && strcmp("WAT", rnRes->sName) // FIXME: better water matching, use SOLVENT template names!
                ) {
            // Not water or hydrogen, add to neighbor point lookup grid array:
            Point point;
            point.x = anAtom->x;
            point.y = anAtom->y;
            point.z = anAtom->z;
            point.group = iResIndex;
            point.member = iAtom;
            VarArrayAdd( prPdb.vaPoints, (GENP)&point );
        }

        IX_REC rec = { (IX_RECPOS)anAtom };
        ATOMKEYt *key = (ATOMKEYt *)rec.key;
        // XXX Drop ChainID, ResID from unique key if they wll not be used
        if (!GDefaults.bPdbKeepChainId && !GDefaults.bPdbUseLinkRecords) {
            key->resSeq=iResIndex;
            memset(key->chainID,0,sizeof(key->chainID)+sizeof(key->cICode)+sizeof(key->name));
        } else {
            key->resSeq = rnRes->iPdbSequence;
            if ( (key->chainID[0] = rnRes->sChainId[0]) ) key->chainID[1] = rnRes->sChainId[1];
            else key->chainID[1]=0; // double NUL for blank chain
            key->cICode = rnRes->cICode;
            memset(key->name,0,sizeof(key->name));
        }
        strcpy(key->name,anAtom->sName);
        if ( add_key( &rec,  &prPdb.ixAtomIndex ) != IX_OK ) {
            if (iDuplicates++ < 50) {
                VP0("-- residue %d: duplicate [%4s %2.2s%4d%c] atom\n",
                        anAtom->iResNameIndex, key->name, key->chainID,
                             key->resSeq, key->cICode );
            }
        }

    }
    // add array sentinel for non-bond search grid points
    if (GDefaults.bPdbAutoMatch || GDefaults.bPdbAutoLink) {
        prPdb.iPGroupStart[iResIndex+1] = iVarArrayElementCount(prPdb.vaPoints);
    }

    if ( iDuplicates ) {
        VPWARN("Atom names in each residue should be unique. %d duplicate atoms found.\n",iDuplicates );
        VP0("     (Same-name atoms are handled by using the first\n" );
        VP0("      occurrence and by ignoring the rest.\n" );
        VP0("      Many instances of duplicate atom names usually come\n" );
        VP0("      from alternate conformations in the PDB file.)\n\n" );
    }
    if (GDefaults.bPdbAutoLink || GDefaults.bPdbAutoMatch ) {
        prPdb.ngBondGrid = neighbor_grid_setup( PVAI(prPdb.vaPoints, Point, 0),
                iVarArrayElementCount(prPdb.vaPoints), prPdb.iPGroupStart, iNumPdbResidues,
                MAX_BOND_LENGTH * GDefaults.dPdbLinkCovalentCutoff ); // max expected bond length * cutoff multiplier

    }
    if (!GDefaults.bPdbAutoMatch) {

        // Use vaUnits, resName and PdbMap to create RESIDUE array
        zPdbConvertNamesAndSequenceNumbers( &prPdb );

        if (vaUnits) {
            int     mismatch, total = 0;
            /*
             *  loadPdbUsingSeq: see if residues match
             */
            VP0("  matching pdb residues -> sequence template\n" );
            VP0("\tres\tpdb\ttemplate\n" );
            for (i=0; i<iVarArrayElementCount(vaUnits); i++) {
                if ( ! strstr( (*PVAI( vaUnits, UNIT, i ))->cHeader.sName,
                               PVAI(prPdb.vaResidues, RESIDUENAMEt, i)->sName) )
                        mismatch = 1;
                else
                        mismatch = 0;
                VP0("\t%d%s\t%s\t%s\n", i+1, (mismatch ? "*" : ""),
                        PVAI(prPdb.vaResidues, RESIDUENAMEt, i)->sName,
                        (*PVAI( vaUnits, UNIT, i ))->cHeader.sName );
                total += mismatch;
            }
            if (total) {
                    VP0("  * = possible mismatch; total %d\n", total );
                    VP0("      (i.e. pdb name not a substring of template)\n\n");
            }
        }
    }

    zPdbCreateUnit(&prPdb);
    if (prPdb.fpPatchFileOut) fclose(prPdb.fpPatchFileOut);

                /* Build the symmetry related monomers */

    if (prPdb.bBIOMT || prPdb.bNCS || prPdb.bSymmOps) {
        if (! iVarArrayElementCount( prPdb.vaMatrices )) {
            VP0("Not expanding %s symmetry, no symmetry operations defined.\n",
                    prPdb.bSymmOps ? "Spacegroup CRYST1" :
                    prPdb.bBIOMT ? "Biomolecule BIOMT" : "NCS MTRIXn");
        } else {
            VP0("Expanding %s symmetry\n", prPdb.bSymmOps ? "Spacegroup CRYST1" :
                        prPdb.bBIOMT ? "Biomolecule BIOMT" : "NCS MTRIXn");
            zPdbCreateSymmetryRelatedMonomers( &prPdb );
        }
    }


                /* Clean up */

    VarArrayDestroy(&prPdb.vaResidues);
    VarArrayDestroy(&prPdb.vaMatrices);
    VarArrayDestroy(&prPdb.vaAtomRecs);
    if (prPdb.vaUnits && !vaUnits)  // vaUnits gets allocated in old-style PDB processing
        VarArrayDestroy(&prPdb.vaUnits);
    if (prPdb.vaLinkRecs)
        VarArrayDestroy(&prPdb.vaLinkRecs);
    destroy_index(&prPdb.ixAtomIndex );
    if (prPdb.vaAtoms) VarArrayDestroy(&prPdb.vaAtoms);
    if (prPdb.vaConectRecs) VarArrayDestroy(&prPdb.vaConectRecs);
    if (prPdb.vaPoints) VarArrayDestroy(&prPdb.vaPoints);
    if (prPdb.ngBondGrid) neighbor_grid_free(prPdb.ngBondGrid);
    if (prPdb.ixResMap.root) destroy_index(&prPdb.ixResMap);
    if (prPdb.iPGroupStart) FREE( prPdb.iPGroupStart );
    if (bFormatCIF) ndb_cif_close();

    VariableSet( "PDB_UNIT", (OBJEKT)prPdb.uUnit );
    ContainerSetName(prPdb.uUnit, "default_name");
    VPTRACEEXIT("uPdbRead" );
    return  prPdb.uUnit ;
}

