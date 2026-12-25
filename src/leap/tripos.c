/*
 *  File:   tripos.c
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
 *  Description:
 *      Code to read TRIPOS files from SYBYL.
 */

/*        Modifications
 *        Mason Louchart  (2011)
 *        Universite de Picardie - Jules Verne, Amiens
 *        http://q4md-forcefieldtools.org
 *
 *        mol3 file format
 */

#include    "basics.h"
#include    "classes.h"
#include    "tripos.h"
#include    "parmLib.h"
#include    <assert.h>

/*
 *  uTriposReadUnit
 *
 *  Author: Christian Schafmeister (1991)
 *
 *  Read a single UNIT from the TRIPOS file.
 *  Return the UNIT, or NULL if nothing was read.
 */
UNIT uTriposReadUnit(FILE *fIn)
{
    STRING sLine;
    int iAtoms;
    VARARRAY vaAtoms = NULL;
    VARARRAY vaResidues = NULL;
    UNIT uUnit;
    STRING sUnitName;
    int iRet;
    double dX, dY, dZ;
    STRING sType, sMolType;
    int iResidue;
    STRING sTemp;
    VECTOR vPos;
    int iIndex, iA, iB;
    ATOM aA, aB;
    int iOrder;
    bool bGotIt;
    int iFileAtoms = 0;
    int iFileBonds = 0;
    int iFileSubstructures = 0;
    int i;
    double dCharge;
    STRING sName, sFlags;
    STRING sOrder;
    int iRootAtom;
    STRING sCmd;
    int iElement;//, iTag, iDummy;
    STRING sMol3="none";
#define TRIPOS_MOLECULE     "@<TRIPOS>MOLECULE"
#define TRIPOS_ATOM     "@<TRIPOS>ATOM"
#define TRIPOS_BOND     "@<TRIPOS>BOND"
#define TRIPOS_SUBSTRUCTURE "@<TRIPOS>SUBSTRUCTURE"
#define AMBER_HEADTAIL  "@<TRIPOS>HEADTAIL"
#define AMBER_RESIDUECONNECT  "@<TRIPOS>RESIDUECONNECT"

/*
fgets a line, skipping whitespace only lines and converting control
characters to spaces; then scan that line; do fail on eof or error.
see below for usage examples.
*/
#define T_FSCANF( iret,f,s,ss,fail) { \
              char *r ;\
              int  isallwhite = 1 ;\
              while(1) { ;\
                  r = fgets( s, sizeof(s), fIn ) ;\
                  if (r == NULL) fail ;\
                  for( ; *r != '\0' ; ++r ) { ;\
                      if ( isspace(*r) ) continue ;\
                      if ( isprint(*r) ) { isallwhite=0; continue; } ;\
                      if ( iscntrl(*r) ) { ;\
                          *r = ' ' ;\
                          VPWARN("Control character read; " \
                              "it was converted to a space!\n" ) ;\
                      } ;\
                  } ;\
                  if ( ! isallwhite ) break ;\
              } ;\
              iret=sscanf ss ; }

    /* Search for the TRIPOS_MOLECULE string */

    bGotIt = false;
    while ( !feof(fIn) && !ferror(fIn) ) {
        T_FSCANF(iRet, fIn, sLine, (sLine, "%s", sCmd), break);
        if (strcmp(sCmd, TRIPOS_MOLECULE) == 0) {
            bGotIt = true;
            break;
        }
    }
    if (!bGotIt) {
        VPFATAL( "Invalid MOL2 format.\n"
                "Cannot find case sensitive record type indicator: %s\n",
                TRIPOS_MOLECULE );
        goto FAIL;
    }

    /* Read the UNITs name */

    uUnit = (UNIT) oCreate(UNITid);
    T_FSCANF(iRet, fIn, sLine, (sLine, "%s", sUnitName), goto READFAIL);
    VP0("Reading MOLECULE named %s", sLine);
    ContainerSetName(uUnit, sUnitName);
    MESSAGE("Reading unit: %s\n", sUnitName);
    T_FSCANF(iRet, fIn, sLine,
             (sLine, "%d %d %d", &iFileAtoms, &iFileBonds,
              &iFileSubstructures), goto READFAIL);
    MESSAGE("Number of atoms: %d\n", iFileAtoms);
    MESSAGE("Number of bonds: %d\n", iFileBonds);
    MESSAGE("Number of substructures: %d\n", iFileSubstructures);
    if (!fgets(sLine,sizeof(sLine),fIn)) goto READFAIL;
    sscanf(sLine, "%s", sMolType);
    if (!fgets(sLine,sizeof(sLine),fIn)) goto READFAIL;
    sscanf(sLine, "%s", sFlags);
    if (!fgets(uUnit->sDescription,sizeof(uUnit->sDescription),fIn)) goto READFAIL;
    StringTrim(uUnit->sDescription);
    bool bElements = strstr(sFlags,"element_types");
    bool bAmberType = strstr(sFlags,"amber_types");

    /* Search for the TRIPOS_ATOM string */

    bGotIt = false;
    while ( !feof(fIn) && !ferror(fIn) ) {
        T_FSCANF(iRet, fIn, sLine, (sLine, "%s", sCmd), break);
        if (strcmp(sCmd, TRIPOS_ATOM) == 0) {
            bGotIt = true;
            break;
        }
    }
    if (!bGotIt) {
        VPFATAL("Invalid MOL2 format.\n"
                "Cannot find case sensitive record type indicator: %s\n",
                TRIPOS_ATOM );
        goto FAIL;
    }

    /* Read in the ATOM records */

    vaAtoms = vaVarArrayCreate(sizeof(ATOM));

    for (i = 0; i < iFileAtoms; i++) {
        dCharge = 0.0;
        T_FSCANF(iRet, fIn, sLine,
                 (sLine, "%d %s %lf %lf %lf %s %d %s %lf", &iIndex, sName,
                  &dX, &dY, &dZ, sType, &iResidue, sTemp, &dCharge), goto READFAIL); // optional comment
        if (iRet != 9) {  // FIXME: actually 6 are valid
            VPFATAL("Invalid MOL2 format.\n"
                    "Incorrect number of items in atom record.\n" );
            goto FAIL;
        }

        /* don't allow the residue number to be greater than no. of
           substructures, nor less than 1:   */
        iResidue = iResidue > iFileSubstructures ? iFileSubstructures : iResidue;
        iResidue = iResidue < 1 ? 1 : iResidue;

        MESSAGE(" Atom: %s\n", sName);
        ATOM aAtom = (ATOM) oCreate(ATOMid);
        ContainerSetName(aAtom, sName);
        AtomSetTempInt(aAtom, iResidue);
        VectorDef(&vPos, dX, dY, dZ);
        AtomSetPosition(aAtom, vPos);

        if (bElements) { // Flag indicates Elements in type column
            iElement = iElementNumber(sType);
        } else if (bAmberType) { // Flag indicates AMBER types in type column
            iElement = iElementNumberFromType(sType);
        } else { // Else this may have TRIPOS types or MCPB.py or other
            // if name begins with upper+lower atom name, assume full 2-letter element, accurate translation
            if (!(sName[0] & 0x20) && (sName[1] & 0x20)) {
                iElement = iElementNumberFromName(sName);
            } else {
                iElement = iElementNumberFromType(sType);
                // If element from type fails, try to use name but prioritize 1-letter elements
                if (iElement == NOELEMENT) iElement = iElementNumberFromName( (char[]){ sName[0], '\0' });
                if (iElement == NOELEMENT) iElement = iElementNumberFromName( sName );
            }
            // Lastly, try to lookup type name as AMBER atom name
            if (iElement == NOELEMENT) iElement = iElementNumberFromName(sType);
        }
        if (iElement == NOELEMENT)
            VPWARN("Mol2: Could not determine element for atom name=%s, type=%s\n",sName,sType);
        AtomSetElement(aAtom, iElement);
        AtomSetType(aAtom, sType);
        AtomSetCharge(aAtom, dCharge);
        VarArrayAdd(vaAtoms, (GENP) & aAtom);
    }
    iAtoms = iVarArrayElementCount(vaAtoms);
    assert( iAtoms == iFileAtoms );

    /* Read the TRIPOS_BOND string */

    T_FSCANF(iRet, fIn, sLine, (sLine, "%s", sCmd), goto READFAIL);
    if (strcmp(sCmd, TRIPOS_BOND) != 0) {
        VPFATAL("Invalid MOL2 format.\n"
                "Cannot find case sensitive record type indicator: %s\n",
                TRIPOS_BOND );
        goto FAIL;
    }

    /* Read in the BOND records */

    for (i = 0; i < iFileBonds; i++) {
        T_FSCANF(iRet, fIn, sLine,
                 (sLine, "%d %d %d %s", &iIndex, &iA, &iB, sOrder), goto READFAIL);
        if (iRet != 4) {
            VPFATAL("Invalid MOL2 format.\n"
                    "Incorrect number of items in bond record.\n" );
            goto FAIL;
        }

        MESSAGE(" Bond %d - %d\n", iA, iB);
        if (iA > iAtoms || iB > iAtoms) {
            VPFATAL("Invalid MOL2 format.\n"
                    "Cannot form bond between atoms %d and %d.\n", iA, iB );
            goto FAIL;
        } else {
            aA = *PVAI(vaAtoms, ATOM, iA - 1);
            aB = *PVAI(vaAtoms, ATOM, iB - 1);
            StringLower(sOrder);
            iOrder = BONDSINGLE;
            if (strcmp(sOrder, "1") == 0) {
                iOrder = BONDSINGLE;
            } else if (strcmp(sOrder, "2") == 0) {
                iOrder = BONDDOUBLE;
            } else if (strcmp(sOrder, "3") == 0) {
                iOrder = BONDTRIPLE;
            } else if (strcmp(sOrder, "ar") == 0) {
                iOrder = BONDAROMATIC;
            } else if (strcmp(sOrder, "am") == 0) {
                iOrder = BONDAROMATIC;
            }
            AtomBondToOrder(aA, aB, iOrder);
        }
    }

    /* Read the RESIDUE stuff */

    if( iFileSubstructures ){
        bool bWarnSubstType = false;
        T_FSCANF(iRet, fIn, sLine, (sLine, "%s", sCmd), goto READFAIL);
        if (strcmp(sCmd, TRIPOS_SUBSTRUCTURE) != 0) {
            VPFATAL("Invalid MOL2 format.\n"
                    "Cannot find case sensitive record type indicator: %s\n",
                    TRIPOS_SUBSTRUCTURE );
            goto FAIL;
        }

        vaResidues = vaVarArrayCreate(sizeof(RESIDUE));
        for (i = 0; i < iFileSubstructures; i++) {
            char sSubstName[16], sSubstType[16], sChain[16], sResType[16];
            int iDictType = 0, iInterBonds = 0;
            const char cSybylLibType[4] = { RESTYPELIGAND, RESTYPEPROTEIN,
                                          RESTYPENUCLEIC, RESTYPESACCHARIDE };
            T_FSCANF(iRet, fIn, sLine,
                     (sLine, "%d%s%d%s%d%s%s%d%s", &iIndex, sSubstName, &iRootAtom, sSubstType,
                                &iDictType, sChain, sResType, &iInterBonds, sFlags),
                      // and followed by optional Comment string
                     goto READFAIL);
            if (!bWarnSubstType && strcmp(sSubstType,"RESIDUE") && strcmp(sSubstType,"****")) {
                VPWARN("Mol2 <TRIPOS>SUBSTRUCTURE:subst_type is %s, expected RESIDUE\n",sSubstType);
                bWarnSubstType = true;
            }
            if (iRet < 8) {
                VPFATAL("Invalid MOL2 format.\n"
                        "Incorrect number of items in substructure record.\n" );
                goto FAIL;
            }

            MESSAGE(" Substructure: %s\n", sSubstName);
            RESIDUE rRes = (RESIDUE) oCreate(RESIDUEid);
            // If resType is defined and not "ROOT", use it for residue name
            if (strcmp(sResType,"ROOT") && strcmp(sResType,"****")) ContainerSetName(rRes, sResType);
            else ContainerSetName(rRes, sSubstName);

            ContainerSetSequence(rRes, iIndex);
            if (iDictType >= 0 && iDictType<4) ResidueSetType(rRes,cSybylLibType[iDictType]);
            else if (iDictType > ' ' && iDictType <= 'z') ResidueSetType(rRes, (char)iDictType);
            else ResidueSetType(rRes,RESTYPELIGAND);
            if (strcmp(sChain,"****")) ResidueSetChainId(rRes,sChain);
            VarArrayAdd(vaResidues, (GENP) & rRes);
        }
    } else {

        vaResidues = vaVarArrayCreate(sizeof(RESIDUE));
        RESIDUE rRes = (RESIDUE) oCreate(RESIDUEid);
        ContainerSetName(rRes, sUnitName);
        ContainerSetSequence(rRes, iIndex);
        VarArrayAdd(vaResidues, (GENP) & rRes);
    }

    /* Connect everything together */
    MESSAGE(" Building the UNIT\n" );

    /* Put the ATOMs within the RESIDUES */

    for (i = 0; i < iVarArrayElementCount(vaAtoms); i++) {
        ATOM aAtom = *PVAI(vaAtoms, ATOM, i);
        iResidue = iAtomTempInt(aAtom);
        RESIDUE rRes = *PVAI(vaResidues, RESIDUE, iResidue - 1);
        ContainerAdd((CONTAINER) rRes, (OBJEKT) aAtom);
        DEREF(aAtom);
    }

/*_____________________________________________________________________________
|                                                                              |
|       Author: Mason Louchart (2011)                                          |
|       http://q4md-forcefieldtools.org                                        |
|       Universite de Picardie - Jules Verne, Amiens                           |
|                                                                              |
|       Tutorial available at                                                  |
|       http://q4md-forcefieldtools.org/Tutorial/leap-mol3.php                 |
|                                                                              |
|       If the AMBER_HEADTAIL tag is read, the rest of the information is      |
|       read (mol3File: head and tail)                                         |
|_____________________________________________________________________________*/
// NOTE: HEAD,TAIL is only relevant to template residues, HEAD,TAIL us a
// property of the parent UNIT and is lost upon polymer assembly
    fgets(sMol3,sizeof(sMol3),fIn);
    if ( strncmp(sMol3,AMBER_HEADTAIL,sizeof(AMBER_HEADTAIL)) == 0 ){
        /* Set the Head and Tail */
        for (int iLineNumber=1; iLineNumber<=2; iLineNumber++){
            int iHeadTailParentNumber;
            STRING sHeadTailName;
            fscanf(fIn, "%s %d", sHeadTailName, &iHeadTailParentNumber);
            if (!iHeadTailParentNumber) continue;
            if (!strcmp(sHeadTailName,"0")) continue;
            RESIDUE rRes = *PVAI(vaResidues, RESIDUE, iHeadTailParentNumber - 1);
            ATOM aAtom = ATOM_from(cContainerFindName(CONTAINER_from(rRes), ATOMid, sHeadTailName ));
            if (!aAtom) continue; // warn if not found?
            if (iLineNumber == 1) UnitSetHead(uUnit, aAtom);
            else UnitSetTail(uUnit, aAtom);
        }
#if 0
            for (AtomNumber = 0; AtomNumber < iVarArrayElementCount(vaAtoms); AtomNumber++){
                ATOM aShortLived = *PVAI(vaAtoms, ATOM, AtomNumber);
                ResSequenceNumber = iContainerSequence(cContainerWithin(aShortLived));
                if ( ResSequenceNumber == HeadTailParentNumber ){
                    if ( strcmp(aShortLived->cHeader.sName, HeadTailName) == 0 ){
                        if (LineNumber == 1){
                            UnitSetHead(uUnit, aShortLived);
                        }
                        else {
                            UnitSetTail(uUnit, aShortLived);
                        }
                    }
                }
            }
        }
#endif
        fseek(fIn, 1, SEEK_CUR);

/*_____________________________________________________________________________
|                                                                              |
|       Author: Mason Louchart (2011)                                          |
|       http://q4md-forcefieldtools.org                                        |
|       Universite de Picardie - Jules Verne, Amiens                           |
|                                                                              |
|       Tutorial available at                                                  |
|       http://q4md-forcefieldtools.org/Tutorial/leap-mol3.php                 |
|                                                                              |
|       If the AMBER_RESIDUECONNECT tag is read, the rest of the information   |
|       is read (mol3File: residue connects)                                   |
|_____________________________________________________________________________*/

        fgets(sMol3,sizeof(sMol3),fIn);
        if ( strncmp(sMol3,AMBER_RESIDUECONNECT,sizeof(AMBER_RESIDUECONNECT)) == 0 ){
            STRING ConnectName[6];
            for (int j=0;j<6;j++) ConnectName[j][0]=0;

            /* Set residues connects */
            for (i=0; i < iVarArrayElementCount(vaResidues); i++){
                int iResNumber;
                fscanf(fIn, "%d %s %s %s %s %s %s",&iResNumber, ConnectName[0], ConnectName[1],
                    ConnectName[2], ConnectName[3], ConnectName[4], ConnectName[5]);
                RESIDUE rRes = *PVAI(vaResidues, RESIDUE, i);
                for (int j=0; j<=5; j++){
                    if (ConnectName[j][0]==0) continue;
                    if (strcmp(ConnectName[j],"0")) continue;
                    ATOM aAtom = ATOM_from(cContainerFindName(CONTAINER_from(rRes),
                                 ATOMid, ConnectName[j] ));
                    if (!aAtom) continue; // warn if not found?
                    ResidueSetConnectAtom(rRes,j,aAtom);
#if 0
                    for (AtomNumber=0; AtomNumber < iVarArrayElementCount(vaAtoms); AtomNumber++){
                            ATOM aShortLived = *PVAI(vaAtoms, ATOM, AtomNumber);
                            ResSequenceNumber = iContainerSequence(cContainerWithin(aShortLived));
                            if ( ResSequenceNumber==ResNumber ){
                                if ( strcmp(aShortLived->cHeader.sName, ConnectName[j]) == 0 ){
                                    ResidueSetConnectAtom(rRes,j,aShortLived);
                                }
                            }
                        }
                    }
#endif
                }
            }
        }
    }

    /* Put the RESIDUES within the UNIT */

    for (i = 0; i < iVarArrayElementCount(vaResidues); i++) {
        RESIDUE rRes = *PVAI(vaResidues, RESIDUE, i);
        ContainerAdd((CONTAINER) uUnit, (OBJEKT) rRes);
        DEREF(rRes);
    }
    VarArrayDestroy(&vaAtoms);
    VarArrayDestroy(&vaResidues);

    return uUnit;

  READFAIL:
    VPFATAL("Error during reading of MOL2 file.\n" );
  FAIL:
    /* Destroy everything */
    if (vaAtoms) {
        for (i = 0; i < iVarArrayElementCount(vaAtoms); i++) {
            ATOM aAtom = *PVAI(vaAtoms, ATOM, i);
            Destroy((OBJEKT *) & aAtom);
        }
        VarArrayDestroy(&vaAtoms);
    }
    if (vaResidues) {
        for (i = 0; i < iVarArrayElementCount(vaResidues); i++) {
            RESIDUE rRes = *PVAI(vaResidues, RESIDUE, i);
            Destroy((OBJEKT *) & rRes);
        }
        VarArrayDestroy(&vaResidues);
    }
    VPFATALDELAYEDEXIT("Last line read: %s", sLine );
    return NULL;
}
