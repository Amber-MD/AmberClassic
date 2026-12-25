/*
 *      File:  mol2File.c based on pdbFile.c 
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
 *   mol2File.c      based on pdbFile.c
 * 
 *      Christine Cezard (2007)
 *
 *     Universite de Picardie - Jules Verne, Amiens
 *     http://q4md-forcefieldtools.org
 *
 *      Description:
 *              Writes a Mol2 file
 */

#include        <limits.h>
#include        <stdio.h>

#include        "basics.h"

#include        "classes.h"
#include        "dictionary.h"
#include        "database.h"
#include        "pdb.h"
#include        "varArray.h"
#include        "avl.h"
#include        "sort.h"
#include        "matrix.h"
#include        "model.h"
#include        "minimizer.h"
#include        "leap.h"
#include        "defaults.h"
#include        "atom.h"
#include        "tripos.h"
#include        "parmLib.h"
#include        "unitio.h"



                /* MOL2WRITEt is used to store data for writing Mol2 files */

typedef struct {
    FILE *fPdbFile;
    int iRecordNumber;
    int iResidueSeq;
    STRING sResidueName;
} MOL2WRITEt;

static void zMol2FileBegin(MOL2WRITEt * pwPFile, FILE * fOut)
{
    pwPFile->fPdbFile = fOut;
    pwPFile->iRecordNumber = 1;
    pwPFile->iResidueSeq = 1;
}

void zMol2FileWriteAtomRecord(MOL2WRITEt * pwPFile, ATOM aAtom, bool bWriteElement)
{
STRING sElement;
    fprintf(pwPFile->fPdbFile, "%3d %-4.4s %11.6f %11.6f %11.6f %-4.4s %2d %-5.5s %8.4f ****",
            pwPFile->iRecordNumber++,
            sContainerName((CONTAINER) aAtom),
            dVX(&vAtomPosition(aAtom)),
            dVY(&vAtomPosition(aAtom)),
            dVZ(&vAtomPosition(aAtom)),
            bWriteElement ? sElementName(iAtomElement(aAtom),sElement) : sAtomType(aAtom),
            pwPFile->iResidueSeq,
            pwPFile->sResidueName,
            dAtomCharge(aAtom));
}


static void zMol2FileWriteContainer(MOL2WRITEt * pwPFile, CONTAINER cCont,
                                    bool bWriteElement)
{
    const int RESIDUE_NAME_LENGTH = 4;
    LOOP lContents;
    ATOM aAtom;

    StringCopyMax(pwPFile->sResidueName,sContainerName(cCont),RESIDUE_NAME_LENGTH);
    if (strlen(sContainerName(cCont)) > RESIDUE_NAME_LENGTH) {
        VP0(" Truncating residue name for Mol2 format: %s -> %s\n",
             sContainerName(cCont), pwPFile->sResidueName);
    }
    /*   } 
     */
    if (iObjectType(cCont) == ATOMid) {
        zMol2FileWriteAtomRecord(pwPFile, (ATOM) cCont, bWriteElement);
        pwPFile->iResidueSeq++;
    } else if (iObjectType(cCont) == RESIDUEid) {
        RESIDUE rRes = (RESIDUE) cCont;
        pwPFile->iResidueSeq = rRes->iTemp;
        if (pwPFile->iResidueSeq == 0)
            pwPFile->iResidueSeq = 1;
        lContents = lLoop((OBJEKT) cCont, DIRECTCONTENTSBYSEQNUM);
        while ((aAtom = (ATOM) oNext(&lContents))) {
            zMol2FileWriteAtomRecord(pwPFile, aAtom, bWriteElement);
        }
    } else if (iObjectType(cCont) == MOLECULEid) {
        lContents = lLoop((OBJEKT) cCont, ATOMS);
        while ((aAtom = (ATOM) oNext(&lContents))) {
            zMol2FileWriteAtomRecord(pwPFile, aAtom, bWriteElement);
        }
        pwPFile->iResidueSeq++;
    }
}

static char *zMol2FileWriteResidueContainer(MOL2WRITEt * pwPFile,
                                            CONTAINER cCont)
{
    const int RESIDUE_NAME_LENGTH = 3;
    char *cPTemp;

    cPTemp = sContainerName(cCont);
    memcpy(pwPFile->sResidueName, cPTemp, RESIDUE_NAME_LENGTH);
    /* The intentional side effect is to truncate long names. */
    pwPFile->sResidueName[RESIDUE_NAME_LENGTH] = '\0';
    if (strlen(cPTemp) > RESIDUE_NAME_LENGTH) {
        VP0(" Truncating residue name for PDB format: %s -> %s\n",
             sContainerName(cCont), pwPFile->sResidueName);
    }

    return (sContainerName(cCont));
}


void Mol2Write(FILE * fOut, UNIT uUnit, bool bWriteElement)
{
    int iResidueCount, iAtomCount = 0, iBondCount, iCount;
    LOOP lContents, lTemp, lResidues;
    SAVERESIDUEt *srPResidue;
    MOL2WRITEt pwFile;
    STRING sTemp;
    char *sName;
    ATOM aAtom1, aAtom2;
    RESIDUE rRes1;
    bool bPert, bFailedGeneratingParameters;

    zMol2FileBegin(&pwFile, fOut);

/* @<TRIPOS>MOLECULE Bloc */
    fprintf(fOut, "@<TRIPOS>MOLECULE\n");
    iResidueCount = iUnitIOAmberOrderResidues(uUnit);


    strcpy(sTemp, sContainerName((CONTAINER) uUnit));

    iCount = 0;
    bPert = false;
    lTemp = lLoop((OBJEKT) uUnit, BONDS);
    while (oNext(&lTemp) != NULL)
        iCount++;

    iAtomCount = 0;
    lTemp = lLoop((OBJEKT) uUnit, ATOMS);
    while (oNext(&lTemp) != NULL)
        iAtomCount++;

    iBondCount = iCount;

    fprintf(fOut, "%s\n", sTemp);
    fprintf(fOut, "%5d %5d %5d     0     1 \n",
            iAtomCount, iBondCount, iResidueCount);
    fprintf(fOut, "SMALL\n");
    fprintf(fOut, "USER_CHARGES\n");
    fprintf(fOut, bWriteElement?"element_types":"amber_types\n");
    fprintf(fOut, "%s\n", uUnit->sDescription);


/* @<TRIPOS>ATOM Bloc */
    fprintf(fOut, "@<TRIPOS>ATOM\n");

    srPResidue = PVAI(uUnit->vaResidues, SAVERESIDUEt, 0);
    for (int i = 0; i < iResidueCount; srPResidue++, i++) {
        RESIDUE rRes = srPResidue->rResidue;
        rRes->iTemp = i + 1;
        zMol2FileWriteContainer(&pwFile, (CONTAINER) rRes, bWriteElement);
    }
    fprintf(fOut, "@<TRIPOS>BOND\n");

    /* Now generate the connectivity table */
    /* Inspired by zUnitIOBuildTables in unitio.c */

    /*bUnitIOIndexBondParameters(plParameters, uUnit, bPert); */

    iAtomCount = 0;
    lTemp = lLoop((OBJEKT) uUnit, ATOMS);
    while (oNext(&lTemp) != NULL)
        iAtomCount++;

    if (iAtomCount) {
        uUnit->vaAtoms = vaVarArrayCreate(sizeof(SAVEATOMt));
        VarArraySetSize((uUnit->vaAtoms), iAtomCount);
        int i = 0;


        lResidues = lLoop((OBJEKT) uUnit, DIRECTCONTENTSBYSEQNUM);
        while ((rRes1 = (RESIDUE) oNext(&lResidues)) != NULL) {
            UnitDoAtoms(uUnit, NULL, rRes1, &i, &bFailedGeneratingParameters,
                         bPert);
        }
    }

    iCount = 0;
    lTemp = lLoop((OBJEKT) uUnit, BONDS);
    while (oNext(&lTemp) != NULL)
        iCount++;
    uUnit->vaConnectivity = vaVarArrayCreate(sizeof(SAVECONNECTIVITYt));
    VarArraySetSize((uUnit->vaConnectivity), iCount);

    if (iCount) {
        int i = 0;
        lTemp = lLoop((OBJEKT) uUnit, BONDS);
        while (oNext(&lTemp) != NULL) {
            /*LoopGetBond(&lTemp, &aAtom1, &aAtom2); */
            (*(&aAtom1)) = (ATOM) (&lTemp)->oaObj[0];
            (*(&aAtom2)) = (ATOM) (&lTemp)->oaObj[1];
            fprintf(fOut, "%5d %5d %5d %5d\n", ++i,
                    (((CONTAINER) (aAtom1))->iTempInt),
                    (((CONTAINER) (aAtom2))->iTempInt),
                    fAtomFindBondFlags(aAtom1, aAtom2));
        }
    }


    fprintf(fOut, "@<TRIPOS>SUBSTRUCTURE\n");
    srPResidue = PVAI(uUnit->vaResidues, SAVERESIDUEt, 0);
    for (int i = 0, j = 1; i < iResidueCount; srPResidue++, i++) {
        ATOM aAtom;
        RESIDUE rRes = srPResidue->rResidue;
        sName = zMol2FileWriteResidueContainer(&pwFile, (CONTAINER) rRes);
// @<TRIPOS>SUBSTRUCTURE
//       1 DA5             1 RESIDUE    0 **** ROOT      1
//       2 DA             31 RESIDUE    0 **** ROOT      2
//
//
//       ROOT flag is in the resName position, and should come after inter_bonds:
//       2 DA             31 RESIDUE    0 **** DA        2 ROOT  Comment...
//
//• subst_id (integer): Substructure identifier.
//• subst_name (string): Substructure name (e.g., residue or ligand name).
//• root_atom (integer): Atom ID of the substructure's root atom.
//• subst_type (string): One of TEMP, PERM, RESIDUE, GROUP, or DOMAIN.
//• dict_type (integer): Associated dictionary type (often 0 if unused). 1=protein
//• chain (string): Chain identifier (often **** when unspecified).
//• sub_type (string): Chain subtype (often **** when unspecified). --> resName
//• inter_bonds (integer): Number of bonds connecting this substructure to other substructures.
//• status (string): SYBYL status bits (such as ROOT|DICT).
//• comment (string): Optional user-defined note.

        char *sChain = sResidueChainId(rRes);
        if (!sChain[0]) sChain = "****";
        iBondCount = 0;
        for (int iConn = (strchr(RESTYPECLASSPOLYMER,cResidueType(rRes)) ? 0 : 2);
                  iConn<MAXCONNECT; iConn++) {
            if (bResidueConnectUsed(rRes,iConn)) iBondCount++;
        }
        fprintf(fOut, "%7d %4s %14d RESIDUE    0 %4.4s  ROOT %6d\n",
                      i + 1, sName, j, sChain, iBondCount);
        lContents = lLoop((OBJEKT) rRes, DIRECTCONTENTSBYSEQNUM);
        while ((aAtom = (ATOM) oNext(&lContents))) j = j + 1;
    }
}
