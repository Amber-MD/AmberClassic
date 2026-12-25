#include "basics.h"
#include "defaults.h"
#include "classes.h"
#include "objekt.h"
#include "container.h"
#include "unit.h"
#include "residue.h"
#include "vector.h"
#include "octree.h" // DIEL_R*
#include "tools.h" // DEFAULT_DISTANCE_SEARCH

// To add a default option parameter:
// 1. Add an item to the defaultstruct in defaults.h
// 2. If enum type, make option[] enum string and optionDesc[] descriptions
//    -> enum option has type S plus options and optioosDesc set
// 3. Make entry in zSDefaultSettings[] array.
//    type: B=boolean, S=string, I=int, D=double, or C=char
//    sNameLower = lowercase, sName = pretty-print form
// 4. set .defval.integer (all types but D) or .defval.real
//    set options,OptionDesc for enum, with .defval.integer pointing to default enum
//    String type S defult is integer for enum, or empty for plain string
//
//  NOTE:  NULL terminates all entry lists.

defaultstruct GDefaults;

typedef struct {
    int  iType; // B=bool, D=double, I=integer, S=string-enum
    char *sNameLower, *sName;
    void *pValue;
    union {
        double real;
        int integer;
        char *string;
    } defval; // integer for boolean, character, and string-enum types as well
    // direct string default (currently) is always empty. If this changes, may need: char *defval.string
    char **options;    // setting tokens
    char **optionDesc; // full descriptive name
} DefaultSetting;

static char opt_null[]="null";
char *PBRadii_options[] =
     {"bondi", "amber6", "mbondi", "mbondi2", "mbondi3", "sirahrad", "parse", NULL};
char *PBRadii_optionDesc[] =
     {"Bondi radii","Amber6 modified Bondi radii","modified Bondi radii", // FIXME "Modified Bondi radii"
       "H(N)-modified Bondi radii", "ArgH and AspGluO modified Bondi2 radii",
       "Sirah radii", "Parse radii", NULL};
static char *Dielectric_options[] = {opt_null,"constant","distance",NULL};
static char *Dielectric_optionDesc[] = {"Undefined","Constant","Distance",NULL};
static char *PdbConvertResname_options[] = {"standard","keep","variant",NULL};
static char *PdbConvertResname_optionDesc[] = {"Standard names","Retain input names",
                                      "Variant names",NULL };
static char *Molecule_options[] = {"none","reorder","contiguous",NULL};
static char *Molecule_optionDesc[] = {"Original","Reorder atoms","Contiguous molecules only",NULL};

// NOTE: uninitialized values get zero. Most defaults are zero and don't need defaults initialization.
static DefaultSetting
zSDefaultSettings[] = {
    { 'B', "compatible", "Compatible", &GDefaults.bCompatible, .defval.integer=1 },
    { 'B', "pdbwritecharges", "PdbWriteCharges", &GDefaults.pdbwritecharges },
    { 'B', "nocenter", "NoCenter", &GDefaults.bNoCenter },
    { 'B', "reorder_residues", "Reorder_Residues", &GDefaults.bReorderResidues, .defval.integer=1 },
    { 'I', "molecules", "Molecules", &GDefaults.iMolecules, // TODO: .defval.integer=MOLECULES_CONTIGUOUS
               .options = Molecule_options, .optionDesc = Molecule_optionDesc },
    { 'B', "original_cmap_order", "Original_CMAP_Order", &GDefaults.bOrigCMAPOrder, .defval.integer=1 },
    { 'B', "oldprmtopformat", "OldPrmtopFormat", &GDefaults.bOldPrmtopFormat },
    { 'D', "prmtopformat", "PrmtopFormat", &GDefaults.dPrmtopFormat, .defval.real=1.0 },
    { 'B', "prmtop_restraints", "Prmtop_Restraints", &GDefaults.bPrmtopRestraints },
    { 'B', "gibbs", "Gibbs", &GDefaults.bGibbs },
    { 'B', "hybrid36", "Hybrid36", &GDefaults.bPdbHybrid36, .defval.integer=1 },
    { 'B', "keep_input_solvent", "Keep_Input_Solvent", &GDefaults.bKeepInputSolvent, .defval.integer=0 },
    { 'B', "keep_chainid", "Keep_chainId", &GDefaults.bPdbKeepChainId },
    { 'B', "charmm", "Charmm", &GDefaults.bCharmm },
    { 'B', "flexiblewater", "FlexibleWater", &GDefaults.bFlexibleWater },
    { 'B', "deleteextrapointangles", "DeleteExtraPointAngles", &GDefaults.bDeleteExtraPointAngles,
               .defval.integer=1 },
    { 'S', "pbradii", "PB Radii", &GDefaults.iGBparm, .defval.integer=2,
               .options = PBRadii_options, .optionDesc = PBRadii_optionDesc },
    { 'D', "searchdistance", "SearchDistance", &GDefaults.dDSearchDistance,
               .defval.real=DEFAULT_DISTANCE_SEARCH },
    { 'D', "gridspace", "GridSpace", &GDefaults.dGridSpace, .defval.real=1.0 },
    { 'B', "random_orientation", "Random_Orientation", &GDefaults.bRandomOrientation, .defval.integer=0 },
    { 'D', "shellextent", "ShellExtent", &GDefaults.dShellExtent, .defval.real=4.0 },
    { 'D', "dipole_damp_factor", "Dipole Damping Factor", &GDefaults.dDipoleDampFactor },
    { 'D', "scee", "SCEE 1-4 Scale Factor", &GDefaults.dSceeScaleFactor, .defval.real=1.2 },
    { 'D', "scnb", "SCNB 1-4 Scale Factor", &GDefaults.dScnbScaleFactor, .defval.real=2.0 },
    { 'B', "cmap", "CMAP", &GDefaults.bCMAP },
    { 'I', "ipol", "IPOL", &GDefaults.iIPOL },
    { 'S', "dielectric", "Dielectric", &GDefaults.iDielectricFlag, .defval.integer=DIEL_R2,
               .options = Dielectric_options, .optionDesc = Dielectric_optionDesc },
    { 'B', "residueimpropers", "ResidueImpropers", &GDefaults.bResidueImpropers },
    { 'B', "pdb_auto_match","PDB_Auto_Match", &GDefaults.bPdbAutoMatch },
    { 'B', "pdb_match_resmap","PDB_Match_ResMap", &GDefaults.bPdbMatchUseResMap, .defval.integer=1 },
    { 'B', "pdb_auto_link","PDB_Auto_Link", &GDefaults.bPdbAutoLink },
    { 'B', "pdb_match_exact","PDB_Match_Exact", &GDefaults.bPdbExactMatch },
    { 'D', "pdb_link_cutoff","PDB_Link_Cutoff", &GDefaults.dPdbLinkCovalentCutoff, .defval.real=1.2 },
    { 'D', "pdb_crosslink_cutoff","PDB_CrossLink_Cutoff", &GDefaults.dPdbCrosslinkCovalentCutoff,
               .defval.real=1.1 },
    { 'B', "pdb_auto_load","PDB_Auto_Load", &GDefaults.bPdbAutoLoadRes },
    { 'C', "pdb_altloc","PDB_AltLoc", &GDefaults.cPdbAltLocSelect, .defval.integer=(int)'A' },
    { 'B', "pdb_use_link","PDB_Use_LINK", &GDefaults.bPdbUseLinkRecords },
    { 'B', "pdb_use_conect","PDB_Use_CONECT", &GDefaults.bPdbUseConect, .defval.integer=1 },
    { 'B', "pdb_link_ions","PDB_Link_Ions", &GDefaults.bPdbLinkIons },
    { 'B', "pdb_reset_chainids","PDB_Reset_ChainIds", &GDefaults.bPdbResetChainID },
    { 'S', "pdb_convert_resname","PDB_Convert_ResName", &GDefaults.iPdbConvertResName,
               .options = PdbConvertResname_options, .optionDesc = PdbConvertResname_optionDesc  },
    { 'I', "pdb_allow_nonconnect","PDB_Allow_NonConnect", &GDefaults.iPdbAllowNonConnect },
    { 'I', "pdb_read_model","PDB_read_Model", &GDefaults.iPdbReadModel, .defval.integer=-1 },
    { 'B', "pdb_expand_symmetry","PDB_Expand_Symmetry", &GDefaults.bPdbExpandSymm },
    { 'B', "pdb_expand_ncs","PDB_Expand_NCS", &GDefaults.bPdbExpandNCSMt, .defval.integer=1 },
    { 'I', "pdb_expand_biomt", "Pdb_Expand_BioMT", &GDefaults.iPdbReadBioMT },
    { 'd', "pdb_build_rotamers","PDB_Build_Rotamers", &GDefaults.dPdbBuildRotamers },
    { 'B', "cif_read_auth","CIF_Read_auth", &GDefaults.bCIFReadAuth, .defval.integer=1 },
    { 'S', "pdb_patch_file","PDB_Patch_File", &GDefaults.sPdbPatchFilename },
    { 'D', "pdb_bulk_q","PDB_Bulk_Q", &GDefaults.dPdbBulkQ, .defval.real=1.0 },
    { 'B', "prmtop_netcdf","PrmTop_NetCDF", &GDefaults.bPrmtopNetcdf },
    { 'B', "timing","Timing", &GDefaults.bTiming },
    { 'B', "track_files","Track_Files", &GDefaults.bTrackFiles },
    { 0 }
};

void InitializeDefaults(void) {
    for (int i=0; zSDefaultSettings[i].sName; i++) {
        switch (zSDefaultSettings[i].iType) {
            case 'B':
                *((bool*)zSDefaultSettings[i].pValue) = zSDefaultSettings[i].defval.integer;
                break;
            case 'I':
                *((int*)zSDefaultSettings[i].pValue) = zSDefaultSettings[i].defval.integer;
                break;
            case 'C':
                *((char*)zSDefaultSettings[i].pValue) = zSDefaultSettings[i].defval.integer;
                break;
            case 'D':
            case 'd':
                *((double*)zSDefaultSettings[i].pValue) = zSDefaultSettings[i].defval.real;
                break;
            case 'S':
                if (zSDefaultSettings[i].options)
                    *((int*)zSDefaultSettings[i].pValue) = zSDefaultSettings[i].defval.integer;
                else if (zSDefaultSettings[i].defval.string)
                    strcpy((char*)zSDefaultSettings[i].pValue, zSDefaultSettings[i].defval.string);
                else
                    (*((STRING*)zSDefaultSettings[i].pValue))[0] = 0;
                break;
            default:
                VPFATAL("Programming error: invalide default type '%c'\n", zSDefaultSettings[i].iType);
        }
    }
}

OBJEKT
SetDefault(char *sParam, OBJEKT oValue) {
STRING sParamLower;
int iOptIndex;
        strcpy(sParamLower,sParam);
        StringLower(sParamLower);
        iOptIndex = -1;
        for (int i=0; zSDefaultSettings[i].sName; i++) {
            if (!strcmp(zSDefaultSettings[i].sNameLower,sParamLower) ||
                // special case for scee, scnb
                (sParamLower[0]=='s' && sParamLower[1]=='c' && !strncmp(zSDefaultSettings[i].sNameLower,sParamLower,4))) {
                iOptIndex=i;
                break;
            }
        }
        if (iOptIndex < 0) {
            VPFATAL("Default setting \"%s\" not found.\n",sParam);
            return NULL;
        }
        int iType = iObjectType(oValue);
        double dValue = ( iType == ODOUBLEid ) ? dODouble(oValue) : 0.0;
        double intpart;
        modf(dValue, &intpart);
        int iValue = (int)intpart;
        int iOptionValue = -1;
        char *sValue = NULL;
        bool bValue = false;
        if (iType == OSTRINGid) {
            sValue = sOString(oValue);
            if (!strcmp("?",sValue)) {
                OBJEKT oResult;
                switch (zSDefaultSettings[iOptIndex].iType) {
                case 'B':
                    dValue = (double) *((bool*)zSDefaultSettings[iOptIndex].pValue);
                    break;
                case 'I':
                    dValue = (double) *((int*)zSDefaultSettings[iOptIndex].pValue);
                    break;
                case 'D':
                case 'd':
                    dValue = *((double*)zSDefaultSettings[iOptIndex].pValue);
                    break;
                case 'C':
                    oResult = (OBJEKT) oCreate(OSTRINGid);
                    {
                        char str[2];
                        str[0] = *((char*)zSDefaultSettings[iOptIndex].pValue);
                        str[1] = 0;
                        OStringDefine( (OSTRING)oResult, strdup(str) );
                    }
                    return oResult;
                    break;
                case 'S':
                    iValue = *((int*)zSDefaultSettings[iOptIndex].pValue);
                    oResult = (OBJEKT) oCreate(OSTRINGid);
                    OStringDefine( (OSTRING)oResult, zSDefaultSettings[iOptIndex].options[iValue] );
                    return oResult;
                    break;
                }
                oResult = (OBJEKT) oCreate(ODOUBLEid);
                ODoubleSet( (ODOUBLE)oResult, dValue );
                return oResult;
            }
        }

        // Special case: IPOL can only be set once
        if ( !strcmp( sParamLower,"ipol") && GDefaults.iIPOLset > 0 ) {
            VPWARN("IPOL has already been set to %i in frcmod/parm.dat.\n",
                            GDefaults.iIPOL);
            VP0("Please change the setting in frcmod/parm.dat.\n");
            return NULL;
        }


        switch (zSDefaultSettings[iOptIndex].iType) {
        case 'B':
            if ( iType == OSTRINGid && (!strcasecmp( sValue, "on" ) || !strcasecmp(sValue,"true")))
                bValue = true;
            else if ( iType == OSTRINGid && (!strcasecmp( sValue, "off" ) || !strcasecmp(sValue,"false")))
                bValue = false;
            else if ( iType == ODOUBLEid && dValue != 0.0 )
                bValue = true;
            else if ( iType == ODOUBLEid && dValue == 0.0 )
                bValue = false;
            else {
                VPFATAL("Set %s: value must be 'on'/'true'/1 or 'off'/'false'/0\n",zSDefaultSettings[iOptIndex].sName);
                return NULL;
            }
            *((bool*)zSDefaultSettings[iOptIndex].pValue) = bValue;
            break;
        case 'D':
            if (dValue < 0.0) {
                dValue = zSDefaultSettings[iOptIndex].defval.real;
                VPWARN("set default: %s value must be greater than 0; resetting to %g\n",
                       zSDefaultSettings[iOptIndex].sName, dValue);
            }
            /* fall-through */
        case 'd': // small d = signed OK
            if ( iType != ODOUBLEid ) {
                VPFATAL("Set %s: value must be a number\n",zSDefaultSettings[iOptIndex].sName);
                return NULL;
            }
            *((double*)zSDefaultSettings[iOptIndex].pValue) = dValue;
            break;
        case 'I':
            if ( iType != ODOUBLEid || dValue != (double)iValue ) {
                VPFATAL("Set %s: value must be an integer\n",zSDefaultSettings[iOptIndex].sName);
                return NULL;
            }
            if ( !strcmp( sParamLower, "ipol") && ( iValue < 0 || iValue > 4 ) ) {
                 iValue = zSDefaultSettings[iOptIndex].defval.integer;
                 VPWARN("Only IPOL = 0 to 4 is supported; resetting IPOL to %d.\n",iValue);
            }
            *((int*)zSDefaultSettings[iOptIndex].pValue) = iValue;
            break;
        case 'C':
            if ( iType != OSTRINGid || (iType == OSTRINGid && strlen(sValue) != 1) ) {
                VPFATAL("Set %s: value must be a single character\n",zSDefaultSettings[iOptIndex].sName);
                return NULL;
            }
            *((char*)zSDefaultSettings[iOptIndex].pValue) = sValue[0];
            break;
        case 'S':
            if ( iType != OSTRINGid) {
                VPFATAL("Set %s: value must be an string\n",zSDefaultSettings[iOptIndex].sName);
                return NULL;
            }
            // Can be raw string or named enum
            if (zSDefaultSettings[iOptIndex].options) {
                for (int i=0;zSDefaultSettings[iOptIndex].options[i];i++) {
                    if (!strcasecmp(zSDefaultSettings[iOptIndex].options[i],sValue)) {
                        iOptionValue = i;
                        break;
                    }
                }
                if (iOptionValue < 0) {
                    STRING sLine;
                    sprintf(sLine,"Set %s: value must be one of '%s'",
                            zSDefaultSettings[iOptIndex].sName, zSDefaultSettings[iOptIndex].options[0]);
                    for (int i=1;zSDefaultSettings[iOptIndex].options[i];i++) {
                        sprintf(sLine+strlen(sLine),", '%s'",zSDefaultSettings[iOptIndex].options[i]);
                    }
                    VPFATAL("%s",sLine);
                    return NULL;
                }
                *((int*)zSDefaultSettings[iOptIndex].pValue) = iOptionValue;
                VP0("%s: Using %s\n", zSDefaultSettings[iOptIndex].sName,
                        zSDefaultSettings[iOptIndex].optionDesc[iOptionValue]);
            } else {
                strcpy(*((STRING*)zSDefaultSettings[iOptIndex].pValue), sValue);
            }
            break;
        }
        return NULL;
}

void
zPrintDefaultSetting(int index) {
    VP0("%25s :    ",zSDefaultSettings[index].sName);
    if (zSDefaultSettings[index].iType == 'B') {
        VP0("%s\n", *((bool*)zSDefaultSettings[index].pValue) ?  "on/true" : "off/false");
    } else if (zSDefaultSettings[index].iType == 'I') {
        VP0("%i\n",*((int*)zSDefaultSettings[index].pValue));
    } else if (zSDefaultSettings[index].iType == 'S') {
        if (!zSDefaultSettings[index].optionDesc) {
            VP0("\"%s\"\n", (char*)zSDefaultSettings[index].pValue);
            return;
        }
        int ioption = *((int*)zSDefaultSettings[index].pValue);
        // We loop only because list length is defined by NULL
        for (int i=0;zSDefaultSettings[index].optionDesc[i]; i++) {
            if (ioption == i) {
                VP0("%s\n",zSDefaultSettings[index].optionDesc[ioption] );
                return;
            }
        }
        VP0("ERROR: Undefined option index: %d\n",ioption );
    } else if (zSDefaultSettings[index].iType == 'D' ||
               zSDefaultSettings[index].iType == 'd') {
        VP0("%lf\n",*((double*)zSDefaultSettings[index].pValue) );
    } else if (zSDefaultSettings[index].iType == 'C') {
        char c = *((char*)zSDefaultSettings[index].pValue);
        if (c) VP0("'%c'\n",*((char*)zSDefaultSettings[index].pValue) );
        else VP0("''\n");
    }
}


void
PrintDefaultSettings(char *cPParam) {
    if (cPParam) {
        for (int i=0;zSDefaultSettings[i].sName;i++) {
            if (!strcasecmp(zSDefaultSettings[i].sName,cPParam)) {
                zPrintDefaultSetting(i);
                return;
            }
        }
        VPWARN("Default parameter %s not found\n", cPParam );
        return;
    }
    for (int i=0;zSDefaultSettings[i].sName;i++)
        zPrintDefaultSetting(i);
}

