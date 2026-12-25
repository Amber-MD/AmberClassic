#ifndef DEFAULTS_H
# define DEFAULTS_H
#include "objekt.h"

typedef struct {
	bool	bCompatible;
	double	dDSearchDistance;
	double	dDESPGridSpace;
	double	dDESPBoxSize;
	float	fDESPDielectric;
	int	iDESPConstant;
	bool	pdbwritecharges;
	bool    bNoCenter;
	bool    bReorderResidues;
	int     iMolecules;
	bool    bOrigCMAPOrder;
        bool    bRandomOrientation;
        bool    bOldPrmtopFormat;
        bool    bPrmtopRestraints;
        double  dPrmtopFormat;
	double	dGridSpace;
	double	dShellExtent;
	int	iDielectricFlag;
	int	iGBparm;
	bool	bGibbs;
	bool 	bCharmm; 
	bool	bResidueImpropers;
	bool	bDeleteExtraPointAngles;
	bool    bPdbHybrid36;
        bool    bKeepInputSolvent;
	bool    bPdbKeepChainId;
	int     iPdbReadBioMT;
	bool    bFlexibleWater;
	double  dDipoleDampFactor;
	double  dSceeScaleFactor;
	double  dScnbScaleFactor;
	bool    bCMAP;
	int     iIPOL;    
	int     iIPOLset;    /* indicate IPOL set in frcmod/parm.dat, not an option */

        double  dPdbLinkCovalentCutoff;
        double  dPdbCrosslinkCovalentCutoff;
        double  dPdbBulkQ;
        double  dPdbBuildRotamers;
        int     iPdbAllowNonConnect;
        int     iPdbReadModel;
        int     iPdbConvertResName;
        bool    bPrmtopNetcdf;
        bool    bPdbAutoMatch;
        bool    bPdbMatchUseResMap;
        bool    bPdbExactMatch;
        bool    bPdbAutoLink;
        bool    bPdbAutoLoadRes;
        bool    bPdbUseLinkRecords;
        bool    bPdbUseConect;
        bool    bPdbLinkIons;
        bool    bPdbResetChainID;
        bool    bPdbExpandNCSMt;
        bool    bPdbExpandSymm;
        bool    bCIFReadAuth;
        bool    bTiming;
        bool    bTrackFiles;
        char    cPdbAltLocSelect;
        STRING  sPdbPatchFilename;
} defaultstruct ;

extern defaultstruct GDefaults;

extern void InitializeDefaults(void);
extern OBJEKT SetDefault(char *sParam, OBJEKT oValue);
extern void PrintDefaultSettings(char *cPParam);

extern char *PBRadii_options[], *PBRadii_optionDesc[];

#define GBPARM_BONDI 0
#define GBPARM_AMBER6 1
#define GBPARM_MBONDI 2
#define GBPARM_MBONDI2 3
#define GBPARM_MBONDI3 4
#define GBPARM_SIRAH 5
#define GBPARM_PARSE 6
#define GBPARM_MAX 6

#define PDB_RESNAME_STANDARD 0
#define PDB_RESNAME_KEEP 1
#define PDB_RESNAME_VARIANT 2

#define MOLECULES_DEFAULT 0
#define MOLECULES_REORDER 1
#define MOLECULES_CONTIGUOUS 2

#endif
