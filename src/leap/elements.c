/*
 *      File:   elements.c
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
 *              Manages the atomic numbers and element names.
 */


#include	"basics.h"

#include        "elements.h"
#include        "parmLib.h"
#include        "amber.h" // to look up elements from addAtomType
#include        "parser.h" // for GplAllParmLibs;

/*	1st 7 rows of periodic table	*/

const ELEMENTt        GeaElements[] = {

	{       "Lp",   LONEPAIR        },

	{       "H",    HYDROGEN        },
	{       "He",   HELIUM          },
	
	{       "Li",   LITHIUM         },
	{       "Be",   BERYLLIUM       },
	{       "B",    BORON           },
	{       "C",    CARBON          },
	{       "N",    NITROGEN        },
	{       "O",    OXYGEN          },
	{       "F",    FLUORINE        },
	{       "Ne",   NEON            },
	
	{       "Na",   SODIUM          },
	{       "Mg",   MAGNESIUM       },
	{       "Al",   ALUMINUM        },
	{       "Si",   SILICON         },
	{       "P",    PHOSPHORUS      },
	{       "S",    SULFUR          },
	{       "Cl",   CHLORINE        },
	{       "Ar",   ARGON           },
	
	{	"K",	POTASSIUM	},
	{	"Ca",	CALCIUM		},
	{	"Sc",	SCANDIUM	},
	{	"Ti",	TITANIUM	},
	{	"V",	VANADIUM	},
	{	"Cr",	CHROMIUM	},
	{	"Mn",	MANGANESE	},
	{	"Fe",	IRON		},
	{	"Co",	COBALT		},
	{	"Ni",	NICKLE		},
	{	"Cu",	COPPER		},
	{	"Zn",	ZINC		},
	{	"Ga",	GALLIUM		},
	{	"Ge",	GERMANIUM	},
	{	"As",	ARSENIC		},
	{	"Se",	SELENIUM	},
	{	"Br",	BROMINE		},
	{	"Kr",	KRYPTON		},
	
	{	"Rb",	RUBIDIUM	},
	{	"Sr",	STRONTIUM	},
	{	"Y",	YTTRIUM		},
	{	"Zr",	ZIRCONIUM	},
	{	"Nb",	NIOBIUM		},
	{	"Mo",	MOLYBDENUM	},
	{	"Tc",	TECHNETIUM	},
	{	"Ru",	RUTHENIUM	},
	{	"Rh",	RHODIUM		},
	{	"Pd",	PALLADIUM	},
	{	"Ag",	SILVER		},
	{	"Cd",	CADMIUM		},
	{	"In",	INDIUM		},
	{	"Sn",	TIN		},
	{	"Sb",	ANTIMONY	},
	{	"Te",	TELLURIUM	},
	{	"I",	IODINE		},
	{	"Xe",	XENON		},
	
	{	"Cs",	CESIUM		},
	{	"Ba",	BARIUM		},
	{	"La",	LANTHANUM	},
	{	"Ce",	CERIUM		},
	{	"Pr",	PRASEODYMIUM	},
	{	"Nd",	NEODYMIUM	},
	{	"Pm",	PROMETHIUM	},
	{	"Sm",	SAMARIUM	},
	{	"Eu",	EUROPIUM	},
	{	"Gd",	GADOLINIUM	},
	{	"Tb",	TERBIUM		},
	{	"Dy",	DYSPROSIUM	},
	{	"Ho",	HOLMIUM		},
	{	"Er",	ERBIUM		},
	{	"Tm",	THULIUM		},
	{	"Yb",	YTTERBIUM	},
	{	"Lu",	LUTETIUM	},
	{	"Hf",	HAFNIUM		},
	{	"Ta",	TANTALUM	},
	{	"W",	TUNGSTEN	},
	{	"Re",	RHENIUM		},
	{	"Os",	OSMIUM		},
	{	"Ir",	IRIDIUM		},
	{	"Pt",	PLATINUM	},
	{	"Au",	GOLD		},
	{	"Hg",	MERCURY		},
	{	"Tl",	THALLIUM	},
	{	"Pb",	LEAD		},
	{	"Bi",	BISMUTH		},
	{	"Po",	POLONIUM	},
	{	"At",	ASTATINE	},
	{	"Rn",	RADON		},

	{	"Fr",	FRANCIUM	},
	{	"Ra",	RADIUM		},
	{	"Ac",	ACTINIUM	},
	{	"Th",	THORIUM		},
	{	"Pa",	PROTACTINIUM	},
	{	"U",	URANIUM		},
	{	"Np",	NEPTUNIUM	},
	{	"Pu",	PLUTONIUM	},
	{	"Am",	AMERICIUM	},
	{	"Cm",	CURIUM		},
	{	"Bk",	BERKELIUM	},
	{	"Cf",	CALIFORNIUM	},
	{	"Es",	EINSTEINIUM	},
	{	"Fm",	FERMIUM		},
	{	"Md",	MENDELEVIUM	},
	{	"No",	NOBELIUM	},
	{	"Lr",	LAWRENCIUM	},
	{	"Rf",	RUTHERFORDIUM	},
	{	"Db",	DUBNIUM		},
	{	"Sg",	SEABORGIUM	},
	{	"Bh",	BOHRIUM		},
	{	"Hs",	HASSIUM		},
	{	"Mt",	MEITNERIUM	},
	{	"Ds",	DARMSTADTIUM	},
	{	"Rg",	ROENTGENIUM	},
	{	"Cn",	COPERNICIUM	},
	{	"Uut",  UNUNTRIUM	},
	{	"Fl",	FLEROVIUM	},
	{	"Uup",	UNUNPENTIUM	},
	{	"Lv",	LIVERMORIUM	},
	{	"Uus",	UNUNSEPTIUM	},
	{	"Uuo",	UNUNOCTIUM	},

	/* Last one must be empty */
	{       "",     NOELEMENT       }
};



/*
 *      iElementNumber
 *
 *	Author:	Christian Schafmeister (1991)
 *
 *      Return the element number for the element name.
 */
int     
iElementNumber(const char *sName )
{
int             i;

    for (i=0; GeaElements[i].iNumber != NOELEMENT; i++)
        if ( strcmp( GeaElements[i].sName, sName ) == 0 ) 
            return GeaElements[i].iNumber;

    return NOELEMENT;
}




/*
 *       iPdbElement
 *
 *       Author: Juno Krahn (2025)
 *
 *       Version fo the above for fixed-width, right-justified, case-insensitive second letter
 */
int
iPdbElementNumber(const char *sName) {
int            i;
    if (sName[0]==0) return 0;
    if (sName[0]==' ') {
        for (i=0; GeaElements[i].iNumber != NOELEMENT; i++) {
            if ( GeaElements[i].sName[1] == 0 && GeaElements[i].sName[0] == sName[1])
                return GeaElements[i].iNumber;
        }
    } else {
        for (i=0; GeaElements[i].iNumber != NOELEMENT; i++) {
            if ( GeaElements[i].sName[0] == sName[0] &&
                 GeaElements[i].sName[1] == (sName[0] | 0x20)) // force 2nd char to lower case
                return GeaElements[i].iNumber;
        }
    }
    return 0;
}




/*
 *      sElementName
 *
 *	Author:	Christian Schafmeister (1991)
 *
 *      Return the element name for the element number.
 */
const char *
sElementName( int iNumber, char *sName )
{
int             i;


    for (i=0; GeaElements[i].iNumber != NOELEMENT; i++) {
        if ( GeaElements[i].iNumber == iNumber ) break;
    }
    if (sName) {
        strcpy( sName, GeaElements[i].sName );
        return sName;
    }
    return GeaElements[i].sName;
}




/*
 *      iElementNumberFromName
 *
 *	Author:	Christian Schafmeister (1991)
 *
 *      Return the element number for the element name.
 *	Compare to uppercase names, and lower case names
 *	which means
 *	first compare the two character element names,
 *	then the one character element names.
 *	Only the first characters of sName are compared.
 */
int
iElementNumberFromName(const char *sName )
{
int             i;
STRING		sTemp;

    /*
     *  strip off any spaces on general principles and
     *	numbers in case sName is from a pdb file
     */

    while ( *sName == ' ' ) sName++;
    while ( isdigit( (unsigned char)*sName ) ) sName++;

		/* Compare the two-character element names */
    for (i=0; GeaElements[i].iNumber != NOELEMENT; i++) {

	if (strlen(GeaElements[i].sName) == 2 ) {
	    strcpy( sTemp, GeaElements[i].sName );
	    sTemp[1] = cUpper(sTemp[1]);
            if ( strncmp( sTemp, sName, 2 ) == 0 ||   // uppercase ***unreliable match*** CA -> Ca
	         strncmp( GeaElements[i].sName, sName, 2 ) == 0 ) // possibly mixed case
	        return GeaElements[i].iNumber;
	}
    }
		/* Compare the one-character element names */
    for (i=0; GeaElements[i].iNumber != NOELEMENT; i++) {

	if (strlen(GeaElements[i].sName) == 1 ) {
	    if ( GeaElements[i].sName[0] == sName[0] )
		return GeaElements[i].iNumber;
	}
    }

    return NOELEMENT;
}


int
iElementNumberFromType(const char *sTypeName )
{
int iTemp, iElement;
PARMSET psTemp;
    PARMLIB_LOOP(GplAllParameters, psTemp,
           (iTemp = iParmSetFindAtom(psTemp, sTypeName)));
    if (iTemp != PARM_NOT_FOUND) {
        ParmSetAtom(psTemp, iTemp, NULL, NULL, NULL, NULL, NULL,
                NULL, NULL, NULL, &iElement, NULL, NULL);
        return iElement;
    }
    return iAtomTypeToElement(sTypeName); // Elements defined by addAtomType command
}
