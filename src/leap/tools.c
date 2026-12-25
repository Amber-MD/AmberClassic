/*
 *      File:   tools.c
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
 *              This file contains several routines that
 *              perform different functions.
 *              These functions are currently called from
 *              the command line interpretor.
 */





#include        <float.h>
#include        "basics.h"
#include        "vector.h"
#include        "matrix.h"
#include        "classes.h"
#include        "dictionary.h"
#include        "database.h"
#include        "parser.h"
#include        "leap.h"
#include        "tools.h"
#include        "mathop.h"
#include        "sort.h"
#include        "neighbors.h"
#include        "defaults.h"

/*
 *      dToolAtomR
 *
 *      Author: Bill Ross (1994)
 *
 *      Get atom size, negative if unknown. 
 *
 *      Note that the R* value in the force field is only a 1st 
 *      approximation of size, since actual atom-atom minimum 
 *      energy distances depend on the atom potential energy 
 *      depth (epsilon) as well.
 */

static double
dToolAtomR( ATOM aAtom )
{
PARMSET         psTemp;
int             iTag;
double          dMass, dPolar, dE, dR, dE14, dR14;
double		dScreenF;
int             iElement, iHybrid;
STRING          sType, sDesc;

        iTag = PARM_NOT_FOUND;
        PARMLIB_DEFAULT_LOOP( psTemp,
                ( iTag = iParmSetFindAtom( psTemp, sAtomType(aAtom) ) ));
        if ( iTag == PARM_NOT_FOUND )
                return  -1.0 ;
        ParmSetAtom( psTemp, iTag, sType,
                   &dMass, &dPolar, &dE, &dR, &dE14, &dR14, &dScreenF,
                                   &iElement, &iHybrid, sDesc );
        return  dR ;
}

/*
 *      dToolFindBiggestAtom
 *
 *      Author: Bill Ross (1994)
 *
 *      Find the biggest atom in the UNIT.
 */
static double
dToolFindBiggestAtom( UNIT uUnit )
{
ATOM            aAtom;
double          dMaxR, dR;

    dMaxR = 0.0;

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {
        dR = dToolAtomR( aAtom );
        if ( dR < 0.1 ) {
            /* R unknown or 0 */
            if ( iAtomElement( aAtom ) == HYDROGEN )
                dR = 1.0;
            else
                dR = ATOM_DEFAULT_RADIUS;
        }
        if ( dR > dMaxR )
                dMaxR = dR;
    }
    return  dMaxR ;
}

/*
 *      dToolUnitMass
 *
 *      Author: Bill Ross (1996)
 *
 *      Get unit's mass, negative if any part unknown. 
 */

static double
dToolUnitMass( UNIT uUnit )
{
ATOM            aAtom;
PARMSET         psTemp;
int             iTag, iElement, iHybrid, iIncomplete;
double          dMass, dPolar, dE, dR, dE14, dR14, dTotalMass;
double		dScreenF;
STRING          sType, sDesc;

        dTotalMass = 0.0;
        iIncomplete = 0;
        LOOPOVERALL(uUnit,ATOMS,aAtom,lAtoms) {
                /*
                 *  try ff=parmlibs 1st
                 */
                iTag = PARM_NOT_FOUND;
                PARMLIB_DEFAULT_LOOP( psTemp,
                    ( iTag = iParmSetFindAtom( psTemp, sAtomType(aAtom) ) ));
                if ( iTag != PARM_NOT_FOUND ) {
                        ParmSetAtom( psTemp, iTag, sType,
                    &dMass, &dPolar, &dE, &dR, &dE14, &dR14, &dScreenF,
                                        &iElement, &iHybrid, sDesc );
                        dTotalMass += dMass;
                        continue;
                }
                /*
                 *  TODO try element
                iElement = iAtomElement( aAtom );
                if ( iElement != NOELEMENT )
                 */
                iIncomplete = 1;
        }
        if ( iIncomplete )
                dTotalMass *= -1;
        return  dTotalMass ;
}

/*
 * --------------------------------------------------------
 *
 *        Solvation routines
 *        
 */


#define DEFAULTR        1.5

                /* This parameter controls how close solvent can */
                /* get to solute before they are considered to be */
                /* overlapping.  */
                /* TODO: Play with the CLOSENESSMODIFIER */
                /* TODO: to get good solvent/solute boundary */

#define CLOSENESSMODIFIER       1.0

                /* Different criteria to use in determining whether a */
                /* solvent RESIDUE is discarded */

#define TOOLSOLUTECOLLISION     0x00000001
#define TOOLOUTSIDESHELL        0x00000002
#define TOOLOUTSIDESPHERE       0x00000004
#define TOOLOUTSIDEOFBOX        0x00000008
#define TOOLOUTSIDEOFOCTBOX     0x00000010
#define TOOLOUTSIDEOFCELL       0x00000020

typedef struct  {
        VECTOR          vCenter;
        double          dRadiusSqd;
        double          dX;
        double          dY;
        double          dZ;
        MATRIX          mFractionalize;
} CRITERIAt;


void
ToolSanityCheckBox( UNIT uUnit )
{
        double  dX, dY, dZ;
        /*
         *  do a minimal sanity check just to be sure..
         */
        UnitGetBox( uUnit, &dX, &dY, &dZ);
 // NOTE: changed from  < 0.1  to   <= 1.0 to disallow 1x1x1 box
        if ( dX <= 1.0  ||  dY <= 1.0  ||  dZ <= 1.0  ||  
                        dUnitBeta( uUnit ) < 0.05 ) {
                /*
                 *  failed sanity check - clean it up 
                 */
                if ( bUnitUseBox( uUnit ) ) {
                        VPWARN(" (turning off box flag on %s - bad param(s)\n", 
                                sContainerName((CONTAINER) uUnit ) );
                        VP0("   beta %e  XYZ %e %e %e)\n",
                                dUnitBeta( uUnit )*RADTODEG, dX, dY, dZ );
                }
                UnitSetBox( uUnit, 0.0, 0.0, 0.0 );
                UnitSetBeta( uUnit, 0.0 ); // FIXME 90 degree default elsewhere
                UnitSetUseBox( uUnit, false );
        }
}

static void
zToolSetTempRadii( UNIT uUnit )
{
ATOM    aAtom;
double  dR;

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {
        dR = dToolAtomR( aAtom );
        if ( dR < 0.1 ) {
                /* R unknown or 0 */
                if ( iAtomElement( aAtom ) == HYDROGEN )
                        dR = 1.0;
                else
                        dR = ATOM_DEFAULT_RADIUS;
        }
        aAtom->dTemp = dR;
    }
}


/*
 *      ToolCenterUnitByRadii
 *
 *      Author: Bill Ross (1994)
 *
 *      Center unit according to a bounding box enclosing 
 *      atoms' vdw radii. Put the radii in each atom's dTemp 
 *      field. If requested, align unit on principal axes
 *      before centering.
 */
void
ToolCenterUnitByRadii( UNIT uUnit, bool bOrient )
{
ATOM            aAtom;
double          dR, dXmin=0, dYmin=0, dZmin=0, dXmax=0, dYmax=0, dZmax=0;
double          dX, dY, dZ;
VECTOR          vPos;
int             iFirst = 1;
    VP0("Centering unit by radii\n");
    ToolSanityCheckBox( uUnit );

    /*
     *  if unit already has a box, it is assumed to be properly
     *  set up already (e.g. orienting WATBOX216 here will
     *  put its diagonals on the axes, and forcing the box
     *  to be at the furthest vdw boundaries is not appropriate
     *  for such a solvent because it is equilibrated in a
     *  periodic system so that at the boundary, the vdw
     *  spheres mesh)
     */
    if ( bUnitUseBox( uUnit ) )
        return;

    if ( bOrient ) {
        VP0("Orienting unit by principle axis\n");
        ToolOrientPrincipleAxisAlongCoordinateAxis( uUnit );
    }

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {
        dR = dToolAtomR( aAtom );
        if ( dR < 0.1 ) {
            /* R unknown or 0 */
            if ( iAtomElement( aAtom ) == HYDROGEN )
                dR = 1.0;
            else {
                dR = ATOM_DEFAULT_RADIUS;
                VP0(" (using default radius %f for %s)\n", 
                                ATOM_DEFAULT_RADIUS, sAtomName(aAtom) );
            }
        }
        aAtom->dTemp = dR;
        vPos = vAtomPosition(aAtom);

        dX = dVX(&vPos) + dR;
        dY = dVY(&vPos) + dR;
        dZ = dVZ(&vPos) + dR;

        if ( iFirst ) {
                dXmax = dX;
                dYmax = dY;
                dZmax = dZ;
        } else {
                if ( dX > dXmax ) 
                        dXmax = dX;
                if ( dY > dYmax ) 
                        dYmax = dY;
                if ( dZ > dZmax ) 
                        dZmax = dZ;
        }

        dX = dVX(&vPos) - dR;
        dY = dVY(&vPos) - dR;
        dZ = dVZ(&vPos) - dR;

        if ( iFirst ) {
                dXmin = dX;
                dYmin = dY;
                dZmin = dZ;
                iFirst = 0;
        } else {
                if ( dX < dXmin )
                        dXmin = dX;
                if ( dY < dYmin )
                        dYmin = dY;
                if ( dZ < dZmin )
                        dZmin = dZ;
        }
    }
    /*
     *  define center of bounding box
     */
    dX = dXmin + 0.5 * (dXmax - dXmin);
    dY = dYmin + 0.5 * (dYmax - dYmin);
    dZ = dZmin + 0.5 * (dZmax - dZmin);

    /*
     *  translate center to origin
     */
    VectorDef( &vPos, -dX, -dY, -dZ );
    ContainerTranslateBy((CONTAINER) uUnit, vPos );
    
    UnitSetBox( uUnit, dXmax-dXmin, dYmax-dYmin, dZmax-dZmin );
}

void
ToolSetUnitBoxByCenters( UNIT uUnit )
{
ATOM            aAtom;
double          dXmin=0, dYmin=0, dZmin=0, dXmax=0, dYmax=0, dZmax=0;
double          dX, dY, dZ;
VECTOR          vPos;
int             iFirst = 1;

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {
        vPos = vAtomPosition(aAtom);
        dX = dVX(&vPos);
        dY = dVY(&vPos);
        dZ = dVZ(&vPos);


        if ( iFirst ) {
                dXmax = dXmin = dX;
                dYmax = dYmin = dY;
                dZmax = dZmin = dZ;
                iFirst = 0;
                continue;
        }
        if ( dX > dXmax ) 
                dXmax = dX;
        else if ( dX < dXmin )
                dXmin = dX;

        if ( dY > dYmax ) 
                dYmax = dY;
        else if ( dY < dYmin )
                dYmin = dY;

        if ( dZ > dZmax ) 
                dZmax = dZ;
        else if ( dZ < dZmin )
                dZmin = dZ;
    }

    UnitSetBox( uUnit, dXmax-dXmin, dYmax-dYmin, dZmax-dZmin );
}

/*
 *      zToolSetupSolvent
 *
 *      Author: Bill Ross
 *
 *      Make a disposable copy of unit with all solvent attributes set.
 *
 */
UNIT
zToolSetupSolvent( UNIT uSolvent )
{
RESIDUE         rRes;

    uSolvent = (UNIT)oCopy( (OBJEKT)uSolvent );

    if ( !bUnitUseBox( uSolvent ) ) {
        /*
         *  Center the unit in terms of its bounding box for periodic
         *      packing purposes.  
         */
        VP0("Solvent has no box, so preparing by making box including vdw\n");
        VP0("(Use 'setBox centers' first if box was pre-equilibrated)\n");
        ToolCenterUnitByRadii( uSolvent, false );

        UnitSetUseBox( uSolvent, true );
        UnitSetBeta( uSolvent, 90.0*DEGTORAD );
    }

    /* 
     *  Make sure that all solvent residues are marked as solvent
     *  and stuff the atom radii for solvent screening
     */
    FOR_RESIDUES_IN_UNIT(rRes,uSolvent)
        ResidueSetType( rRes, RESTYPESOLVENT);

    /*
     *  set solvent atoms' dTemp = R*
     */
    zToolSetTempRadii( uSolvent );

    return  uSolvent ;
}


/* Collect all of the atoms in the solute UNIT */
/* into an array of positions and RADII for faster */
/* checking of close contacts */
static void
zToolBuildSoluteArray( UNIT uSolute, double dCloseness, VARARRAY *vaPSolute)
{
int             iAtoms;
VARARRAY        vaSolute;
ATOM            aAtom;
Point           *ptPTmp;

    iAtoms = 0;
    LOOPOVERALL(uSolute,ATOMS,aAtom,lTemp) iAtoms++;
    
    vaSolute = vaVarArrayCreate( sizeof(Point) );
    VarArraySetSize( vaSolute, iAtoms );
    *vaPSolute = vaSolute;
 
    if ( iAtoms == 0 ) 
        return;

    ptPTmp = PVAI( vaSolute, Point, 0 );
    LOOPOVERALL(uSolute,ATOMS,aAtom,lTemp) {
        ptPTmp->r = dToolAtomR( aAtom );
        if ( ptPTmp->r < 0.1 )  {
            /* R unknown or 0 */
            if ( iAtomElement( aAtom ) == HYDROGEN )
                ptPTmp->r = 1.0;
            else
                ptPTmp->r = ATOM_DEFAULT_RADIUS;
        }
        ptPTmp->r *= dCloseness;
        ptPTmp->x = vAtomPosition( aAtom ).dX;
        ptPTmp->y = vAtomPosition( aAtom ).dY;
        ptPTmp->z = vAtomPosition( aAtom ).dZ;
        ptPTmp->group=0;
        ptPTmp++;
    }
}
/* ======================================================================
 * PBC utility routines
 * Conventions:
 *   - All coordinates in Angstrom
 *   - MATRIX is column-major 4x4: m[col][row], translation in m[3][0..2]
 *   - Fractional transforms: a along x, b in xy-plane (crystallographic std)
 *   - Cell angles in degrees
 * ====================================================================== */


/* -----------------------------------------------------------------------
 * zdPBCCellVolume
 * det(M) = product of diagonal of the upper-triangular frac->cart matrix.
 * --------------------------------------------------------------------- */
static double
zdPBCCellVolume( MATRIX M )
{
    /* M[col][row], diagonal is M[0][0], M[1][1], M[2][2] */
    return M[0][0] * M[1][1] * M[2][2];
}


/* -----------------------------------------------------------------------
 * zPBCOrthoBoundingBox
 * Transforms all 8 unit cell corners to Cartesian and returns min/max.
 * Handles obtuse angles correctly (some corners have negative coords).
 * --------------------------------------------------------------------- */
static void
zPBCOrthoBoundingBox( UNIT uUnit,
        double *dXmin, double *dXmax,
        double *dYmin, double *dYmax,
        double *dZmin, double *dZmax )
{
MATRIX  M, Mi;
double  xmin, xmax, ymin, ymax, zmin, zmax;
double  fx, fy, fz, cx, cy, cz;
int     ix, iy, iz;

    BuildFractionalTransforms( uUnit, M, Mi );

    xmin = ymin = zmin =  1e30;
    xmax = ymax = zmax = -1e30;

    for ( ix = 0; ix <= 1; ix++ )
    for ( iy = 0; iy <= 1; iy++ )
    for ( iz = 0; iz <= 1; iz++ ) {
        fx = (double)ix;
        fy = (double)iy;
        fz = (double)iz;

        /* frac->cart: M[col][row], v'[row] = sum_col M[col][row]*v[col] */
        cx = M[0][0]*fx + M[1][0]*fy + M[2][0]*fz;
        cy = M[0][1]*fx + M[1][1]*fy + M[2][1]*fz;
        cz = M[0][2]*fx + M[1][2]*fy + M[2][2]*fz;

        if ( cx < xmin ) xmin = cx;
        if ( cx > xmax ) xmax = cx;
        if ( cy < ymin ) ymin = cy;
        if ( cy > ymax ) ymax = cy;
        if ( cz < zmin ) zmin = cz;
        if ( cz > zmax ) zmax = cz;
    }

    *dXmin = xmin;  *dXmax = xmax;
    *dYmin = ymin;  *dYmax = ymax;
    *dZmin = zmin;  *dZmax = zmax;
}


/* -----------------------------------------------------------------------
 * zToolBuildSoluteArrayWrapped
 * Wraps all atoms into the P1 unit cell and replicates any atom within
 * R Angstrom of a cell face into the buffer layer outside that face.
 * Output array contains Angstrom coordinates, sized to actual count.
 * Valid for R < min(a, b, c).
 * --------------------------------------------------------------------- */
static void
zToolBuildSoluteArrayWrapped( UNIT uUnit,
        double dCloseness,
        VARARRAY *vaPSolute )
{
VARARRAY    vaSolute;
ATOM        aAtom;
MATRIX      M, Mi;
double      Rf[3];

    BuildFractionalTransforms( uUnit, M, Mi );

    /* --- fractional buffer thickness per axis (conservative, row-norm) ---
     * Mi is column-major so row i is Mi[0][i], Mi[1][i], Mi[2][i]        */
    for (int i = 0; i < 3; i++ ) {
        double rn = sqrt( Mi[0][i]*Mi[0][i] +
                          Mi[1][i]*Mi[1][i] +
                          Mi[2][i]*Mi[2][i] );
        Rf[i] = dCloseness * rn;
    }

    vaSolute = vaVarArrayCreate( sizeof(Point) );

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {

        /* --- atom radius --- */
        double r = dToolAtomR( aAtom );
        if ( r < 0.1 ) {
            if ( iAtomElement( aAtom ) == HYDROGEN )
                r = 1.0;
            else
                r = ATOM_DEFAULT_RADIUS;
        }
        r *= dCloseness;

        /* --- Cartesian position --- */
        double cx = vAtomPosition( aAtom ).dX;
        double cy = vAtomPosition( aAtom ).dY;
        double cz = vAtomPosition( aAtom ).dZ;

        /* --- cart->frac: Mi column-major, v'[i] = sum_j Mi[j][i]*v[j] --- */
        double fx = Mi[0][0]*cx + Mi[1][0]*cy + Mi[2][0]*cz;
        double fy = Mi[0][1]*cx + Mi[1][1]*cy + Mi[2][1]*cz;
        double fz = Mi[0][2]*cx + Mi[1][2]*cy + Mi[2][2]*cz;

        /* --- wrap into [0, 1) --- */
        double wx = fx - floor(fx);
        double wy = fy - floor(fy);
        double wz = fz - floor(fz);

        /* --- offsets needed on each axis --- */
        int dxs[3], dys[3], dzs[3];
        int nx=0, ny=0, nz=0;

        dxs[nx++] = 0;
        if ( wx      <= Rf[0] ) dxs[nx++] = -1;
        if ( wx > 1.0 - Rf[0] ) dxs[nx++] = +1;

        dys[ny++] = 0;
        if ( wy      <= Rf[1] ) dys[ny++] = -1;
        if ( wy > 1.0 - Rf[1] ) dys[ny++] = +1;

        dzs[nz++] = 0;
        if ( wz      <= Rf[2] ) dzs[nz++] = -1;
        if ( wz > 1.0 - Rf[2] ) dzs[nz++] = +1;

        /* --- emit all image combinations, frac->cart --- */
        int ix, iy, iz;
        for ( ix = 0; ix < nx; ix++ )
        for ( iy = 0; iy < ny; iy++ )
        for ( iz = 0; iz < nz; iz++ ) {
            double ifx = wx + dxs[ix];
            double ify = wy + dys[iy];
            double ifz = wz + dzs[iz];

            Point p = {
                M[0][0]*ifx + M[1][0]*ify + M[2][0]*ifz,
                M[0][1]*ifx + M[1][1]*ify + M[2][1]*ifz,
                M[0][2]*ifx + M[1][2]*ify + M[2][2]*ifz,
                0, { .r = r }
            };
            VarArrayAdd(vaSolute,&p);
        }
    }
    *vaPSolute = vaSolute;
}



/*
 *      zbToolAtomFailsCriteria
 *
 *      Author: Christian Schafmeister (1991)
 *      Revised: Bill Ross (1994)
 *
 *      Return true if the atom fails any criteria determined 
 *      by iCriteria 
 */
static inline bool
zbToolAtomFailsCriteria( ATOM aAtom,
                         int iCriteria, // flags: ouside of box or octbox, defined by cPCriteria->dX,dY,dZ
                         CRITERIAt *cPCriteria,
                         NeighborGrid *ngSolute, 
                         double dCloseness,
                         double dFarness2
                       )
{
double          dR, dRadii2, dX, dY, dZ, dDist2, dClosest2;
VECTOR          vPos;
const Pair      *pairs;
size_t          npairs;


    vPos = vAtomPosition(aAtom);

    /*
     *  first check 'outside' clip criteria since this is faster
     */
    if ( iCriteria & (TOOLOUTSIDEOFBOX | TOOLOUTSIDEOFOCTBOX) ) {
        double  dXabs, dYabs, dZabs;

        dXabs = fabs(dVX(&vPos));
        dYabs = fabs(dVY(&vPos));
        dZabs = fabs(dVZ(&vPos));

        if ( iCriteria & TOOLOUTSIDEOFBOX ) {
                /*
                 *  check if atom falls outside of clipped rectangular box
                 */
                if ( dXabs >= cPCriteria->dX ) return true;
                if ( dYabs >= cPCriteria->dY ) return true;
                if ( dZabs >= cPCriteria->dZ ) return true;
        }
        if ( iCriteria & TOOLOUTSIDEOFOCTBOX ) {
                /*
                 *  check if atom falls outside of oct/diagonal clip 
                 */
                if ( (dXabs / cPCriteria->dX) +
                     (dYabs / cPCriteria->dY) +
                     (dZabs / cPCriteria->dZ) > 1.5 )
                    return true;
        }
    }
    if ( iCriteria & TOOLOUTSIDEOFCELL ) {
        dX = dVX(&vPos);
        dY = dVY(&vPos);
        dZ = dVZ(&vPos);
        /* --- cart -> frac --- */
        double dFX = cPCriteria->mFractionalize[0][0]*dX +
                     cPCriteria->mFractionalize[1][0]*dY +
                     cPCriteria->mFractionalize[2][0]*dZ;
        if (dFX <=0.0 || dFX >= 1.0) return true;
        double dFY = cPCriteria->mFractionalize[0][1]*dX +
                     cPCriteria->mFractionalize[1][1]*dY +
                     cPCriteria->mFractionalize[2][1]*dZ;
        if (dFY <=0.0 || dFY >= 1.0) return true;
        double dFZ = cPCriteria->mFractionalize[0][2]*dX +
                     cPCriteria->mFractionalize[1][2]*dY +
                     cPCriteria->mFractionalize[2][2]*dZ;
        if (dFZ <=0.0 || dFZ >= 1.0) return true;
    }


    if ( iCriteria & TOOLOUTSIDESPHERE ) {
        /*
         *  check if atom falls outside of clipped sphere
         */
        dX = dVX(&vPos) - dVX(&(cPCriteria->vCenter));
        dY = dVY(&vPos) - dVY(&(cPCriteria->vCenter));
        dZ = dVZ(&vPos) - dVZ(&(cPCriteria->vCenter));
        dDist2 = dX * dX  +  dY * dY  +  dZ * dZ;
        if ( dDist2 > cPCriteria->dRadiusSqd ) return true;
    }

    /*
     *  consider overlap w/ solute atoms - if there are no candidates,
     *  there is no problem unless a shell is desired (in which case
     *  the caller is responsible for making sure all solute atoms within
     *  shell range of the solvent box are in the list).
     */

    dClosest2 = 1e+10;
    dR = aAtom->dTemp;  /* radius */
    if ( dR <= 0.0 ) dR = DEFAULTR;
    dR *= dCloseness * CLOSENESSMODIFIER;
 
    if (neighbor_grid_query_point(ngSolute,vPos.dX,vPos.dY,vPos.dZ,
                          -1, 0, &pairs, &npairs))
        VPFATAL("Problem with Neighbor Grid query\n");

    for(int i=0;i<(int)npairs;i++) {
            dDist2 = pairs[i].d2;
            dRadii2 = dR + pairs[i].to_r;
            dRadii2 *= dRadii2;

            if ( dDist2 < dClosest2 ) dClosest2 = dDist2;
            if ( dDist2 < dRadii2 && (iCriteria & TOOLSOLUTECOLLISION) ) return true;
    }

    /* Check if the closest solute atom to the solvent */
    /* is farther than the dFarness parameter.  If it is */
    /* then it will be outside the solvent shell and has */
    /* to be eliminated */
    if ( dClosest2 >= dFarness2 && (iCriteria & TOOLOUTSIDESHELL) )
        return true;

    return false;
}




/*
 *      zToolDiscardInvalidSolvent
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Check the solvent UNIT for solvent RESIDUES 
 *      that do not pass the tests specified by the iCriteria
 *      flags.
 *      This means checking for things like if the
 *      ATOMs of the solvent UNIT are colliding with
 *      solute, whether they fall outside of a shell around
 *      the solute, or if they fall outside of a solvent sphere.
 */
static inline void
zToolDiscardInvalidSolvent( UNIT uSolvent, int iCriteria, CRITERIAt *cPCriteria,
        NeighborGrid *ngSolute, double dCloseness, double dFarness2 )
{
RESIDUE         rRes;
ATOM            aAtom;

                /* Check each atom in each molecule of the */
                /* solvent unit.  If there is a collision with */
                /* an atom in the solute then discard the entire */
                /* molecule of solvent */

    FOR_RESIDUES_IN_UNIT(rRes,uSolvent) {
        // Mark bulk solvent residues
        ResidueSetFlags(rRes, RESIDUEBULKSOLVENT); 
        /*
         *  check each atom in the solvent residue against the
         *  solute using fast neighbor grid
         */
        FOR_ATOMS_IN_RESIDUE(aAtom, rRes) {
            if ( zbToolAtomFailsCriteria( aAtom, iCriteria, cPCriteria,
                            ngSolute, dCloseness, dFarness2 ) ) {

                    /* Remove the RESIDUE from the solvent unit */
                MESSAGE("Removing a residue\n" );                

                REF( rRes );  /* bContainerRemove() needs this */
                bContainerRemove( (CONTAINER)uSolvent, (OBJEKT)rRes );
                ContainerDestroy((CONTAINER *) &rRes );
                break;
            }
            // Also mark BULK solvent atoms
            AtomSetFlags(aAtom, ATOMBULKSOLVENT);
        }
    }
}




/*
 *      zToolFindBoundingBoxRadii
 *
 *      Author: Bill Ross (1994)
 *
 *      Find the dimensions of the box which contains
 *      the UNIT, including atom r*'s. Assumes box is
 *      centered; this is the max of the absolute values,
 *      so is 1/2 of each edge.
 */
static void
zToolFindBoundingBoxRadii( UNIT uUnit, double *dPX, double *dPY, double *dPZ )
{
ATOM            aAtom;
double          dR, dX, dY, dZ;
VECTOR          vPos;

    *dPX = 0.0;
    *dPY = 0.0;
    *dPZ = 0.0;

    LOOPOVERALL(uUnit,ATOMS,aAtom,lTemp) {
        dR = dToolAtomR( aAtom );
        if ( dR < 0.1 ) {
            /* R unknown or 0 */
            if ( iAtomElement( aAtom ) == HYDROGEN )
                dR = 1.0;
            else
                dR = ATOM_DEFAULT_RADIUS;
        }
        vPos = vAtomPosition(aAtom);
        dX = fabs(dVX(&vPos)) + dR;
        dY = fabs(dVY(&vPos)) + dR;
        dZ = fabs(dVZ(&vPos)) + dR;
        if ( dX > *dPX ) *dPX = dX;
        if ( dY > *dPY ) *dPY = dY;
        if ( dZ > *dPZ ) *dPZ = dZ;
    }
}

/*
 *      zToolAddAllBoxes
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Overlay many solvent boxes on the system.
 */
static void
zToolAddAllBoxes( UNIT uSolute, VARARRAY vaSolute, UNIT uSolvent, 
                double dCloseness,
                int iX, int iY, int iZ,
                double dXStart, double dYStart, double dZStart,
                double dXSolvent, double dYSolvent, double dZSolvent,
                double dBuffer, int iCriteria, CRITERIAt *cPCriteria )
{
double          dX, dY, dZ;
int             ix, iy, iz;
VECTOR          vPos;
UNIT            uSolventDup;
double          dFarness2 = dBuffer * dBuffer;
NeighborGrid    *ngSolute;
                        
    unsigned int nbgroups[2]={0,iVarArrayElementCount( vaSolute )};
    // R cutoff = twice the largest radius, or dBuffer for shell mode (dBuffer becomes dCloseness)
    ngSolute = neighbor_grid_setup(PVAI(vaSolute, Point, 0), nbgroups[1], nbgroups, 1,
            (iCriteria & TOOLOUTSIDESHELL) ? dBuffer : (2.0 * dToolFindBiggestAtom(uSolute)) );

                /* Loop over all solvent boxes to add */

    VP2("The number of boxes:  x=%2d  y=%2d  z=%2d\n", iX, iY, iZ );

    dX = dXStart;
    for ( ix=0; ix<iX; ix++, dX -= dXSolvent ) {
        dY = dYStart;
        for ( iy=0; iy<iY; iy++, dY -= dYSolvent ) {
            dZ = dZStart;
            for ( iz=0; iz<iZ; iz++, dZ -= dZSolvent ) {
                MESSAGE("Adding box at: ix=%d  iy=%d  iz=%d\n", ix, iy, iz);
                VectorDef( &vPos, dX, dY, dZ );

                /*
                 *  copy the solvent box & place it
                 */
                uSolventDup = (UNIT)oCopy( (OBJEKT)uSolvent );
                ContainerCenterAt((CONTAINER) uSolventDup, vPos );
                MESSAGE("Center of solvent box is: %lf, %lf, %lf\n", dX, dY, dZ );

                /*
                 *  discard unwanted residues from solvent box
                 *      TODO - for multi-residue solute molecules,
                 *      probably need to improve
                 */
                zToolDiscardInvalidSolvent( uSolventDup, iCriteria, cPCriteria,
                                        ngSolute, dCloseness, dFarness2 );
                UnitJoin( uSolute, uSolventDup );
            }
        }
    }
    neighbor_grid_free(ngSolute);
}

static void
EwaldRotate( UNIT uUnit, double *dPAngle )
{
ATOM    aAtom;
double  tetra_angl, phi, cos1, sin1, cos2, sin2, pi;
double  t11, t12, t13, t21, t22, t23, t31, t32, t33;

/* for isotropic octbox only */

  tetra_angl=2*acos(1./sqrt(3.));
  pi = GDefaults.bCompatible ? 3.1415927 : PI;
  phi=pi/4.;
  cos1=cos(phi);
  sin1=sin(phi);
  phi=pi/2.-tetra_angl/2.;
  cos2=sqrt(2.)/sqrt(3.);
  sin2=1./sqrt(3.);


  /********************************************************/
  /*       45 around z axis, (90-tetra/2) around y axis, */
  /*       90 around x axis                               */
  /*                                                      */
  /*   (1  0  0)    (cos2  0 -sin2)    (cos1 -sin1  0)    */
  /*   (0  0 -1)    (   0  1     0)    (sin1  cos1  0)    */
  /*   (0  1  0)    (sin2  0  cos2)    (   0     0  1)    */
  /*                                                      */
  /*   cntr-clk       clock              clock            */
  /*   Looking down + axis of rotation toward origin      */
  /********************************************************/

  t11= cos2*cos1;
  t12=-cos2*sin1;
  t13=-sin2;
  t21=-sin2*cos1;
  t22= sin2*sin1;
  t23=-cos2;
  t31= sin1;
  t32= cos1;
  t33=0;

  LOOPOVERALL(uUnit,ATOMS,aAtom,lAtoms) {
        double dX = vAtomPosition(aAtom).dX;
        double dY = vAtomPosition(aAtom).dY;
        double dZ = vAtomPosition(aAtom).dZ;
        VECTOR vNewPosition = {
            t11*dX + t12*dY + t13*dZ,
            t21*dX + t22*dY + t23*dZ,
            t31*dX + t32*dY + t33*dZ
        };
        AtomSetPosition(aAtom, vNewPosition);
  }
  if (GDefaults.bCompatible) *dPAngle = tetra_angl*180./pi;
  else *dPAngle = tetra_angl * RADTODEG;
}

/*
 *      zToolSolvateAndShell
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      This routine solvates the ENTIRE solute UNIT.
 *      It does this by determining the minimum number
 *      of solvent UNITS that will solvate the solute with
 *      a caller specified buffer zone on all sides.
 *      This routine makes repeated copies of the solvent UNIT.
 *      This routine also creates solvent SHELLS.  This is done
 *      by specifying a reasonable dFarness parameter which defines
 *      the maximum distance a solvent atom may be from the nearest
 *      solute atom.
 *      Define the bounding box of the solute/solvent system only if
 *      !bShell.
 *      If bClip is true then solvent that falls out of the box centered on
 *      0,0,0 and with a width of dXW, dYW, dZW in the three
 *      coordinate directions will be thrown out.
 */
void
zToolSolvateAndShell( UNIT uSolute, UNIT uSolvent, 
                double dXW, double dYW, double dZW, double dCloseness,
                double dFarness, bool bShell, bool bClip, bool bOct,
                bool bIsotropic )
{
double          dXBox, dYBox, dZBox;
double          dXWidth, dYWidth, dZWidth;
int             iX, iY, iZ;
double          dXSolvent, dYSolvent, dZSolvent;
double          dXStart, dYStart, dZStart;
VARARRAY        vaSolute;
double          dBuffer;
int             iCriteria;
CRITERIAt       cCriteria;

    /*
     *  make temporary array of solute atoms for faster checking
     */
    zToolBuildSoluteArray( uSolute, dCloseness, &vaSolute );

                /* Setup the flags that control what criteria are used */
                /* to reject solvent molecules */

    iCriteria = TOOLSOLUTECOLLISION;
    if ( bShell ) 
        iCriteria |= TOOLOUTSIDESHELL;

    /*
     *  get bounding box of solute and set bound on solvated system
     *  - box set already by ToolCenterUnitByRadii()
     */
    UnitGetBox( uSolute, &dXBox, &dYBox, &dZBox );
    VP0("  Solute vdw bounding box:              %-5.3lf %-5.3lf %-5.3lf\n", 
                                dXBox, dYBox, dZBox );

    dXWidth = dXBox + dXW * 2;
    dYWidth = dYBox + dYW * 2;
    dZWidth = dZBox + dZW * 2;

    if ( bIsotropic ) {
        double  dTemp, dMax;

        dTemp = dXWidth * dYWidth * dZWidth;

        dMax = MAX(dXWidth, dYWidth);
        dMax = MAX(dMax, dZWidth);
        dXWidth = dYWidth = dZWidth = dMax;

        dTemp = (dMax * dMax * dMax - dTemp ) / dTemp;

        VP0("  Total bounding box for atom centers:  %5.3lf %5.3lf %5.3lf\n", 
                        dXWidth, dYWidth, dZWidth );
        VP0("      (box expansion for 'iso' is %5.1lf%%)\n", dTemp * 100.0 );

        /*
         *  to make the actual clip right, 'iso' the solute box
         */
        dTemp = MAX(dXBox, dYBox);
        dTemp = MAX(dTemp, dZBox);
        dXBox = dYBox = dZBox = dTemp;
    } else
        VP0("  Total bounding box for atom centers:  %5.3lf %5.3lf %5.3lf\n", 
                        dXWidth, dYWidth, dZWidth );

    if ( bClip ) {
        /*
         *  If the solvated system should be clipped to the exact
         *      size the user specified then note the criterion
         *      & dimensions (for 0,0,0-centered system)
         */
        iCriteria |= TOOLOUTSIDEOFBOX;
        cCriteria.dX = 0.5 * dXBox + dXW;
        cCriteria.dY = 0.5 * dYBox + dYW;
        cCriteria.dZ = 0.5 * dZBox + dZW;
    }
    else cCriteria.dX = cCriteria.dY = cCriteria.dZ = 0;

    if ( bOct ) {
        /* maybe allow oct clip on integer boxes someday.. but for now: */
        if ( !bClip )
                DFATAL("oct but no clip\n" );
        iCriteria |= TOOLOUTSIDEOFOCTBOX;
    }
    /*
     *  see how many solvent boxes req'd in each dimension
     */
    UnitGetBox( uSolvent, &dXSolvent, &dYSolvent, &dZSolvent );
    VP0("  Solvent unit box:                     %5.3lf %5.3lf %5.3lf\n", 
                                        dXSolvent, dYSolvent, dZSolvent );

    iX = ( dXWidth / dXSolvent ) + 1;
    iY = ( dYWidth / dYSolvent ) + 1;
    iZ = ( dZWidth / dZSolvent ) + 1;

    /* 
     *  Calculate the center of the first solvent box 
     *  (the one that goes in the max XYZ corner), given
     *  that the solute is centered at 0,0,0
     */
    dXStart = 0.5 * dXSolvent * (double) (iX-1);
    dYStart = 0.5 * dYSolvent * (double) (iY-1);
    dZStart = 0.5 * dZSolvent * (double) (iZ-1);

                /* If the caller wants a solvent shell then */
                /* make sure that the box used to find interesting solute */
                /* spheres takes into account the dFarness parameter */
                /* so that there are at least some solute spheres in */
                /* the interesting list to check against solvent */

    if ( bShell ) 
        dBuffer = dFarness;
    else 
        dBuffer = 0.0;


    { //FIXME: check this -- Is this really the best way to get atom count??
      // Better to loop over residues and sum iContainerNumberOfChildren(res)
      // *** BUT that skips bare ATOMs which are techically supported even though a bad idea
        ATOM aAtom;
        int iAtomCount = 0;
        LOOPOVERALL(uSolute,ATOMS,aAtom,lTemp) iAtomCount++;
        uSolute->iFirstBulkSolvent = iAtomCount+1;
    }

                /* Add all of the boxes of solvent */


    zToolAddAllBoxes( uSolute, vaSolute, uSolvent, dCloseness,
                        iX, iY, iZ,
                        dXStart, dYStart, dZStart,
                        dXSolvent, dYSolvent, dZSolvent,
                        dBuffer, iCriteria, &cCriteria );

    VarArrayDestroy( &vaSolute );

                /* Define the size of the new solute/solvent system */

    if ( !bShell ) {
        double  dMaxX, dMaxY, dMaxZ, dVolume, dMass;

        ToolCenterUnitByRadii( uSolute, false );
        UnitSetUseBox( uSolute, true );
        if ( bOct ) {
                UnitSetBoxOct( uSolute, true );
                if ( bIsotropic ) {
                        double  dAngle;

                        zToolFindBoundingBoxRadii( uSolute, &dMaxX, &dMaxY, 
                                                                &dMaxZ );
                        EwaldRotate( uSolute, &dAngle );
                        // dAngle return is always 109.471220634490691369246 ( to some precision )
                        UnitSetAlphaBetaGamma( uSolute, dAngle*DEGTORAD );
                        dAngle = ( dMaxX + dMaxY + dMaxZ ) / 3.0;

                        /* MFC just add an angstrom to the desired box size
                           rather than using the bounding box size */
                        if (bClip)
                            dAngle = cCriteria.dX + .5;

                        dMaxX = dMaxY = dMaxZ = dAngle * sqrt(3.0) * 0.5;
                } else
                        zToolFindBoundingBoxRadii( uSolute, &dMaxX, &dMaxY, 
                                                                &dMaxZ );
        } else {
                zToolFindBoundingBoxRadii( uSolute, &dMaxX, &dMaxY, &dMaxZ );
                UnitSetBeta( uSolute, 90.0*DEGTORAD );
        }
        dMaxX *= 2;
        dMaxY *= 2;
        dMaxZ *= 2;
        UnitSetBox( uSolute, dMaxX, dMaxY, dMaxZ );

        if ( !bIsotropic )
                VP0("  Total vdw box size:%s%5.3lf %5.3lf %5.3lf angstroms.\n", 
                    "                   ", dMaxX, dMaxY, dMaxZ );
        dVolume = dMaxX * dMaxY * dMaxZ;
        double scale;
        if (bOct && GDefaults.bCompatible) {
            scale = 0.7698004;
        // actual scale for 109.47122063449069136902 = 0.76980035891950101940
        // original code:
        //if ( bOct )
        //        dVolume *= 0.7698004;   /* = sqrt(1 - 3*cost^2 - 2*cost^3),
        //                            where cost = -1/3 = cos(109.471)   */
        } else {
            double ca = cos(uSolute->dAlpha);
            double cb = cos(uSolute->dBeta );
            double cg = cos(uSolute->dGamma);
            scale = sqrt(1.0 - ca*ca - cb*cb - cg*cg + 2.0*ca*cb*cg);
        }
        dVolume *= scale;
        VP0("  Volume: %5.3lf A^3 %s\n", dVolume, (bOct ? "(oct)" : "") );

        dMass = dToolUnitMass( uSolute );

        if ( dMass > 0.0 ) {
                VP0("  Total mass %5.3f amu,  Density %5.3lf g/cc\n", 
                        dMass, dMass / ( dVolume * 0.602204 ) ); 
        } else if ( dMass < 0.0 ) {
                VP0("  Mass > %5.3f amu,  Density > %5.3lf g/cc\n",
                        fabs(dMass), fabs(dMass) / ( dVolume * 0.602204 ) );
                VP0("      (type - hence mass - of one or more atoms could not be found)\n" );
        } else {
                VP0("  Mass could not be determined, so density unknown\n" );
                VP0("      (i.e. type of all atoms could not be found)\n" );
        }
    }
}

//      Author: Juno Krahn (2026)
void
ToolSolvateCell( UNIT uSolute, UNIT uSolvent, double dCloseness)
{
int             iX, iY, iZ;
double          dXSolvent, dYSolvent, dZSolvent;
double          dXStart, dYStart, dZStart;
double          dXWidth, dYWidth, dZWidth;
VARARRAY        vaSolute;
int             iCriteria;
CRITERIAt       cCriteria = {0};

    if (!bUnitUseBox( uSolute ) && !bUnitFlagsSet(uSolute, UNITBOXCRYST1) ) {
        VPFATAL("UNIT Cell must be set before using SolvateCell\n");
    }
    UnitResetFlags( uSolute, UNITBOXCRYST1);
    UnitSetUseBox( uSolute, true );
    if (!GDefaults.bNoCenter && GDefaults.bPdbExpandSymm) {
        // Check for point group tag in UNIT Description, added by pdbFile.c from CRYST1
        // TODO: test if this code works
        char *p = strstr(sUnitDescription(uSolute),"PG: ");
        if (p && p[4]>='1' && p[4]<='6' && p[5]==';') {
            VECTOR vCenterModel = vContainerGeometricCenter((CONTAINER)uSolute);
            VECTOR vCenterCell = {
                uSolute->dXWidth * 0.5,
                uSolute->dYWidth * 0.5,
                uSolute->dZWidth * 0.5
            };
            VECTOR vShift = {0,0,0};
            if (p[4]=='1')
                vShift = vVectorSub(&vCenterCell,&vCenterModel);
            else if (p[4]=='2')
                vShift.dY = vCenterCell.dY - vCenterModel.dY;
            else if (p[4]>='3' && p[4]<='6')
                vShift.dZ = vCenterCell.dZ - vCenterModel.dZ;
            VP0("Centering Solute along non-fixed primitive axes, by translation: %8.3f,%8.3f,%8.3f\n",
                     vShift.dX, vShift.dY, vShift.dZ);
            /* --- apply shift to original */
            ATOM aAtom;
            LOOPOVERALL(uSolute,ATOMS,aAtom,lAtoms) {
                VECTOR vNewPosition = {
                    vAtomPosition(aAtom).dX + vShift.dX,
                    vAtomPosition(aAtom).dY + vShift.dY,
                    vAtomPosition(aAtom).dZ + vShift.dZ
                };
                AtomSetPosition(aAtom, vNewPosition);
            }
        }
    }

    /*
     *  make temporary array of solute atoms for faster checking
     */
    zToolBuildSoluteArrayWrapped( uSolute, dCloseness, &vaSolute );

    /*
     *  get bounding box of solute and set bound on solvated system
     *  - box set already by ToolCenterUnitByRadii()
     */
    double          dX, dY, dZ, dA, dB, dG;
    UnitGetCell( uSolute, &dX, &dY, &dZ, &dA, &dB, &dG );
    VP0("\nPeriodic box: %10.5lf, %10.5lf, %10.5lf\n", dX, dY, dZ );
    if ( fabs(dA-90.0*DEGTORAD) > 1e-4 || fabs(dB-90.0*DEGTORAD) > 1e-4 || fabs(dG-90.0*DEGTORAD) > 1e-4 )
        VP0("              a=%8.4f, b=%8.4f, g=%8.4f\n",
                    dA*RADTODEG, dB*RADTODEG, dG*RADTODEG );
    /* Setup the flags that control what criteria are used */
    /* to reject solvent molecules */
    iCriteria = TOOLSOLUTECOLLISION | TOOLOUTSIDEOFCELL;
    MATRIX M, Mi;
    BuildFractionalTransforms( uSolute, M, Mi );
    memcpy(cCriteria.mFractionalize, Mi, sizeof(Mi));

    double dXMax, dXMin, dYMax, dYMin, dZMax, dZMin; 
    zPBCOrthoBoundingBox(uSolute, &dXMin, &dXMax, &dYMin, &dYMax, &dZMin, &dZMax);
    dXWidth = dXMax - dXMin;
    dYWidth = dYMax - dYMin;
    dZWidth = dZMax - dZMin;

    VP0("\nOrthogonal Bounding Box: Width: %8.3lf %8.3lf %8.3lf\n", dXWidth, dYWidth, dZWidth );
    VP0("                         Min:   %8.3lf %8.3lf %8.3lf\n", dXMin, dYMin, dZMin );
    VP0("                         Max:   %8.3lf %8.3lf %8.3lf\n", dXMax, dYMax, dZMax );

    /*
     *  see how many solvent boxes req'd in each dimension
     */
    UnitGetBox( uSolvent, &dXSolvent, &dYSolvent, &dZSolvent );
    VP0("  Solvent unit box:                     %5.3lf %5.3lf %5.3lf\n", 
                                        dXSolvent, dYSolvent, dZSolvent );

    iX = ( dXWidth / dXSolvent ) + 1;
    iY = ( dYWidth / dYSolvent ) + 1;
    iZ = ( dZWidth / dZSolvent ) + 1;
    VP2("The number of boxes:  x=%2d  y=%2d  z=%2d\n", iX, iY, iZ );

    /* 
     *  Calculate the center of the first solvent box 
     *  (the one that goes in the max XYZ corner)
     */
    dXStart = dXMax - dXSolvent * 0.5;
    dYStart = dYMax - dYSolvent * 0.5;
    dZStart = dZMax - dZSolvent * 0.5;

                /* Add all of the boxes of solvent */

    zToolAddAllBoxes( uSolute, vaSolute, uSolvent, dCloseness,
                        iX, iY, iZ,
                        dXStart, dYStart, dZStart,
                        dXSolvent, dYSolvent, dZSolvent,
                        0.0/*dBuffer*/, iCriteria, &cCriteria );

    VarArrayDestroy( &vaSolute );

                /* Define the size of the new solute/solvent system */

    UnitSetUseBox( uSolute, true );
    double dVolume = zdPBCCellVolume(M);
    VP0("  Volume: %5.3lf A^3 (cell)\n", dVolume );

    double dMass = dToolUnitMass( uSolute );

    if ( dMass > 0.0 ) {
            VP0("  Total mass %5.3f amu,  Density %5.3lf g/cc\n", 
                    dMass, dMass / ( dVolume * 0.602204 ) ); 
    } else if ( dMass < 0.0 ) {
/* 0.60221408 = Avogadro (6.02214076e23 mol-1) * A3_to_cc (1e-24 cc/A3) */
            VP0("  Mass > %5.3f amu,  Density > %5.3lf g/cc\n",
                    fabs(dMass), fabs(dMass) / ( dVolume * 0.602204 ) );
            VP0("      (type - hence mass - of one or more atoms could not be found)\n" );
    } else {
            VP0("  Mass could not be determined, so density unknown\n" );
            VP0("      (i.e. type of all atoms could not be found)\n" );
    }
}



/*
 *      zToolSolvateInSphere
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      This routine solvates a portion of the UNIT within a 
 *      sphere of solvent.
 *      It does this by determining the minimum number of
 *      solvent boxes that are required to contain the sphere
 *      specified in the arguments.  The routine
 *      makes repeated copies of the solvent UNIT.
 */
void
zToolSolvateInSphere( UNIT uSolute, UNIT uSolvent, VECTOR *vPCenter,
                                double dRadius, double dCloseness )
{
int             iX, iY, iZ;
double          dXSolvent, dYSolvent, dZSolvent;
double          dXStart, dYStart, dZStart;
VARARRAY        vaSolute;
double          dDiam, dBuffer;
int             iCriteria;
CRITERIAt       cCriteria;

    zToolBuildSoluteArray( uSolute, dCloseness, &vaSolute );

    UnitGetBox( uSolvent, &dXSolvent, &dYSolvent, &dZSolvent );

                /* Calculate how many solvent boxes are required */
                /* to enclose the sphere in each direction */

    dDiam = 2.0 * dRadius;
    iX = dDiam / dXSolvent + 1;
    iY = dDiam / dYSolvent + 1;
    iZ = dDiam / dZSolvent + 1;

                /* Calculate the position of the center of */
                /* the first solvent box */

    dXStart = 0.5 * dXSolvent * (double)(iX-1) + dVX(vPCenter);
    dYStart = 0.5 * dYSolvent * (double)(iY-1) + dVY(vPCenter);
    dZStart = 0.5 * dZSolvent * (double)(iZ-1) + dVZ(vPCenter);

    dBuffer = 0.0;
    iCriteria = TOOLSOLUTECOLLISION | TOOLOUTSIDESPHERE;
    cCriteria.dRadiusSqd = dRadius * dRadius;
    cCriteria.vCenter = *vPCenter;
    
                /* Add all of the boxes of solvent */

    zToolAddAllBoxes( uSolute, vaSolute, uSolvent, dCloseness,
                        iX, iY, iZ,
                        dXStart, dYStart, dZStart,
                        dXSolvent, dYSolvent, dZSolvent,
                        dBuffer, iCriteria, &cCriteria );

    VarArrayDestroy( &vaSolute );
}




/*
        add ions at residue 1st-atom positions
*/

/*
 *  ToolInitSolventPotential() - for each solvent residue,
 *      calc potential at xyz of 1st atom.
 *  TODO - maybe restrict solv to those w/in some distance
 *      of solvent, building vaSolvent here.
 *
 *      Bill Ross, UCSF Jan 1995.
 */
void
ToolInitSolventPotential( UNIT uUnit, VARARRAY vaSolvent, 
        int *iPMinPotRes, int *iPMaxPotRes )
{
int             i, iSolvRes;
RESIDUE         rRes, *PrSolvRes;
double          dMinPot=0, dMaxPot=0;

        iSolvRes = iVarArrayElementCount( vaSolvent );
        PrSolvRes = PVAI( vaSolvent, RESIDUE, 0);
        for ( i=0; i<iSolvRes; i++, PrSolvRes++ ) {
                ATOM    aSolvAtom = aResidueImagingAtom( *PrSolvRes );
                double  dXSolv, dYSolv, dZSolv, dPot;
/*
VP1("solv res %d 0x%lx\n", i, *PrSolvRes );
*/
if ( aSolvAtom == NULL )
 DFATAL(" solvatom %d null\n", i );
                dXSolv = vAtomPosition( aSolvAtom ).dX;
                dYSolv = vAtomPosition( aSolvAtom ).dY;
                dZSolv = vAtomPosition( aSolvAtom ).dZ;

                dPot = 0.0;
                FOR_RESIDUES_IN_UNIT(rRes,uUnit) {
                        ATOM    aSoluteAtom;

                        /* TODO - maybe possible to break here? */
                        if ( cResidueType( rRes ) == RESTYPESOLVENT )
                                continue;

                        /*
                         *  add this solute residue's atoms'
                         *      contributions to solvent residue's 
                         *      potential
                         */
                        FOR_ATOMS_IN_RESIDUE(aSoluteAtom, rRes) {
                                double  dX, dY, dZ, dR;

                                dX = dXSolv - vAtomPosition(aSoluteAtom).dX;
                                dY = dYSolv - vAtomPosition(aSoluteAtom).dY;
                                dZ = dZSolv - vAtomPosition(aSoluteAtom).dZ;

                                dR = sqrt( dX * dX  + dY * dY  +  dZ * dZ );
                                dPot += dAtomCharge( aSoluteAtom ) / dR;
                        }
                }
                /*
                 *  set the solvent res = the accumulated potential
                 */
                (*PrSolvRes)->dTemp = dPot;
/*
*/
                /*
                 *  keep track of max/min solvent res potentials
                 */
                if ( i == 0 ) {
                        dMinPot = dMaxPot = dPot;
                        *iPMinPotRes = *iPMaxPotRes = 0;
                } else if ( dPot < dMinPot ) {
                        *iPMinPotRes = i;
                        dMinPot = dPot;
                } else if ( dPot > dMaxPot ) {
                        *iPMaxPotRes = dPot;
                        dMaxPot = dPot;
                }
        }
}

void
ToolReplaceSolvent( UNIT uUnit, VARARRAY vaSolvent, int iSolv, 
        UNIT uIon, double dCharge, int *iPMinPotRes, int *iPMaxPotRes )
{
RESIDUE         *rPRes;
ATOM            aSolvAtom;
VECTOR          vPos;
UNIT            uPlace;
int             i, iSolvRes, iSeen;
double          dMinPot, dMaxPot;

        /*
         *  get position of 1st atom in solvent
         */
        rPRes = PVAI( vaSolvent, RESIDUE, iSolv );
        aSolvAtom = aResidueImagingAtom( *rPRes );
        vPos = vAtomPosition( aSolvAtom );

        /*
         *  Make a copy of ion unit, position it, & add to unit.
         */
        uPlace = (UNIT) oCopy( (OBJEKT)uIon );
        ContainerCenterAt((CONTAINER) uPlace, vPos );
        UnitJoin( uUnit, uPlace );

        /*
         *  delete the solvent residue & null the pointer in the array
         */
        REF( *rPRes );  /* bContainerRemove() needs this */
        if ( bContainerRemove( (CONTAINER)uUnit, (OBJEKT)*rPRes ) == false)
                DFATAL("rmv solv %d failed\n", iSolv );
        ContainerDestroy((CONTAINER *) rPRes );
        *rPRes = NULL;

        /*
         *  update the charges according to the new ion
         */
        dMinPot = FLT_MAX;
        dMaxPot = FLT_MIN;
        iSeen = 0;
        rPRes = PVAI( vaSolvent, RESIDUE, 0);
        iSolvRes = iVarArrayElementCount( vaSolvent );
        for ( i=0; i<iSolvRes; i++, rPRes++ ) {
                double  dX, dY, dZ, dR;

                if ( *rPRes == NULL )   /* already deleted */
                        continue;

                aSolvAtom = aResidueImagingAtom( *rPRes );
                dX = vPos.dX - vAtomPosition( aSolvAtom ).dX;
                dY = vPos.dY - vAtomPosition( aSolvAtom ).dY;
                dZ = vPos.dZ - vAtomPosition( aSolvAtom ).dZ;
                dR = sqrt( dX * dX  +  dY * dY  +  dZ * dZ );

                (*rPRes)->dTemp += dCharge / dR;

                if ( iSeen++ == 0 ) {
                        dMinPot = dMaxPot = (*rPRes)->dTemp;
                        *iPMinPotRes = *iPMaxPotRes = i;
                } else if ( (*rPRes)->dTemp < dMinPot ) {
                        *iPMinPotRes = i;
                        dMinPot = (*rPRes)->dTemp;
                } else if ( (*rPRes)->dTemp > dMaxPot ) {
                        *iPMaxPotRes = i;
                        dMaxPot = (*rPRes)->dTemp;
                }
        }
}



// Generate non-bond grid, with minimum radius set by VdW or given radius
NeighborGrid *
NonbondSetup( UNIT uUnit, float dRadius ) {
unsigned int            iAtoms, iResidues;
ATOM                    aAtom;
RESIDUE                 rRes;
double                  dMaxR, dR;
VARARRAY                vaGroups;
VARARRAY                vaPoints;
NeighborGrid            *ngAtomGrid = NULL;

    vaPoints = vaVarArrayCreate( sizeof(Point) );
    vaGroups = vaVarArrayCreate( sizeof(unsigned int) );
    dMaxR = 1.0; // minimum radius
    iAtoms = 0;
    iResidues = 0;
    VarArrayAdd(vaGroups, &iAtoms);
    LOOPOVERALL(uUnit,RESIDUES,rRes,lResidue) {
        LOOPOVERALL(rRes,ATOMS,aAtom,lAtom) {
            Point p = {
                    vAtomPosition( aAtom ).dX,
                    vAtomPosition( aAtom ).dY,
                    vAtomPosition( aAtom ).dZ,
                    iResidues,
                    { .p = (void*)aAtom }};
            VarArrayAdd(vaPoints, &p);
            if (!dRadius) {
                dR = dToolAtomR( aAtom );
                if (dR > dMaxR) dMaxR = dR;
            }
            iAtoms++;
        }
        VarArrayAdd(vaGroups, &iAtoms);
        iResidues++;
    }
    if (iAtoms > 1) {
        ngAtomGrid = neighbor_grid_setup(PVAI(vaPoints, Point, 0), iAtoms,
                     PVAI(vaGroups, unsigned int, 0), iResidues,
                     dRadius ? dRadius : dMaxR);
    }
    VarArrayDestroy(&vaPoints);
    VarArrayDestroy(&vaGroups);
    return ngAtomGrid;
}

static inline double
dSwitching(double dR, double dRon, double dRoff) {
    if (dR <= dRon) return 1.0;
    else if (dR >= dRoff) return 0.0;
    double x = (dR - dRon) / (dRoff - dRon);
    return 1.0 + (-10.0 + (15.0-6.0*x)*x)*x*x*x;
}

int bondDistance(const ATOM aFrom, const ATOM aTo, int iMaxBonds)
{
    if (!aFrom || !aTo || aFrom == aTo || iMaxBonds <= 0) return 0;
    int best = 0;
    const int count = iAtomCoordination(aFrom);
    for (int i = 0; i < count; ++i) {
        const ATOM aNext = aFrom->aaBonds[i];
        if (!aNext) continue;
        if (aNext == aTo) return 1;
        int child = bondDistance(aNext, aTo, iMaxBonds - 1);
        if (child != 0) {
            int distance = child + 1;
            if (best == 0 || distance < best)
                best = distance;
        }
    }

    return best;
}

/* r, dRI, dRJ, delta: Angstrom
 * dEI, dEJ: positive well depths in kcal/mol
 * dRI, dRJ: AMBER Rmin/2 radii
 * delta == 0: standard Lennard-Jones
 * delta >  0: quadratic softened repulsion
 */
double
dSoftVdW(double dRadius,
         double dEI, double dRI,
         double dEJ, double dRJ,
         double dDelta, double dCap)
{
    double dEps, dR, dOverlap, x, x6, dResult;

    if (!isfinite(dRadius)     || dRadius < 0.0 ||
        !isfinite(dDelta) || dDelta < 0.0 ||
        !isfinite(dEI)   || dEI < 0.0 ||
        !isfinite(dEJ)   || dEJ < 0.0 ||
        !isfinite(dRI)   || dRI < 0.0 ||
        !isfinite(dRJ)   || dRJ < 0.0)
        return NAN;

    dEps = sqrt(dEI) * sqrt(dEJ);
    dR = dRI + dRJ;

    if (dEps == 0.0 || dR == 0.0)
        return 0.0;

    if (dDelta > 0.0 && dRadius < dR) {
        dOverlap = (dR - dRadius) / dDelta;
        dResult = dEps * (dOverlap * dOverlap - 1.0);
    } else {
        if (dRadius == 0.0) return dCap;
        x = dR / dRadius;
        x6 = x * x * x;
        x6 *= x6;
        dResult = dEps * x6 * (x6 - 2.0);
    }
    if (dResult > dCap) dResult = dCap;
    return dResult;
}

/* Uses dSwitching().
 *
 * dQI, dQJ: charges in elementary-charge units
 * dR, dRon, dRoff: Angstrom
 * dDielectric: relative dielectric; 1.0 for vacuum Coulomb
 * dScale: multiplier, e.g. 1.0 or 1.0 / SCEE
 * dCap: positive energy magnitude cap, kcal/mol
 *
 * Requires:
 *   dR >= 0, 0 <= dRon < dRoff,
 *   dDielectric > 0, dScale >= 0, dCap > 0.
 */
static inline double
dElectrostatic(double dR,
               double dQI, double dQJ,
               double dDielectric,
               double dRon, double dRoff,
               double dCap)
{
    const double dCoulomb = 332.0522173;
    double dQQ, dEnergy;

    if (dR >= dRoff) return 0.0;

    dQQ = dQI * dQJ;
    if (dQQ == 0.0) return 0.0;

    if (dR == 0.0) {
        dEnergy = copysign(dCap, dQQ);
    } else {
        dEnergy = dCoulomb * dQQ / (dDielectric * dR);
        dEnergy = fmax(-dCap, fmin(dCap, dEnergy));
    }

    return dSwitching(dR, dRon, dRoff) * dEnergy;
}

double
NonbondEnergy(UNIT uUnit, ATOM aAtom, NeighborGrid *ngGrid,
        double dRon, double dRoff, double dDeltaLJ,
        double dDielectric, double dVScale14, double dEScale14, double dCap) {
    const Pair *pairGrid;
    size_t iNPairs;
    if (neighbor_grid_query_point(ngGrid,
            dVX(&vAtomPosition(aAtom)),
            dVY(&vAtomPosition(aAtom)),
            dVZ(&vAtomPosition(aAtom)),
            RESIDUE_from(cContainerWithin(aAtom))->iTemp, // group
            (intptr_t)aAtom,
            &pairGrid, &iNPairs)) return 0;
    printf("Nonbound count = %ld\n",iNPairs);
    double dEI, dRI, dEI14, dRI14, dEnergy=0;
    int iParam = iParmSetFindAtom(uUnit->psParameters, sAtomType(aAtom));
    if (iParam == PARM_NOT_FOUND) return 0;
    ParmSetAtom(uUnit->psParameters, iParam,
                    NULL, NULL, NULL, &dEI, &dRI, &dEI14, &dRI14,
                    NULL, NULL, NULL, NULL );
    for (int i=0;i<iNPairs;i++) {
        ATOM aTo = (ATOM)pairGrid[i].to_p;
        int iDist = bondDistance(aAtom, aTo, 3);
        if (iDist<3) continue;
        iParam = iParmSetFindAtom(uUnit->psParameters, sAtomType(aTo));
        if (iParam == PARM_NOT_FOUND) continue;
        double dR = sqrt(pairGrid[i].d2);
        double dEJ, dRJ, dEJ14, dRJ14;
        ParmSetAtom(uUnit->psParameters, iParam,
                    NULL, NULL, NULL, &dEJ, &dRJ, &dEJ14, &dRJ14,
                    NULL, NULL, NULL, NULL );
        double dVDW;
        if (iDist == 3 && dEI14 && dEJ14 && dRI14 && dRJ14) {
            dVDW = dSoftVdW(dR, dEI14, dRI14, dEJ14, dRJ14, dDeltaLJ, dCap);
        } else {
            dVDW = dSoftVdW(dR, dEI, dRI, dEJ, dRJ, dDeltaLJ, dCap);
            if (iDist == 3) dVDW *= dVScale14;
        }
        double dELEC = dElectrostatic(dR,
               dAtomCharge(aAtom), dAtomCharge(aTo),
               dDielectric, dRon, dRoff, dCap);
            if (iDist == 3) dELEC *= dEScale14;
        dEnergy += dVDW + dELEC;
    }
    return dEnergy;
}




/*
--------------------------------------------------------

        Create bonds in a distance search
        
*/


        
/*
 *      iToolDistanceSearch
 *
 *      Author: Christian Schafmeister (1991)
 *      Amended: Bill Ross (add shortest bonds first) 1993
 *
 *      Do an N^2 search of all atoms, searching for
 *      pairs that are close enough to create a bond between
 *      them.  The argument bAbsoluteDistance is used to determine
 *      the criteria to use to create bonds.   If bAbsoluteDistance
 *      is true then dCloseness is used as an absolute distance
 *      where atoms closer than that are bonded.  If false then
 *      dCloseness is a multiplier of the average of the Van der Waals
 *      distances.
 *
 *      iOperation defines whether bonds should be created or
 *      if close contacts should be just reported.
 *
 *      Return the number of bonds created or close contacts found.
 */

typedef struct  {
        VECTOR          vPos;
        double          dR;
        ATOM            aAtom;
} BONDSEARCHt;

typedef struct {
        ATOM            aAtom1, aAtom2;
        double          dDist;
} PAIRt;

int
iToolDistanceSearch( CONTAINER cCont, double dCloseness, bool bAbsoluteDistance,
                                int iOperation )
{
VARARRAY                vaAtoms;
int                     iAtoms, i, j;
ATOM                    aAtom;
BONDSEARCHt             *bsPAtom1, *bsPAtom2;
VECTOR                  vPos, vPos2;
double                  dR, dX, dY, dZ;
double                  dDist, dMaxR;
STRING                  sTemp, sTemp1, sTemp2;
int                     iCount;
// Identified bonding pairs (for bond creation only):
VARARRAY                vaPairs;
PAIRt                   pair, *Ppair;
int                     iPairs;
// Neighbor grid points (query points):
VARARRAY                vaPoints;
// Neighbor grid pairs (distance results):
const Pair              *pairGrid;
size_t                  npairs;


                /* Collect all of the atoms in the CONTAINER cCont */
                /* into an array of positions and Rs for faster */
                /* checking of close contacts */

    vaPoints = vaVarArrayCreate( sizeof(Point) );
    vaAtoms = vaVarArrayCreate( sizeof(BONDSEARCHt) );
    if ( iOperation == DISTANCE_SEARCH_CREATE_BONDS ) vaPairs = vaVarArrayCreate( sizeof(PAIRt) );
    dMaxR = 0;
    iAtoms = 0;
    LOOPOVERALL(cCont,ATOMS,aAtom,lTemp) {
        Point p = {
                vAtomPosition( aAtom ).dX,
                vAtomPosition( aAtom ).dY,
                vAtomPosition( aAtom ).dZ,
                1, // one big group
                { .member = iAtoms }};
        VarArrayAdd(vaPoints, &p);
        dR = dToolAtomR( aAtom );
        if ( dR < 0.1 )       {
            /* R unknown or 0 */
            if ( iAtomElement( aAtom ) == HYDROGEN )
                dR = 1.0;
            else
                dR = ATOM_DEFAULT_RADIUS;
        }
        dR *= dCloseness;
        BONDSEARCHt b = { vAtomPosition(aAtom), dR, aAtom };
        VarArrayAdd(vaAtoms, &b);
        if (dR > dMaxR) dMaxR = dR;
        iAtoms++;
    }
    if (iAtoms < 2) {
        VarArrayDestroy(&vaPoints);
        VarArrayDestroy(&vaAtoms);
    }
    
    if ( iAtoms == 0 ) {
        VPWARN("No atoms to bond\n" );
        return  0 ;
    }
    if ( iAtoms < 2 ) {
        VPWARN("Only one atom\n" );
        return  0 ;
    }

    NeighborGrid    *ngAtoms;
    unsigned int nbgroups[2]={0,iAtoms};
    ngAtoms = neighbor_grid_setup(PVAI(vaPoints, Point, 0), nbgroups[1], nbgroups, 1,
            bAbsoluteDistance ? dCloseness : dMaxR);

                /* Compare the position of every atom with every other */
                /* atom, looking for possible bonding contacts.  If one */
                /* is found and a bond can be created then create a bond */

    iCount = 0;
    bsPAtom1 = PVAI( vaAtoms, BONDSEARCHt, 0 );
    for ( i=0; i<iAtoms; i++, bsPAtom1++ ) {
        vPos = bsPAtom1->vPos;
        if (neighbor_grid_query_point(ngAtoms,vPos.dX,vPos.dY,vPos.dZ,
                          -1, 0, &pairGrid, &npairs))
            VPFATAL("Problem with Neighbor Grid query\n");
        for (j=0;j<npairs;j++) {
            bsPAtom2 = PVAI( vaAtoms, BONDSEARCHt, pairGrid[j].to_member );
            if (iContainerSequence(bsPAtom1->aAtom) > iContainerSequence(bsPAtom2->aAtom)) continue;

            if (bsPAtom1 == bsPAtom2) continue;

            if ( bAtomBondedTo( bsPAtom1->aAtom, bsPAtom2->aAtom ) )
                continue;

            vPos2 = bsPAtom2->vPos;

            if ( bAbsoluteDistance ) 
                dR = dCloseness;
            else
                dR = 0.5 * (bsPAtom1->dR + bsPAtom2->dR);
            dR *= dR;

            dX = dVX(&vPos) - dVX(&vPos2);
            dY = dVY(&vPos) - dVY(&vPos2);
            dZ = dVZ(&vPos) - dVZ(&vPos2);
            dDist = dX*dX + dY*dY + dZ*dZ;

            if ( dDist < dR ) {

                        /* Check if there is already a bond between them */
                
                    iCount++;
                    switch ( iOperation ) {
                        case DISTANCE_SEARCH_CREATE_BONDS:

                            /*
                             *  create list of bondable atoms & the distances
                             */

                            if ( iAtomElement(bsPAtom1->aAtom) == HYDROGEN &&
                                 iAtomElement(bsPAtom2->aAtom) == HYDROGEN ) {
                                VP2("Hydrogens %s and %s within bonding distance\n",
                                   sContainerFullDescriptor( 
                                                (CONTAINER)bsPAtom1->aAtom, sTemp1 ),
                                   sContainerFullDescriptor( 
                                                (CONTAINER)bsPAtom2->aAtom, sTemp2 ) );
                                continue;
                            }
                            pair.aAtom1 = bsPAtom1->aAtom;
                            pair.aAtom2 = bsPAtom2->aAtom;
                            pair.dDist = dDist;
                            VarArrayAdd(vaPairs,&pair);
                            break;
                        case DISTANCE_SEARCH_PRINT_WARNINGS:
			  if ( strcmp( sAtomName( bsPAtom1->aAtom ), "EPW" ) == 0 ||
			       strcmp( sAtomName( bsPAtom2->aAtom ), "EPW" ) == 0 ) {
			    /* Lone pair, ignore it  */
			  } else {
                            if (iVerbosity()>2)
                            VPWARN("Close contact of %.3lf angstroms between "
                                "nonbonded atoms %s (iElem=%d) and %s (iElem=%d)\n-------  %s (R=%g) and %s (R=%g)\n",
                                sqrt( dDist ), sAtomName( bsPAtom1->aAtom ), iAtomElement(bsPAtom1->aAtom),
                                sAtomName( bsPAtom2->aAtom ),iAtomElement(bsPAtom1->aAtom),
                                sContainerFullDescriptor( (CONTAINER)bsPAtom1->aAtom, sTemp1 ),bsPAtom1->dR,
                                sContainerFullDescriptor( (CONTAINER)bsPAtom2->aAtom, sTemp2 ),bsPAtom2->dR  );
                            else 
                            VPWARN("Close contact of %.3lf angstroms between "
                                "nonbonded atoms %s and %s\n-------  %s and %s\n",
                                sqrt( dDist ), sAtomName( bsPAtom1->aAtom ), sAtomName( bsPAtom2->aAtom ),
                                sContainerFullDescriptor( (CONTAINER)bsPAtom1->aAtom, sTemp1 ),
                                sContainerFullDescriptor( (CONTAINER)bsPAtom2->aAtom, sTemp2 ));
			  }
			  break;
                        default:
                            DFATAL("Invalid iToolDistanceSearch operation: %d\n",
                                iOperation );
                            break;
                    }
            }
        }                   
    }
    if ( iOperation == DISTANCE_SEARCH_CREATE_BONDS ) {

        /*
         *  assign bonds starting with the shortest distances
         */

        Ppair = PVAI( vaPairs, PAIRt, 0 );
        iPairs = iVarArrayElementCount( vaPairs );

        VP0("%d pairs of atoms within potential bonding distance\n", iCount);
        VP0("%d are not H-H pairs\n", iPairs );

        SortByDouble( Ppair, iPairs, sizeof(PAIRt), &Ppair->dDist, true );
        iCount = 0;
        for (i=0; i<iPairs; i++, Ppair++ ) {
                
                if ( bAtomCoordinationSaturated( Ppair->aAtom1 ) ) {
                        VP0("Atom %s has maximum number of bonds.\n",
                            sContainerFullDescriptor( (CONTAINER)Ppair->aAtom2, sTemp ) );
                        continue;
                }
                if ( bAtomCoordinationSaturated( Ppair->aAtom2 ) ) {
                        VP0("Atom %s has maximum number of bonds.\n",
                            sContainerFullDescriptor( (CONTAINER)Ppair->aAtom2, sTemp ) );
                        continue;
                }
                AtomBondToFlags( Ppair->aAtom1, Ppair->aAtom2, 
                                BONDTEMPORARY | BONDSINGLE );
                iCount++;
        }
        VarArrayDestroy( &vaPairs );
    }

    neighbor_grid_free( ngAtoms );
    VarArrayDestroy(&vaPoints);
    VarArrayDestroy( &vaAtoms );

    return iCount;
}





/*
 *+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+=+
 *
 *      Work with principle axis of the molecule.
 */


/*
 *      ToolOrientPrincipleAxisAlongCoordinateAxis
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Translate the GEOMETRIC center of the UNIT to the origin
 *      and calculate the principle axis, and then rotate the
 *      UNIT so that it's principle axis' are co-linear with
 *      the coordinate axis'.
 */
void
ToolOrientPrincipleAxisAlongCoordinateAxis( UNIT uUnit )
{
VECTOR          vTemp, vEigenvalues;
MATRIX          mMoment, mDiagonalize;
int             iSteps;
ATOM            aAtom;
VECTOR          vPos;
double          dDot;

        /* Translate the GEOMETRIC center of the UNIT to the origin */

    VectorDef( &vTemp, 0.0, 0.0, 0.0 );
    ContainerCenterAt((CONTAINER) uUnit, vTemp );

        /* Now calculate the moment of inertia in terms of GEOMETRY */
        /* meaning assign a mass of 1 to ALL ATOMS */

    MathOpMomentOfInertia( uUnit, mMoment );

        /* Diagonalize the moment of inertia matrix */

    VectorDef( &vEigenvalues, 1.0, 2.0, 3.0 );
    MatrixIdentity( mDiagonalize );
    iSteps = 1234;
    MathOpDiagonalize( mMoment, &vEigenvalues, mDiagonalize, &iSteps );

        /* Check the handedness of the diagonalized matrix */
        /* If it is the wrong hand then it will transform the */
        /* UNIT into a mirror image */

    vPos = vVectorCross( (VECTOR *)mDiagonalize[0], (VECTOR *)mDiagonalize[1] );
    dDot = dVectorDot( &vPos, (VECTOR *)mDiagonalize[2] );
    MESSAGE("The handedness of the transformation is (+1=Right): %lf\n",
                dDot );

        /* If the handedness of the matrix is wrong then change it */
    if ( dDot < 0.0 ) {
        mDiagonalize[2][0] *= -1.0;
        mDiagonalize[2][1] *= -1.0;
        mDiagonalize[2][2] *= -1.0;
    }

        /* Apply the matrix to the UNIT */

    LOOPOVERALL(uUnit,ATOMS,aAtom,lAtoms) {
        vPos = vAtomPosition(aAtom);
        MatrixTimesVector( vPos, mDiagonalize, vPos );
        AtomSetPosition( aAtom, vPos );
    }
}





/*
 *----------------------------------------------------------------
 *
 */


/*
 *      bToolGeometricCenter
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Return a VECTOR that is obtained from the oObjekt
 *      argument.
 *
 *      If oObject is a CONTAINER then the geometric center
 *      of the ATOMs within the CONTAINER is returned.
 *
 *      If oObject is a LIST of CONTAINERs then the geometric
 *      center of all ATOMs withing all of the CONTAINERs is returned.
 *
 *      If oObject is a LIST of 3 ODOUBLEs then the vector
 *      defined by the three doubles is returned.
 *
 *      Return true if the geometric center was defined.
 *
 */
bool
bToolGeometricCenter( OBJEKT oObjekt, VECTOR *vPCenter )
{
LISTLOOP        llElements;
OBJEKT          oElement, oNum;
CONTAINER       cCont;
VECTOR          vPos;
int             i, iCount;
ATOM            aAtom;
bool            bVector;
double          daElements[3];

    if ( bObjectInClass( oObjekt, CONTAINERid ) ) {
        *vPCenter = vContainerGeometricCenter((CONTAINER)oObjekt);
    } else if ( iObjectType(oObjekt) == LISTid ) {
        bVector = true;
        llElements = llListLoop((LIST)oObjekt);
        i = 0;
        while ( (oElement = oListNext(&llElements)) ) {
            if ( iObjectType(oElement) == ASSOCid ) {
                oNum = oAssocObject(oElement);
                if ( iObjectType(oNum) == ODOUBLEid ) {
                    if ( i<3 ) {
                        daElements[i] = dODouble(oNum);
                        i++;
                    } else {
                        bVector = false;
                        break;
                    }
                } else {
                    bVector = false;
                    break;
                }
            } else {
                bVector = false;
                break;
            }
        }
        if ( bVector ) {
            VectorDef( vPCenter, 
                        daElements[0], 
                        daElements[1], 
                        daElements[2] );
        } else {
            VectorDef( &vPos, 0.0, 0.0, 0.0 );
            iCount = 0;
            llElements = llListLoop( (LIST)oObjekt );
            while ( (oElement = oListNext(&llElements)) ) {
                if ( iObjectType(oElement) == ASSOCid ) {
                    cCont = (CONTAINER)oAssocObject(oElement);
                } else 
                    cCont = (CONTAINER)oElement;
                if ( !bObjectInClass( (OBJEKT)cCont, CONTAINERid ) ) 
                        return false;
                LOOPOVERALL(cCont,ATOMS,aAtom,lAtoms) {
                    vPos = vVectorAdd( &vPos, &vAtomPosition(aAtom) );
                    iCount++;
                }
            }
            if ( iCount > 0 ) {
                *vPCenter = vVectorTimesScalar( &vPos, 1/iCount );
            }
        }
    }
    return true;
}


/*
 *      lToolListOfResidues
 *
 *      Author: Christian Schafmeister (1991)
 *
 *      Return a list of residues by finding the residues within
 *      the UNIT with the correct sequence numbers.
 *
 *      Arguments:
 *              [0] -   Unit with residues.
 *              [1] -   List of residue numbers or ranges.
 *
 *      Ranges are expressed as two element lists within the main
 *      list.
 *
 */
LIST
lToolListOfResidues( UNIT uUnit, LIST lResidues )
{
LIST            lList;
LISTLOOP        llNumbers, llTemp;
CONTAINER       cAdd;
int             iSeq, iSeqStart, iSeqStop, i;
ASSOC           aAss;
OBJEKT          oObj;
                
    lList = (LIST)oCreate(LISTid);
    llNumbers = llListLoop( lResidues );
    while ( ( aAss = (ASSOC)oListNext(&llNumbers) ) != NULL ) {
        oObj = oAssocObject(aAss);
        if ( iObjectType(oObj) == ODOUBLEid ) {
            iSeq = (int)(dODouble(oObj));
            cAdd = cContainerFindSequence((CONTAINER) uUnit, RESIDUEid, iSeq );
            if ( cAdd != NULL ) {
                ListAdd( lList, (OBJEKT)cAdd );
                MESSAGE("Adding residue %s\n", sContainerName(cAdd) );
            }
            
                /* If the object is a list then get the two values */
                /* that should be in it and search for the range */
                /* of RESIDUEs that they describe */
        } else {
            llTemp = llListLoop( (LIST)oObj );
            aAss = (ASSOC)oListNext(&llTemp);
            if ( aAss == NULL ) {
                VPFATALEXIT("Invalid residue range specified.\n" );
                break;
            }
            iSeqStart = (int)(dODouble(oAssocObject(aAss)));
            aAss = (ASSOC)oListNext(&llTemp);
            if ( aAss == NULL ) {
                VPFATALEXIT("Invalid residue range specified.\n" );
                break;
            }
            iSeqStop  = (int)(dODouble(oAssocObject(aAss)));
            for ( i=iSeqStart; i<=iSeqStop; i++ ) {
                cAdd = cContainerFindSequence((CONTAINER) uUnit, RESIDUEid, i );
                if ( cAdd != NULL ) {
                    ListAdd( lList, (OBJEKT)cAdd );
                    MESSAGE("Adding residue %s\n", sContainerName(cAdd) );
                }
            }
        }
    }
    return lList;
}

/*
 *      2026 SSchott checked modifications to ToolOctBoxCheck, as suggested by 
 *      Nikolai Skrynnikov, Danil Yevdokimov, Olga O. Lebedenko and
 *      Ivan S. Podkorytov and improved with Claude. Mods fixes bugs in padding,
 *      making sure octahedral box is scaled to fit whole solute. Additional
 *      vdW and anisotropic box checks. 
 */
void
ToolOctBoxCheck( UNIT uSolute, double *dPBuf, bool bMsg, bool bIsotropic )
{
ATOM            aAtom;
VECTOR          vPos;
double          dXBox, dYBox, dZBox;
double          dXhalf, dYhalf, dZhalf, dXunit, dYunit, dZunit;
double          dX, dY, dZ, dTmp, dMax, dBmax;

        /*  
         *  get vdw bounding box (set by ToolCenterUnitByRadii)
         *  and isotropize if requested, matching zToolSolvateAndShell
         */
        UnitGetBox( uSolute, &dXBox, &dYBox, &dZBox );
        if ( bIsotropic ) {
                dTmp = MAX(dXBox, dYBox);
                dTmp = MAX(dTmp, dZBox);
                dXBox = dYBox = dZBox = dTmp;
        }

        /*
         *  calc halfbox matching downstream clipping criteria
         */
        dXhalf = 0.5 * dXBox + dPBuf[0];
        dYhalf = 0.5 * dYBox + dPBuf[1];
        dZhalf = 0.5 * dZBox + dPBuf[2];

        /*
         *  find unit vector of diagonal
         */
        dX = dYhalf * dZhalf;
        dY = dXhalf * dZhalf;
        dZ = dXhalf * dYhalf;

        dTmp = 1.0 / sqrt( dX*dX + dY*dY + dZ*dZ );

        dXunit = dX * dTmp;
        dYunit = dY * dTmp;
        dZunit = dZ * dTmp;
        
        /*
         *  find max atom distance from origin along the diagonal
         */
        dMax = 0.0;
        LOOPOVERALL(uSolute,ATOMS,aAtom,lTemp) {
                vPos = vAtomPosition(aAtom);

                dX = dVX(&vPos);
                dY = dVY(&vPos);
                dZ = dVZ(&vPos);

                dTmp =  fabs(dX) * dXunit +
                        fabs(dY) * dYunit +
                        fabs(dZ) * dZunit;
                dTmp += aAtom->dTemp;

                if ( dTmp > dMax )
                        dMax = dTmp;
        }

        /*
         *  calc distance of diagonal face from origin
         */
        dBmax = 1.5 * dXhalf * dYhalf * dZhalf /
                sqrt( dYhalf*dYhalf*dZhalf*dZhalf +
                      dXhalf*dXhalf*dZhalf*dZhalf +
                      dXhalf*dXhalf*dYhalf*dYhalf );
        
        /*
         *  see if diagonal clearance is satisfied
         */
        dTmp = dMax + dPBuf[3];
        if ( dTmp <= dBmax ) {
                if ( dPBuf[3] == 0.0 )
                        VP0("(Diagonal clearance is %f)\n", dMax );
                return;
        }

        /*
         *  not satisfied: scale up box
         */
        dTmp /= dBmax;
        if ( bMsg )
          VP0("Scaling up box by a factor of %f to meet diagonal cut criterion\n",
            dTmp );

        dPBuf[0] += dXhalf * (dTmp - 1.0);                                                                                                                                                          
        dPBuf[1] += dYhalf * (dTmp - 1.0);                                                                                                                                                          
        dPBuf[2] += dZhalf * (dTmp - 1.0); 

}
