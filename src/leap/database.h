/*
 *      File:   database.h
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
 *              Routines to manage an object oriented database.
 *              The database is an ASCII file with
 *              very little internal structure, making
 *              it human readible, editable, and portable.
 */

#ifndef DATABASE_H
#define DATABASE_H

#ifndef	DICTIONARY_H
#include	"dictionary.h"
#endif


#define MAXDATALINELEN  1000
#define MAXPREFIXSTACK  10

typedef struct  {
	long            lFileOffset;
	STRING          sName;
	int             iType;
	int             iRows;
} ENTRYt;

typedef ENTRYt	*ENTRY;

typedef struct DB_ITEMSTRUCT {
        int      iType;
        union {
            int *integer;
            double *real;
            char *string;
            const char *cstring;
            unsigned char *uchar;
        } ptr;
        int iStride;
        const char *sName;
} DB_ITEMt;

#define DB_ARG_NAME(name,p,size) _Generic((p), \
    int *:       (DB_ITEMt){.iType=ENTRYINTEGER,.ptr.integer = (int*)p, .iStride=size, .sName = name }, \
    double *:    (DB_ITEMt){.iType=ENTRYDOUBLE, .ptr.real = (double*)p, .iStride=size, .sName = name }, \
    char *:      (DB_ITEMt){.iType=ENTRYSTRING, .ptr.string = (char*)p, .iStride=size, .sName = name }, \
    const char *:(DB_ITEMt){.iType=ENTRYSTRING, .ptr.cstring = (const char *)p, .iStride=size, .sName = name } \
)
#define DB_ARG(p,size) _Generic((p), \
    int *:       (DB_ITEMt){.iType=ENTRYINTEGER, .ptr.integer = (int*)p, .iStride=size }, \
    double *:    (DB_ITEMt){.iType=ENTRYDOUBLE, .ptr.real = (double*)p, .iStride=size }, \
    char *:      (DB_ITEMt){.iType=ENTRYSTRING, .ptr.string = (char*)p, .iStride=size }, \
    const char *:(DB_ITEMt){.iType=ENTRYSTRING, .ptr.cstring = (const char *)p, .iStride=size } \
)
#define DB_END() (DB_ITEMt){.iType=0}

#define	DB_READ		1
#define	DB_WRITE	2

#define	DB_RANDOM_ACCESS	1
#define	DB_SEQUENTIAL_ACCESS	2

typedef struct  {
	int		iAccessMode;
	FILE		*fDataBase;
	STRING          sFileName;
	int		iOpenMode;
	int             iPrefix;
	STRING          saPrefixStack[MAXPREFIXSTACK];
	bool            bCompactFileAtClose;
	DICTIONARY      dEntries;
	int             iCurrentLine;
	char            sLookAhead[MAXDATALINELEN];
	int		iLastSequentialOperation;

			/* Loop over entries with a certian prefix */
	STRING		sLoopPrefix;
	DICTLOOP	dlEntryLoop;

} DATABASEt;

typedef DATABASEt	*DATABASE;

#define	LENGTH_NOT_KNOWN	-1

#define ENTRYTYPE       0x0000000F
#define ENTRYINTEGER    0x00000001
#define ENTRYDOUBLE     0x00000002
#define ENTRYSTRING     0x00000003

#define ENTRYMODIFIER   0x000000F0
#define ENTRYSINGLE     0x00000010
#define ENTRYARRAY      0x00000020
#define ENTRYTABLE      0x00000040


/*
 *	DATABASE open modes.
 *
 *	File can be opened for read-only or read-write
 */

#define	OPENREADONLY	1
#define	OPENREADWRITE	2


/*
 *	DATABASE errors.
 */

extern	int	GiDBLastError;
#define	DB_ERROR_NONE			0
#define	DB_ERROR_INVALID_FILE		1
#define	DB_ERROR_INVALID_DATABASE	2

#define iDBLastError()			(GiDBLastError)

/*
 *--------------------------------------------------------------------
 *
 *	Routines for random access files
 */

extern DATABASE		dbDBRndOpen( char *sFileName, int iOpenMode );
extern bool		bDBRndDeleteEntry( DATABASE db, char *sOrgEntry );
extern void		DBRndLoopEntryWithPrefix( DATABASE db, 
				char *sOrgEntry );
extern bool		bDBRndNextEntryWithPrefix( DATABASE db, char *sEntry );

/*
 *--------------------------------------------------------------------
 *
 *	Routines for accessing DB_SEQUENTIAL_ACCESS files
 */

extern DATABASE		dbDBSeqOpen( char *sFileName, int iOpenMode );
extern void		DBSeqRewind( DATABASE db );
extern void		DBSeqSkipData( DATABASE db );
extern long		lDBSeqCurPos( DATABASE db );
extern void		DBSeqGoto( DATABASE db, long lPos );

/*
 *--------------------------------------------------------------------
 *
 *	Routines used on both DB_RANDOM_ACCESS and
 *	DB_SEQUENTIAL_ACCESS files.
 */


#define	sDBName(d)	(d->sName)

extern bool		bDBGetType( DATABASE db, char *sOrgEntry, 
				int *iPType, int *iPLength );
extern bool		bDBGetValue( DATABASE dbData, char *sOrgEntry, 
				int *iPLength, GENP PBuffer, int iBufferInc );
extern void		DBPutValue( DATABASE db, char *sOrgEntry, int iType, 
				int iCount, GENP PData, int iDataInc );
extern bool		bDBGetTableType( DATABASE db, char *sOrgEntry, 
				int *iPType, int *iPLength,
                                DB_ITEMt *items, int iMaxItems, STRING sLine);

extern bool	bDBGetTable( DATABASE db, char *sOrgEntry, int *iPLength, DB_ITEMt *items);
extern void	DBPutTable( DATABASE db, char *sOrgEntry, int iLines, DB_ITEMt *items);

extern void	DBClose( DATABASE *Pdb );
extern void	DBPushPrefix( DATABASE db, char *sStr );
extern void	DBPopPrefix( DATABASE db );
extern void	DBZeroPrefix( DATABASE db );
extern void	DBPushZeroPrefix( DATABASE db, char *sStr );


#endif  /* ifdef DATABASE_H */
