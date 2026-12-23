/*
 *      File:   leap.c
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
 *              This is the file that starts the LEaP parser.
 *
 *
 *      $Author: sbrozell $
 *      $Date: 2010/02/22 01:59:46 $
 *      $Log: tLeap.c,v $
 *      Revision 10.1  2010/02/22 01:59:46  sbrozell
 *      FixedL
 *      pgcc -D_FILE_OFFSET_BITS=64 -D_LARGEFILE_SOURCE -DBINTRAJ     -c -o tLeap.o tLeap.c
 *      PGC-W-0156-Type not specified, 'int' assumed (tLeap.c: 145)
 *
 *      Revision 10.0  2008/04/15 23:22:21  case
 *      bring tags to 10.0
 *
 *      Revision 9.0  2006/04/03 23:35:29  case
 *      bring tag up to version 9.0
 *
 *      Revision 8.2  2006/03/17 02:28:00  case
 *      Wei's changes to start to make things 64-bit clean
 *
 *      Revision 8.1  2006/02/10 20:57:33  case
 *      rename getline -> tl_getline to avoid name conflict with a system getline
 *      funtion
 *
 *      Revision 8.0  2004/03/14 06:19:30  case
 *      updating the version numbers
 *
 *      Revision 7.2  1999/06/15 03:58:06  ross
 *      teLeap compiles
 *
 *      Revision 7.1  1999/04/26 18:45:18  ross
 *      ansify
 *
 *      Revision 7.0  1997/10/08 04:21:38  case
 *      version 5.0
 *
 * Revision 6.1  97/03/29  09:14:30  09:14:30  ross (wilson ross)
 * don't fee line
 * 
 * Revision 6.0  95/03/31  20:53:17  20:53:17  ross (wilson ross)
 * "4.1 release"
 * 
 * Revision 1.6  95/03/23  01:45:46  01:45:46  ross (wilson ross)
 * 1995 copyright
 * 
 * Revision 1.5  95/03/22  04:08:15  04:08:15  ross (wilson ross)
 * romsky
 * 
 * Revision 1.3  93/04/06  00:01:38  schaf
 * Corrected ProgramName stuff
 * 
 * Revision 1.1  92/11/10  20:08:52  schaf
 * Initial revision
 * 
 * Revision 1.1  92/11/10  16:52:17  schaf
 * Initial revision
 * 
 * Revision 1.2  90/11/30  12:52:54  schaf
 * Testing
 * 
 *
 *      The main program for LEaP.
 */


#include        <ctype.h>

#include        "basics.h"
#include        "classes.h"
#include        "dictionary.h"
#include        "parser.h"
#include        "block.h"
#include        "leap.h"
#include        "block.h"
#include        "getline.h"

void ParseInit(RESULTt * rPResult);
void ParseArguments(int argc, char *argv[]);
void ParseShutdown(void);
extern void ParseBlock(BLOCK, RESULTt *);
/*
 *******************************************************************
 *
 *      MAIN PROGRAM
 *
 *
 *      Amended: Vladimir Romanovski (1994)
 *        It was added the ``input-edit'' library facility.
 */

static char *stripwhite(char *string)
{
    register char *s, *t;

    for (s = string; isspace(*s); s++)
        /*EMPTY*/;

    if (*s == '\0')
        return s;

    t = s + strlen(s) - 1;
    while (t > s && isspace(*t))
        t--;

    *++t = '\0';

    return s;
}


int main(int argc, char *argv[])
{
    BLOCK bCmd;
    RESULTt rResult;

    setbuf(stdout, NULL);

    strcpy(GsProgramName, argv[0]);

    BasicsInitialize();
#ifdef DEBUG
    printf("sizeof(OBJEKTt)=%d\n",(int)sizeof(OBJEKTt));
    printf("sizeof(CONTAINERt)=%d\n",(int)sizeof(CONTAINERt));
    printf("sizeof(UNITt)=%d\n",(int)sizeof(UNITt));
    printf("sizeof(RESIDUEt)=%d\n",(int)sizeof(RESIDUEt));
    printf("sizeof(ATOMt)=%d\n",(int)sizeof(ATOMt));
    printf("sizeof(CONTAINERNAMEt)=%d\n",(int)sizeof(CONTAINERNAMEt));
#endif

    GbGraphicalEnvironment = false;

    ParseArguments(argc, argv);

    ParseInit(&rResult);

    bCmd = bBlockCreate();

    while (rResult.iCommand != CMD_QUIT) {
        char *line = NULL;
        char *cp;

        line = tl_getline("> ");
        cp = stripwhite(line);

        if (*cp) {
            gl_histadd(cp);

            for (; *cp; cp++)
                (void) bBlockAddChar(bCmd, *cp);

            if (bBlockAddChar(bCmd, '\n')) {
                ParseBlock(bCmd, &rResult);
                BlockEmpty(bCmd);
            }
        }

    }
    BlockDestroy(&bCmd);

    ParseShutdown();

    BasicsFinalize();

    return 0;
}
