/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
#include "myio.h"

FILE *myopen(char *name,char *modus)
{
  FILE *tmp;
  if( (tmp = (FILE *)fopen(name,modus)) == NULL)
    {
      fprintf(stderr,"error opening \"%s\"\n",name);
      exit(-1);
    };
  return ((FILE *)tmp);
}	

/*
  open a file, and exit with an error message if that fails
*/
FILE *myopen_wn(char *name,char *modus, char *program)
{
  FILE *tmp;
  if( (tmp = (FILE *)fopen(name,modus)) == NULL)
    {
      fprintf(stderr,"%s: myopen: error opening \"%s\"\n",program,name);
      exit(-1);
    };
  return ((FILE *)tmp);
}	
