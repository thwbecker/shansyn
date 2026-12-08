/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/* 
   routine to expand spherical harmonic coefficients into
   a field
   
   the coefficients are assumed to be in the physical normalization, that 
   is normalized as in Dahlen and Tromp

   (see abconvert.c for a conversion between geodetic and physical convention)

   uses plgndr to compute the associated Legendre polynomials by the stable recurrence
   formula (see e.g. Numerical Rec.) with included normalization factors

   function value at theta, phi is calculated by summing up l and m contributions
   or doing the m sum as an inverse FFT



*/
#include "shsyn.h"

#define FFT_CAST unsigned long

/*
  shsyn: synthesis of a spherical harmonic expansion read from
  stdin, see phelp() for the arguments; the work is done in
  shsyn_expand()
*/
int main(int argc, char **argv )
{
  int lmax,i,nlon,wrap_around,
    nlat,sum_mode,out_mode,lmax1,nn=0,
    lmsize,rslmsize,rc,
    writeparameterfile=WPF,nr_of_coeff_sets;
  COMP_PRECISION dx,dy,
    dincx,dincy,xmin,xmax,
    ymin,ymax,tmp;

  BOOLEAN calcder,verbose,changed_bounds=FALSE,grd_out;

  char grdfilename[2000]="";
  FILE *out;
#ifndef USE_GMT4
  void *API;
#endif
  verbose=(BE_VERBOSE)?(TRUE):(FALSE);
  /* 
     handle command line arguments 
  */
  if((argc > 1) && (strcmp(argv[1],"-h")==0))
    argc=-9;
  /*
    default settings
  */
  sum_mode=DEF_SUM_MODE;
  out_mode=DEF_OUT_MODE;
  dincx=DEF_INC;
  dincy=-1;
  xmin=XMINS;
  xmax=XMAXS;
  ymin=YMINS;
  ymax=YMAXS;
  //
  switch(argc){
  case 1:{
    break;
  }
  case 2:{
    sscanf(argv[1],DATA_FSCAN_FORMAT,&dincx);
    break;
  }
  case 3:{
    sscanf(argv[1],DATA_FSCAN_FORMAT,&dincx);
    sscanf(argv[2],"%i",&sum_mode);
    break;
  }
  case 4:{
    sscanf(argv[1],DATA_FSCAN_FORMAT,&dincx);
    sscanf(argv[2],"%i",&sum_mode);
    check_out_mode(argv[3],&out_mode,grdfilename);
    break;
  }
  case 8:{
    sscanf(argv[1],DATA_FSCAN_FORMAT,&dincx);
    sscanf(argv[2],"%i",&sum_mode);
    check_out_mode(argv[3],&out_mode,grdfilename);
    sscanf(argv[4],DATA_FSCAN_FORMAT,&xmin);
    sscanf(argv[5],DATA_FSCAN_FORMAT,&xmax);
    sscanf(argv[6],DATA_FSCAN_FORMAT,&ymin);
    sscanf(argv[7],DATA_FSCAN_FORMAT,&ymax);
    changed_bounds=TRUE;
    break;
  }
  case 9:{
    sscanf(argv[1],DATA_FSCAN_FORMAT,&dincx);
    sscanf(argv[2],"%i",&sum_mode);
    check_out_mode(argv[3],&out_mode,grdfilename);
    sscanf(argv[4],DATA_FSCAN_FORMAT,&xmin);
    sscanf(argv[5],DATA_FSCAN_FORMAT,&xmax);
    sscanf(argv[6],DATA_FSCAN_FORMAT,&ymin);
    sscanf(argv[7],DATA_FSCAN_FORMAT,&ymax);
    changed_bounds=TRUE;
    sscanf(argv[8],DATA_FSCAN_FORMAT,&dincy);
    break;
  }
  default:{
    phelp(argv[0]);
    exit(-1);
  }
  }
  if(dincx <= 0.0){
    fprintf(stderr,"%s: spatial increment should be >= 0, dx: %g\n",
	    argv[0],dincx);
    exit(-1);
  }
  if(ymax < ymin){
    tmp=ymin;
    ymin=ymax;
    ymax=tmp;
  }
  if(xmax < xmin){
    tmp=xmin;
    xmin=xmax;
    xmax=tmp;
  }
  if((ymin< -90)||(ymax > 90)){
    fprintf(stderr,"%s: latitude should be between -90 and 90, ymin: %g ymax: %g\n",
	    argv[0],ymin,ymax);
    exit(-1);
  }
  if(changed_bounds && (sum_mode != SUM_OVER_L_AND_M)){
    if(verbose)
      fprintf(stderr,"%s: sum_mode reset to loops since limits changed from defaults\n",
	      argv[0]);
    sum_mode=SUM_OVER_L_AND_M;
  }
  if(dincy == -1)// same y spacing as x spacing
    dincy=dincx;
  // within limits?
  if((sum_mode < SUM_OVER_L_AND_M)  || 
     (sum_mode >  FFT_SUM) || 
     (out_mode < ASCII_STDOUT)|| 
     (out_mode > GRADIENT)){
    fprintf(stderr,"%s: sum_mode %i and out_mode %i out of limits\n",
	    argv[0],sum_mode,out_mode);
    phelp(argv[0]);
    exit(-1);
  }else{
    if(verbose)
      fprintf(stderr,"%s: sum_mode: %i and out_mode: %i\n",
	      argv[0],sum_mode,out_mode);
  }
  if((out_mode != TWO_GRDS) && 
     (out_mode != GRADIENT)){
    // no derivatives
    calcder=FALSE;
    nr_of_coeff_sets=1;
  }else{
    /* 
       have to calculate vector fields, 
       poloidal and tororidal part 
       or gradient of scalar fields
    */
    calcder=TRUE;
    if(out_mode != GRADIENT)
      nr_of_coeff_sets=2;
    else
      nr_of_coeff_sets=1;
  }
  if((out_mode==ONE_GRD) || (out_mode==TWO_GRDS) || (out_mode==GRADIENT))
    grd_out = TRUE;
  else
    grd_out = FALSE;
  if(grd_out){
#ifdef USE_GMT4
    GMT_begin (argc, argv);
#else
    API = GMT_Create_Session (argv[0], 2U, 0, NULL);
#endif
  }

  /* 
     read in the maximum order of expansion 
  */
  rc=fscanf(IN_FILE,"%i",&lmax);
  if(!rc){
    fprintf(stderr,"%s: header read error\n",argv[0]);
    exit(-1);
  }
  if(lmax<0){ 
    phelp(argv[0]);
    exit(-1);
  }
  // limits and ranges
  lmax1=lmax+1;
  rslmsize=lmax1*(lmax1+1);
  lmsize=(int)((COMP_PRECISION)rslmsize/2.0);
  /* number of nodes; the upper bounds are adjusted below to match */
  nlat=(int)floor((ymax-ymin)/dincy+1e-6)+1;
  nlon=(int)floor((xmax-xmin)/dincx+1e-6)+1;
  /* 
     for FFT, change the number of points in longitude to multiple of the FFT 2^n
     further, adjust the phi values
     
     since we are using vector harmonics, avoid poles for now and adjust latitudes
  */
  if(sum_mode == FFT_SUM){
    i=MAX((int)nlon/2,lmax1);
    nn=nextpwrtwo(i);
    nlon=nn*2;
    nlat=(nlat>=nlon/2)?(nlat):(nlon/2);
    if(verbose)
      fprintf(stderr,"%s: readjusting nlon, nlat and xrange for FFT\n",argv[0]);
    xmin=0.0;
    dx = 360.0/(COMP_PRECISION)(nlon);
    // the output will be from 0...360, really
    // even though we only calculate up to 360-dx
    xmax=xmin+dx*((COMP_PRECISION)(nlon-1));

    if((out_mode==TWO_GRDS)||(out_mode==GRADIENT)){
      /*
	avoid the poles: nlat nodes at cell centers, the previous
	version wrote a header with nlat-1 rows and a different
	spacing
      */
      dy = 180.0/(COMP_PRECISION)nlat;
      ymax =  90.0 - dy/2.0;
      ymin = -90.0 + dy/2.0;
    }else{
      dy = 180.0/(COMP_PRECISION)(nlat-1);
      ymax =  90.0;
      ymin = -90.0;
    }

    wrap_around=1;
  }else{
    dx = dincx;
    dy = dincy;
    /* make the upper bounds consistent with the node count */
    xmax = xmin + dx*(COMP_PRECISION)(nlon-1);
    ymax = ymin + dy*(COMP_PRECISION)(nlat-1);
    wrap_around=0;
  }
  if(verbose){
    fprintf(stderr,"%s: lmax=%i nlon=%i nlat=%i\n",
	    argv[0],lmax,nlon+wrap_around,nlat);
    fprintf(stderr,"%s: E=%g dx=%g W=%g S=%g dy=%g N=%g\n",
	    argv[0],xmin,dx,xmax+wrap_around*(COMP_PRECISION)dx,
	    ymin,dy,ymax);
  }
  if(writeparameterfile){// write size of field to file
    out=fopen("expansion.par","w");
    fprintf(out,"%20.10lf %20.10lf %20.10lf %20.10lf %20.10lf %20.10lf %i %i\n",
	    xmin,dx,xmax+wrap_around*dx,
	    ymin,dy,ymax,nlon+wrap_around,nlat);
    fclose(out);
  }
  /* 
     synthesis and output
  */
  shsyn_expand(argv[0],argc,argv,&API,lmax,lmsize,nlat,nlon,wrap_around,
	       sum_mode,out_mode,nr_of_coeff_sets,calcder,verbose,xmin,xmax,
	       ymin,ymax,dx,dy,grdfilename);
  if(verbose)
    fprintf(stderr,"%s: Done.\n",argv[0]);
  if(grd_out){
#ifdef USE_GMT4
    GMT_end (argc, argv);
#else
    /* temp fix */
    GMT_Destroy_Session (API);
#endif
  }
  return 0;
}

/*
  synthesis of the expansion read from stdin on nlat latitudes
  from ymin to ymax and nlon longitudes from xmin, one latitude
  ring at a time, and output as ASCII, binary, or grd file(s)

  sum_mode: SUM_OVER_L_AND_M (direct or chirp-z sums along the
  rings) or FFT_SUM; out_mode as in phelp(); calcder is set for
  vector fields and gradients (two output grids)
*/
void shsyn_expand(char *program, int argc, char **argv, void **API, int lmax,
		  int lmsize, int nlat, int nlon, int wrap_around, int sum_mode,
		  int out_mode, int nr_of_coeff_sets, BOOLEAN calcder,
		  BOOLEAN verbose, COMP_PRECISION xmin, COMP_PRECISION xmax,
		  COMP_PRECISION ymin, COMP_PRECISION ymax, COMP_PRECISION dx,
		  COMP_PRECISION dy, char *grdfilename)
{
  int i,j,k,m,nlon1,lmax1,os1,nout,nfft;
  COMP_PRECISION dtheta,thetamin,thetamax,*y,min,max,avg,phi,
    *sinarr,*cosarr,*tmparr,*ap,*bp,*row,*dptheta,
    *p,*cf,*sf,*bfft,*wa,*wj;
  BOOLEAN use_chirp;
  GMT_PRECISION *gmtval;
  lmax1 = lmax + 1;
  /*
    y coordinates, cos(theta), from ymin (south) to ymax
  */
  if((y=(COMP_PRECISION *)calloc(nlat,sizeof(COMP_PRECISION)))==NULL)
    MEMERROR;
  thetamin = LATITUDE2THETA(ymin);
  thetamax = LATITUDE2THETA(ymax);
  if(nlat > 1)
    dtheta = (thetamax-thetamin)/((COMP_PRECISION)(nlat-1));
  else
    dtheta = 0.0;
  for(i=0;i < nlat;i++)
    y[i] = cos(thetamin + (COMP_PRECISION)i*dtheta);
  /*
    read the coefficients
  */
  if((ap=(COMP_PRECISION *)malloc((size_t)nr_of_coeff_sets*lmsize*sizeof(COMP_PRECISION)))==NULL ||
     (bp=(COMP_PRECISION *)malloc((size_t)nr_of_coeff_sets*lmsize*sizeof(COMP_PRECISION)))==NULL){
    fprintf(stderr,"%s: A B memerror, lmax=%i lmsize=%i\n",program,lmax,lmsize);
    exit(-1);
  }
  read_ab(ap,bp,lmax,program,IN_FILE,nr_of_coeff_sets,lmsize,verbose);
  /*
    work space for one latitude ring: Legendre functions,
    derivatives, Fourier coefficients and function values
  */
  nout = (calcder)?(2):(1);	/* number of output fields */
  nlon1 = nlon + wrap_around;	/* repeat phi = 0 at 360 for FFT */
  if(((p=(COMP_PRECISION *)malloc(lmsize*sizeof(COMP_PRECISION)))==NULL)||
     ((dptheta=(COMP_PRECISION *)malloc(lmsize*sizeof(COMP_PRECISION)))==NULL)||
     ((cf=(COMP_PRECISION *)malloc(nout*lmax1*sizeof(COMP_PRECISION)))==NULL)||
     ((sf=(COMP_PRECISION *)malloc(nout*lmax1*sizeof(COMP_PRECISION)))==NULL)||
     ((row=(COMP_PRECISION *)malloc(nlon1*sizeof(COMP_PRECISION)))==NULL))
    MEMERROR;
  cosarr = sinarr = tmparr = bfft = wa = wj = NULL;
  nfft = 0;
  use_chirp = ((sum_mode == SUM_OVER_L_AND_M) && (lmax >= SHSYN_CHIRP_MIN_L))?(TRUE):(FALSE);
  if(use_chirp){
    /* 
       sum along latitude rings for arbitrary longitude spacing with
       the chirp-z algorithm, O((nlon+lmax) log(nlon+lmax))
    */
    chirp_setup(lmax,nlon,LONGITUDE2PHI(xmin),DEG2RAD(dx),&nfft,&bfft,&wa,&wj);
    if((tmparr=(COMP_PRECISION *)malloc(2*nfft*sizeof(COMP_PRECISION)))==NULL)
      MEMERROR;
    if(verbose)
      fprintf(stderr,"%s: chirp-z summation along rings, FFT length %i\n",program,nfft);
  }else if(sum_mode == SUM_OVER_L_AND_M){
    /* 
       cos(m phi) and sin(m phi) for direct summation, O(nlon lmax)
    */
    if(((cosarr=(COMP_PRECISION *)malloc((size_t)nlon*lmax1*sizeof(COMP_PRECISION)))==NULL)||
       ((sinarr=(COMP_PRECISION *)malloc((size_t)nlon*lmax1*sizeof(COMP_PRECISION)))==NULL))
      MEMERROR;
    for(j=0;j < nlon;j++){
      phi = LONGITUDE2PHI(xmin) + (COMP_PRECISION)j * DEG2RAD(dx);
      os1 = j*lmax1;
      for(m=0;m <= lmax;m++){
	cosarr[os1+m] = cos((COMP_PRECISION)m*phi);
	sinarr[os1+m] = sin((COMP_PRECISION)m*phi);
      }
    }
  }else{
    /* FFT, nlon = 2 nn complex points */
    if((tmparr=(COMP_PRECISION *)malloc(2*nlon*sizeof(COMP_PRECISION)))==NULL)
      MEMERROR;
  }
  if(out_mode == ASCII_STDOUT){
    gmtval = NULL;
  }else{
    if((gmtval=(GMT_PRECISION *)calloc((size_t)nout*nlon1*nlat,sizeof(GMT_PRECISION)))==NULL){
      fprintf(stderr,"%s: memerror for gmtval\n",program);
      exit(-1);
    }
  }
  /* 
     loop over latitudes
  */
  min = FLT_MAX;
  max = -FLT_MAX;
  avg = 0.0;
  for(i=0;i < nlat;i++){
    if(verbose)
      fprintf(stderr,"%s: lat = %11g\r",program,ymin+(COMP_PRECISION)i*dy);
    plgndr((y+i),1,p,lmax);
    ring_synthesis_coeff(out_mode,lmax,y[i],ap,bp,lmsize,p,dptheta,cf,sf);
    for(k=0;k < nout;k++){
      if(use_chirp)
	ring_evaluate_chirp((cf+k*lmax1),(sf+k*lmax1),lmax,nlon,nfft,bfft,wa,wj,tmparr,row);
      else if(sum_mode == SUM_OVER_L_AND_M)
	ring_evaluate_sum((cf+k*lmax1),(sf+k*lmax1),lmax,nlon,cosarr,sinarr,row);
      else
	ring_evaluate_fft((cf+k*lmax1),(sf+k*lmax1),lmax,nlon,tmparr,row);
      if(wrap_around)
	row[nlon] = row[0];
      if(k == 0){		/* statistics for first field */
	for(j=0;j < nlon1;j++){
	  if(row[j] < min)
	    min = row[j];
	  if(row[j] > max)
	    max = row[j];
	  avg += row[j];
	}
      }
      if(out_mode == ASCII_STDOUT){
	/* lines from south to north, west to east */
	for(j=0;j < nlon1;j++){
	  fprintf(OUT_FILE,ASCII_DATA_FORMAT,row[j]);
	  fprintf(OUT_FILE,"\n");
	}
      }else{
	/* grids are stored from north to south */
	os1 = k*nlon1*nlat + (nlat-i-1)*nlon1;
	for(j=0;j < nlon1;j++)
	  gmtval[os1+j] = (GMT_PRECISION)row[j];
      }
    }
  }
  if(verbose){
    fprintf(stderr,"\n%s: min= %10g avg= %10g max= %10g\n",
	    program,min,avg/((COMP_PRECISION)(nlon1*nlat)),max);
  }
  /*
    output
  */
  switch(out_mode){
  case ASCII_STDOUT:
    break;
  case ONE_GRD:
  case BINARY_STDOUT:
    grid_output(out_mode,grdfilename,gmtval,nlon1,nlat,xmin,xmax+wrap_around*dx,
		ymin,ymax,dx,dy,argc,argv,lmax,verbose,API);
    break;
  case TWO_GRDS:
  case GRADIENT:
    my_gmt_write_grd(gmtval, verbose, argc,argv,
		     FIRST_VEL_OUT, nlon1,nlat,
		     xmin, xmax+dx*wrap_around,
		     ymin, ymax, dx,  dy,API);
    my_gmt_write_grd((gmtval+nlon1*nlat), verbose, argc,argv,
		     SECOND_VEL_OUT, nlon1,nlat,
		     xmin, xmax+dx*wrap_around,
		     ymin, ymax, dx,  dy,API);
    break;
  default:
    fprintf(stderr,"inconsistency, out_mode %i undefined \n",out_mode);
    exit(-1);
    break;
  }
  free(y);
  free(ap);
  free(bp);
  free(p);
  free(dptheta);
  free(cf);
  free(sf);
  free(row);
  if(cosarr){
    free(cosarr);
    free(sinarr);
  }
  if(tmparr)
    free(tmparr);
  if(use_chirp){
    free(bfft);
    free(wa);
    free(wj);
  }
  if(gmtval)
    free(gmtval);
}

/*
  smallest power of two >= i
*/
int nextpwrtwo(int i)
{
  COMP_PRECISION y;
  y = ceil(log((COMP_PRECISION)i)*1.44269504088896341);
  return (int)pow(2,y);
}

/*
  print usage of shsyn
*/
void phelp(char *name)
{
  fprintf(stderr,"%s [dincx(%g)] [sum_mode(%i)] [out_mode(%i)] [ xmin(%g) xmax(%g) ymin(%g) ymax(%g) ] [dincy (dincx)]\n\n",
	  name,DEF_INC,DEF_SUM_MODE,DEF_OUT_MODE,
	  XMINS,XMAXS,YMINS,YMAXS);
  fprintf(stderr,"\tExpands spherical harmonics coefficients into spatial domain, the\n");
  fprintf(stderr,"\tinput is Thorsten's ASCII AB format as produced by \"shana\"\n");
  fprintf(stderr,"\t(fully normalized physical convention as in Dahlen and Tromp:\n");
  fprintf(stderr,"\tl_max\n");
  fprintf(stderr,"\tA_00 B_00\n\tA_10 B_10\n\tA_11 B_11\n\t...)\n");
  fprintf(stderr,"\t%s was compiled with %s precision.\n",name,COMPILE_PREC);
  fprintf(stderr,"\tArguments have to be given in the order indicated above.\n");
  fprintf(stderr,"\tdinc:     increment in longitudinal and latitudinal direction\n");
  fprintf(stderr,"\tsum_mode: %i      sum over l, then over m along each latitude, output on the\n",
	  SUM_OVER_L_AND_M);
  fprintf(stderr,"\t                 requested grid (chirp-z FFT for l_max >= %i, direct sum below)\n",
	  SHSYN_CHIRP_MIN_L);
  fprintf(stderr,"\t          %i      sum over l, then radix-2 inverse FFT for m; global output only,\n",
	  FFT_SUM);
  fprintf(stderr,"\t                 nlon and nlat are reset to powers of two, i.e. dinc is changed\n");
  fprintf(stderr,"\tout_mode: %i      for ASCII output in one column\n",
	  ASCII_STDOUT);
  fprintf(stderr,"\t                 bottom to top slow, left to right fast index\n");
  fprintf(stderr,"\t                 can be read, eg., by piping to xyz2grd -ZBLa\n");
  fprintf(stderr,"\t          string for GMT grd output in file \"string.grd\"\n");
  fprintf(stderr,"\t          %i      for GMT style binary output to stdout\n",
	  BINARY_STDOUT);
  fprintf(stderr,"\t                 (scanline, ie. top to bottom, left to right)\n");
  fprintf(stderr,"\t                 can be read, eg., by piping to xyz2grd -ZTLf\n");
  fprintf(stderr,"\t          %i      expects AB for pol. and tor. coefficients\n",
	  TWO_GRDS);
  fprintf(stderr,"\t                 for GMT style binary output to %s (v_phi)and\n",FIRST_VEL_OUT);
  fprintf(stderr,"\t                 %s (v_theta)\n",SECOND_VEL_OUT);
  fprintf(stderr,"\t                 in this case, the format of the expansion file is:\n");
  fprintf(stderr,"\t                 l_max\n");
  fprintf(stderr,"\t                 AP_00 BP_00 AT_00 BT_00\n");
  fprintf(stderr,"\t                 AP_10 BP_10 AT_10 BT_10\n");
  fprintf(stderr,"\t                 AP_11 BP_11 AT_11 BT_11 ...)\n");
  fprintf(stderr,"\t          %i      output of GRADIENT of AB expanded field to %s and\n",
	  GRADIENT,FIRST_VEL_OUT);
  fprintf(stderr,"\t                 %s\n",SECOND_VEL_OUT);
  fprintf(stderr,"\t          This scheme implies that you can not create grid files with\n");
  fprintf(stderr,"\t          names of %i.grd, %i.grd, %i.grd, or %i.grd.\n",
	  ASCII_STDOUT,BINARY_STDOUT,TWO_GRDS,GRADIENT);
  fprintf(stderr,"\t          out_modes %i and %i work with both sum modes\n",TWO_GRDS,GRADIENT);
  fprintf(stderr,"\txmin...:  range for expansion in geographical coordinates, the upper\n");
  fprintf(stderr,"\t          bounds are adjusted to xmin + n dinc\n");
  fprintf(stderr,"\tdinxy:    increment in y direction, if not set equal to increment in x\n");
  fprintf(stderr,"\n");
}

/* read in the spherical harmonic coefficients en block */

void read_ab(COMP_PRECISION *ap, COMP_PRECISION *bp, 
	     int lmax, char *mainname, FILE *in, 
	     int nr_of_coeff_sets,int lmsize,int verbose)
{
  int l,m,i;
  COMP_PRECISION *total_power,tmp_pow;
  total_power=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*nr_of_coeff_sets);
  for(i=0;i<nr_of_coeff_sets;i++)
    total_power[i]=0.0;
  
  for(l=0;l<=lmax;l++){
    for(m=0;m<=l;m++){
      for(i=0;i<nr_of_coeff_sets;i++){
	if((fscanf(IN_FILE,TWO_DATA_FSCAN_FORMAT,
		   (ap+i*lmsize+POSLM(l, m)),
		   (bp+i*lmsize+POSLM(l, m))))!=2){
	  fprintf(stderr,"%s: A B read error, set=%i l=%i m=%i\n",mainname,i,l,m);
	  fprintf(stderr,"%s: expecting %i sets of coefficients\n",mainname,nr_of_coeff_sets);
	  exit(-1);
	}
      }
    }
  }
  if(verbose){
    fprintf(stderr,"%s: read %i sets of coefficients with lmax=%i \n",
	    mainname,nr_of_coeff_sets,lmax);
    for(l=0;l<=lmax && l<5;l++){
      fprintf(stderr,"%s: ",mainname);
      for(i=0;i<nr_of_coeff_sets;i++){
	tmp_pow=degree_power((ap+i*lmsize),(bp+i*lmsize),l,TRUE);
	total_power[i] += tmp_pow;
	fprintf(stderr,"set:%3i l:%4i pow^2:%10g ",i+1,l,tmp_pow);
      }
      fprintf(stderr,"\n");
    }
    for(l=5;l<=lmax;l++)
      for(i=0;i<nr_of_coeff_sets;i++)
	total_power[i] += 
	  degree_power((ap+i*lmsize),(bp+i*lmsize),l,TRUE);
    for(i=0;i<nr_of_coeff_sets;i++)
      fprintf(stderr,"%s: set %i: total power^2 per lmax: %20g\n",
	      mainname,i+1,
	      total_power[i]/((lmax!=0)?
			      ((COMP_PRECISION)lmax):(1.0)));
  }
  free(total_power);
}

/*
  output mode from the command line argument: 0, 2, 3, or 4, or
  else the name of a grd file (mode 1), which is returned in
  grdfilename with .grd appended
*/
void check_out_mode(char *argument, int *out_mode,char *grdfilename)
{
  if(strcmp(argument,"0") == 0)
    *out_mode=0;
  else if(strcmp(argument,"2") == 0)
    *out_mode=2;
  else if(strcmp(argument,"3") == 0)
    *out_mode=3;
  else if(strcmp(argument,"4") == 0)
    *out_mode=4;
  else{
    sprintf(grdfilename,"%s.grd",argument);
    *out_mode=1;
  }
}

/*

  Fourier coefficients of the synthesized field along one latitude
  ring at cos(theta) = y, such that

  f(phi) = c[0] + sum_{m=1}^{lmax} ( c[m] cos(m phi) + s[m] sin(m phi) )

  scalar output: one field in c[0...lmax], s[0...lmax]

  vectors (out_mode TWO_GRDS, poloidal coefficients in ap, bp and
  toroidal in ap+lmsize, bp+lmsize) or gradient (GRADIENT): the
  phi component in c[0...lmax] and the theta component in
  c[lmax+1...2*lmax+1], same for s

  p has to hold the Legendre functions X_lm at y, dptheta is work
  space for the theta derivatives

  at the poles, the m/sin(theta) X_lm and d_theta X_lm limits are
  only non-zero for m = 1, where, from Dahlen and Tromp (B.120),
  d_theta X_l1 = -1/2 sqrt(l(l+1)) X_l0, and X_l1/sin(theta) -> +/-
  d_theta X_l1 at the north/south pole

*/
#define SHSYN_POLE_EPS 1e-10
void ring_synthesis_coeff(int out_mode, int lmax, COMP_PRECISION y,
			  COMP_PRECISION *ap, COMP_PRECISION *bp, int lmsize,
			  COMP_PRECISION *p, COMP_PRECISION *dptheta,
			  COMP_PRECISION *c, COMP_PRECISION *s)
{
  int l,m,ip,lmax1,k,nout,at_pole;
  COMP_PRECISION sint,pole_sign,pm,dpt,dpt1,kfac,*at,*bt;
  lmax1 = lmax + 1;
  if((out_mode == TWO_GRDS) || (out_mode == GRADIENT))
    nout = 2;
  else
    nout = 1;
  for(k=0;k < nout*lmax1;k++){
    c[k] = 0.0;
    s[k] = 0.0;
  }
  if(nout == 1){
    /* scalar */
    for(l=0;l <= lmax;l++){
      for(m=0;m <= l;m++){
	ip = POSLM(l,m);
	c[m] += ap[ip] * p[ip];
	s[m] += bp[ip] * p[ip];
      }
    }
  }else{
    at = ap + lmsize;		/* toroidal, only used for TWO_GRDS */
    bt = bp + lmsize;
    sint = sqrt(fabs((1.0-y)*(1.0+y)));
    at_pole = (sint < SHSYN_POLE_EPS)?(TRUE):(FALSE);
    pole_sign = (y > 0)?(1.0):(-1.0);
    if(!at_pole)
      pdtheta_lgndr(&y,1,p,dptheta,lmax,NULL,FALSE);
    for(l=1;l <= lmax;l++){	/* no l = 0 contribution */
      if(out_mode == TWO_GRDS)	/* 1/sqrt(l(l+1)) for vector harmonics */
	kfac = 1.0/sqrt((COMP_PRECISION)l*(COMP_PRECISION)(l+1));
      else
	kfac = 1.0;
      dpt1 = -0.5*sqrt((COMP_PRECISION)l*(COMP_PRECISION)(l+1)) * p[POSLM(l,0)];
      for(m=0;m <= l;m++){
	ip = POSLM(l,m);
	if(!at_pole){
	  pm  = (COMP_PRECISION)m * p[ip]/sint; /* 1/sin(theta) d_phi */
	  dpt = dptheta[ip];			/* d_theta */
	}else{
	  if(m == 1){
	    dpt = dpt1;
	    pm  = pole_sign * dpt1;
	  }else{
	    dpt = 0.0;
	    pm  = 0.0;
	  }
	}
	pm  *= kfac;
	dpt *= kfac;
	if(out_mode == TWO_GRDS){
	  /*
	    u_phi   = (BP P_m - AT D) cos + (-AP P_m - BT D) sin
	    u_theta = (AP D + BT P_m) cos + ( BP D - AT P_m) sin
	  */
	  c[m]       +=  bp[ip]*pm  - at[ip]*dpt;
	  s[m]       += -ap[ip]*pm  - bt[ip]*dpt;
	  c[lmax1+m] +=  ap[ip]*dpt + bt[ip]*pm;
	  s[lmax1+m] +=  bp[ip]*dpt - at[ip]*pm;
	}else{
	  /*
	    1/sin(theta) d_phi f = BP P_m cos - AP P_m sin
	    d_theta f            = AP D cos   + BP D sin
	  */
	  c[m]       +=  bp[ip]*pm;
	  s[m]       += -ap[ip]*pm;
	  c[lmax1+m] +=  ap[ip]*dpt;
	  s[lmax1+m] +=  bp[ip]*dpt;
	}
      }
    }
  }
  /* real spherical harmonics have a sqrt(2) factor for m > 0 */
  for(k=0;k < nout;k++){
    for(m=1;m <= lmax;m++){
      c[k*lmax1+m] *= SQRT_TWO;
      s[k*lmax1+m] *= SQRT_TWO;
    }
  }
}
#undef SHSYN_POLE_EPS

/*
  evaluate f(phi_j) = c[0] + sum_m (c[m] cos(m phi_j) + s[m] sin(m phi_j))
  by direct summation, cosarr[j*(lmax+1)+m] = cos(m phi_j), same for sin
*/
void ring_evaluate_sum(COMP_PRECISION *c, COMP_PRECISION *s, int lmax,
		       int nlon, COMP_PRECISION *cosarr,
		       COMP_PRECISION *sinarr, COMP_PRECISION *row)
{
  int j,m,os,lmax1;
  COMP_PRECISION v;
  lmax1 = lmax + 1;
  for(j=0;j < nlon;j++){
    os = j*lmax1;
    v = c[0];
    for(m=1;m <= lmax;m++){
      v += c[m] * cosarr[os+m];
      v += s[m] * sinarr[os+m];
    }
    row[j] = v;
  }
}

/*
  same, by one inverse FFT for nfft equally spaced phi_j = j 2 pi/nfft
  (nfft has to be a power of two larger than 2*lmax), work has to
  hold 2*nfft values
*/
void ring_evaluate_fft(COMP_PRECISION *c, COMP_PRECISION *s, int lmax,
		       int nfft, COMP_PRECISION *work,
		       COMP_PRECISION *row)
{
  int j,m;
  for(j=0;j < 2*nfft;j++)
    work[j] = 0.0;
  work[0] = c[0];
  for(m=1;m <= lmax;m++){
    /* X_m = (c + i s)/2 and its complex conjugate for -m; dfour1
       with isign = -1 sums X_m exp(-i m phi) */
    work[2*m]          =  0.5*c[m];
    work[2*m+1]        =  0.5*s[m];
    work[2*(nfft-m)]   =  0.5*c[m];
    work[2*(nfft-m)+1] = -0.5*s[m];
  }
  dfour1(work-1,(FFT_CAST)(nfft),-1);
  for(j=0;j < nfft;j++)
    row[j] = work[2*j];
}

/*

  setup for ring_evaluate_chirp(): Bluestein's chirp-z algorithm
  to evaluate sum_m C_m exp(i m phi_j) at the nlon equally spaced
  phi_j = phi0 + j dphi, j = 0...nlon-1, for any dphi and nlon, by
  radix-2 FFTs of length nfft >= nlon + lmax

  uses m j = (m^2 + j^2 - (j-m)^2)/2, so that with w = exp(i dphi)

  sum_m C_m w^(m j) = w^(j^2/2) sum_m [C_m w^(m^2/2)] w^(-(j-m)^2/2)

  which is a convolution. bfft holds the FFT of w^(-k^2/2) for
  k = -lmax...nlon-1, wa = w^(m^2/2) exp(i m phi0), wj = w^(j^2/2),
  all complex, real and imaginary parts interleaved

*/
void chirp_setup(int lmax, int nlon, COMP_PRECISION phi0,
		 COMP_PRECISION dphi, int *nfft, COMP_PRECISION **bfft,
		 COMP_PRECISION **wa, COMP_PRECISION **wj)
{
  int n,k,m,j,idx;
  COMP_PRECISION ang;
  n = 1;
  while(n < (nlon + lmax))
    n *= 2;
  *nfft = n;
  *bfft = (COMP_PRECISION *)calloc(2*n,sizeof(COMP_PRECISION));
  *wa   = (COMP_PRECISION *)malloc(2*(lmax+1)*sizeof(COMP_PRECISION));
  *wj   = (COMP_PRECISION *)malloc(2*nlon*sizeof(COMP_PRECISION));
  if(!(*bfft) || !(*wa) || !(*wj))
    MEMERROR;
  for(k=-lmax;k < nlon;k++){
    ang = -0.5*dphi*(COMP_PRECISION)k*(COMP_PRECISION)k;
    if(k < 0)
      idx = k + n;
    else
      idx = k;
    (*bfft)[2*idx]   = cos(ang);
    (*bfft)[2*idx+1] = sin(ang);
  }
  dfour1((*bfft)-1,(FFT_CAST)n,1);
  for(m=0;m <= lmax;m++){
    ang = 0.5*dphi*(COMP_PRECISION)m*(COMP_PRECISION)m + (COMP_PRECISION)m*phi0;
    (*wa)[2*m]   = cos(ang);
    (*wa)[2*m+1] = sin(ang);
  }
  for(j=0;j < nlon;j++){
    ang = 0.5*dphi*(COMP_PRECISION)j*(COMP_PRECISION)j;
    (*wj)[2*j]   = cos(ang);
    (*wj)[2*j+1] = sin(ang);
  }
}

/*
  evaluate f(phi_j) = c[0] + sum_m (c[m] cos(m phi_j) + s[m] sin(m phi_j))
  with the chirp-z algorithm, see chirp_setup(); work has to hold
  2*nfft values
*/
void ring_evaluate_chirp(COMP_PRECISION *c, COMP_PRECISION *s, int lmax,
			 int nlon, int nfft, COMP_PRECISION *bfft,
			 COMP_PRECISION *wa, COMP_PRECISION *wj,
			 COMP_PRECISION *work, COMP_PRECISION *row)
{
  int j,m;
  COMP_PRECISION cre,cim,zre,zim,norm;
  for(j=0;j < 2*nfft;j++)
    work[j] = 0.0;
  /* a_m = C_m w^(m^2/2) exp(i m phi0), C_m = c_m - i s_m */
  for(m=0;m <= lmax;m++){
    cre = c[m];
    if(m == 0)
      cim = 0.0;
    else
      cim = -s[m];
    work[2*m]   = cre*wa[2*m]   - cim*wa[2*m+1];
    work[2*m+1] = cre*wa[2*m+1] + cim*wa[2*m];
  }
  /* convolution with w^(-k^2/2) */
  dfour1(work-1,(FFT_CAST)nfft,1);
  for(j=0;j < nfft;j++){
    zre = work[2*j]*bfft[2*j]   - work[2*j+1]*bfft[2*j+1];
    zim = work[2*j]*bfft[2*j+1] + work[2*j+1]*bfft[2*j];
    work[2*j]   = zre;
    work[2*j+1] = zim;
  }
  dfour1(work-1,(FFT_CAST)nfft,-1);
  /* real part of w^(j^2/2) times the convolution */
  norm = 1.0/(COMP_PRECISION)nfft;
  for(j=0;j < nlon;j++){
    zre = work[2*j]   * norm;
    zim = work[2*j+1] * norm;
    row[j] = wj[2*j]*zre - wj[2*j+1]*zim;
  }
}
