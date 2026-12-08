/* part of the shansyn spherical harmonics package, 

   see COPYRIGHT for license 


*/
#include "shana.h"
int finite(double );		/* why doesn't this get included with math.h? */
#define myfinite(x) (finite((double)(x)))

void spline(COMP_PRECISION *,COMP_PRECISION *,
	    int ,COMP_PRECISION  ,COMP_PRECISION ,
	    COMP_PRECISION *);
/* 
   
   shana

   calculates a real spherical harmonic expansion using theoretical
   physics-type fully normalized spherical harmonics as specified in
   Dahlen and Tromp (Theoretical Global Seismology, 1998, Appendix B)

   uses 

   - binary or ASCII block gridded data on the surface of the Earth
   (can be in GMT/netcdf format) and solves by straightforward
   integration
   
   - irregularly distributed data and performs least squares fit

   - contour lines along which Delta functions are integrated, or

   - individual points whose Delta function contributions are added up

   type shana -h for information on the parameter settings


   possible improvements: FFTs (instead of direct sums) for the
   Fourier sums along latitude rings in block_analysis()

   (c) Thorsten Becker 1999 - 2026 thwbecker@post.harvard.edu


*/
// check for floating exceptions in velocity routines
//
//#define CHECK_FLOATING_EXCEPTION

int main(int argc, char *argv[] )
{
  int lmax,lmc,lmax1,lmsize,nlon,nlat,i,j,opmode,nrp=0,intmode,verbose=BE_VERBOSE,flip=0,pixelreg,
    calculate_derivatives,vectors,nlontimesnlat,os1,os2,rc,pixelreg2,nlon_ls;
  DATA_PRECISION *func=NULL,avg,min,max,*cloc,minphi,maxphi,
    mintheta,maxtheta,dtheta=0.,dphi=0.,*tmp;
  COMP_PRECISION damping,theta,phi;
  double tmpd,pxs,pys;
  char *filename;
#ifdef USE_GMT4
  int ret_code;
  struct GRD_HEADER *header;
  GMT_LONG dummy[4]={0,0,0,0};
  header=(struct GRD_HEADER *)calloc(1,sizeof(struct GRD_HEADER));
  double wesn[6];
#else  /* new GMT API */
  void *API;                        /* The API control structure */
  struct GMT_GRID *G = NULL;        /* Structure to hold output grid */
  struct GMT_GRID_HEADER *header = NULL;
#endif

  filename=(char *)malloc(sizeof(char)*STRING_LENGTH*2);

#ifdef USE_GMT4  
  /*  */
  GMT_begin (argc, argv);
  GMT_grd_init (header, argc, argv, FALSE);
  GMT_program = argv[0];
#else
  API = GMT_Create_Session (argv[0], 2U, 0, NULL);
#endif
  
  if(argc > 1 && strcmp(argv[1],"-h") == 0 )
    argc=-9;

  calculate_derivatives=vectors=FALSE;
  lmax=DEF_LMAX;
  opmode=DEF_OPMODE;
  intmode=DEF_INT_MODE;
  damping = DEF_DAMPING;
  /* 
     argument assignment , check some of the flags
  */
  switch(argc){
  case 1:{
    break;
  }
  case 2:{
    sscanf(argv[1],"%i",&lmax);
    break;
  }
  case 3:{
    sscanf(argv[1],"%i",&lmax);
    check_opmode(argv[2],&opmode,filename,
		 &vectors,&calculate_derivatives);
    break;
  }
  case 4:{
    sscanf(argv[1],"%i",&lmax);
    check_opmode(argv[2],&opmode,filename,
		 &vectors,&calculate_derivatives);
    sscanf(argv[3],"%i",&intmode);
    break;
  }
  case 5:{
    sscanf(argv[1],"%i",&lmax);
    check_opmode(argv[2],&opmode,filename,
		 &vectors,&calculate_derivatives);
    sscanf(argv[3],"%i",&intmode);
    sscanf(argv[4],"%lf",&tmpd);
    damping = (COMP_PRECISION) tmpd;
    break;
  }
  default:{
    phelp(argv[0]);
    exit(-1);
  }}

  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  lmax1 = lmax+1;
  lmc = lmsize*2 - lmax1;
  if(lmax >= 0){
    if(verbose)
      fprintf(stderr,"%s: expansion to l_max=%i, DOF %i-1\n",argv[0],lmax,lmc);
  }else {
    fprintf(stderr,"%s: expansion to l_max=%i doesn't make sense\n",argv[0],lmax);
    phelp(argv[0]);
    exit(-1);
  }
  if(opmode < 0){
    flip=1;
    opmode*= -1;
    if(verbose)
      fprintf(stderr,"%s: latitudes are flipped\n",argv[0]);
  }
  if(intmode == GAUSSIAN)
    fprintf(stderr,"%s: WARNING: Gaussian mode interpolates onto l_max+1 latitudes and aliases any power above l_max\n",
	    argv[0]);
  

  
  /* 

     DATA INPUT 
     
  */
  // flags and default settings for input
  pixelreg=FALSE;
  switch(opmode){
    /* 

       read in binary block data of a global scalar function

    */
  case BLOCK:{
    if(verbose)
      fprintf(stderr,"%s: expecting binary block on offset (grid) coordinates\n",argv[0]);
    rc =fread(&nlat,sizeof(int),1,stdin);
    rc+=fread(&nlon,sizeof(int),1,stdin);
    if(verbose)
      fprintf(stderr,"%s: read dimensions expecting nlon:%i times nlat:%i values\n",
	      argv[0],nlon,nlat);
    myrealloc_dp(&func,(nlontimesnlat=nlon*nlat));
    zero_dp(func,nlontimesnlat);
    rc+=fread(func,sizeof(DATA_PRECISION)*nlontimesnlat,1,stdin);
    minmax(&min,&max,&avg,func,nlontimesnlat);
    //
    // this are the expected input data coordinates
    // dx/2 <= x <= 360-dx/2 and -90+dy/2 <= y <= 90-dy/2
    //
    dphi=      TWOPI/((COMP_PRECISION)nlon);
    minphi=    0.5*dphi;
    maxphi=    minphi+(COMP_PRECISION)(nlon-1)*dphi;
    //
    dtheta=    PI/((COMP_PRECISION)nlat);
    mintheta=  PI - 0.5*dtheta;
    maxtheta=  mintheta-(COMP_PRECISION)(nlat-1)*dtheta;
    if(verbose)
      field_message(minphi,dphi,maxphi,mintheta,dtheta,maxtheta,
		    nlon,nlat,min,max,avg,argv[0]);
    break;
  }
    /* 

       lon lat value data

       CONTOUR:

       read in ASCII contours for integration of Delta functions along
       contours

       POINTS_FOR_AB:
       POINTS_FOR_A_MATRIX:
     
       read in ASCII lon lat coordinates for creation of an A matrix for
       least squares solution of fitting problem OR for spherical
       harmonic analysis of spotted delta function type points that have
       a scalar value

     
    */
  case POINTS_FOR_AB:
  case POINTS_FOR_A_MATRIX:
  case POINTS_FOR_A_MATRIX_ASCII:
  case POINTS_FOR_AVEC_MATRIX:
  case POINTS_FOR_AVEC_MATRIX_ASCII:
  case CONTOUR:{ 
    if(verbose){
      if(intmode == LEAST_SQUARES)
	fprintf(stderr,"%s: reading lon lat z for least squares fit of spherical harmonics\n",
		argv[0]);
      else{
	if(opmode == CONTOUR)
	  fprintf(stderr,"%s: reading contour lon lat z tripels along which to integrate\n",argv[0]);
	else if(opmode == POINTS_FOR_A_MATRIX)
	  fprintf(stderr,"%s: expecting lon lat z for A matrix (binary, single precision) output (z unused)\n",
		  argv[0]);
	else if(opmode == POINTS_FOR_AVEC_MATRIX)
	  fprintf(stderr,"%s: expecting lon lat z for A matrix vector field (binary, single precision) output (z unused)\n",
		  argv[0]);
	else if(opmode == POINTS_FOR_A_MATRIX_ASCII)
	  fprintf(stderr,"%s: expecting lon lat z for A matrix (ascii) output (z unused)\n",
		  argv[0]);
	else if(opmode == POINTS_FOR_AVEC_MATRIX_ASCII)
	  fprintf(stderr,"%s: expecting lon lat z for A matrix vector field (ascii) output (z unused)\n",
		  argv[0]);
	else if(opmode == POINTS_FOR_AB)
	  fprintf(stderr,"%s: expecting lon lat z for sum over Delta points\n",argv[0]);
      }
    }
    nrp=1;
    mymalloc_dp(&cloc,2*nrp);
    myrealloc_dp(&func,nrp);
    os1 = 0;
    while(fscanf(stdin,THREE_GMTDATA_FSCAN_FORMAT,
		 (cloc+os1),(cloc+os1+1),(func+(nrp-1))) == 3){
      /* reformat coordinates */
      *(cloc+os1)  =LONGITUDE2PHI( *(cloc+os1));
      *(cloc+os1+1)=LATITUDE2THETA(*(cloc+os1+1));
      nrp++;
      os1 += 2;
      myrealloc_dp(&cloc,2*nrp);
      myrealloc_dp(&func,nrp);
    }
    nrp--;
    if(verbose)
      fprintf(stderr,"%s: read %i points\n",argv[0],nrp);
    if(!nrp){
      fprintf(stderr,"%s: Exiting, no data.\n",argv[0]);
      exit(-1);
    }
    minmax(&min,&max,&avg,func,nrp);
    if((opmode == CONTOUR)&&(intmode != LEAST_SQUARES))	/* contour input */
      if(nrp!=1)
	for(i=0;i<nrp;i++)
	  if(dist_rad(cloc,i, (i<nrp-1)?(i+1):(i-1)) > 0.5*PI/(COMP_PRECISION)lmax){
	    fprintf(stderr,"%s: pts. %i and %i have low spacing of %g degrees\n",
		    argv[0],i,i+1,dist_rad(cloc,i, (i<nrp-1)?(i+1):(i-1))/PIOVERONEEIGHTY);
	    fprintf(stderr,"%s: maximum should be around %g for lmax=%i\n",
		    argv[0],90.0/(COMP_PRECISION)lmax,lmax);
	  }
    
    if(verbose)
      fprintf(stderr,"%s: min=%10g avg=%10g max=%10g\n",
	      argv[0],min,avg/((COMP_PRECISION)(nrp)),max);
    break;
  } 
    /* 

       read in ASCII block data of a global scalar function
  
    */
  case ASCII_BLOCK:{
    if(verbose)
      fprintf(stderr,"%s: reading ascii block on grid registration coordinates\n",argv[0]);
    nlon=1;

    myrealloc_dp(&func,nlon);
    while((fscanf(stdin,"%f ",(func+nlon-1)))==1){
      nlon++;
      myrealloc_dp(&func,nlon);
    }
    nlon--;
    nlat=(int)sqrt((COMP_PRECISION)nlon/2.);
    nlon=2*nlat;

    // swap ordering
    mymalloc_dp(&tmp,nlon*nlat);
    for(os1=i=0;i<nlat;i++,os1+=nlon)
      for(os2=j=0;j<nlon;j++,os2+=nlat)
	*(tmp+os2+i)= *(func+os1+j);
    j=nlon*nlat;
    for(i=0;i<j;i++)
      func[i]= tmp[i];
    free(tmp);

    // dx/2 <= x <= 360-dx/2 and -90+dy/2 <= y <= 90-dy/2
    if(verbose)
      fprintf(stderr,"%s: nlon=%i, nlat=%i\n",argv[0],nlon,nlat);
    minmax(&min,&max,&avg,func,nlat*nlon);
    dphi=  TWOPI/((COMP_PRECISION)nlon);
    minphi=0.5*dphi;
    maxphi=minphi+(COMP_PRECISION)(nlon-1)*dphi;
    dtheta=  PI/((COMP_PRECISION)nlat);
    mintheta=PI - 0.5*dtheta;
    maxtheta=mintheta - (COMP_PRECISION)(nlat-1)*dtheta;
    if(verbose)
      field_message(minphi,dphi,maxphi,mintheta,dtheta,maxtheta,nlon,nlat,min,max,avg,argv[0]);
    break;
  }
    /* 
       
       read in ASCII block data of a global scalar function with header
       
    */
  case ASCII_BLOCK_HEADER:{
    if(verbose)
      fprintf(stderr,"%s: reading ascii block with header\n",argv[0]);
    
    if(fscanf(stdin,"%i %i %f %f %f %f\n",&nlon,&nlat,&minphi,&maxphi,&mintheta,&maxtheta)!=6){
      fprintf(stderr,"%s: need header line with nlon nlat minphi maxphi mintheta maxtheta\n\n",argv[0]);
      exit(-1);
    }
    minphi=  LONGITUDE2PHI(minphi);
    maxphi=  LONGITUDE2PHI(maxphi);
    mintheta=LATITUDE2THETA(mintheta);
    maxtheta=LATITUDE2THETA(maxtheta);
    dphi=  (maxphi-minphi)    /((COMP_PRECISION)(nlon-1));
    dtheta=fabs((maxtheta-mintheta)/((COMP_PRECISION)(nlat-1)));
    myrealloc_dp(&func,(nlontimesnlat=nlon*nlat));
    /* read in data */
    for(i=0;i<nlat;i++)
      for(os1=j=0;j<nlon;j++,os1+=nlat)
	if(fscanf(stdin,"%f ",(func+os1+i))!=1){
	  fprintf(stderr,"%s: read error at  %i %i\n",argv[0],i,j);
	  exit(-1);
	}
    if(flip)/* flip the latitudes */
      gmt2myconvention_rotate4(func,nlon,nlat,1);
    minmax(&min,&max,&avg,func,nlontimesnlat);
    if(verbose)
      field_message(minphi,dphi,maxphi,mintheta,dtheta,maxtheta,nlon,nlat,min,max,avg,argv[0]);
    break;
  }
    /* 
     
       read in GMT grd file of scalar data 

    */
  case GMT_BLOCK:{
#ifdef USE_GMT4
    if((ret_code = GMT_read_grd_info (filename,header))< 0){
      /* return code has changed for GMT4, i presume? */
      fprintf(stderr,"%s: error opening %s for grdinfo\n",argv[0],filename);
      exit(-1);
    }else{
      pixelreg=(header->node_offset?TRUE:FALSE);
      minphi=LONGITUDE2PHI(header->x_min+(pixelreg?header->x_inc/2.0:0.0));	
      maxphi=LONGITUDE2PHI(header->x_max-(pixelreg?header->x_inc/2.0:0.0));
      mintheta=LATITUDE2THETA(header->y_min+(pixelreg?header->y_inc/2.0:0.0));	
      maxtheta=LATITUDE2THETA(header->y_max-(pixelreg?header->y_inc/2.0:0.0));
      dphi=  DEG2RAD( header->x_inc);
      dtheta=DEG2RAD( header->y_inc);
      // for grid line registered nx_i = (x_i^max-x_i^min)/dx_i + 1
      // for pixel reg            nx_i = (x_i^max-x_i^min)/dx_i
      nlon=header->nx;
      nlat=header->ny;
    }
#else
    /* read header info */
    if((G = GMT_Read_Data (API, GMT_IS_GRID, GMT_IS_FILE,
			   GMT_IS_SURFACE, GMT_CONTAINER_ONLY, NULL, filename, NULL))==NULL)
      return (-1);
    header = G->header;

    pixelreg=(header->registration == GMT_GRID_PIXEL_REG)?TRUE:FALSE;
    minphi=LONGITUDE2PHI(header->wesn[GMT_XLO]+(pixelreg?header->inc[GMT_X]/2.0:0.0));
    maxphi=LONGITUDE2PHI(header->wesn[GMT_XHI]-(pixelreg?header->inc[GMT_X]/2.0:0.0));
    mintheta=LATITUDE2THETA(header->wesn[GMT_YLO]+(pixelreg?header->inc[GMT_Y]/2.0:0.0));
    maxtheta=LATITUDE2THETA(header->wesn[GMT_YHI]-(pixelreg?header->inc[GMT_Y]/2.0:0.0));
    dphi=  DEG2RAD( header->inc[GMT_X]);
    dtheta=DEG2RAD( header->inc[GMT_Y]);
    // for grid line registered nx_i = (x_i^max-x_i^min)/dx_i + 1
    // for pixel reg            nx_i = (x_i^max-x_i^min)/dx_i
    nlon=header->n_columns;
    nlat=header->n_rows;
    
#endif
    if(!vectors){ 
      /* 
	 read in scalar data field from GMT grd file 
      */
      fprintf(stderr,"%s: reading from grd-file %s\n",argv[0],filename);
      myrealloc_dp(&func,nlon*nlat);
#ifdef USE_GMT4
      GMT_read_grd(filename,header, func, 0.0, 0.0, 0.0, 0.0, dummy, 0);
      gmt2myconvention_rotate4(func,nlon,nlat,1.0);
#else
      /* read data */
      if((G = GMT_Read_Data (API, GMT_IS_GRID, GMT_IS_FILE,
			     GMT_IS_SURFACE, GMT_DATA_ONLY, NULL, filename, G))==NULL)
	return (-1);

      gmt2myconvention_rotate(func,nlon,nlat,1,G,API);
#endif
      minmax(&min,&max,&avg,func,(nlontimesnlat=nlat*nlon));
      if(verbose)
	field_message(minphi,dphi,maxphi,mintheta,dtheta,maxtheta,nlon,nlat,min,max,avg,argv[0]);
      if((minphi == maxphi) || (mintheta == maxtheta)){
	fprintf(stderr,"%s: use arrays with non-overlapping borders: %g <= x <= %g, %g <= y <= %g\n",
		argv[0],PHI2LONGITUDE(minphi),PHI2LONGITUDE(maxphi),
		THETA2LATITUDE(mintheta),THETA2LATITUDE(maxtheta));
	exit(-1);
      }
    }else{ 
      /* 
	 read in vectors from two grd files 
	 use dimensions specs from first one and check if second has identical
	 bounds
      */
      if(verbose)
	fprintf(stderr,"%s: reading phi component from grd-file %s\n",argv[0],filename);
      myrealloc_dp(&func,(nlontimesnlat=nlon*nlat)*2);
      /* read from grid */
#ifdef USE_GMT4
      GMT_read_grd (filename,header, func, 0.0, 0.0, 0.0, 0.0, dummy, 0);
      gmt2myconvention_rotate4(func,nlon,nlat,1.0);
#else  /* read datA */
      if((G = GMT_Read_Data (API, GMT_IS_GRID, GMT_IS_FILE,
			     GMT_IS_SURFACE, GMT_DATA_ONLY, NULL, filename, G))==NULL)
	return (-1);
      gmt2myconvention_rotate(func,nlon,nlat,1.0,G,API);
#endif
      minmax(&min,&max,&avg,func,nlontimesnlat);
      if(verbose)
	field_message(minphi,dphi,maxphi,mintheta,dtheta,maxtheta,nlon,nlat,min,max,avg,argv[0]);
      /* second velocity file */
      if(verbose)
	fprintf(stderr,"%s:     and theta component from grd-file %s\n",argv[0],(filename+STRING_LENGTH));

#ifdef USE_GMT4
      if(GMT_read_grd_info ((filename+STRING_LENGTH),header)== -1){
	fprintf(stderr,"%s: error opening %s for grdinfo\n",argv[0],filename);
	exit(-1);
      }
      /* compare cell centers, minphi etc. were shifted for pixel registration */
      pixelreg2 = (header->node_offset)?TRUE:FALSE;
      pxs = (pixelreg2)?(header->x_inc/2.0):(0.0);
      pys = (pixelreg2)?(header->y_inc/2.0):(0.0);
      if(SIGNIFICANTLY_DIFFERENT((header->x_min+pxs), PHI2LONGITUDE(minphi)) ||
	 SIGNIFICANTLY_DIFFERENT((header->y_min+pys), THETA2LATITUDE(mintheta)) ||
	 SIGNIFICANTLY_DIFFERENT((header->x_max-pxs), PHI2LONGITUDE(maxphi)) ||
	 SIGNIFICANTLY_DIFFERENT((header->y_max-pys), THETA2LATITUDE(maxtheta)) ||
	 SIGNIFICANTLY_DIFFERENT(header->nx, nlon) || 
	 SIGNIFICANTLY_DIFFERENT(header->ny, nlat) ||
	 (pixelreg2 != pixelreg)){
	fprintf(stderr,"%s: %s and %s have to have identical size\n",
		argv[0],(filename),(filename+STRING_LENGTH));
	fprintf(stderr,"%s: delta xmin: %g\n",
		argv[0],(header->x_min+pxs)-PHI2LONGITUDE(minphi));
	fprintf(stderr,"%s: delta ymin: %g\n",
		argv[0],(header->y_min+pys)-THETA2LATITUDE(mintheta));
	fprintf(stderr,"%s: delta xmax: %g\n",
		argv[0],(header->x_max-pxs)-PHI2LONGITUDE(maxphi));
	fprintf(stderr,"%s: delta ymax: %g\n",
		argv[0],(header->y_max-pys)-THETA2LATITUDE(maxtheta));
	fprintf(stderr,"%s: delta nx:   %i\n",
		argv[0],header->nx -nlon );
	fprintf(stderr,"%s: delta ny:   %i\n",
		argv[0],header->ny -nlat );
	exit(-1);
      }
      GMT_read_grd ((filename+STRING_LENGTH),header,
		    (func+nlontimesnlat), 0.0, 0.0, 0.0, 0.0, dummy, 0);
      gmt2myconvention_rotate4((func+nlontimesnlat),nlon,nlat,1.0);
      
#else
      if((G = GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_CONTAINER_ONLY, NULL, (filename + STRING_LENGTH), NULL))==NULL)
	return (-1);
      header = G->header;
      /* compare cell centers, minphi etc. were shifted for pixel registration */
      pixelreg2 = (header->registration == GMT_GRID_PIXEL_REG)?TRUE:FALSE;
      pxs = (pixelreg2)?(header->inc[GMT_X]/2.0):(0.0);
      pys = (pixelreg2)?(header->inc[GMT_Y]/2.0):(0.0);
      if(SIGNIFICANTLY_DIFFERENT((header->wesn[GMT_XLO]+pxs), PHI2LONGITUDE(minphi)) ||
	 SIGNIFICANTLY_DIFFERENT((header->wesn[GMT_YLO]+pys), THETA2LATITUDE(mintheta)) ||
	 SIGNIFICANTLY_DIFFERENT((header->wesn[GMT_XHI]-pxs), PHI2LONGITUDE(maxphi)) ||
	 SIGNIFICANTLY_DIFFERENT((header->wesn[GMT_YHI]-pys), THETA2LATITUDE(maxtheta)) ||
	 ((int)header->n_columns != nlon) ||
	 ((int)header->n_rows != nlat) ||
	 (pixelreg2 != pixelreg)){
	fprintf(stderr,"%s: %s and %s have to have identical size\n",
		argv[0],(filename),(filename+STRING_LENGTH));
	fprintf(stderr,"%s: delta xmin: %g\n",
		argv[0],(header->wesn[GMT_XLO]+pxs)-PHI2LONGITUDE(minphi));
	fprintf(stderr,"%s: delta ymin: %g\n",
		argv[0],(header->wesn[GMT_YLO]+pys)-THETA2LATITUDE(mintheta));
	fprintf(stderr,"%s: delta xmax: %g\n",
		argv[0],(header->wesn[GMT_XHI]-pxs)-PHI2LONGITUDE(maxphi));
	fprintf(stderr,"%s: delta ymax: %g\n",
		argv[0],(header->wesn[GMT_YHI]-pys)-THETA2LATITUDE(maxtheta));
	fprintf(stderr,"%s: delta nx:   %i\n",
		argv[0],header->n_columns -nlon );
	fprintf(stderr,"%s: delta ny:   %i\n",
		argv[0],header->n_rows -nlat );
	exit(-1);
      }
      if((G = GMT_Read_Data (API, GMT_IS_GRID, GMT_IS_FILE,
			     GMT_IS_SURFACE, GMT_DATA_ONLY, NULL, (filename+STRING_LENGTH), G))==NULL)
	return (-1);
      gmt2myconvention_rotate((func+nlontimesnlat),nlon,nlat,1.0,G,API);
#endif
      minmax(&min,&max,&avg,(func+nlontimesnlat),nlontimesnlat);
      if(verbose)
	field_message(minphi,dphi,maxphi,mintheta,
		      dtheta,maxtheta,nlon,nlat,min,max,avg,argv[0]);
    } /* end vectors branch */
    if(intmode == LEAST_SQUARES){
      /* 
	 need to initialize cloc array, my convention; a redundant
	 last column at minphi + 360 degrees is not used since it
	 would double the weight of that meridian
      */
      if(fabs((maxphi-minphi) - TWOPI) < 0.25*dphi)
	nlon_ls = nlon - 1;
      else
	nlon_ls = nlon;
      nrp = nlon_ls*nlat;
      mymalloc_dp(&cloc,nrp*2);
      for(j=0,phi=minphi;j < nlon_ls;j++,phi += dphi){ /*  */
	for(i=0,theta=mintheta;i<nlat;i++,theta -= dtheta){ /* theta is the fast index */
	  *(cloc+(j*nlat+i)*2)  =phi;
	  *(cloc+(j*nlat+i)*2+1)=theta;
	}
      }
      if(vectors && (nlon_ls < nlon)){
	/* the theta component has to follow the nrp phi values */
	for(i=0;i < nrp;i++)
	  func[nrp+i] = func[nlontimesnlat+i];
      }
    }
    break;
  }
  default:{
    fprintf(stderr,"%s: opmode %i is not supported\n",argv[0],opmode);
    exit(-1);
  }}
  if((opmode!=CONTOUR) && (opmode!=POINTS_FOR_A_MATRIX) && (opmode!=POINTS_FOR_AVEC_MATRIX) 
     && (opmode!=POINTS_FOR_A_MATRIX_ASCII)&& (opmode!=POINTS_FOR_AVEC_MATRIX_ASCII)	\
     && (opmode!=POINTS_FOR_AB) 
     && (nlat < lmax+1)){
    fprintf(stderr,"%s: nlat (%i) is lower than l_{max}+1 (%i).\n",argv[0],nlat,lmax+1);
    fprintf(stderr,"%s: you might want to use lmax=%i instead\n",argv[0],nlat-1);
    if(intmode == GAUSSIAN){
      fprintf(stderr,"%s: for Gaussian integration mode, we need at least lmax+1 points\n",
	      argv[0]);
      exit(-1);
    }
  }
  if(verbose)
    fprintf(stderr,"%s: input done, computing coefficients...\n",argv[0]);
  calc_coeff(&func,lmax,nlon,nlat,argv[0],opmode,cloc,nrp,intmode,verbose,
	     minphi,maxphi,dphi,mintheta,maxtheta,dtheta,
	     vectors, calculate_derivatives,pixelreg,damping);
  if(verbose)
    fprintf(stderr,"%s:\tdone.\n",argv[0]);

#ifdef USE_GMT4
  // this would be nice, but it saometimes gave a double free error, need to check
  //GMT_end (argc, argv);
#else
  GMT_Destroy_Session (API);
#endif

	
  return 0;
}

/*************************************************************/
/* 

   routine to do the SPHERICAL HARMONIC EXPANSION

*/
/*************************************************************/
void calc_coeff(DATA_PRECISION **func,int lmax,
		int nlon,int nlat, char *program,
		int opmode,DATA_PRECISION *cloc, int nrp,
		int intmode,int verbose,DATA_PRECISION minphi, 
		DATA_PRECISION maxphi,
		DATA_PRECISION dphi,DATA_PRECISION mintheta,
		DATA_PRECISION maxtheta, 
		DATA_PRECISION dtheta, int vectors, 
		int calculate_derivatives, 
		int pixelreg, COMP_PRECISION damping)
{
  /*
    least squares, or integration for block, point, and contour data,
    or output of the A matrix
  */
  if(intmode == LEAST_SQUARES){
    shana_least_squares(func,lmax,program,opmode,cloc,nrp,verbose,vectors,damping);
  }else{
    switch(opmode){
    case GMT_BLOCK:
    case ASCII_BLOCK_HEADER:
    case ASCII_BLOCK:
    case BLOCK:
      shana_block_data(func,lmax,nlon,nlat,program,intmode,verbose,minphi,maxphi,dphi,mintheta,maxtheta,dtheta,vectors);
      break;
    case POINTS_FOR_AB:
    case CONTOUR:
      shana_point_data(func,lmax,program,opmode,cloc,nrp,verbose);
      break;
    case POINTS_FOR_AVEC_MATRIX_ASCII:
    case POINTS_FOR_AVEC_MATRIX:
    case POINTS_FOR_A_MATRIX_ASCII:
    case POINTS_FOR_A_MATRIX:
      shana_a_matrix(lmax,program,opmode,cloc,nrp,verbose,vectors);
      break;
    default:
      fprintf(stderr,"%s: unknown opmode %i\n",program,opmode);
      exit(-1);
      break;
    }
  }
}

/*
  least squares estimate of the coefficients from block, point,
  or contour data, optionally damped; uses make_a() and LAPACK
*/
void shana_least_squares(DATA_PRECISION **func,int lmax, char *program,
			 int opmode,DATA_PRECISION *cloc, int nrp,int verbose, int vectors, COMP_PRECISION damping)
{
  COMP_PRECISION norm,chi2,sum,dnorm;

  int i=0,j,k,l,m,n,lmsize,klim,nsize[3],nrp2,damping_mode;
  /* least squares in double precision, A matrix output stays single precision */
  COMP_PRECISION *aflt = NULL,*sol=NULL, *sigma = NULL,*aflt_copy=NULL;

  DATA_PRECISION *tmp_dfunc,*tmp_cloc;

  // some size and length variables
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  /*


    LEAST SQUARES ESTIMATE

  */
  /* switch damping mode */
  if(fabs(damping) > 0)
    if(damping < 0){
      damping_mode = 2;		/* gradient */
      damping = -damping;
    }
    else
      damping_mode = 1;		/* norm */
  else
    damping_mode = 0;
  if(verbose){
    fprintf(stderr,"%s: least squares inversion, ",program);
    if(damping_mode)
      fprintf(stderr,"%s damping with %g\n",(damping_mode == 1)?("norm"):("roughness"),damping);
    else
      fprintf(stderr,"no damping\n");
  }
  /*

    start inversion part

  */
  switch(opmode){
  case POINTS_FOR_A_MATRIX:
  case POINTS_FOR_A_MATRIX_ASCII:
  case POINTS_FOR_AVEC_MATRIX:
  case POINTS_FOR_AVEC_MATRIX_ASCII:
  case POINTS_FOR_AB:
  case CONTOUR:
  case GMT_BLOCK:
    /*
      weights for every data point
    */
    nrp2 = vectors ? nrp * 2 : nrp;
    myrealloc_cp(&sigma,nrp2);
    /* assign sigma = 1 / weight */
    if(opmode != GMT_BLOCK){
      for(i=0;i < nrp2;i++)
	sigma[i] = 1.0;
    }else{			/* GMT block */
      /*
	block data, weigh by area and reject points at the poles;
	values are kept component-major (all u_phi, then all
	u_theta for vectors) as the rows of the A matrix. the
	previous version interleaved the vector components and
	failed with a count check when pole rows were rejected

	rows are divided by sigma, so sigma = 1/sqrt(sin(theta))
	weighs the squared residuals by sin(theta), proportional to
	the cell area; the previous version used sigma =
	1/sin(theta), i.e. sin^2(theta) weights
      */
      k = 0;
      tmp_dfunc = tmp_cloc = NULL;
      myrealloc_dp(&tmp_cloc,2*nrp);
      myrealloc_dp(&tmp_dfunc,nrp2);
      for(i=0;i < nrp;i++){
	sum = sin(cloc[i*2+1]); /* sin(theta) */
	if(fabs(sum) > EPS_DATA_PREC){
	  /* use this point */
	  tmp_cloc[k*2]   = cloc[i*2];
	  tmp_cloc[k*2+1] = cloc[i*2+1];
	  tmp_dfunc[k] = (*func)[i];
	  sigma[k] = 1.0/sqrt(fabs(sum));
	  if(vectors)		/* stride nrp for now */
	    tmp_dfunc[nrp+k] = (*func)[nrp+i];
	  k++;
	}
      }
      if(verbose)
	fprintf(stderr,"%s: used %i out of %i total points, rejected %i polar latitude points in GMT block\n",
		program,k,nrp,nrp-k);
      if(vectors){
	/* theta components directly after the k phi components */
	for(i=0;i < k;i++){
	  tmp_dfunc[k+i] = tmp_dfunc[nrp+i];
	  sigma[k+i] = sigma[i];
	}
      }
      nrp = k;		/* shrink */
      nrp2 = vectors ? nrp * 2 : nrp;
      myrealloc_cp(&sigma,nrp2);
      myrealloc_dp(&cloc,nrp*2);
      for(i=0;i < nrp*2;i++)
	cloc[i] = tmp_cloc[i];
      myrealloc_dp(func,nrp2);
      for(i=0;i < nrp2;i++)	/* assign */
	*(*func+i) = tmp_dfunc[i];
      free(tmp_dfunc);
      free(tmp_cloc);
    }
    /*

      get the A matrix, fortran style, and use sigma

    */
    make_a(lmax,lmsize,nrp,&aflt,cloc,verbose,
	   program,damping_mode,nsize,damping,TRUE,TRUE,sigma,vectors);
    /*
      save, for variance reduction (choose speed over mem usage)
    */
    myrealloc_cp(&aflt_copy,nsize[2]);
    memcpy(aflt_copy,aflt,(size_t)(nsize[2])*sizeof(COMP_PRECISION));
    /*
      assign data to solution vector which will get overwritten
    */
    myrealloc_cp(&sol,nsize[0]);
    for(i=0;i < nrp2;i++)	/* function values */
      sol[i] = *(*func+i)/sigma[i];
    for(;i < nsize[0];i++)	/* for damping */
      sol[i] = 0.0;
    /* solve and overwrite function values with solution
       coefficients and a matrix with something else */
#ifdef USE_LAPACK
    solver_ab_lls(aflt,nsize[0],nsize[1],sol,program);
#else
    fprintf(stderr,"%s: recompile with LAPACK support, need solver_ab_lls for least squares \n",program);
    exit(-1);
#endif
    /* don't need that output */
    free(aflt);
    /*
      assess solution
    */
    /* solution norm */
    norm = chi2 = 0.0;
    for(i=0;i < nsize[1];i++)
      norm += sol[i]*sol[i];
    norm = sqrt(norm);
    /*
      misfit
    */
    chi2 = dnorm = 0.0;
    klim = vectors ? 2 : 1;
    for(i=0;i < nrp;i++){
      for(k = 0; k < klim;k++){
	n = k*nrp + i;	/* row of the A matrix */
	sum = 0.0;
	for(j=0;j < nsize[1];j++) /* aflt is fortran style and
				     weighted, need to undo */
	  sum += aflt_copy[j*nsize[0]+n] * sol[j];

	sum *= sigma[n];	/* undo 1/sigma scaling for A(i,j) */
	/* misfit/sigma */
	sum = (sum - (*(*func+k*nrp+i)))/sigma[n];
	sum = sum * sum;
	chi2 += sum;
	dnorm += (*(*func+k*nrp+i)) * (*(*func+k*nrp+i));
      }
    }
    dnorm = sqrt(dnorm);
    fprintf(stderr,"%s: solution DOF: %i solution norm: %.5e VR(1-chi/|x|): %.1f%%\n",
	    program,nsize[1],norm,(1-sqrt(chi2)/dnorm)*100);
    free(aflt_copy);
    free(sigma);		/* no use anymore  */

    /*
      output of solution
    */
    fprintf(stdout,"%i\n",lmax);
    if(vectors){
      fprintf(stdout,COEFF_DATA_FORMAT,0.0,0.0);
      fprintf(stdout,"\t");
      fprintf(stdout,COEFF_DATA_FORMAT,0.0,0.0); /* no degree zero term */
      fprintf(stdout,"\n");

      for(j=0,l=1;l <= lmax;l++){
	for(m=0;m <= l;m++){
	  if(m == 0){
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],0.0); /* A */
	    j++;
	    fprintf(stdout,"\t");	/* C */
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],0.0);
	    j++;
	  }else{
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],sol[j+1]); /* AB */
	    j += 2;
	    fprintf(stdout,"\t");
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],sol[j+1]); /* CD */
	    j += 2;
	  }
	  fprintf(stdout,"\n");
	}
      }
    }else{			/* scalar */
      for(j=l=0;l <= lmax;l++){
	for(m=0;m <= l;m++){
	  /* scalar */
	  if(m == 0){
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],0.0);
	    j++;
	  }else{
	    fprintf(stdout,COEFF_DATA_FORMAT,sol[j],sol[j+1]);
	    j += 2;
	  }
	  fprintf(stdout,"\n");
	}
      }
    }
    free(sol);
    break;
  default:
    fprintf(stderr,"opmode %i not implemented for least squares yet\n",opmode);
    exit(-1);
  }
  /*
    END LEAST SQUARES

  */
}

/*
  analysis of block (grid) data by integration in latitude and
  longitude, see block_analysis()
*/
void shana_block_data(DATA_PRECISION **func,int lmax,
		      int nlon,int nlat, char *program,
		      int intmode,int verbose,DATA_PRECISION minphi,
		      DATA_PRECISION maxphi,
		      DATA_PRECISION dphi,DATA_PRECISION mintheta,
		      DATA_PRECISION maxtheta,
		      DATA_PRECISION dtheta, int vectors)
{
  COMP_PRECISION *y=NULL,*x=NULL,theta,phi,tmp,
    *tmp_func,*absc=NULL,*sndder,phirange,
    thetarange;
  COMP_PRECISION normfac;
  int i=0,j,k,l,m,lmsize,lmax1,nlontimesnlat,nr_gauss_pts,lmax_max,os1,ic1,ic2,
    jc1,jc2,phisumlim,thetasumlim,ysumn,warned;
  /* least squares in double precision, A matrix output stays single precision */

  COMP_PRECISION *wring=NULL,*ca=NULL,*cb=NULL,*cat=NULL,*cbt=NULL,x0;
  int nring;
  /* 
     y is cos(theta) 
     x is phi
     p is the legendre function array (point modes)
     for block data, see block_analysis()
     
  */
  y=x=NULL;
#ifdef REDUCE_LMAX
  /*
    this is some sort of check if we have enough data points
    for trapeziodal integration: degree l would normally need
    2l data points to be exact;
  */
  lmax_max=(int)(nlat-1)/2;
#else
  lmax_max=lmax;
#endif
  // some size and length variables
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  lmax1=lmax+1;
  // number of Gauss integration points, should be lmax+1
  nr_gauss_pts=lmax1;
  nlontimesnlat=nlon*nlat;

  /* use block data */
  phirange=fabs(maxphi-minphi);
  thetarange=fabs(maxtheta-mintheta);
  // check the boundaries in longitude to see if full geographical coverage
  // tolerances relative to the grid spacing (input is single precision)
  ic1=(fabs(phirange-TWOPI)<0.25*dphi);
  ic2=(fabs(phirange-TWOPI+dphi)<0.25*dphi);
  if(!ic1 && !ic2){
    fprintf(stderr,"%s: expecting full longitudinal coverage, ics: %i %i, range: %g dx: %g\n",
	    program,ic1,ic2,PHI2LONGITUDE(phirange),PHI2LONGITUDE(dphi));
    exit(-1);
  }else{
    if(ic1){
      /* 
	 full 360 range with redundant repetition
	 of phi=0 value. limit summation to 0...360-dx
      */
      phisumlim=nlon-1;
      // check if values at Greenwich are same
      for(os1=(nlon-1)*nlat,i=warned=0;i<nlat;i++)
	if((*func)[i] != ((*func)[os1+i])){
	  if(!warned){
	    fprintf(stderr,
		    "%s: at least one mismatch at the Greenwich, averaging\n",
		    program);
	    warned=1;
	  }
	  // average in this case
	  (*func)[i]=((*func)[i] + ((*func)[os1+i]))/2.0;
	}
    }else{ // Greenwich only in field once, use all points in x direction
      phisumlim=nlon;
    }
  }
  // now check latitudes
  // a fixed tolerance of 1e-2 misclassified pixel registered grids
  // with spacing < ~0.57 degrees as including the poles
  jc1=(fabs(thetarange-PI)<0.25*dtheta);
  jc2=(fabs(thetarange-PI+dtheta)<0.25*dtheta);
  if(!jc1 && !jc2){
    fprintf(stderr,"%s: expecting full latitudinal coverage, range: %g (%g), %g(%g) %g(%g)\n",
	    program,RAD2DEG(thetarange),RAD2DEG(PI-dtheta),mintheta,THETA2LATITUDE(mintheta),
	    maxtheta,THETA2LATITUDE(maxtheta));
    exit(-1);
  }else{
    thetasumlim=nlat;
    if(jc1){
      /* 
	 full 180 range with both North and South pole values
	 use only half values at poles if we use sum rule, for Gauss, it's OK
      */
      if(intmode == TRAPEZOIDAL)
	for(os1=nlat-1,j=i=0;i<nlon;i++,j+=nlat){
	  ((*func)[j])     /= 2.0;
	  ((*func)[j+os1]) /= 2.0;
	}
      // we should count both polar entries only as a half box, thus
      ysumn=nlat-1;
      // NOTE: this is different from the integration loop end which is
      // thetasumlim and always equal to nlat
    }else{
      // check if whole lat range covered, ie. if offset like -90+dy/2 and 90-dy/2
      if((fabs(mintheta-PI+dtheta/2.0)>1e-6)||
	 (fabs(maxtheta-dtheta/2.0)>1e-6)){
	fprintf(stderr,"%s: error: use latitude range from %g to %g for %g spacing\n",
		program,THETA2LATITUDE(PI-dtheta/2.0),
		THETA2LATITUDE(dtheta/2.0),RAD2DEG(dtheta));
	exit(-1);
      }
      // all boxes count in this case to divide PI
      ysumn=nlat;
    }
  }
  /*
    x coordinates (0 to 2 pi) if pixel registration, shift from original values
    to mid of cell
  */
  myrealloc_cp(&x,nlon);
  zero_cp(x,nlon);
  for(j=0,phi=minphi; j < nlon;j++,phi += dphi)
    x[j]= phi;
  /*
    y coordinates, form 0 (north) to pi (south), y is cos(theta)
  */
  myrealloc_cp(&y,nlat);
  zero_cp(y,nlat);
  // shouldn't use dtheta since this is positive by definition
  tmp=(COMP_PRECISION)(maxtheta-mintheta)/(COMP_PRECISION)(nlat-1);
  // y coords from now on are in cos(theta)
  for(i=0,theta=mintheta; i<nlat;i++,theta += tmp){
    y[i] = cos(theta);
    /* fprintf(stderr,"i: %i nlat: %i y[i]: %12g\n",i,nlat,y[i]); */
  }
  if(intmode == QUADRATURE){
    /*
      recompute nodes in double precision since the grid bounds
      were passed as single precision; the first longitude is
      snapped to a multiple of half the spacing
    */
    tmp = TWOPI/(COMP_PRECISION)phisumlim;
    x0 = 0.5*tmp*rint((COMP_PRECISION)minphi/(0.5*tmp));
    for(j=0;j < nlon;j++)
      x[j] = x0 + (COMP_PRECISION)j*tmp;
    for(i=0;i < nlat;i++){
      if(jc1)		/* poles included */
	theta = PI - PI*(COMP_PRECISION)i/(COMP_PRECISION)(nlat-1);
      else
	theta = PI - PI*((COMP_PRECISION)i+0.5)/(COMP_PRECISION)nlat;
      y[i] = cos(theta);
    }
  }
#ifdef DEBUG
  fprintf(stderr,"%s: integration coord range: x: %g to %g y: %g(%g) to %g(%g)\n",
	  program,
	  PHI2LONGITUDE(x[0]), PHI2LONGITUDE(x[phisumlim-1]),
	  THETA2LATITUDE(acos(y[0])),acos(y[0]),
	  THETA2LATITUDE(acos(y[thetasumlim-1])),
	  acos(y[thetasumlim-1]));
#endif
  /*
    latitude ring nodes (absc, cos(theta)) and weights, such that
    sum_i wring[i] g(absc[i]) approximates int_{-1}^{1} g(x) dx
  */
  switch(intmode){
  case TRAPEZOIDAL:
    /*
      simple sum with sin(theta) d theta per ring; if the range
      includes the poles, the pole values were halved above
    */
    if(verbose)
      fprintf(stderr,"%s: simple summation in theta\n",program);
    nring = thetasumlim;
    mymalloc_cp(&wring,nring);
    for(i=0;i < nring;i++)
      wring[i] = sqrt(fabs((1.0-y[i])*(1.0+y[i]))) * PI/(COMP_PRECISION)ysumn;
    absc = y;
    break;
  case QUADRATURE:
    /*
      Clenshaw-Curtis (poles included) or Fejer's first rule (pixel
      type registration), exact for band limited fields with
      lmax <= (nlat-1)/2
    */
    if(verbose)
      fprintf(stderr,"%s: %s quadrature in theta\n",program,
	      (jc1)?("Clenshaw-Curtis"):("Fejer (first rule)"));
    if(lmax > (nlat-1)/2)
      fprintf(stderr,"%s: WARNING: quadrature is only exact for lmax <= (nlat-1)/2 = %i\n",
	      program,(nlat-1)/2);
    nring = nlat;
    mymalloc_cp(&wring,nring);
    lat_quadrature_weights(nring,jc1,wring);
    absc = y;
    break;
  case GAUSSIAN:
    /*
      interpolate data onto lmax+1 Gauss points with splines,
      then use Gauss-Legendre quadrature
    */
    if(verbose)
      fprintf(stderr,"%s: Using Gaussian integration in theta...\n",program);
    if(nr_gauss_pts > nlat){
      fprintf(stderr,"gauss interpolation assumes that nlat >= nr_gauss_pts\n");
      fprintf(stderr,"now, nlat: %i and nr_gauss_pts: %i\n",
	      nlat, nr_gauss_pts);
      exit(-1);
    }
    nring = nr_gauss_pts;
    mymalloc_cp(&absc,nring);
    mymalloc_cp(&wring,nring);
    /* numerical recipes style, with shifted index */
    gauleg_orig(-1.0,1.0,absc-1,wring-1,nring);
    // arrays for spline interpolation
    mymalloc_cp(&tmp_func,nlat);
    mymalloc_cp(&sndder,nlat);
    for(k=0;// interpolate all values, might be two sets for vel
	k < nlontimesnlat*((vectors)?(2):(1));
	k += nlontimesnlat){
      for(os1=j=0;j<phisumlim;j++,os1+=nlat){// loop through longitude values
	// interpolate the y values on Gauss points
	for(i=0;i<nlat;i++)// lat values to be interpolated
	  tmp_func[i]= *(*func+k+os1+i);
	// linear interpolation
	/*
	  for(i=0;i<nr_gauss_pts;i++)
	  *(func+k+j*nlat+i)=interpolate(y,tmp_func,absc[i],nlat);
	  */
	/*
	  splines
	  obtain second derivatives, use natural condition for
	  boundaries (again, numrec calling style)
	*/
	spline(y-1,tmp_func-1,nlat,1e30,1e30,sndder-1);
	for(i=0;i<nr_gauss_pts;i++)
	  /* interpolate tmp_func(y)
	     with sndder second derivatives
	     as func+j*nlat (absc)
	     func gets overwritten
	  */
	  splint(y-1,tmp_func-1,sndder-1,nlat,absc[i],(*func+k+os1+i));
      }
    }
    free(tmp_func);
    free(sndder);
    break;
  default:{
    fprintf(stderr,"%s: block mode: integration mode %i not implemented.\n",program, intmode);
    phelp(program);
    exit(-1);
    break;
  }}
  /*
    analysis, Fourier sums along rings, then Legendre sums
  */
  normfac = TWO_PI/((COMP_PRECISION)(phisumlim));
  mymalloc_cp(&ca,lmsize);
  mymalloc_cp(&cb,lmsize);
  if(vectors){
    mymalloc_cp(&cat,lmsize);
    mymalloc_cp(&cbt,lmsize);
    if(verbose){
      fprintf(stderr,"%s: using velocity expansion, spheroidal and toroidal output\n",
	      program);
      fprintf(stderr,"%s: Dahlen and Tromp convention\n",
	      program);
    }
  }
  block_analysis(*func,nlat,nlon,nring,phisumlim,absc,wring,x,
		 lmax,vectors,normfac,ca,cb,cat,cbt);
  /*
    output
  */
  fprintf(stdout,"%i\n",lmax);
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      os1 = POSLM(l,m);
      if(l > lmax_max){	/* zero out, too few points */
	ca[os1] = cb[os1] = 0.0;
	if(vectors)
	  cat[os1] = cbt[os1] = 0.0;
      }
      if(vectors){
	fprintf(stdout,"%22.15e %22.15e %22.15e %22.15e\n",
		ca[os1],cb[os1],cat[os1],cbt[os1]);
      }else{
	fprintf(stdout,COEFF_DATA_FORMAT,ca[os1],cb[os1]);
	fprintf(stdout,"\n");
      }
    }
  }
  if(lmax > lmax_max){
    fprintf(stderr,"%s: WARNING: zeroed out all coefficients above %i\n",
	    program,lmax_max);
    fprintf(stderr,"%s: WARNING: since we only have %i points in latitude\n",
	    program,nlat);
  }
  free(wring);
  free(ca);
  free(cb);
  if(vectors){
    free(cat);
    free(cbt);
  }
  if(absc && (absc != y))	/* separate array only for Gauss points */
    free(absc);
  if(y)
    free(y);

  if(x)
    free(x);
}

/*
  coefficients of point data (sums of delta functions) or contour
  data (integration along the contour)
*/
void shana_point_data(DATA_PRECISION **func,int lmax, char *program,
		      int opmode,DATA_PRECISION *cloc, int nrp,int verbose)
{
  COMP_PRECISION *p=NULL,f[3][2],tmp,tmp2,
    ctmp[2],dist;

  int i=0,l,m,lmsize,memneeded,lookup_p=1,coeff,os1;
  /* least squares in double precision, A matrix output stays single precision */

  // some size and length variables
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  /* use data x/y/z to integrate along a contour
     using delta functions
  */

  if(verbose)
    fprintf(stderr,"%s: Initializing...\n",program);
  /* Legendre functions */
  /* check if space needed smaller than MEMLIMIT */
  memneeded=lmsize*nrp*sizeof(COMP_PRECISION)/ONE_MEGABYTE;
  if(memneeded > MEMLIMIT){
    lookup_p=0;
    if(verbose)
      fprintf(stderr,"%s: using individual function calls for Assoc. Legendre pol.\n",
	      program);
  }else{
    if(verbose)
      fprintf(stderr,"%s: constructing Assoc. legendre functions...\n",program);
    myrealloc_cp(&p,lmsize*nrp);
    zero_cp(p,lmsize*nrp);
    plgndr2(cloc,nrp,p,lmax);
  }
  /*
    start output
  */
  if(verbose){
    if(opmode==CONTOUR)
      fprintf(stderr,"%s: Using Dirac function integration along scalar contours\n",program);
    else
      fprintf(stderr,"%s: Using Dirac functions on x/y/z data\n",program);
  }
  fprintf(stdout,"%i\n",lmax);
  if(lookup_p){/* use look up table for the Legendre functions */
    for(l=0;l<=lmax;l++){
      for(m=0;m<=l;m++){
	ctmp[0] = ctmp[1] = 0.0;
	if(nrp == 1){
	  f[0][0] = P(l,m,0) * (COMP_PRECISION)((*func)[0]);
	  if(m==0)
	    ctmp[0] += f[0][0];
	  else{
	    tmp = SQRT_TWO * f[0][0];
	    tmp2 = (COMP_PRECISION)m*(COMP_PRECISION)cloc[0];
	    ctmp[0] += tmp * cos(tmp2);
	    ctmp[1] += tmp * sin(tmp2);
	  }
	}else{
	  /*
	    first function value for a and b,
	    f[first/second value][a or b]
	    Legendre * function * { cos \atop sin}
	  */
	  i=0;// if we just want the SHA of points
	  tmp= P(l,m,i)*(COMP_PRECISION)((*func)[i]);
	  tmp2 = (COMP_PRECISION)m*(COMP_PRECISION)(*(cloc));
	  f[0][0] = tmp * cos(tmp2);
	  f[0][1] = tmp * sin(tmp2);
	  if(opmode != CONTOUR){/* add first term to sum
				   if we are not integrating */
	    tmp=(m==0)?(1.0):(SQRT_TWO);
	    for(coeff=0;coeff<2;coeff++)
	      ctmp[coeff] += tmp * f[0][coeff];
	  }
	  for(os1=2,i=1;i<nrp;i++,os1+=2){/* integrate over points
					     along a contour */
	    tmp= P(l,m,i)*(COMP_PRECISION)((*func)[i]);
	    /* second function value for a and b */
	    tmp2 = (COMP_PRECISION)m*
	      (COMP_PRECISION)(*(cloc+os1));
	    f[1][0] = tmp * cos(tmp2);
	    f[1][1] = tmp * sin(tmp2);
	    if(opmode == CONTOUR){/* we want to integrate
				     over a contour */
	      /* 
		 this gives the scaling factor depending
		 on distance between points, divides it by
		 two for the trapezoidal rule
		 and multiplies by sqrt(2) for m != 0
		 for the normalization of the coefficients
	      */
	      if(m==0)
		dist= dist_rad(cloc,i-1,i) * 0.5;
	      else
		dist= SQRT_TWO * dist_rad(cloc,i-1,i) * 0.5;
	      for(coeff=0;coeff<2;coeff++){/* we can't pull
					      the averaging
					      out of this loop
					      since dist changes! */
		/* sum contributions */
		ctmp[coeff] += dist * (f[0][coeff]+f[1][coeff]);
		/* make the second function value the
		   first for integration */
		f[0][coeff]=f[1][coeff];
	      }
	    }else{/* simply add up contributions of all
		     points to this particular mode */
	      tmp=(m==0)?(1.0):(SQRT_TWO);
	      for(coeff=0;coeff<2;coeff++)
		ctmp[coeff] += tmp * f[1][coeff];
	    }
	  }
	}
	// write coefficients for this mode
	fprintf(stdout,COEFF_DATA_FORMAT,ctmp[0],ctmp[1]);
	fprintf(stdout,"\n");
      }
      if(verbose)
	fprintf(stderr,"%s: l=%i\r",program,l);
    }
  }else{
    /*
      construct Legendre function for every single
      point individually
    */
    for(l=0;l<=lmax;l++){
      for(m=0;m<=l;m++){
	ctmp[0]=ctmp[1]=0.0;
	if(nrp==1){
	  f[0][0] = slgndr(l,m,cos((COMP_PRECISION)cloc[1])) * (COMP_PRECISION)((*func)[0]);
	  if(m==0)
	    ctmp[0] += f[0][0];
	  else{
	    tmp=SQRT_TWO * f[0][0];
	    tmp2 = (COMP_PRECISION)m* (COMP_PRECISION)(*(cloc));
	    ctmp[0] += tmp * cos(tmp2);
	    ctmp[1] += tmp * sin(tmp2);
	  }
	} else {
	  tmp=slgndr(l,m,cos((COMP_PRECISION)cloc[1]));
	  tmp2 = (COMP_PRECISION)m*(COMP_PRECISION)(*(cloc));
	  /* first point, was (*func)[i] with i left over from the
	     previous (l,m) loop */
	  f[0][0] = tmp*(COMP_PRECISION)((*func)[0])*cos(tmp2);
	  f[0][1] = tmp*(COMP_PRECISION)((*func)[0])*sin(tmp2);
	  if(opmode != CONTOUR){// add first term to sum if we are not integrating
	    tmp=(m==0)?(1.0):(SQRT_TWO);
	    for(coeff=0;coeff < 2;coeff++)
	      ctmp[coeff] += tmp * f[0][coeff];
	  }
	  for(os1=2,i=1;i<nrp;i++,os1+=2){/* integrate over points along a contour */
	    tmp=slgndr(l,m,cos((COMP_PRECISION)cloc[i*2+1]));
	    /* second function value for a and b */
	    tmp2 = (COMP_PRECISION)m* (COMP_PRECISION)(*(cloc+os1));
	    f[1][0] = tmp * (COMP_PRECISION)((*func)[i])*cos(tmp2);
	    f[1][1] = tmp * (COMP_PRECISION)((*func)[i])*sin(tmp2);
	    if(opmode == CONTOUR){
	      if(m==0)
		dist= dist_rad(cloc,i-1,i)*0.5;
	      else
		dist= SQRT_TWO * dist_rad(cloc,i-1,i) * 0.5;
	      for(coeff=0;coeff < 2;coeff++){
		ctmp[coeff] += dist * (f[0][coeff]+f[1][coeff]);
		f[0][coeff]=f[1][coeff];
	      }
	    }else{
	      tmp=(m==0)?(1.0):(SQRT_TWO);
	      for(coeff=0;coeff<2;coeff++)
		ctmp[coeff] += tmp * f[1][coeff];
	    }
	  }
	}
	fprintf(stdout,COEFF_DATA_FORMAT,ctmp[0],ctmp[1]);
	fprintf(stdout,"\n");
      }
    }
    if(verbose)
      fprintf(stderr,"\n");
  }

  if(p)
    free(p);
}

/*
  write the A matrix for the least squares problem for point data,
  in ASCII (C style) or binary (Fortran style) format
*/
void shana_a_matrix(int lmax, char *program,
		    int opmode,DATA_PRECISION *cloc, int nrp,int verbose, int vectors)
{
  int i=0,j,lmsize,
    lmc,os1,nsize[3],nrp2;
  /* least squares in double precision, A matrix output stays single precision */
  COMP_PRECISION *aflt = NULL, *sigma = NULL;
  float ftmp;

  // some size and length variables
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  if((opmode == POINTS_FOR_AVEC_MATRIX_ASCII) || (opmode == POINTS_FOR_AVEC_MATRIX))
    vectors = 1;
  else
    vectors = 0;
  /*
    c style matrix, don't divide by sigma
  */
  make_a(lmax,lmsize,nrp,&aflt,cloc,verbose,program,0,nsize,0.0,FALSE,FALSE,sigma,vectors);
  lmc = nsize[1];	/* number of non-zero paramteres */
  if(vectors)
    nrp2 = nrp * 2;
  else
    nrp2 = nrp;
  fprintf(stderr,"%s: (%i points, %i data (vector: %i) and %i different, non-zero coefficients)\n",
	  program,nrp,nrp2,vectors,lmc);
  if((opmode == POINTS_FOR_A_MATRIX_ASCII)||(opmode ==  POINTS_FOR_AVEC_MATRIX_ASCII)){
    for(i=0;i < nrp2;i++){
      for(j=0;j < lmc;j++){	/* print C style */
	fprintf(stdout,"%12.5e ",aflt[i*lmc+j]);
      }
      fprintf(stdout,"\n");
    }
  }else{
    fprintf(stderr,"%s: binary single precision FORTRAN style output will be %i rows by %i cols\n",
	    program,nrp,lmc);

    for(j=0;j < lmc;j++)	/* print */
      for(i=0,os1=j;i < nrp2;i++,os1+=lmc)
	{
	  ftmp = (float)aflt[os1];
	  fwrite(&ftmp,sizeof(float),(size_t)1,stdout);
	}
  }
  free(aflt);
}


/* 

   make an A matrix for least squares solution 

   pass a as NULL on init 

   
   asize[0] = m = number of rows    = number of data ( x 2 for vectors) + (damping ? number of parameters : 0)
   asize[1] = n = number of columns = number of parameters
   asize[2] = n * m

   damping mode: 0: no damping
   1: norm damping constant set to damping
   2: l/L scaled

   sigma is a weighting function
		 
*/


void make_a(int lmax, int lmsize, int nrp, COMP_PRECISION **a, DATA_PRECISION *cloc,int verbose,
	    char *program,int damping_mode, int *asize, COMP_PRECISION damping,
	    int fortran_style,int use_sigma, 
	    COMP_PRECISION *sigma, int vectors)
{
  int lmax1,lmc;
  int i,j,k,klim,l,m,nrp2,ip;
  COMP_PRECISION tmp2,sinmphi,cosmphi,tmp_a,tmp_b,loc_sigma;
  COMP_PRECISION *p,*dptheta,*dp2,scale,*y,sig_l_factor,one_over_sin_theta,yp,sint,pole_sign;
  int at_pole;
  lmax1 = lmax + 1;
  dp2 = NULL;			/* second derivatives are not computed */
  
 
  /* 
     A(m,n) 

     m = number of rows    = number of data (x 2 for vectors ) + (damping ? number of parameters : 0)
     n = number of columns = number of parameters (lmc)

  */
  /* number of non-zero parameters */
  lmc = lmsize*2 - lmax1; 
  if(vectors){
    lmc--;			/* no L = 0 term */
    lmc *= 2;			/* two sets */
    klim = 2;
    nrp2 = nrp * 2;
  }else{
    klim = 1;
    nrp2 = nrp;
  }
  asize[0] = nrp2 + ((damping_mode > 0)?(lmc):(0));
  asize[1] = lmc;
  asize[2] = asize[1] * asize[0];
  if(verbose)
    fprintf(stderr,"%s: A matrix: %i data locations (%i values), %i free parameters, m: %i n: %i, dmode %i dfac %g\n",
	    program,nrp,nrp2,lmc,asize[0],asize[1],damping_mode,damping);
  if(verbose)
    fprintf(stderr,"%s: Initializing A matrix...\n",program);
  myrealloc_cp(a,asize[2]);
  for(i=0;i < asize[2];i++)
    *(*a+i) = 0.0;			/* init as zero */
  
#define LOC_AIJ(i,j) (*(*a + aij(i,j,asize[0],asize[1],fortran_style)))

  /* legendre functions */
  if(verbose)
    fprintf(stderr,"%s: constructing Assoc. legendre functions...lmsize %i nrp %i\n",
	    program,lmsize,nrp);
  mycalloc_cp(&p,lmsize * nrp);
  /* 

     get the legendre functions at the desired latitudes

  */
  plgndr2(cloc,nrp,p,lmax);
  if(vectors){
    /* get derivatives */
    mycalloc_cp(&y,nrp);
    for(i=0;i < nrp;i++)
      y[i] = cos(cloc[i*2+1]);
    /* 
       compute 
    */
    mycalloc_cp(&dptheta,lmsize * nrp);
    pdtheta_lgndr(y,nrp,p,dptheta,lmax,dp2,0);
    free(y);
  }else{
    dp2 = NULL;
  }

  /* 
     use look up table for the Legendre functions,
     assemble matrix in memory
  */

  for(ip=0;ip < nrp;ip++){		    /* loop through points */
    /*
      1/|sin(theta)|, consistent with the Legendre functions; at the
      poles, the limits are used, see vector_basis_factors()
    */
    yp = cos((COMP_PRECISION)cloc[ip*2+1]);
    sint = sqrt(fabs((1.0-yp)*(1.0+yp)));
    at_pole = (sint < 1e-10)?(TRUE):(FALSE);
    one_over_sin_theta = (at_pole)?(0.0):(1.0/sint);
    pole_sign = (yp > 0)?(1.0):(-1.0);
    for(k=0;k < klim;k++){	/* for vectors, will loop; else only
				   executed once */
      i = ip + k  * nrp;	/* data counter, rows of matrix */
      if(use_sigma)
	loc_sigma = sigma[i];
      else
	loc_sigma = 1.0;
#ifdef DEBUG
      if(fabs(loc_sigma) < 1e-5){
	fprintf(stderr,"error, cannot use zero sigma weighting\n");
	exit(-1);
      }
#endif
      j = 0;			/* columns of matrix */
      for(l=0;l <= lmax;l++){
	if(vectors){
	  if(l > 0){
	    /* normalization factor */
	    sig_l_factor = (1/sqrt((COMP_PRECISION)(l*(l+1))));
	    sig_l_factor /= loc_sigma; /* use sigma here */

	    for(m=0;m <= l;m++){
	      vector_basis_factors(l,m,P(l,m,ip),DPTHETA(l,m,ip),P(l,0,ip),
				   at_pole,pole_sign,one_over_sin_theta,&tmp_a,&tmp_b);
	      tmp_a *= sig_l_factor;
	      tmp_b *= sig_l_factor;
	      if(m > 0){
		/* real harmonics normalization, as in the scalar
		   case below; was missing for vectors */
		tmp_a *= SQRT_TWO;
		tmp_b *= SQRT_TWO;
	      }
	      if(m == 0){
		if(k == 0){
		  /* Blm phi */
		  LOC_AIJ(i,j) = (tmp_a);
		  j++;
		  /* Clm phi */
		  LOC_AIJ(i,j) = (-tmp_b);
		  j++;
		}else{
		  /* Blm theta */
		  LOC_AIJ(i,j) = (tmp_b);
		  j++;
		  /* Clm theta */
		  LOC_AIJ(i,j) = (tmp_a);
		  j++;
		}
	      }else{
		tmp2 = (COMP_PRECISION)m* (COMP_PRECISION)(*(cloc+ip*2)); /* m * phi */
		cosmphi = cos(tmp2);
		sinmphi = sin(tmp2);


		/*
		  the 1/sin(theta) d_phi terms: d_phi (A cos + B sin) =
		  m (B cos - A sin); the previous version used A cos + B sin
		  for these, inconsistent with shsyn and block analysis
		*/
		if(k == 0){
		  /* Blm phi */
		  LOC_AIJ(i,j) = (-tmp_a * sinmphi);
		  j++;
		  LOC_AIJ(i,j) = ( tmp_a * cosmphi);
		  j++;
		  /* Clm phi */
		  LOC_AIJ(i,j) = (-tmp_b * cosmphi);
		  j++;
		  LOC_AIJ(i,j) = (-tmp_b * sinmphi);
		  j++;
		}else{
		  /* Blm theta */
		  LOC_AIJ(i,j) = (tmp_b * cosmphi);
		  j++;
		  LOC_AIJ(i,j) = (tmp_b * sinmphi);
		  j++;
		  /* Clm theta */
		  LOC_AIJ(i,j) = (-tmp_a * sinmphi);
		  j++;
		  LOC_AIJ(i,j) = ( tmp_a * cosmphi);
		  j++;
		}
	      }
	    }
	  }
	}else{			/* scalar */
	  for(m=0;m <= l;m++){
	    if(m == 0){
	      LOC_AIJ(i,j) = P(l,m,ip)/loc_sigma;
	      j++;
	    }else{
	      /* m times phi location of data i */
	      tmp2 = (COMP_PRECISION)m* (COMP_PRECISION)(*(cloc+ip*2)); /* m * phi */
	      LOC_AIJ(i,j) = ((SQRT_TWO * P(l,m,ip) * cos(tmp2))/loc_sigma);
	      j++;
	      LOC_AIJ(i,j) = ((SQRT_TWO * P(l,m,ip) * sin(tmp2))/loc_sigma);
	      j++;
	    }
	  }
	}
      }	/* l loop */
    } /* k loop for vectors */
  }   /* end point loop */

  if(verbose)
    fprintf(stderr,"%s: A matrix done.\n",program);

  free(p);
  if(vectors)
    free(dptheta);
    
  for(i=nrp2;i < asize[0];i++){
    j=0;
    /*
      vector fields have no l = 0 parameters; starting at l = 0
      wrote past the end of each damping row and damped the wrong
      parameters
    */
    for(l=(vectors)?(1):(0);l <= lmax;l++){
      switch(damping_mode){
      case 1:			/* norm damping */
	scale = damping;
	break;
      case 2:			/* roughness */
	scale = damping * (double)l/(double)lmax;
	break;
      default:
	fprintf(stderr,"damp mode %i undefined\n",damping_mode);
	exit(-1);
      }
      for(m=0;m <= l;m++){
	if(m == 0){
	  LOC_AIJ(i,j)   = ((i-nrp2) == j)?(scale):(0.0);
	  j++;
	  if(vectors){
	    LOC_AIJ(i,j) = ((i-nrp2) == j)?(scale):(0.0);
	    j++;
	  }
	}else{
	  LOC_AIJ(i,j)   = ((i-nrp2) == j)?(scale):(0.0);
	  j++;
	  LOC_AIJ(i,j)   = ((i-nrp2) == j)?(scale):(0.0);
	  j++;
	  if(vectors){
	    LOC_AIJ(i,j) = ((i-nrp2) == j)?(scale):(0.0);
	    j++;
	    LOC_AIJ(i,j) = ((i-nrp2) == j)?(scale):(0.0);
	    j++;
	  }
	}
      }
    }
  }
#undef LOC_AIJ

}
/* 
   get offset for A(M,N) matrix 

   SLOW!!!
*/
int aij(int i, int j, int m, int n, int fortran_style)
{
#ifdef DEBUG
  if((i >= m)||(j>=n)){
    fprintf(stderr,"aij: out of bounds i: %i m: %i j: %i n: %i\n",i,m,j,n);
    exit(-1);
  }
#endif
  if(fortran_style){
    return j * m + i;
  }else{			/* C style */
    return i * n + j;
  }
}

/* linear interpolation function */
COMP_PRECISION interpolate(COMP_PRECISION *x,DATA_PRECISION *y,COMP_PRECISION x0,int n)
{
  int j,k;
  COMP_PRECISION ifunc,a,b;
  /* 
     find the bordering data points 
  */
  j=k=0;
  while(k<n && x[k]<=x0)
    k++;
  if(k==n){
    k--;
    j=k-1;
  }else if(k==0){
    j=0;
    k=1;
  }else{
    j=k-1;
  }
  // linearly interpolate
  a=(x[k]-x0)/(x[k]-x[j]);
  b=1.0-a;
  ifunc =a*(COMP_PRECISION)y[j];// f[y[j]]
  ifunc+=b*(COMP_PRECISION)y[k];// f[y[k]]=f[y[j+1]]
  return ifunc;
}
/* 
   calculate the distance on the sphere based on my theta and phi 
   coordinates of the contour data points

   returns distance in radians 

*/
DATA_PRECISION dist_rad(DATA_PRECISION *cloc, int i, int j)
{
  COMP_PRECISION tmp1,tmp2,tmp3;
  int os1,os2;
  os1 = i * 2;
  os2 =j * 2;
  tmp1  = (cloc[os2+1]-cloc[os1+1])/2.0;
  tmp1  = sin(tmp1);
  tmp1  = tmp1 * tmp1;
  tmp2  = (cloc[os1]-cloc[os2])/2.0;
  tmp2  = sin(tmp2);
  tmp2  = tmp2 * tmp2;
  tmp3  = tmp1;
  tmp3 += sin(cloc[os1+1]) * sin(cloc[os2+1]) * tmp2;
  tmp3 = sqrt(tmp3);
  return (DATA_PRECISION)(2.0*asin(tmp3));
}
/* since we allow for grd filenames, have to do some funny
   checking for numerical opmodes
*/
void check_opmode(char *argument, int *op_mode, char *filename,
		  int *vectors, int *calculate_derivatives)
{
  char a[3],b[3],c[3],d[3],f[3],g[3],h[3],i[3],j[3];
  sprintf(a,"%1i",BLOCK);
  sprintf(b,"%1i",CONTOUR);
  sprintf(c,"%1i",ASCII_BLOCK);
  sprintf(d,"%1i",ASCII_BLOCK_HEADER);
  sprintf(f,"%1i",POINTS_FOR_A_MATRIX);
  sprintf(g,"%1i",POINTS_FOR_AB);
  sprintf(h,"%1i",POINTS_FOR_A_MATRIX_ASCII);
  sprintf(i,"%1i",POINTS_FOR_AVEC_MATRIX);
  sprintf(j,"%1i",POINTS_FOR_AVEC_MATRIX_ASCII);
 
  if(strcmp(argument,a) == 0)
    *op_mode=BLOCK;
  else if(strcmp(argument,b) == 0)
    *op_mode=CONTOUR;
  else if(strcmp(argument,c) == 0)
    *op_mode=ASCII_BLOCK;
  else if(strcmp(argument,d) == 0)
    *op_mode=ASCII_BLOCK_HEADER;
  else if(strcmp(argument,f) == 0)
    *op_mode=POINTS_FOR_A_MATRIX;
  else if(strcmp(argument,g) == 0)
    *op_mode=POINTS_FOR_AB;
  else if(strcmp(argument,h) == 0)
    *op_mode=POINTS_FOR_A_MATRIX_ASCII;
  else if(strcmp(argument,i) == 0)
    *op_mode=POINTS_FOR_AVEC_MATRIX;
  else if(strcmp(argument,j) == 0)
    *op_mode=POINTS_FOR_AVEC_MATRIX_ASCII;
  else{
    sprintf(filename,"%s.grd",argument);
    *op_mode=GMT_BLOCK;
    if(strcmp(argument,FST_VEC_FILE_START) == 0){
      sprintf((filename+STRING_LENGTH),SCD_VEC_FILE);
      *vectors=TRUE;
      *calculate_derivatives=TRUE;
    }
  }
}
/*
  
  scale, rotate, and check

*/

/* 
   version for GMT4, using array flip 
*/
void gmt2myconvention_rotate4(GMT_PRECISION *func,int nlon,int nlat,
			      GMT_PRECISION factor)
{
  int i,j,warned=0,os1,os2,os3,nm;
  GMT_PRECISION *array;
  mymalloc_dp(&array,nlon * nlat);
  // scale
  nm = nlon*nlat;
  for(i=0;i<nm;i++){
    if(!myfinite(func[i])){
      func[i]=0.0;
      if(!warned){
	fprintf(stderr,"WARNING: at least one NaN entry in the data has been replaced with zero\n");
	warned=1;
      }
    }
    array[i] =  func[i]*factor;
  }
  // rotate
  os3 = (nlat-1) * nlon;
  for(os1=j=0;j<nlon;j++,os1 += nlat){
    for(os2=os3,i=0;i<nlat;i++,os2 -= nlon)
      *(func + os1 + i)= *(array + os2 + j);
  }
  free(array);
}

#ifndef USE_GMT4
/* version for GMT > 4 */
void gmt2myconvention_rotate(GMT_PRECISION *func,int nlon,int nlat,
			     GMT_PRECISION factor, struct GMT_GRID *G, void *API)
{
  int i,j,warned=0,ij,ijm;
  //float mean = 0;
  for(j=0;j < nlon;j++){
    for(i=0;i < nlat;i++){
      ij = GMT_Get_Index (API, G->header, i, j); /* row, col */
      //ijm = j*nlat+i;
      ijm = j*nlat+nlat-1-i;		 /* convert from top down to
					    bottom up */
      func[ijm] =  G->data[ij] * factor; /* assign and scale */
      //mean +=  G->data[ij];
      if(!myfinite(func[ijm])){
	func[ijm] = 0.0;
	if(!warned){
	  fprintf(stderr,"WARNING: at least one NaN entry in the data has been replaced with zero\n");
	  warned=1;
	}
      }
    }
  }
  //fprintf(stderr,"converted %i by %i data, mean: %11g\n",nlon,nlat,mean/(float)nlon*nlat);
}
#endif

/*
  print usage of shana
*/
void phelp(char *name)
{
  fprintf(stderr,"\n%s [l_max, %i] [input mode, %1i] [integration mode, %i] [damping, %g]\n",
	  name,DEF_LMAX,DEF_OPMODE,DEF_INT_MODE,DEF_DAMPING);
  fprintf(stderr,"\t calculates spherical harmonic expansion for norm=1\n\t real theoretical physics spherical harmonic coefficients\n");
  fprintf(stderr,"\t as in Dahlen and Tromp (1998)\n\n");
  fprintf(stderr,"\t l_max:      maximum order of expansion\n");
  fprintf(stderr,"\t input mode: choose different forms of possible input\n\n");
  
  fprintf(stderr,"\t             name<.grd>: read from GMT grd-file\n");
  fprintf(stderr,"\t                         if name is %s, look for %s.grd and %s to\n",
	  FST_VEC_FILE_START,FST_VEC_FILE_START,SCD_VEC_FILE);
  fprintf(stderr,"\t                         expand vector field with phi theta components\n\n");
  fprintf(stderr,"\t             something like \"shana 31 mygrid\" where mygrid.grd is a netcdf/GMT grid file\n");
  fprintf(stderr,"\t             is likely what you want\n\n");

  fprintf(stderr,"\t             %i: read an ASCII file with points (lon, lat, d) for\n",CONTOUR);
  fprintf(stderr,"\t                 contour delta function integration (e.g. for slabs)\n");
  fprintf(stderr,"\t             %i: read an ASCII file with spotted points (lon, lat, z) for A matrix output\n",
	  POINTS_FOR_A_MATRIX);
  fprintf(stderr,"\t                 where A is m by n with n the spherical harmonics coefficients evaluated at m data locations (2m for vectors, u_phi and u_theta)\n");
  fprintf(stderr,"\t                 (A matrix will be in binary single precision, FORTRAN style), e.g. for later least squares inversion\n");
  fprintf(stderr,"\t             %i: same as %i, but ascii output, regular, C style\n",
	  POINTS_FOR_A_MATRIX_ASCII,POINTS_FOR_A_MATRIX);
  fprintf(stderr,"\t             %i: same as %i but output for poloidal/toroidal vector field expansion\n",
	  POINTS_FOR_AVEC_MATRIX,POINTS_FOR_A_MATRIX);
  fprintf(stderr,"\t             %i: same as %i but output for poloidal/toroidal vector field expansion\n\n",
	  POINTS_FOR_AVEC_MATRIX_ASCII,POINTS_FOR_A_MATRIX_ASCII);

  fprintf(stderr,"\t             %i: read an ASCII file with spotted points (lon, lat, z) for spotted SH analysis with delta functions\n",
	  POINTS_FOR_AB);
  fprintf(stderr,"\n\n\t             If the interpolation mode is %i, modes %i, %i, and %i will fit regular SH with least squares\n",
	  LEAST_SQUARES,CONTOUR,POINTS_FOR_A_MATRIX,POINTS_FOR_AB);
  fprintf(stderr,"\t             Quite likely, you will not want to use these modes else, as they only make sense for special cases.\n\n\n");



  fprintf(stderr,"\t             %i: read a binary block of n times m data values\n",BLOCK);
  fprintf(stderr,"\t                 (%i bytes/value) with dimensions\n",
	  (int)sizeof(DATA_PRECISION));
  fprintf(stderr,"\t                 as leading integers n and m (%i bytes/value))\n",(int)sizeof(int));
  fprintf(stderr,"\t                 the input is assumed to be dx/2<=x<=360-dx/2 and -90+dy/2<=y<=90-dy/2\n");
  fprintf(stderr,"\t                 Regular spacing in lon and lat is assumed\n");

  fprintf(stderr,"\t             %i: read an ASCII block with nlon data columns in nlat rows\n",ASCII_BLOCK);
  fprintf(stderr,"\t                 expects nlon=2*nlat, size determined from # of points\n");
  fprintf(stderr,"\t                 the input is assumed to be dx/2<=x<=360-dx/2 and -90+dy/2<=y<=90-dy/2\n");

  fprintf(stderr,"\t             %i: read an ascii block with header line (-%i for latitude flip)\n",
	  ASCII_BLOCK_HEADER,ASCII_BLOCK_HEADER);
  fprintf(stderr,"\t                 header has format:\n");
  fprintf(stderr,"\t                 nlon nlat lon_min lon_max lat_min lat_max\n\n");
  fprintf(stderr,"\t int. mode:  choose integration mode for block data (theta dir.)\n");
  fprintf(stderr,"\t             %i: sum up block data with sin(theta) weights (\"trapezoidal\")\n",
	  TRAPEZOIDAL);
  fprintf(stderr,"\t             %i: Clenshaw-Curtis (grid line registration, poles included) or\n",QUADRATURE);
  fprintf(stderr,"\t                Fejer (pixel registration) quadrature weights in latitude,\n");
  fprintf(stderr,"\t                exact for band limited data with l_max <= (nlat-1)/2\n");
  fprintf(stderr,"\t             %i: spline interpolation onto l_max+1 Gauss points and Gaussian quadrature,\n",GAUSSIAN);
  fprintf(stderr,"\t                only accurate if the data have no power above l_max\n");
  fprintf(stderr,"\t             %i: least squares fit (works for input mode: %i, %i, %i (same), and GMT grid, interpolated)\n",
	  LEAST_SQUARES,CONTOUR,POINTS_FOR_A_MATRIX,POINTS_FOR_AB);
  fprintf(stderr,"\n\tdamping:     damping value for least-squares fit (%g), if negative use roughness, else normal\n",DEF_DAMPING);
  fprintf(stderr,"\n\t             lon and lat should be given in degrees\n");
  fprintf(stderr,"\t             and the code expects data in roughly 0-360,-90 to 90 format\n\n");
  fprintf(stderr,"EXAMPLE USAGE:\n\n");
  fprintf(stderr,"1) shana 100 topo\n\nexpand spatial data in netcdf topo.grd up to l_max = 100 by means of the default integration mode %i and print coefficients to stdout\nuse abconvert to convert coefficients into other formats, compute power, etc.\n\n",DEF_INT_MODE);
  fprintf(stderr,"2) shana 10 topo 3\n\nexpand spatial data in netcdf topo.grd up to l_max = 10 by means of least-squares inversion (requires LAPACK support compiled in)\n\n");
  fprintf(stderr,"3) shana 10 topo | shsyn 1 0 tmp.10\n\nexpand spatial data in topo.grd up to l_max = 10 and write a 1 deg resolution grid to tmp.10.grd\n\n");
  fprintf(stderr,"4) shana 10 1 3 -0.5 < tmp.lonlatz > tmp.ab\n\nread irregularly distributed lon lat value data in tmp.lonlatz and best-fit a l_max = 10 expansion with roughness damping of 0.5\n\n");
}

/*
  minimum, maximum, and mean of size values of func
*/
void minmax(DATA_PRECISION *min, DATA_PRECISION *max, DATA_PRECISION *avg, 
	    DATA_PRECISION *func, int size)
{
  int i;
  *min= *func;
  *max= *func;
  *avg= *func;
  for(i=1;i<size;i++){
    if(func[i] > *max)
      *max= func[i];
    if(*(func+i)< *min)
      *min= func[i];
    *avg += func[i];
  }
  if(i>0)
    *avg /= (DATA_PRECISION)i;
}

/*
  print the grid geometry and the data range to stderr
*/
void field_message(DATA_PRECISION minphi,DATA_PRECISION dphi, DATA_PRECISION maxphi,
		   DATA_PRECISION mintheta,DATA_PRECISION dtheta, DATA_PRECISION maxtheta,
		   int nlon, int nlat,
		   DATA_PRECISION min,DATA_PRECISION max, DATA_PRECISION avg,
		   char *program)
{
  fprintf(stderr,"%s: input data field size: %7i by %7i\n",program,nlon,nlat);
  fprintf(stderr,"%s:             min:    dx/avg:      max\n",program);
  fprintf(stderr,"%s:    x:%10g:%10g:%10g\n",
	  program,PHI2LONGITUDE(minphi), RAD2DEG(dphi),PHI2LONGITUDE(maxphi));
  fprintf(stderr,"%s:    y:%10g:%10g:%10g\n",program,
	  THETA2LATITUDE(mintheta),RAD2DEG(dtheta),THETA2LATITUDE(maxtheta));
  fprintf(stderr,"%s:    z:%10g:%10g:%10g\n",
	  program,min,avg,max);
}

#ifdef USE_LAPACK

/* 

   solve A(m,n).x(n) = b(m) using LAPACK linear least squares 

   b needs to be dimensioned MAX(n,m) since it will be x on output

*/
//#define DEBUG_SOLVER
void solver_ab_lls(COMP_PRECISION *a, int m, int n, COMP_PRECISION *b,char *program)
{
  COMP_PRECISION *work;
  int info,lda,ldb,mn,lwork,nrhs=1,nb=256; /* nb is the blocksize */
  char trans='N';
#ifdef DEBUG_SOLVER
  FILE *out;
  int i,j;
#endif

  lda = m;
  ldb = MAX(m,n);
  mn = MIN(n,m);
  lwork =  2*(mn + MAX(mn, nrhs )*nb);

  mymalloc_cp(&work,lwork);
  fprintf(stderr,"%s: solver_ab_lls: m: %i n: %i (lwork: %i)\n",program,m,n,lwork);  
  /* LAPACK least squares */
  dgels_(&trans,&m, &n, &nrhs, a, &lda, b, &ldb, work, &lwork, &info);
  if(info != 0){
    fprintf(stderr,"%s: solver_ab_lls: LAPACK returned error code %i for m: %i n: %i\n",
	    program,info,m,n);
    exit(-1);
  }

  free(work);
}
#endif

/*

  latitude quadrature weights for int_{-1}^{1} g(x) dx with x =
  cos(theta), for n equiangular nodes

  with_poles = TRUE:  Clenshaw-Curtis rule, theta_k = k pi/(n-1),
  k = 0...n-1, poles included
  with_poles = FALSE: Fejer's first rule, theta_k = (k+1/2) pi/n,
  k = 0...n-1, as for pixel registration

  for both rules, the weights are symmetric, the order of the nodes
  (north to south or south to north) does not matter

*/
void lat_quadrature_weights(int n, int with_poles, COMP_PRECISION *w)
{
  int k,j,nint,jmax;
  COMP_PRECISION theta,sum,bfac;
  if(with_poles){
    if(n < 2){
      fprintf(stderr,"lat_quadrature_weights: need at least two nodes, n: %i\n",n);
      exit(-1);
    }
    nint = n - 1;		/* number of intervals */
    jmax = nint/2;
    for(k=0;k < n;k++){
      theta = PI*(COMP_PRECISION)k/(COMP_PRECISION)nint;
      sum = 0.0;
      for(j=1;j <= jmax;j++){
	if((2*j) == nint)
	  bfac = 1.0;
	else
	  bfac = 2.0;
	sum += bfac/(4.0*(COMP_PRECISION)j*(COMP_PRECISION)j-1.0) *
	  cos(2.0*(COMP_PRECISION)j*theta);
      }
      w[k] = (1.0 - sum)/(COMP_PRECISION)nint;
      if((k > 0) && (k < nint))
	w[k] *= 2.0;
    }
  }else{
    jmax = n/2;
    for(k=0;k < n;k++){
      theta = PI*((COMP_PRECISION)k + 0.5)/(COMP_PRECISION)n;
      sum = 0.0;
      for(j=1;j <= jmax;j++){
	sum += cos(2.0*(COMP_PRECISION)j*theta)/
	  (4.0*(COMP_PRECISION)j*(COMP_PRECISION)j-1.0);
      }
      w[k] = 2.0/(COMP_PRECISION)n * (1.0 - 2.0*sum);
    }
  }
}

/*

  Fourier sums along latitude rings

  fc[i*(lmax+1)+m] = sum_{j=0}^{nphi-1} f(i,j) cos(m x_j)
  fs[i*(lmax+1)+m] = sum_{j=0}^{nphi-1} f(i,j) sin(m x_j)

  for rings i = 0...nring-1, where f(i,j) = f[j*nlat+i]

*/
void ring_fourier_sums(DATA_PRECISION *f, int nlat, int nring, int nphi,
		       COMP_PRECISION *x, int lmax,
		       COMP_PRECISION *fc, COMP_PRECISION *fs)
{
  int i,j,m,lmax1,os,os2;
  COMP_PRECISION *ct,*st,fij;
  lmax1 = lmax + 1;
  mymalloc_cp(&ct,lmax1);
  mymalloc_cp(&st,lmax1);
  for(i=0;i < nring*lmax1;i++){
    fc[i] = 0.0;
    fs[i] = 0.0;
  }
  for(j=0;j < nphi;j++){
    for(m=0;m <= lmax;m++){
      ct[m] = cos((COMP_PRECISION)m * x[j]);
      st[m] = sin((COMP_PRECISION)m * x[j]);
    }
    os2 = j*nlat;
    for(i=0;i < nring;i++){
      fij = (COMP_PRECISION)f[os2+i];
      os = i*lmax1;
      for(m=0;m <= lmax;m++){
	fc[os+m] += fij * ct[m];
	fs[os+m] += fij * st[m];
      }
    }
  }
  free(ct);
  free(st);
}

/*

  spherical harmonic analysis of data on nring latitude rings with
  nphi equally spaced longitudes each

  f:      data, f[j*nlat+i] for ring i and longitude j; for vectors,
  u_phi as above and u_theta at f[nlat*nlon + j*nlat+i]
  ynode:  cos(theta) of the rings
  wring:  ring weights such that sum_i wring[i] g(ynode[i])
  approximates int_{-1}^{1} g(x) dx
  x:      longitudes (radians) of the first nphi columns
  normfac: 2 pi / nphi

  output, indexed by POSLM(l,m):
  scalar:  a, b (at, bt unused)
  vectors: poloidal a, b and toroidal at, bt, in the Dahlen and
  Tromp convention as in the previous version of shana

  Legendre functions are computed one ring at a time, memory use
  is O(lmax^2), not O(lmax^2 nring)

*/
void block_analysis(DATA_PRECISION *f, int nlat, int nlon, int nring,
		    int nphi, COMP_PRECISION *ynode, COMP_PRECISION *wring,
		    COMP_PRECISION *x, int lmax, int vectors,
		    COMP_PRECISION normfac,
		    COMP_PRECISION *a, COMP_PRECISION *b,
		    COMP_PRECISION *at, COMP_PRECISION *bt)
{
  int i,l,m,lmax1,lmsize,os,ip;
  COMP_PRECISION *fc,*fs,*fct,*fst,*p,*dptheta,*kl;
  fc = fs = fct = fst = dptheta = NULL;
  lmax1 = lmax + 1;
  lmsize = lmax1*(lmax1+1)/2;
  /* Fourier sums along rings */
  mymalloc_cp(&fc,nring*lmax1);
  mymalloc_cp(&fs,nring*lmax1);
  ring_fourier_sums(f,nlat,nring,nphi,x,lmax,fc,fs);
  if(vectors){
    mymalloc_cp(&fct,nring*lmax1);
    mymalloc_cp(&fst,nring*lmax1);
    ring_fourier_sums((f+nlat*nlon),nlat,nring,nphi,x,lmax,fct,fst);
    mymalloc_cp(&dptheta,lmsize);
  }
  mymalloc_cp(&p,lmsize);
  /* 1/sqrt(l(l+1)) */
  mymalloc_cp(&kl,lmax1);
  kl[0] = 1.0;
  for(l=1;l <= lmax;l++)
    kl[l] = 1.0/sqrt((COMP_PRECISION)l*(COMP_PRECISION)(l+1));
  for(ip=0;ip < lmsize;ip++){
    a[ip] = 0.0;
    b[ip] = 0.0;
    if(vectors){
      at[ip] = 0.0;
      bt[ip] = 0.0;
    }
  }
  /* Legendre sums, one ring at a time */
  for(i=0;i < nring;i++){
    os = i*lmax1;
    plgndr((ynode+i),1,p,lmax);
    if(vectors)
      ring_add_vector(p,dptheta,ynode[i],wring[i],kl,lmax,
		      (fc+os),(fs+os),(fct+os),(fst+os),a,b,at,bt);
    else
      ring_add_scalar(p,wring[i],lmax,(fc+os),(fs+os),a,b);
  }
  /* normalization */
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      ip = POSLM(l,m);
      if(m == 0){
	a[ip] *= normfac;
	b[ip] *= normfac;
      }else{
	a[ip] *= SQRT_TWO*normfac;
	b[ip] *= SQRT_TWO*normfac;
      }
      if(vectors){
	if(m == 0){
	  at[ip] *= normfac;
	  bt[ip] *= normfac;
	}else{
	  at[ip] *= SQRT_TWO*normfac;
	  bt[ip] *= SQRT_TWO*normfac;
	}
      }
    }
  }
  free(fc);
  free(fs);
  free(p);
  free(kl);
  if(vectors){
    free(fct);
    free(fst);
    free(dptheta);
  }
}

/*
  add the contribution of one ring to scalar coefficients

  p: Legendre functions X_lm for this ring
  fc, fs: Fourier sums for this ring, indexed by m
*/
void ring_add_scalar(COMP_PRECISION *p, COMP_PRECISION wr, int lmax,
		     COMP_PRECISION *fc, COMP_PRECISION *fs,
		     COMP_PRECISION *a, COMP_PRECISION *b)
{
  int l,m,ip;
  COMP_PRECISION pw;
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      ip = POSLM(l,m);
      pw = p[ip] * wr;
      a[ip] += pw * fc[m];
      b[ip] += pw * fs[m];
    }
  }
}

/*
  add the contribution of one ring to vector (poloidal/toroidal)
  coefficients

  uses k (m/sin(theta)) X_lm and k d_theta X_lm, k = 1/sqrt(l(l+1));
  at the poles, the m/sin(theta) X_lm and d_theta X_lm limits are
  only non-zero for m = 1, where, from Dahlen and Tromp (B.120),

  d_theta X_l1 = -1/2 sqrt(l(l+1)) X_l0

  and X_l1/sin(theta) -> +/- d_theta X_l1 at the north/south pole

*/
#define SHANA_POLE_EPS 1e-10
void ring_add_vector(COMP_PRECISION *p, COMP_PRECISION *dptheta,
		     COMP_PRECISION yr, COMP_PRECISION wr,
		     COMP_PRECISION *kl, int lmax,
		     COMP_PRECISION *fcp, COMP_PRECISION *fsp,
		     COMP_PRECISION *fct, COMP_PRECISION *fst,
		     COMP_PRECISION *a, COMP_PRECISION *b,
		     COMP_PRECISION *at, COMP_PRECISION *bt)
{
  int l,m,ip,at_pole;
  COMP_PRECISION sint,pm,dpt,dpt1,pole_sign;
  sint = sqrt(fabs((1.0-yr)*(1.0+yr)));
  at_pole = (sint < SHANA_POLE_EPS)?(TRUE):(FALSE);
  pole_sign = (yr > 0)?(1.0):(-1.0);
  if(!at_pole)
    pdtheta_lgndr(&yr,1,p,dptheta,lmax,NULL,FALSE);
  for(l=1;l <= lmax;l++){	/* no l = 0 term */
    dpt1 = -0.5*sqrt((COMP_PRECISION)l*(COMP_PRECISION)(l+1)) * p[POSLM(l,0)];
    for(m=0;m <= l;m++){
      ip = POSLM(l,m);
      if(!at_pole){
	pm  = (COMP_PRECISION)m * p[ip]/sint;
	dpt = dptheta[ip];
      }else{
	if(m == 1){
	  dpt = dpt1;
	  pm  = pole_sign * dpt1;
	}else{
	  dpt = 0.0;
	  pm  = 0.0;
	}
      }
      pm  *= kl[l] * wr;
      dpt *= kl[l] * wr;
      a[ip]  +=  dpt * fct[m] - pm  * fsp[m];
      b[ip]  +=  pm  * fcp[m] + dpt * fst[m];
      at[ip] += -dpt * fcp[m] - pm  * fst[m];
      bt[ip] +=  pm  * fct[m] - dpt * fsp[m];
    }
  }
}
#undef SHANA_POLE_EPS

/*
  m/sin(theta) X_lm and d_theta X_lm for the vector harmonics A
  matrix; at the poles, only m = 1 is non-zero with d_theta X_l1 =
  -1/2 sqrt(l(l+1)) X_l0 (Dahlen and Tromp, B.120) and X_l1/sin(theta)
  -> +/- d_theta X_l1 at the north/south pole
*/
void vector_basis_factors(int l, int m, COMP_PRECISION plm,
			  COMP_PRECISION dplm, COMP_PRECISION pl0,
			  int at_pole, COMP_PRECISION pole_sign,
			  COMP_PRECISION one_over_sin_theta,
			  COMP_PRECISION *pm, COMP_PRECISION *dpt)
{
  COMP_PRECISION dpt1;
  if(!at_pole){
    *pm  = (COMP_PRECISION)m * plm * one_over_sin_theta;
    *dpt = dplm;
  }else{
    if(m == 1){
      dpt1 = -0.5*sqrt((COMP_PRECISION)l*(COMP_PRECISION)(l+1)) * pl0;
      *pm  = pole_sign * dpt1;
      *dpt = dpt1;
    }else{
      *pm  = 0.0;
      *dpt = 0.0;
    }
  }
}
