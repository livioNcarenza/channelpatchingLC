//// ACTIVE NEMATIC DROPLETS ///////////

/* Binary Fluid - coupled to hydrodynamics and Q - */

/*
#include <iostream>
#include <fstream>
#include <cstdlib>
#include <iomanip>

#include <cmath>
*/

#include "mpi.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/types.h> 
#include <sys/wait.h>

/* useful constants */
#define Pi 3.141592653589793
#define Piover2 1.570796326794897
#define threePiover2 4.71238898
#define twoPi 6.283185307
#define fivePiover2 7.853981634

/*
 *	Lattice Boltzmann
 */

/* program parameters */
#define Lx 6     // dimension +4 (ghost cells strip for procs MPI communication)
#define Ly 256   	// dimension 
#define Lz 96	   	// dimension 

int Lx_M, Ly_M, Lz_M;

#define Nmax 100000			// total number of iterations 
#define stepskipenergy 100		// output energy every stepskipenergy steps
#define stepskipconfig 1000		// output configuration every stepskipconfig steps
#define stepskip 5000                	// output graphics every stepskip steps
#define stepskip_prof 100
#define phivr 1.0
#define dt 1.0
#define densityinit 2.0			// initial value for the density everywhere
int thermalization = 5000;		
double tau1[Lx];

int iupa[Lx],idwna[Lx];
int jupa[Ly],jdwna[Ly];
int kupa[Lz],kdwna[Lz];

/* physical parameters */
#define temperature 0.5
double bodyforce = 0.0;					/* body force to set Pouiseuille flow */
double bodyforceLC = 0.0; //0.00003;				/* body force to set Pouiseuille flow */
double bodyforceISO = 0.0; //0.0001;			/* body force to set Pouiseuille flow */


double friction = .1;
double amplitude;			/* amplitude for perturbation */

double vwtp = 0.0;
double vwbt = 0.0;

/* function declarations */
void observables(double [Lx][Ly][Lz][15]);
void equilibriumdistQ(void);

void initialize(void);

void collision(void);
void collisionpr(void);

void update0(double [Lx][Ly][Lz][15], double [Lx][Ly][Lz][15]);
void update (double [Lx][Ly][Lz][15], double [Lx][Ly][Lz][15], double [Lx][Ly][Lz][15]);

void energy_function(void);
void plotenergy(int n);


void plotV(int n);

void correction(int);
double globalP[3];

#define n 3
void jacobi(double (*a)[n], double d[], double (*v)[n], int *nrot);
#undef n

void wdmp(int nc );
void rdmp(char* filename);


/* lattice Boltzmann variables */
double C[Lx][Ly][Lz][15];
double Cpr[Lx][Ly][Lz][15];
double feq[Lx][Ly][Lz][15];

double f[Lx][Ly][Lz][15];
double fold[Lx][Ly][Lz][15];
double fpr[Lx][Ly][Lz][15];
double fnew[Lx][Ly][Lz][15];

int e[15][3];

/* observables */
double density[Lx][Ly][Lz];
double ux[Lx][Ly][Lz];
double uy[Lx][Ly][Lz];
double uz[Lx][Ly][Lz];
double umax;

void plotumax(int n);

/* switch */
#define BC 1
#define NEMATIC 1
#define CHOL 0
#define READ_FROM_FILE 1

/*
 *	Binary Fluid
 */

/* binary fluid parameters */

#define Aphi 0.1//-0.016

double M = 0.1;// 0.5;				/*0.05*/ /* need to tweak */

double radius = 28.0;
double thickness_zeta = 24.0;
double slab[Lx][Ly][Lz];

/* switch */
#define DROPLET 1
/* variables */
double phi[Lx][Ly][Lz];
double phiold[Lx][Ly][Lz];
double phibot[Lx][Ly];
double phitop[Lx][Ly];
double dphidx[Lx][Ly][Lz],dphidy[Lx][Ly][Lz],dphidz[Lx][Ly][Lz];
double laplacianphi[Lx][Ly][Lz];

double mu[Lx][Ly][Lz];		/* chemical potential */

double Area, Area_M;
double Areaz, Areaz_M;

double sxx[Lx][Ly][Lz];		/* dxphidxphi */
double sxy[Lx][Ly][Lz];
double sxz[Lx][Ly][Lz];
double syy[Lx][Ly][Lz];
double syz[Lx][Ly][Lz];
double szz[Lx][Ly][Lz];

double Ja[Lx][Ly][Lz][3];	/* advective current */
double Jd[Lx][Ly][Lz][3];	/* diffusive current */

double h_phi[Lx][Ly][Lz];
double h_phiold[Lx][Ly][Lz];

double Vx = 0.0;
double Vy = 0.0;
double Vz = 0.0;

int R1;

double phi_average, phi_average_M;
double phi_average0, phi_total_inside0;
double phi_total, phi_total_M;
double phi_total_inside, phi_total_inside_M;

/* functions */
void phi_function(void);

void initializephi(void);

void updatephi0(double phipr[Lx][Ly][Lz], double phiold[Lx][Ly][Lz]);
void updatephi(double phinew[Lx][Ly][Lz], double phiold[Lx][Ly][Lz]);

void profile_int(int iter);
double reference[Lx][Ly][Lz];
double reference_flat[Lz];

/* mathematical functions */
double max(double, double);
double min(double, double);
double dx_(double phi[Lx][Ly][Lz], int i, int j, int k);
double dy_(double phi[Lx][Ly][Lz], int i, int j, int k);
double dz_(double phi[Lx][Ly][Lz], int i, int j, int k);
double laplacian_(double phi[Lx][Ly][Lz], int i , int j , int k);


/* elastic parameters */
#define K 0.04//0.025//0.04

double activity = 0.0;


double zeta[Lx][Ly][Lz];
double zetaold[Lx][Ly][Lz];
double mu_z[Lx][Ly][Lz];
double h_z[Lx][Ly][Lz];
double h_zold[Lx][Ly][Lz];

double z_average, z_average_M;
double z_average0, z_total_inside0;
double z_total, z_total_M;
double z_total_inside, z_total_inside_M;

/* functions */
#define Azeta 0.06
#define Kzeta 0.05
#define Mzeta 0.1

void zeta_function(void);
void initializezeta(void);
void updatezeta0(double zetapr[Lx][Ly][Lz], double zetaold[Lx][Ly][Lz]);
void updatezeta(double zetanew[Lx][Ly][Lz], double zetaold[Lx][Ly][Lz]);

#define Wphi -0.01				//anchoring constant (<0 homeotropic, >0 tangential)
#define Wz -0.05						//anchoring constant (<0 homeotropic, >0 tangential)

double xi = 0.7; //1.1 			/*1.1*/ /* |xi|>1: flow-aligning, |xi|<1: flow-tumbling; xi>0: rod-like, xi<0: disc-like */
double G = .5;				/* rotational diffusion constant */

/* boundary conditions */

double alpha_s = 1.0;				//1.0 //boundary strength: 0.0 = no boundaries
double alpha_t = 1.0; 				//1.0 //boundary condition for phi: 0.0 = no boundaries
double angztop = 90.0;				//angles
double angzbot = 90.0;
double angxytop = 0.0;
double angxybot = 0.0;
double wallamp = 0.0;			//nematic order at the boundaries

double WanchZ = 0.05;
double WanchZ_top[Lx][Ly],WanchZ_bottom[Lx][Ly]; 			//anchoring constant (<0 homeotropic, >0 tangential)
#define ll 4.0
double dzanch[Lz];				//function for wall anchoring




/* electric parameters */
double epsa = 0.0;			//dielectric anisotropy
double Ef[Lx][Ly][Lz][3];		//electric field

/* function declarations */
void initializeE(void);

/* functions Beris-Edwards */
void initializeQ(void);
void Q_function(void);
void updateQ0(double Qxxpr[Lx][Ly][Lz],  double Qxypr[Lx][Ly][Lz],  double Qxzpr[Lx][Ly][Lz], double Qyypr[Lx][Ly][Lz],  double Qyzpr[Lx][Ly][Lz],
	      double Qxxold[Lx][Ly][Lz], double Qxyold[Lx][Ly][Lz], double Qxzold[Lx][Ly][Lz], double Qyyold[Lx][Ly][Lz], double Qyzold[Lx][Ly][Lz]);
void updateQ(double Qxxnew[Lx][Ly][Lz], double Qxynew[Lx][Ly][Lz], double Qxznew[Lx][Ly][Lz], double Qyynew[Lx][Ly][Lz], double Qyznew[Lx][Ly][Lz],
	     double Qxxold[Lx][Ly][Lz], double Qxyold[Lx][Ly][Lz], double Qxzold[Lx][Ly][Lz], double Qyyold[Lx][Ly][Lz], double Qyzold[Lx][Ly][Lz]);

/*Q tensor variables*/
double Qxx[Lx][Ly][Lz],Qxy[Lx][Ly][Lz],Qxz[Lx][Ly][Lz],Qyy[Lx][Ly][Lz],Qyz[Lx][Ly][Lz];					//Q-tensor components
double Qxxold[Lx][Ly][Lz],Qxyold[Lx][Ly][Lz],Qxzold[Lx][Ly][Lz],Qyyold[Lx][Ly][Lz],Qyzold[Lx][Ly][Lz];			//previous step Q-tensor configuration
double DEHxx[Lx][Ly][Lz],DEHxy[Lx][Ly][Lz],DEHxz[Lx][Ly][Lz],DEHyy[Lx][Ly][Lz],DEHyz[Lx][Ly][Lz];			//molecular field + advection
double DEH2xx[Lx][Ly][Lz],DEH2xy[Lx][Ly][Lz],DEH2xz[Lx][Ly][Lz],DEH2yy[Lx][Ly][Lz],DEH2yz[Lx][Ly][Lz];			//molecular field
double DEHxxold[Lx][Ly][Lz],DEHxyold[Lx][Ly][Lz],DEHxzold[Lx][Ly][Lz],DEHyyold[Lx][Ly][Lz],DEHyzold[Lx][Ly][Lz];	//molecular field + advection (predictor estimation)
double Qgradphitotalx[Lx][Ly][Lz],Qgradphitotaly[Lx][Ly][Lz],Qgradphitotalz[Lx][Ly][Lz];

#if BC
double Qxxbot[Lx][Ly],Qxybot[Lx][Ly],Qxzbot[Lx][Ly],Qyybot[Lx][Ly],Qyzbot[Lx][Ly];
double Qxxtop[Lx][Ly],Qxytop[Lx][Ly],Qxztop[Lx][Ly],Qyytop[Lx][Ly],Qyztop[Lx][Ly];
#endif

double hmol[Lx][Ly][Lz][3];
double h[Lx][Ly][Lz][3];
double Fh[Lx][Ly][Lz][15];

double hold[Lx][Ly][Lz][3];
double hnew[Lx][Ly][Lz][3];

double Fh[Lx][Ly][Lz][15];

/* variables for hydrodynamic stresses */
double tauxy[Lx][Ly][Lz], tauxz[Lx][Ly][Lz], tauyz[Lx][Ly][Lz];								//antisymmetric stress tensor
double DG2xx[Lx][Ly][Lz],DG2yy[Lx][Ly][Lz],DG2xy[Lx][Ly][Lz],DG2yx[Lx][Ly][Lz];						//stress tensor (elastic)
double DG2xz[Lx][Ly][Lz],DG2zx[Lx][Ly][Lz],DG2yz[Lx][Ly][Lz],DG2zy[Lx][Ly][Lz],DG2zz[Lx][Ly][Lz],pG[Lx][Ly][Lz];	//stress tensor (elastic)


double L1 = 0.01;
double L2 = 0.01;
double q0 = 0.0;		// chirality
#define GDphi 0.1 		// 0.15

#define Abulk 0.1		// bulk constant
double gammac;
#define gamma 2.45
#define etas 0.55

double freeE , freeE_M;
double FreeE_full, FreeE_full_M;
double FreeE_1 ,  FreeE_1_M ;
double FreeE_2 , FreeE_2_M;
double FreeE_3, FreeE_3_M;

double energy, energy_M;
double energy_phi_bulk_M, energy_phi_bulk;
double energy_Q_bulk_M, energy_Q_bulk;
double energy_Q_elastic_M, energy_Q_elastic;
double energy_anch_M, energy_anch;
double energy_phi_el_M, energy_phi_el;

/*
 *	coupling parameters
 */

FILE *fp3;
char filename[64];
FILE *output1;
char filename1[64];
FILE *output2;
char filename2[64];
FILE *output3;
char filename3[64];
FILE *output4;
char filename4[64];

void print_info_file(void);

void cm(int iter);
double Distance_PBC ( double p1, double p2, double box );
double prov_x;
double prov_y;
double prov_z;
int flag_x=0.0;
int flag_y=0.0;
int flag_z=0.0;
/* MPI function and definition */

#define MASTER 0
int numtasks, taskid; 									//total number of processes in MPI communicator , process ID in MPI communicator 
int left , right; 									//neighborhood variables
int tag_up_down = 1 , tag_down_up = 3 , tag_left_right = 2 , tag_right_left = 4; 	//these go as tags in passing_ function

double starttime , endtime; 								// this goes for MPI time of processing measurements

// this functions allow processors to communicate 
void passing_field(double field[Lx][Ly][Lz]); 
void passing_15(double field[Lx][Ly][Lz][15]);
void passing_3(double field[Lx][Ly][Lz][3]);
void passing_fields(void); 

void passing_to_MASTER (double ***field_M ,double field[Lx][Ly][Lz]);

MPI_Datatype facetype_yz;
MPI_Datatype facetype3_yz;
MPI_Datatype facetype15_yz;
MPI_Datatype iostd15;
MPI_Datatype iostd;
MPI_Datatype ioint;
MPI_Datatype DT4vectorfield;
MPI_Datatype DT4vectorfield15;


int n;
int n0 = 0;
int volume, volume_tot;
int volume15;
int extent;
char command[500];


int main(int argc, char** argv)
{

	sprintf(command, "mkdir profile"); 
	int err1 = system(command);
	

	//Initializing MPI environment	
	MPI_Init(&argc, &argv);


	MPI_Comm_rank(MPI_COMM_WORLD,&taskid);		// obtaining the rank of the process
	MPI_Comm_size(MPI_COMM_WORLD, &numtasks);	// obtain the number of processes in the communicator


	Lx_M = (Lx-4)*numtasks;           	// defining the x-length of the global cluster
	Ly_M = Ly;				// defining the y-length of the global cluster
	Lz_M = Lz;				// defining the z-length of the global cluster


	// defining vector derived data types
	MPI_Type_contiguous( Ly*Lz, MPI_DOUBLE, &facetype_yz);
	MPI_Type_commit(&facetype_yz);

	MPI_Type_contiguous( Ly*Lz*3, MPI_DOUBLE, &facetype3_yz);
	MPI_Type_commit(&facetype3_yz);

	MPI_Type_contiguous( Ly*Lz*15, MPI_DOUBLE, &facetype15_yz);
	MPI_Type_commit(&facetype15_yz);

	

	volume=Lx*Ly*Lz;
	volume_tot=volume*numtasks;
	volume15=15*volume;	

  MPI_Type_contiguous(volume, MPI_DOUBLE, &DT4vectorfield);
	extent = numtasks * volume * sizeof(double);
	MPI_Type_create_resized(DT4vectorfield, 0, extent, &iostd);
	MPI_Type_commit(&iostd);

	MPI_Type_contiguous(volume, MPI_DOUBLE, &DT4vectorfield15);
	extent = numtasks * volume15 * sizeof(double);
	MPI_Type_create_resized(DT4vectorfield15, 0, extent, &iostd15);
	MPI_Type_commit(&iostd15);

	MPI_Type_vector(1, 1, 1*numtasks, MPI_INT, &ioint);
	MPI_Type_commit(&ioint);


/**************  VIRTUAL TOPOLOGY *******************/
	if(taskid==MASTER) left=numtasks-1;
	else left=taskid-1;
	
	if(taskid==(numtasks-1)) right=MASTER;
	else right=taskid+1;
		
/**************  VIRTUAL TOPOLOGY *******************/

	starttime = MPI_Wtime();

	int i,j,k,l;
	int n=0;


	double tol = 1.0E-9;
	double tolerance, Vybefore, Vzbefore;


	/* Seed random number generator */
	srand48( (long) taskid*taskid );


/****************** INITIALIZATION FUNCTIONS ***********************/
	initialize();
	initializephi();
	initializezeta();
	initializeQ();
	initializeE();

	#if READ_FROM_FILE  
	
	n0 = atoi(argv[1]);		
	rdmp(argv[1]);

        for(i=0;i<Lx;i++){
	        for(j=0;j<Ly;j++){
        	    for(k=0;k<Lz;k++){
        		    phiold[i][j][k]=phi[i][j][k];
        		    reference[i][j][k]=phi[i][j][k];
								// Qxx[i][j][k] = Qxx[i][200][k];
								// Qxy[i][j][k] = Qxy[i][200][k];
								// Qxz[i][j][k] = Qxz[i][200][k];
								// Qyy[i][j][k] = Qyy[i][200][k];
								// Qyz[i][j][k] = Qyz[i][200][k];
        	    }
        	}
        }

	passing_field(zeta);		
	passing_field(Qxx);
	passing_field(Qxy);
	passing_field(Qxz);
	passing_field(Qyy);	
	passing_field(Qyz);

	#endif



	print_info_file();

/**********************************************************************/

	zeta_function();
	//phi_function();
	energy_function();	
	Q_function();	
	observables(f);
	//phi_average0 = phi_average_M;
  //phi_total_inside0 = phi_total_inside_M;
	
	//z_average0 = z_average_M;
  //z_total_inside0 = z_total_inside_M;

	//correction(n+n0);

	/*********** plot initial configuration ************/
	plotenergy(n+n0); 
	wdmp(n+n0);
	/***************************************************/
	profile_int(n+n0);

	for (n = 1; n <= Nmax; n++) {
        
        
            	
		if (n%250==0) cm(n+n0);
		if (n%10==0 && taskid== MASTER) printf("%d %E\n", n, phi_average_M);


		
		if((n+n0)<=thermalization){
			/************** Cahn-Hilliard equation zeta************************/
			for (i = 0; i < Lx; i++) {
				for (j = 0; j < Ly; j++) {
					for (k = 0; k < Lz; k++) {
						zetaold[i][j][k] = zeta[i][j][k];
					}
				}
			}

			/* predictor */
			zeta_function();					/* find mu */
			updatezeta0(zeta, zetaold);			/* find phi primed */
		}
		/************** Cahn-Hilliard equation ****************************************/

		

		/************** Cahn-Hilliard equation ****************************************/
		//for (i = 0; i < Lx; i++) {
		//	for (j = 0; j < Ly; j++) {
		//		for (k = 0; k < Lz; k++) {
		//			phiold[i][j][k] = phi[i][j][k];
		//		}
		//	}
		//}

		/* predictor */
		//phi_function();					/* find mu */
		//updatephi0(phi, phiold);			/* find phi primed */

		/************** Cahn-Hilliard equation ****************************************/
		/* corrector */
		//phi_function();
		//updatephi(phi, phiold);

		/************************ update Q tensor ******************************/
		for (i = 0; i < Lx; i++) {
			for (j = 0; j < Ly; j++) {
				for (k = 0; k < Lz; k++) {
					Qxxold[i][j][k] = Qxx[i][j][k];
					Qxyold[i][j][k] = Qxy[i][j][k];
					Qxzold[i][j][k] = Qxz[i][j][k];
					Qyyold[i][j][k] = Qyy[i][j][k];
					Qyzold[i][j][k] = Qyz[i][j][k];
				}
			}
		}
		/* predictor */
		energy_function();
		Q_function();		/* find molecular field */
		updateQ0(Qxx,Qxy,Qxz,Qyy,Qyz,Qxxold,Qxyold,Qxzold,Qyyold,Qyzold);  	//find predictor esitimate of Q-tensor

		/************************ update Q tensor ******************************/

		/* corrector */
		energy_function();
		Q_function();
		updateQ(Qxx,Qxy,Qxz,Qyy,Qyz,Qxxold,Qxyold,Qxzold,Qyyold,Qyzold);  	//find correction of Q-tensor
		
		//phi_function();
		Q_function();
		
		
		/************************* Lattice Boltzmann ******************************/
		//add hydrodynamics after thermalization is reached
		// if ((n+n0)>thermalization){

		// 	// saving previous configuration of Q-tensor
		// 	for (i = 0; i < Lx; i++) {
		// 		for (j = 0; j < Ly; j++) {
		// 			for (k = 0; k < Lz; k++) {
		// 				for (l = 0; l < 15; l++) {
		// 					fold[i][j][k][l] = f[i][j][k][l];
		// 				}
		// 			}
		// 		}
		// 	}

		// 	/* predictor */
		// 	observables(fold);			//compute hydrodynamic observables from LBM distribution functions
		// 	equilibriumdistQ();			//compute equilibrium distribution functions
		// 	collision();				//compute predictor collision operator
		// 	update0(fpr,fold);			//predictor estimate of distribution functions

		// 	/* corrector */
		// 	observables(fpr);			//compute hydrodynamic observables from LBM distribution functions
		// 	equilibriumdistQ();			//compute equilibrium distribution functions
		// 	collisionpr();				//compute corrector collision operator
		// 	update(f,fpr,fold);			//find correction of distribution functions

		// 	observables(f);				//compute hydrodynamic observables from LBM distribution functions
		// }


		//correction(n+n0);				//enforce conservation of concentration field
		/**************************************************************************/
		

		/***************** plot ***************************************/
		if ( (n+n0) % stepskipenergy == 0) {
		  	plotenergy(n+n0);
		}

		if ( (n+n0) % stepskip == 0) {

		  wdmp(n0 + n);	
		  plotV(n+n0);
		  plotumax(n+n0);


			tolerance = (Vy - Vybefore)/Vybefore;
			Vybefore = Vy;

			if (tolerance > -tol && tolerance < tol) {
				break;
			}
		}
		
		
		if ( (n+n0) % stepskip_prof == 0) {
			profile_int(n+n0);
		}



		/**************************************************************/
	}


/********************************* terminating execution *************************/
endtime = MPI_Wtime();

if (taskid == MASTER ) {
	sprintf(filename, "job_info.txt");
	if  ((fp3 = fopen(filename,"a"))==NULL) exit(0);
 	fprintf(fp3, "Tempo di esecuzione %f\n\n" , endtime-starttime);
	fclose(fp3);
}
MPI_Finalize();
return 0;
/********************************* terminating execution *************************/


}


void print_info_file(void) {
	if(taskid==MASTER){
		sprintf(filename, "job_info.txt");
		if  ((fp3 = fopen(filename,"a"))==NULL) exit(0);
		fprintf(fp3, "JOB INFO \nThis is an MPI program for LBM \n"
			"Number of processors in the communicator MPI_COMM_WORLD: %d \n"
			"Start time: %f \n\n"
			"Iteration: %d \n\n"
			"---Some physical info---\n"
			"X-axes: %d grid points (%d/numprocs+4)\n"
			"Y-axes: %d grid points (%d)\n"
			"Z-axes: %d grid points (%d)\n\n"
			"---Membrane info---\n"
			"radius: %lf \n"
			"--- LBM Parameters ---\n"
			"dt: %f \n"
			"tau1: %f \n"
			"Boundary conditions: %d \n"
			"Nematic: %d \n"
			"Cholesteric: %d \n"
			"--- Parameters for binary mixture ---\n"
			"Aphi: %lf \n"
			"K: %lf \n"
			"--- Parameters for polarization ---\n"
			"Abulk: %lf \n\n"
			"L1: %lf \n\n"
			"W (L_0 di Sulaiman): %lf \n\n"
			"xi (flow alining/tumbling -- rod/disk-like: %lf \n"
			"G rotational diffusion constant: %lf \n"
			"--- Electric parameters ---\n"
			"epsa: %lf \n"
			"--- Coupling ---\n"
			"(anchoring for zeta) W: %lf \n"
			"Activity: %lf \n\n\n",
			numtasks, starttime, n0, Lx, Lx_M, Ly, Ly_M ,
			Lz, Lz_M, radius, dt, tau1[5] , BC, NEMATIC, CHOL , Aphi,  K , Abulk, L1, Wphi,  xi, G, epsa, Wz, activity);
		fclose(fp3);
	}
	MPI_Barrier(MPI_COMM_WORLD);
}


/* MPI function */

void passing_field(double field[Lx][Ly][Lz])
{
	int l=0;
	int r=1;

	MPI_Status Stat; // required variable for receive routines

	// Sending first physical left face (x=2 plane) to left task
	if (taskid%2==0) MPI_Send(&field[2][0][0],1,facetype_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0],1,facetype_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[2][0][0],1,facetype_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0],1,facetype_yz,right,l,MPI_COMM_WORLD,&Stat);

	// Sending second physical left face (x=3 plane) to left task
	if (taskid%2==0) MPI_Send(&field[3][0][0],1,facetype_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0],1,facetype_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[3][0][0],1,facetype_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0],1,facetype_yz,right,l,MPI_COMM_WORLD,&Stat);


	//Sending to right task

	// Sending first physical right face (x=Lx-3 plane) to right task
	if (taskid%2==0) MPI_Send(&field[Lx-3][0][0],1,facetype_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0],1,facetype_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-3][0][0],1,facetype_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0],1,facetype_yz,left,r,MPI_COMM_WORLD,&Stat);

	// Sending second physical right face (Lx-4 plane) to left task
	if (taskid%2==0) MPI_Send(&field[Lx-4][0][0],1,facetype_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0],1,facetype_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-4][0][0],1,facetype_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0],1,facetype_yz,left,r,MPI_COMM_WORLD,&Stat);


MPI_Barrier(MPI_COMM_WORLD);

}

void passing_15(double field[Lx][Ly][Lz][15])
{


	MPI_Status Stat;

	int l=0;
	int r=1;

		//Sending to left task

	// Sending first physical left face (x=2 plane) to left task
	if (taskid%2==0) MPI_Send(&field[2][0][0][0],1,facetype15_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0][0],1,facetype15_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[2][0][0][0],1,facetype15_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0][0],1,facetype15_yz,right,l,MPI_COMM_WORLD,&Stat);

	// Sending second physical left face (x=3 plane) to left task
	if (taskid%2==0) MPI_Send(&field[3][0][0][0],1,facetype15_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0][0],1,facetype15_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[3][0][0][0],1,facetype15_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0][0],1,facetype15_yz,right,l,MPI_COMM_WORLD,&Stat);


	//Sending to right task

	// Sending first physical right face (x=Lx-3 plane) to right task
	if (taskid%2==0) MPI_Send(&field[Lx-3][0][0][0],1,facetype15_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0][0],1,facetype15_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-3][0][0][0],1,facetype15_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0][0],1,facetype15_yz,left,r,MPI_COMM_WORLD,&Stat);

	// Sending second physical right face (Lx-4 plane) to left task
	if (taskid%2==0) MPI_Send(&field[Lx-4][0][0][0],1,facetype15_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0][0],1,facetype15_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-4][0][0][0],1,facetype15_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0][0],1,facetype15_yz,left,r,MPI_COMM_WORLD,&Stat);

MPI_Barrier(MPI_COMM_WORLD);

}


void passing_3(double field[Lx][Ly][Lz][3])
{
	MPI_Status Stat;

	int l=0;
	int r=1;

	//Sending to left task

	// Sending first physical left face (x=2 plane) to left task
	if (taskid%2==0) MPI_Send(&field[2][0][0][0],1,facetype3_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0][0],1,facetype3_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[2][0][0][0],1,facetype3_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-2][0][0][0],1,facetype3_yz,right,l,MPI_COMM_WORLD,&Stat);

	// Sending second physical left face (x=3 plane) to left task
	if (taskid%2==0) MPI_Send(&field[3][0][0][0],1,facetype3_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0][0],1,facetype3_yz,right,l,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[3][0][0][0],1,facetype3_yz,left,l,MPI_COMM_WORLD);
 	else MPI_Recv(&field[Lx-1][0][0][0],1,facetype3_yz,right,l,MPI_COMM_WORLD,&Stat);


	//Sending to right task

	// Sending first physical right face (x=Lx-3 plane) to right task
	if (taskid%2==0) MPI_Send(&field[Lx-3][0][0][0],1,facetype3_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0][0],1,facetype3_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-3][0][0][0],1,facetype3_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[1][0][0][0],1,facetype3_yz,left,r,MPI_COMM_WORLD,&Stat);

	// Sending second physical right face (Lx-4 plane) to left task
	if (taskid%2==0) MPI_Send(&field[Lx-4][0][0][0],1,facetype3_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0][0],1,facetype3_yz,left,r,MPI_COMM_WORLD,&Stat);

	if (taskid%2==1) MPI_Send(&field[Lx-4][0][0][0],1,facetype3_yz,right,r,MPI_COMM_WORLD);
 	else MPI_Recv(&field[0][0][0][0],1,facetype3_yz,left,r,MPI_COMM_WORLD,&Stat);


MPI_Barrier(MPI_COMM_WORLD);
}

	

void passing_fields(void)
{
	passing_field(phi); 		MPI_Barrier(MPI_COMM_WORLD);
	passing_field(phiold);		MPI_Barrier(MPI_COMM_WORLD);

	passing_field(h_phi);		MPI_Barrier(MPI_COMM_WORLD);
	passing_field(h_phiold);	MPI_Barrier(MPI_COMM_WORLD);

	passing_field(mu);  		MPI_Barrier(MPI_COMM_WORLD);

	passing_field(ux);			MPI_Barrier(MPI_COMM_WORLD);
    passing_field(uy);			MPI_Barrier(MPI_COMM_WORLD);
    passing_field(uz);			MPI_Barrier(MPI_COMM_WORLD);

	passing_field(tauxy);		MPI_Barrier(MPI_COMM_WORLD);
    passing_field(tauxz);		MPI_Barrier(MPI_COMM_WORLD);
	passing_field(tauyz);		MPI_Barrier(MPI_COMM_WORLD);

	passing_field(sxx);			MPI_Barrier(MPI_COMM_WORLD);
    passing_field(sxy);			MPI_Barrier(MPI_COMM_WORLD);
    passing_field(sxz);			MPI_Barrier(MPI_COMM_WORLD);
	passing_field(syy);			MPI_Barrier(MPI_COMM_WORLD);
    passing_field(syz);			MPI_Barrier(MPI_COMM_WORLD);
	passing_field(szz);			MPI_Barrier(MPI_COMM_WORLD);

	passing_15(f);				MPI_Barrier(MPI_COMM_WORLD);
	passing_15(feq);			MPI_Barrier(MPI_COMM_WORLD);
	passing_15(fold);			MPI_Barrier(MPI_COMM_WORLD);
	passing_15(fpr);			MPI_Barrier(MPI_COMM_WORLD);

	passing_15(C);				MPI_Barrier(MPI_COMM_WORLD);
	passing_15(Cpr);			MPI_Barrier(MPI_COMM_WORLD);
}


		


void passing_to_MASTER (double ***field_M ,double field[Lx][Ly][Lz])
{
	MPI_Status Stat1;

//	for ( int task = 0 ; task < numtasks ; task++){
//		if (taskid == task || taskid==MASTER) {
//			for (int i = 2 ; i < Lx-2 ; i++) {
//				if(taskid==task) MPI_Send(&field[0][2][2],1,facetype_p2M,MASTER,i,MPI_COMM_WORLD);
//				if(taskid==MASTER) MPI_Recv(&field_M[i-2 + task*Lx_M][0][0],Ly_M*Lz_M,MPI_DOUBLE,task,i,MPI_COMM_WORLD,&Stat1);
			//if (taskid == MASTER) printf("ok %d %d\n" , i-2 + task*Lx_M, task );
//			}
//			MPI_Barrier;
//		}
		
//	}	
	
}



/*
 * 	Lattice Boltzmann
 */

/* initialization */
void initialize(void)
{
	int i, j, k, l;
	double ccsh1,ccsh2;

	e[0][0]= 0;
	e[0][1]= 0;
	e[0][2]= 0;

	e[1][0]= 1;
	e[1][1]= 0;
	e[1][2]= 0;

	e[2][0]= 0;
	e[2][1]= 1;
	e[2][2]= 0;

	e[3][0]= -1;
	e[3][1]= 0;
	e[3][2]= 0;

	e[4][0]= 0;
	e[4][1]= -1;
	e[4][2]= 0;

	e[5][0]= 0;
	e[5][1]= 0;
	e[5][2]= 1;

	e[6][0]= 0;
	e[6][1]= 0;
	e[6][2]= -1;

	e[7][0]= 1;
	e[7][1]= 1;
	e[7][2]= 1;

	e[8][0]= -1;
	e[8][1]= 1;
	e[8][2]= 1;

	e[9][0]= -1;
	e[9][1]= -1;
	e[9][2]= 1;

	e[10][0]= 1;
	e[10][1]= -1;
	e[10][2]= 1;

	e[11][0]= 1;
	e[11][1]= 1;
	e[11][2]= -1;

	e[12][0]= -1;
	e[12][1]= 1;
	e[12][2]= -1;

	e[13][0]= -1;
	e[13][1]= -1;
	e[13][2]= -1;

	e[14][0]= 1;
	e[14][1]= -1;
	e[14][2]= -1;

	for (i = 1; i < Lx-1; i++) {
		//if (i == Lx-1) {iupa[i]  = 0;}		else {iupa[i]  = i+1;}
		//if (i == 0)    {idwna[i] = Lx-1;}	else {idwna[i] = i-1;}
		iupa[i]  = i+1;
		idwna[i] = i-1;

		int imod = i-2+(Lx-4)*taskid;
		tau1[i] = 2.5;
		if (imod<thickness_zeta || imod>Lx_M-thickness_zeta) tau1[i] = 7.5;


		for (j = 0; j < Ly; j++) {
			if (j == Ly-1) {jupa[j]  = 0;}		else {jupa[j]  = j+1;}
			if (j == 0)    {jdwna[j] = Ly-1;}	else {jdwna[j] = j-1;}
			//jupa[j]  = j+1;
			//jdwna[j] = j-1;	

      //define anchoring
      //anchoring constant (<0 homeotropic, >0 tangential)
      if (imod>thickness_zeta && imod<Lx_M-thickness_zeta){
        if((j>=32 && j<64) || (j>=96 && j<128) || (j>=160 && j<192) || (j>=224 && j<256)){
          //tantential
          WanchZ_bottom[i][j] = WanchZ;
          WanchZ_top[i][j]  = WanchZ;
        }
        else {
          //homeotropic
          WanchZ_bottom[i][j] = -WanchZ;
          WanchZ_top[i][j]  = -WanchZ;
        }
      }
      else{
          //no anchoring
          WanchZ_bottom[i][j] = 0.0;
          WanchZ_top[i][j]  = 0.0;
      }
      

			for (k = 0; k < Lz; k++) {
				if (k == Lz-1) {kupa[k]  = 0;}		else {kupa[k]  = k+1;}
				if (k == 0)    {kdwna[k] = Lz-1;}	else {kdwna[k] = k-1;}
				//kupa[k]  = k+1;
				//kdwna[k] = k-1;

				density[i][j][k] = densityinit;

				/* initialise f */
				for (l = 0; l < 15; l++) {
					f[i][j][k][l] = density[i][j][k]/15.0;
				}
			}
		}
	}

	for (k = 0; k < Lz; k++) {
		ccsh1 = exp( ((double)k) / ll) + exp( - ((double)k) / ll);
		ccsh2 = exp( ((double)(Lz_M-1-k)) / ll) + exp( - ((double)(Lz_M-1-k)) / ll);
		dzanch[k] = (4.0/ll)*(1.0/(ccsh1*ccsh1)-1.0/(ccsh2*ccsh2));
	}

MPI_Barrier(MPI_COMM_WORLD);

	passing_15(f);				

}

void initializeE() {
	int i,j,k,l;

	for(i=2;i<Lx-2;i++) {
		for(j=0;j<Ly;j++) {
			for(k=0;k<Lz;k++) {
				Ef[i][j][k][0]=0.0;
				Ef[i][j][k][1]=0.0;
				Ef[i][j][k][2]=0.0;
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);					 				

	passing_3(Ef);				

MPI_Barrier(MPI_COMM_WORLD);
}

/* predictor-corrector of the LB step */
void update0(double fpr[Lx][Ly][Lz][15], double fold[Lx][Ly][Lz][15])
{
	int i, j, k, l, imod, jmod, kmod;
	double rb;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				/* main LB equation */
				for (l = 0; l < 15; l++) {
					imod = i - e[l][0];
					jmod = j - e[l][1];
					kmod = k - e[l][2];

					fpr[i][j][k][l] = fold[imod][jmod][kmod][l] + dt*C[imod][jmod][kmod][l];


					if(alpha_s>0.0) {
						if (k == 0) {
		
							fpr[i][j][k][5] = fpr[i][j][k][6];

							rb = fpr[i][j][k][0]+fpr[i][j][k][1]+fpr[i][j][k][2]+fpr[i][j][k][3]+fpr[i][j][k][4] +
					     			2.0*(fpr[i][j][k][6]+fpr[i][j][k][11]+fpr[i][j][k][12]+fpr[i][j][0][13]+fpr[i][j][0][14]);

							fpr[i][j][k][7] = 0.25*(-fpr[i][j][k][1]-fpr[i][j][k][2]+fpr[i][j][k][3]+fpr[i][j][k][4]) +
                                      			  0.25*(-fpr[i][j][k][11]+fpr[i][j][k][12]+fpr[i][j][k][14]+rb*vwbt) +
                                   		          0.75*fpr[i][j][k][13];

							fpr[i][j][k][8] = 0.25*(fpr[i][j][k][1]-fpr[i][j][k][2]-fpr[i][j][k][3]+fpr[i][j][k][4]) +
                                      			  0.25*(fpr[i][j][k][11]-fpr[i][j][k][12]+fpr[i][j][k][13]-rb*vwbt) +
                                      			  0.75*fpr[i][j][k][14];

							fpr[i][j][k][9] = 0.25*(fpr[i][j][k][1]+fpr[i][j][k][2]-fpr[i][j][k][3]-fpr[i][j][k][4]) +
                                      			  0.25*(-fpr[i][j][k][13]+fpr[i][j][k][14]+fpr[i][j][k][12]-rb*vwbt) +
                                      			  0.75*fpr[i][j][k][11];

							fpr[i][j][k][10] = 0.25*(-fpr[i][j][k][1]+fpr[i][j][k][2]+fpr[i][j][k][3]-fpr[i][j][0][4]) +
                                      			   0.25*(fpr[i][j][k][11]+fpr[i][j][k][13]-fpr[i][j][k][14]+rb*vwbt) +
                                      			   0.75*fpr[i][j][k][12];
						}

						else if (k == Lz-1) {
							fpr[i][j][k][6] = fpr[i][j][k][5];

							rb = fpr[i][j][k][0]+fpr[i][j][k][1]+fpr[i][j][k][2]+fpr[i][j][k][3]+fpr[i][j][k][4]+
							     2.0*(fpr[i][j][k][5]+fpr[i][j][k][7]+fpr[i][j][k][8]+fpr[i][j][k][9]+fpr[i][j][k][10]);

							fpr[i][j][k][11] = 0.25*(-fpr[i][j][k][1]-fpr[i][j][k][2]+fpr[i][j][k][3]+fpr[i][j][k][4]) +
                                      			   0.25*(-fpr[i][j][k][7]+fpr[i][j][k][8]+fpr[i][j][k][10]+rb*vwtp) +
                                       			   0.75*fpr[i][j][k][9];

							fpr[i][j][k][12] = 0.25*(fpr[i][j][k][1]-fpr[i][j][k][2]-fpr[i][j][k][3]+fpr[i][j][k][4]) +
                                      			   0.25*(fpr[i][j][k][7]-fpr[i][j][k][8]+fpr[i][j][k][9]-rb*vwtp) +
                                      			   0.75*fpr[i][j][k][10];

							fpr[i][j][k][13] = 0.25*(fpr[i][j][k][1]+fpr[i][j][k][2]-fpr[i][j][k][3]-fpr[i][j][k][4]) +
                                     			   0.25*(-fpr[i][j][k][9]+fpr[i][j][k][10]+fpr[i][j][k][8]-rb*vwtp) +
                                     			   0.75*fpr[i][j][k][7];

							fpr[i][j][k][14] = 0.25*(-fpr[i][j][k][1]+fpr[i][j][k][2]+fpr[i][j][k][3]-fpr[i][j][k][4]) +
                                       			   0.25*(fpr[i][j][k][7]+fpr[i][j][k][9]-fpr[i][j][k][10]+rb*vwtp) +
                                      			   0.75*fpr[i][j][k][8];
						}
					}
				}
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);
	
	passing_15(fpr);
}
void update(double fnew[Lx][Ly][Lz][15], double fpr[Lx][Ly][Lz][15], double fold[Lx][Ly][Lz][15])
{
	int i, j, k, l, imod, jmod, kmod;
	double rb;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				/* main LB equation */
				for (l = 0; l < 15; l++) {
					imod = i - e[l][0];
					jmod = j - e[l][1];
					kmod = k - e[l][2];

					fnew[i][j][k][l] = fold[imod][jmod][kmod][l] + 0.5*dt*(C[imod][jmod][kmod][l] + Cpr[i][j][k][l]);

					if(alpha_s>0.0) {
						if (k == 0) {
							fnew[i][j][k][5] = fnew[i][j][0][6];

							rb = fnew[i][j][k][0]+fnew[i][j][k][1]+fnew[i][j][k][2]+fnew[i][j][k][3]+fnew[i][j][k][4] +
					     			2.0*(fnew[i][j][k][6]+fnew[i][j][k][11]+fnew[i][j][k][12]+fnew[i][j][k][13]+fnew[i][j][k][14]);

							fnew[i][j][k][7] = 0.25*(-fnew[i][j][k][1]-fnew[i][j][k][2]+fnew[i][j][k][3]+fnew[i][j][k][4]) +
                                      			   0.25*(-fnew[i][j][k][11]+fnew[i][j][k][12]+fnew[i][j][k][14]+rb*vwbt) +
                                      			   0.75*fnew[i][j][k][13];

							fnew[i][j][k][8] = 0.25*(fnew[i][j][k][1]-fnew[i][j][k][2]-fnew[i][j][k][3]+fnew[i][j][k][4]) +
                                      			   0.25*(fnew[i][j][k][11]-fnew[i][j][k][12]+fnew[i][j][k][13]-rb*vwbt) +
                                      			   0.75*fnew[i][j][k][14];

							fnew[i][j][k][9] = 0.25*(fnew[i][j][k][1]+fnew[i][j][k][2]-fnew[i][j][k][3]-fnew[i][j][k][4]) +
                                      			   0.25*(-fnew[i][j][k][13]+fnew[i][j][k][14]+fnew[i][j][k][12]-rb*vwbt) +
                                      			   0.75*fnew[i][j][k][11];

							fnew[i][j][k][10] = 0.25*(-fnew[i][j][k][1]+fnew[i][j][k][2]+fnew[i][j][k][3]-fnew[i][j][k][4]) +
                                       			    0.25*(fnew[i][j][k][11]+fnew[i][j][k][13]-fnew[i][j][k][14]+rb*vwbt) +
                                       			    0.75*fnew[i][j][k][12];
					}
						else if(k==Lz-1){
							fnew[i][j][k][6] = fnew[i][j][k][5];

							rb = fnew[i][j][k][0]+fnew[i][j][k][1]+fnew[i][j][k][2]+fnew[i][j][k][3]+fnew[i][j][k][4] +
					     		2.0*(fnew[i][j][k][5]+fnew[i][j][k][7]+fnew[i][j][k][8]+fnew[i][j][k][9]+fnew[i][j][k][10]);

							fnew[i][j][k][11] = 0.25*(-fnew[i][j][k][1]-fnew[i][j][k][2]+fnew[i][j][k][3]+fnew[i][j][k][4]) +
                                        		    0.25*(-fnew[i][j][k][7]+fnew[i][j][k][8]+fnew[i][j][k][10]+rb*vwtp) +
                                       			    0.75*fnew[i][j][k][9];

							fnew[i][j][k][12] = 0.25*(fnew[i][j][k][1]-fnew[i][j][k][2]-fnew[i][j][k][3]+fnew[i][j][k][4]) +
                                       			    0.25*(fnew[i][j][k][7]-fnew[i][j][k][8]+fnew[i][j][k][9]-rb*vwtp) +
                                       			    0.75*fnew[i][j][k][10];
	
							fnew[i][j][k][13] = 0.25*(fnew[i][j][k][1]+fnew[i][j][k][2]-fnew[i][j][k][3]-fnew[i][j][k][4]) +
                                       			    0.25*(-fnew[i][j][k][9]+fnew[i][j][k][10]+fnew[i][j][k][8]-rb*vwtp) +
                                      			    0.75*fnew[i][j][k][7];

							fnew[i][j][k][14] = 0.25*(-fnew[i][j][k][1]+fnew[i][j][k][2]+fnew[i][j][k][3]-fnew[i][j][k][4]) +
                                       			    0.25*(fnew[i][j][k][7]+fnew[i][j][k][9]-fnew[i][j][k][10]+rb*vwtp) +
                                      			    0.75*fnew[i][j][k][8];
						}   
					}
				}
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);
	
	passing_15(fnew);
}

/* collision operator */
void collision(void)
{
	int i, j, k, l;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				for (l = 0; l < 15; l++) {
					C[i][j][k][l] = (feq[i][j][k][l] - f[i][j][k][l])/tau1[i];
				}
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);

	passing_15(C);

	
}
void collisionpr(void)
{
	int i, j, k, l;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				for (l = 0; l < 15; l++) {
					Cpr[i][j][k][l] = (feq[i][j][k][l] - fpr[i][j][k][l])/tau1[i];
				}
			}
		}
	}
MPI_Barrier(MPI_COMM_WORLD);

	passing_15(Cpr);
}


/* calculate equilibrium distribution for Q tensor*/
void equilibriumdistQ(void)
{
  double A0,A1,A2,B1,B2,C0,C1,C2,D1,D2;
  double G1xx,G2xx,G2xy,G2xz,G2yz,G1yy,G2yy,G1zz,G2zz;

  double rho,phil,Qxxl,Qxyl,Qyyl,Qxzl,Qyzl,Qzzl,usq,udote,omdote;
  double nnxxl,nnyyl;
  double Hxx,Hyy,Hxy,Hxz,Hyz,Qsqxx,Qsqxy,Qsqyy,Qsqzz,Qsqxz,Qsqyz,TrQ2;
  double sigxx,sigyy,sigxy,sigxz,sigyz,sigzz;
  double Force[3];
  double dbdtauxb,dbdtauyb,dbdtauzb;
  double hx,hy,hz;

  int i, j, k, l;
  int iup, jup, kup;
  int iup2, jup2, kup2;
  int idwn, jdwn, kdwn;
  int idwn2, jdwn2, kdwn2;

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j< Ly; j++) {
      for (k = 0; k < Lz; k++) {
			  iup = iupa[i];
				jup = jupa[j];
				kup = kupa[k];

				iup2 = iupa[iupa[i]];
				jup2 = jupa[jupa[j]];
			  kup2 = kupa[kupa[k]];

				idwn = idwna[i];
				jdwn = jdwna[j];
				kdwn = kdwna[k];

				idwn2 = idwna[idwna[i]];
				jdwn2 = jdwna[jdwna[j]];
				kdwn2 = kdwna[kdwna[k]];

				rho = density[i][j][k];
				phil = phi[i][j][k];

				Qxxl = Qxx[i][j][k];
				Qxyl = Qxy[i][j][k];
				Qyyl = Qyy[i][j][k];
				Qxzl = Qxz[i][j][k];
				Qyzl = Qyz[i][j][k];
				Qzzl = -Qxxl - Qyyl;

				nnxxl = Qxxl + 1.0/3.0;
				nnyyl = Qyyl + 1.0/3.0;

				Qsqxx = Qxxl + Qyyl;
				Qsqzz = Qsqxx*Qsqxx + Qxzl*Qxzl + Qyzl*Qyzl;
				Qsqxy = Qxyl*Qsqxx + Qxzl*Qyzl;
				Qsqxz = Qxxl*Qxzl - Qxzl*Qsqxx + Qxyl*Qyzl;
				Qsqyz = Qxyl*Qxzl - Qyzl*Qsqxx + Qyyl*Qyzl;
				Qsqxx = Qxxl*Qxxl + Qxyl*Qxyl + Qxzl*Qxzl;
				Qsqyy = Qyyl*Qyyl + Qxyl*Qxyl + Qyzl*Qyzl;
				TrQ2  = Qsqxx + Qsqyy + Qsqzz;

				Hxx = DEH2xx[i][j][k];
				Hxy = DEH2xy[i][j][k];
				Hxz = DEH2xz[i][j][k];
				Hyy = DEH2yy[i][j][k];
				Hyz = DEH2yz[i][j][k];

				/* there should be a minus sign in actual equation (I put it.) */
				sigxx=2.0/3.0*xi*((1.0+3.0*Qxxl)*(Hxx*(1.0-2.0*Qxxl-Qyyl)-Hyy*(Qxxl+2.0*Qyyl)-2.0*Hyz*Qyzl)+(Hxy*Qxyl+Hxz*Qxzl)*(1.0-6.0*Qxxl));
				sigxy=xi*(Hxy*(2.0/3.0+Qxxl-4.0*Qxyl*Qxyl+Qyyl)-Hxx*Qxyl*(-1.0+4.0*Qxxl+2.0*Qyyl)-Hyy*Qxyl*(-1.0+4.0*Qyyl+2.0*Qxxl)+Hxz*(-4.0*Qxyl*Qxzl+Qyzl)+Hyz*(Qxzl-4.0*Qxyl*Qyzl));
				sigyy=2.0/3.0*xi*((1.0+3.0*Qyyl)*(Hyy*(1.0-Qxxl-2.0*Qyyl)-Hxx*(2.0*Qxxl+Qyyl)-2.0*Hxz*Qxzl)+(Hxy*Qxyl+Hyz*Qyzl)*(1.0-6.0*Qyyl));
				sigxz=xi*(Hxz*(2.0/3.0-4.0*Qxzl*Qxzl-Qyyl)-Hxx*Qxzl*(4.0*Qxxl+2.0*Qyyl)-Hyy*Qxzl*(1.0+4.0*Qyyl+2.0*Qxxl)+Hxy*(Qyzl-4.0*Qxyl*Qxzl)+Hyz*(Qxyl-4.0*Qxzl*Qyzl));
				sigyz=xi*(Hyz*(2.0/3.0-4.0*Qyzl*Qyzl-Qxxl)-Hyy*Qyzl*(4.0*Qyyl+2.0*Qxxl)-Hxx*Qyzl*(1.0+4.0*Qxxl+2.0*Qyyl)+Hxy*(Qxzl-4.0*Qxyl*Qyzl)+Hxz*(Qxyl-4.0*Qxzl*Qyzl));
				sigzz=-(sigxx+sigyy); // Davide to check this! (It's correct!)
				
				// if (zeta[i][j][k]>0.2){
				// 	sigxx += activity*Qxxl;//zeta*phi[i][j][k]*Qxxl;
				// 	sigxy += activity*Qxyl;
				// 	sigxz += activity*Qxzl;
				// 	sigyy += activity*Qyyl;
				// 	sigyz += activity*Qyzl;
				// 	sigzz += activity*Qzzl;
				// }

				/* anti-symmetric part of stress tensor */
				dbdtauxb =  dy_(tauxy,i,j,k) + dz_(tauxz,i,j,k);
				dbdtauyb = -dx_(tauxy,i,j,k) + dz_(tauyz,i,j,k);
				dbdtauzb = -dy_(tauyz,i,j,k) - dx_(tauxz,i,j,k);

				/* thermodynamic stress go- */
				Force[0] = dx_(DG2xx,i,j,k) + dy_(DG2xy,i,j,k) + dz_(DG2xz,i,j,k);
				Force[1] = dx_(DG2xy,i,j,k) + dy_(DG2yy,i,j,k) + dz_(DG2yz,i,j,k);
				Force[2] = dx_(DG2xz,i,j,k) + dy_(DG2yz,i,j,k) + dz_(DG2zz,i,j,k);
				
				/* thermodynamic stress go- */
				if (zeta[i][j][k]>=0.5){
					Force[0] += -friction*ux[i][j][k];
        	Force[1] += -friction*uy[i][j][k];
        	Force[2] += -friction*uz[i][j][k];
				}
				
				//Force[0] -= globalP[0];
				//Force[1] -= globalP[1];
				//Force[2] -= globalP[2];
				
				int imod = i - 2 + (Lx-4)*taskid;
				if(imod > 1.2*thickness_zeta || imod < Lx_M-1.2*thickness_zeta){
					if(phi[i][j][k]>1.0){ Force[1] += bodyforceLC; }
					if(phi[i][j][k]<1.0) { Force[1] += bodyforceISO; }
				}
					
				A2 = (rho*temperature+0.0*phivr*pG[i][j][k])/10.0;
				A1 = A2;
				A0 = rho-14.0*A2;
				B2 = rho/24.0;
				B1 = 8.0*B2;
				C2 = -rho/24.0;
				C1 = 2.0*C2;
				C0 = -2.0*rho/3.0;
				D2 = rho/16.0;
				D1 = 8.0*D2;
				G2xx = phivr*sigxx/16.0;
				G2yy = phivr*sigyy/16.0;
				G2zz = phivr*sigzz/16.0;
				G2xy = phivr*sigxy/16.0;
				G2xz = phivr*sigxz/16.0;
				G2yz = phivr*sigyz/16.0;
				G1xx = 8.0*G2xx;
				G1yy = 8.0*G2yy;
				G1zz = 8.0*G2zz;

				usq = ux[i][j][k]*ux[i][j][k] + uy[i][j][k]*uy[i][j][k] + uz[i][j][k]*uz[i][j][k];

				/* i = 0 */
				feq[i][j][k][0] = A0 + C0*usq;

				/* i = 1, 2, 3, 4, 5, 6 */
				for (l = 1; l <= 6; l++) {
				  udote = ux[i][j][k]*e[l][0] + uy[i][j][k]*e[l][1] + uz[i][j][k]*e[l][2];

				  omdote  = Force[0]*e[l][0] + Force[1]*e[l][1] + Force[2]*e[l][2];
				  omdote += dbdtauxb*e[l][0] + dbdtauyb*e[l][1] + dbdtauzb*e[l][2];

				  feq[i][j][k][l] = A1 + B1*udote + C1*usq + D1*udote*udote
					   	  		+ G1xx*e[l][0]*e[l][0] + G1yy*e[l][1]*e[l][1] + G1zz*e[l][2]*e[l][2]
						  			+ tau1[i]*omdote/3.0;
				}

				/* i = 7, 8, 9, 10, 11, 12, 13, 14 */
				for (l = 7; l <= 14; l++) {
				  udote = ux[i][j][k]*e[l][0] + uy[i][j][k]*e[l][1] + uz[i][j][k]*e[l][2];

				  omdote  = Force[0]*e[l][0] + Force[1]*e[l][1] + Force[2]*e[l][2];
				  omdote += dbdtauxb*e[l][0] + dbdtauyb*e[l][1] + dbdtauzb*e[l][2];

				  feq[i][j][k][l] = A2 + B2*udote + C2*usq + D2*udote*udote
					      	  + G2xx*e[l][0]*e[l][0] + G2yy*e[l][1]*e[l][1] + G2zz*e[l][2]*e[l][2]
						  			+ 2.0*G2xy*e[l][0]*e[l][1] + 2.0*G2xz*e[l][0]*e[l][2] + 2.0*G2yz*e[l][1]*e[l][2]
					    	  	+ tau1[i]*omdote/24.0;
				}
			}
		}
	}

	MPI_Barrier(MPI_COMM_WORLD);
	passing_15(feq);
}


/* calculate observables */
void observables(double fdum[Lx][Ly][Lz][15])
{
	int i, j, k, l;
	int iup,idwn;
	int jup,jdwn;
	int kup,kdwn;
	int R, R1_M;
	double phi_total;
	double Vx_M, Vy_M, Vz_M;
	
	Area=0.0;
	Area_M=0.0;
	//Areaz=0.0;
	//Areaz_M=0.0;
	phi_average=0.0;
	phi_average_M=0.0;
	z_average=0.0;
	z_average_M=0.0;
	phi_total=0.0;
	phi_total_M=0.0;
	z_total=0.0;
	z_total_M=0.0;
	phi_total_inside=0.0;
	phi_total_inside_M=0.0;
	z_total_inside=0.0;
	z_total_inside_M=0.0;

	/* calculate local density and velocity */
	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				density[i][j][k] = 0.0;

				ux[i][j][k] = 0.0;
				uy[i][j][k] = 0.0;
				uz[i][j][k] = 0.0;

				for (l = 0; l < 15; l++) {
					density[i][j][k] += fdum[i][j][k][l];

					ux[i][j][k] += fdum[i][j][k][l]*e[l][0];
					uy[i][j][k] += fdum[i][j][k][l]*e[l][1];
					uz[i][j][k] += fdum[i][j][k][l]*e[l][2];
				}
				ux[i][j][k] = ux[i][j][k]/density[i][j][k];
				uy[i][j][k] = uy[i][j][k]/density[i][j][k];
				uz[i][j][k] = uz[i][j][k]/density[i][j][k];

				phi_average += phi[i][j][k];
				phi_total += phi[i][j][k];

				z_average += zeta[i][j][k];
				z_total += zeta[i][j][k];

				if (phi[i][j][k] > 0.5){
					Area += 1.0;
					phi_total_inside += phi[i][j][k];
				}
				if (zeta[i][j][k] > 0.2){
					//Areaz += 1.0;
					z_total_inside += zeta[i][j][k];
				}
			}
		}
	}

	Vx = 0.0;
	Vy = 0.0;
    	Vz = 0.0;

	R = 0;
	R1 = 0;
	R1_M = 0;
    	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
/* ancora da parallelizzare*/
	 	                Vx += phi[i][j][k]*ux[i][j][k];
	        	        Vy += phi[i][j][k]*uy[i][j][k];
	        	        Vz += phi[i][j][k]*uz[i][j][k];

				if (phi[i][j][k] > 1.0) {R += 1;}
				if (R > R1_M) {R1_M = R;}
			}


			R = 0;
		}
    	}
	R1_M = R1_M/2;

MPI_Barrier(MPI_COMM_WORLD);

	MPI_Allreduce(&phi_total, &phi_total_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&phi_total_inside, &phi_total_inside_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&phi_average, &phi_average_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
  	MPI_Allreduce(&Area, &Area_M, 1, MPI_DOUBLE, MPI_SUM , MPI_COMM_WORLD);

	MPI_Allreduce(&z_total, &z_total_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&z_total_inside, &z_total_inside_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&z_average, &z_average_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
  	//MPI_Allreduce(&Areaz, &Areaz_M, 1, MPI_DOUBLE, MPI_SUM , MPI_COMM_WORLD);

	MPI_Allreduce(&Vx, &Vx_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Vy, &Vy_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Vz, &Vz_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&R1_M, &R1, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);


	phi_total = phi_total_M;
	phi_average_M = phi_average_M / (Lx_M * Ly_M * Lz_M);

	z_total = z_total_M;
	z_average_M = z_average_M / (Lx_M * Ly_M * Lz_M);
	


    	Vx = Vx_M/phi_total;
    	Vy = Vy_M/phi_total;
	Vz = Vz_M/phi_total;

MPI_Barrier(MPI_COMM_WORLD);
	passing_field(ux);		
	passing_field(uy);	
	passing_field(uz);		
	passing_field(density);

}

/*
 *	Binary Fluid
 */

/* initialization */
void initializephi(void)
{
	int i, j, k;
	int imod, jmod, kmod;
	int R;
        double RR = 0.01;    
        double R1;


	if (alpha_s > 0.0) {
		for (i=0;i<Lx-2;i++) {
			imod = taskid*(Lx-4) + i - 2;
			for (j=0;j<Ly;j++) {
				if (imod>thickness_zeta && imod<Lx_M-thickness_zeta){
					phitop[i][j]=2.0;
					phibot[i][j]=2.0;	
				}
				else {
					phitop[i][j]=0.0;
					phibot[i][j]=0.0;	
				}
			}
		}
	}


	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0 ; k < Lz; k++) {

				imod = taskid*(Lx-4) + i - 2;
				jmod = j;
				kmod = k;

 				if (imod>thickness_zeta && imod<Lx_M-thickness_zeta){
					phi[i][j][k]=2.0;	
					reference[i][j][k]=phi[i][j][k];
					reference_flat[k]=2.0;
				}
				else {
					phi[i][j][k]=0.0;	
					reference[i][j][k]=phi[i][j][k];
					reference_flat[k]=0.0;
				}

				phiold[i][j][k] = phi[i][j][k];
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);	
passing_field(phi);			

}


/* calculate chemical potential */
void phi_function()
{
  int i, j, k;
  int iup, jup, kup;
  int iup2, jup2, kup2;
  int idwn, jdwn, kdwn;
  int idwn2, jdwn2, kdwn2;

  double dphidxl,dphidyl,dphidzl;
  double d2phidxdx,d2phidxdy,d2phidxdz;
  double d2phidydy,d2phidydz,d2phidzdz;

  double dQxxdx,dQxxdy,dQxxdz,dQxydx,dQxydy,dQxydz,dQyydx,dQyydy,dQyydz;
  double dQxzdx,dQxzdy,dQxzdz,dQyzdx,dQyzdy,dQyzdz;
  double dQyxdx,dQyxdy,dQyxdz;
  double dQzxdx,dQzxdy,dQzxdz,dQzydx,dQzydy,dQzydz;
  double dQzzdx,dQzzdy,dQzzdz;
  double divQx,divQy,divQz;

  double gradphisq,phil,f;
  double vx, vy, vz;
  double vxdphidx, vydphidy, vzdphidz;

  double Qsqxx,Qsqxy,Qsqxz,Qsqyy,Qsqyz,Qsqzz;
  double Qxxl,Qxyl,Qxzl,Qyyl,Qyzl,Qzzl;
  double TrQ2;

  double Psquare,gradPsq;
  double divu;

  /* find chemical potential */
  phi_total = 0.0;
  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
				dphidx[i][j][k]=dx_(phi,i,j,k);
				dphidy[i][j][k]=dy_(phi,i,j,k);
				dphidz[i][j][k]=dz_(phi,i,j,k);
      }
    }
  }
  passing_field(dphidx);
  passing_field(dphidy);
  passing_field(dphidz);

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
				laplacianphi[i][j][k]=laplacian_(phi,i,j,k);
      }
    }
  }

  #if BC
	for(i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			laplacianphi[i][j][0]    = laplacianphi[i][j][1];
		  laplacianphi[i][j][Lz-1] = laplacianphi[i][j][Lz-2];
	  	}
	}
  #endif

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
				Qxxl = Qxx[i][j][k];
				Qxyl = Qxy[i][j][k];
				Qyyl = Qyy[i][j][k];
				Qxzl = Qxz[i][j][k];
				Qyzl = Qyz[i][j][k];
				Qzzl = -Qxxl - Qyyl;

				Qsqxx = Qxxl + Qyyl;
				Qsqzz = Qsqxx*Qsqxx + Qxzl*Qxzl + Qyzl*Qyzl;
				Qsqxy = Qxyl*Qsqxx + Qxzl*Qyzl;
				Qsqxz = Qxxl*Qxzl - Qxzl*Qsqxx + Qxyl*Qyzl;
				Qsqyz = Qxyl*Qxzl - Qyzl*Qsqxx + Qyyl*Qyzl;
				Qsqxx = Qxxl*Qxxl + Qxyl*Qxyl + Qxzl*Qxzl;
				Qsqyy = Qyyl*Qyyl + Qxyl*Qxyl + Qyzl*Qyzl;

				TrQ2 = Qsqxx + Qsqyy + Qsqzz;

				d2phidxdx=dx_(dphidx,i,j,k);
				d2phidxdy=dx_(dphidy,i,j,k);
				d2phidxdz=dx_(dphidz,i,j,k);
				d2phidydy=dy_(dphidy,i,j,k);
				d2phidydz=dy_(dphidz,i,j,k);
				d2phidzdz=dz_(dphidz,i,j,k);

				dQxxdx = dx_(Qxx,i,j,k);
				dQxydx = dx_(Qxy,i,j,k);
				dQxzdx = dx_(Qxz,i,j,k);
				dQyxdx = dQxydx;
				dQyydx = dx_(Qyy,i,j,k);
				dQyzdx = dx_(Qyz,i,j,k);
				dQzxdx = dQxzdx;
				dQzydx = dQyzdx;
				dQzzdx = -(dQxxdx+dQyydx);

				dQxxdy = dy_(Qxx,i,j,k);
				dQxydy = dy_(Qxy,i,j,k);
				dQxzdy = dy_(Qxz,i,j,k);
				dQyxdy = dQxydy;
				dQyydy = dy_(Qyy,i,j,k);
				dQyzdy = dy_(Qyz,i,j,k);
				dQzxdy = dQxzdy;
				dQzydy = dQyzdy;
				dQzzdy = -(dQxxdy+dQyydy);

				dQxxdz = dz_(Qxx,i,j,k);
				dQxydz = dz_(Qxy,i,j,k);
				dQxzdz = dz_(Qxz,i,j,k);
				dQyxdz = dQxydz;
				dQyydz = dz_(Qyy,i,j,k);
				dQyzdz = dz_(Qyz,i,j,k);
				dQzxdz = dQxzdz;
				dQzydz = dQyzdz;
				dQzzdz = -(dQxxdz+dQyydz);

				divQx=dQxxdx+dQxydy+dQxzdz;
				divQy=dQxydx+dQyydy+dQyzdz;
				divQz=dQxzdx+dQyzdy+dQzzdz;

				if (zeta[i][j][k]<0.5){
					mu[i][j][k] = Aphi*(phi[i][j][k]*phi[i][j][k]*phi[i][j][k] - 3.0*phi[i][j][k]*phi[i][j][k] + 2.0*phi[i][j][k]) - K*laplacianphi[i][j][k] ;
					mu[i][j][k] -= 2.0*Wphi*(divQx*dphidx[i][j][k]+divQy*dphidy[i][j][k]+divQz*dphidz[i][j][k]);
					mu[i][j][k] -= 2.0*Wphi*(Qxxl*d2phidxdx+2.0*Qxyl*d2phidxdy+2.0*Qxzl*d2phidxdz+Qyyl*d2phidydy+2.0*Qyzl*d2phidydz+Qzzl*d2phidzdz);
				}
				else{
					mu[i][j][k] = Aphi*(phi[i][j][k]*phi[i][j][k]*phi[i][j][k] + 3.0*phi[i][j][k]*phi[i][j][k] + 2.0*phi[i][j][k]) - K*laplacianphi[i][j][k] ;
				}
				phi_total += phi[i][j][k];
      }
    }
  }
	
	
		/* boundary condition for mu */

  #if BC	
	  for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {

				if(k == 0) {
					mu[i][j][k] = mu[i][j][k+1];
				}
				if(k == Lz-1) {
					mu[i][j][k] = mu[i][j][k-1];
				}

			}
		}
	}
  #endif
  MPI_Barrier(MPI_COMM_WORLD);
  passing_field(mu);

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
				iup  = iupa[i];
				iup2 = iupa[iupa[i]];

				jup  = jupa[j];
				jup2 = jupa[jupa[j]];

				kup  = kupa[k];
				kup2 = kupa[kupa[k]];

				idwn  = idwna[i];
				idwn2 = idwna[idwna[i]];

				jdwn  = jdwna[j];
				jdwn2 = jdwna[jdwna[j]];

				kdwn  = kdwna[k];
				kdwn2 = kdwna[kdwna[k]];

				vx = ux[i][j][k];
				vy = uy[i][j][k];
				vz = uz[i][j][k];

				phil = phi[i][j][k];

				/* upwind scheme 3rd order */
				vxdphidx = max(vx,0.0)*(2.0*phi[iup][j][k]  + 3.0*phi[i][j][k]   - 6.0*phi[idwn][j][k] +     phi[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -phi[iup2][j][k] + 6.0*phi[iup][j][k] - 3.0*phi[i][j][k]    - 2.0*phi[idwn][j][k]) /6.0;
				vydphidy = max(vy,0.0)*(2.0*phi[i][jup][k]  + 3.0*phi[i][j][k]   - 6.0*phi[i][jdwn][k] +     phi[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -phi[i][jup2][k] + 6.0*phi[i][jup][k] - 3.0*phi[i][j][k]    - 2.0*phi[i][jdwn][k]) /6.0;
				vzdphidz = max(vz,0.0)*(2.0*phi[i][j][kup]  + 3.0*phi[i][j][k]   - 6.0*phi[i][j][kdwn] +     phi[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -phi[i][j][kup2] + 6.0*phi[i][j][kup] - 3.0*phi[i][j][k]    - 2.0*phi[i][j][kdwn]) /6.0;

				divu = dx_(ux,i,j,k) + dy_(uy,i,j,k) + dz_(uz,i,j,k);
				
				if(zeta[i][j][k]<0.5){
					h_phi[i][j][k] = -vxdphidx - vydphidy - vzdphidz - phil*(divu) + M*laplacian_(mu,i,j,k);
				}
				else{
					h_phi[i][j][k] = 0.0;
				}
				
				#if BC
					if(k==0)	h_phi[i][j][k] = -alpha_t*(phil-phibot[i][j]);
					if(k==Lz-1)	h_phi[i][j][k] = -alpha_t*(phil-phitop[i][j]);
				#endif
			}
    }
  }
	MPI_Barrier(MPI_COMM_WORLD);
	passing_field(h_phi);

	MPI_Allreduce(&phi_total, &phi_total_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	phi_average = phi_total_M/(double)(Lx_M*Ly_M*Lz_M);
	phi_total = phi_total_M;

	MPI_Barrier(MPI_COMM_WORLD);
}


/* predictor-corrector for phi */
void updatephi0(double phipr[Lx][Ly][Lz], double phiold[Lx][Ly][Lz])
{
	int i, j, k;
	double dphidz;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
					phipr[i][j][k] = phiold[i][j][k] + dt*h_phi[i][j][k];
					h_phiold[i][j][k] = h_phi[i][j][k];
			}
		}
	}
MPI_Barrier(MPI_COMM_WORLD);
	


#if BC
	/* boundary condition for phi */
	for (i = 0; i < Lx; i++) {
		for (j = 0; j < Ly; j++) {
			phipr[i][j][0]    = phipr[i][j][1];
			phipr[i][j][Lz-1] = phipr[i][j][Lz-2];
	
		}
	}
#endif	
	
	passing_field(phipr);		
}



void updatephi(double phinew[Lx][Ly][Lz], double phiold[Lx][Ly][Lz])
{
	int i, j, k;
	double dphidz;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
					phinew[i][j][k] = phiold[i][j][k] + 0.5*dt*(h_phi[i][j][k] + h_phiold[i][j][k]);
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);

#if BC
	/* boundary condition for phi */
	for (i = 0; i < Lx; i++) {
		for (j = 0; j < Ly; j++) {
			phinew[i][j][0]    = phinew[i][j][1];
			phinew[i][j][Lz-1] = phinew[i][j][Lz-2];	
		}
	}
#endif	

	passing_field(phinew);	
}



/* Initialization */
void initializeQ(void)
{
  int i, j, k;
  int imod, jmod, kmod;
  double AA=0.1;
  double phase,phase2;
  double phil;
  double Pxl,Pyl,Pzl,Pmag;
  double dphidx,dphidy,dphidz,gradphisq;



  #if BC
	for (i=2;i<Lx-2;i++) {
	  for (j=0;j<Ly;j++) {

			jmod = j;

			#if CHOL > 0
			  Qxxtop[i][j]= wallamp*(sin(q0*jmod-Pi/2.0)*sin(q0*jmod-Pi/2.0)-1.0/3.0);
			  Qxytop[i][j]= wallamp*0.0;
			  Qyytop[i][j]= wallamp*(-1.0/3.0);
			  Qxztop[i][j]= wallamp*sin(q0*jmod-Pi/2.0)*cos(q0*jmod-Pi/2.0);
			  Qyztop[i][j]= wallamp*0.0;

			  Qxxbot[i][j]= wallamp*(sin(q0*jmod-Pi/2.0)*sin(q0*jmod-Pi/2.0)-1.0/3.0);
			  Qxybot[i][j]= wallamp*0.0;
			  Qyybot[i][j]= wallamp*(-1.0/3.0);
			  Qxzbot[i][j]= wallamp*sin(q0*jmod-Pi/2.0)*cos(q0*jmod-Pi/2.0);
			  Qyzbot[i][j]= wallamp*0.0;

			#else
				Qxxtop[i][j]= wallamp*(sin(angztop/180.0*Pi)*sin(angztop/180.0*Pi)*
			     cos(angxytop/180.0*Pi)*cos(angxytop/180.0*Pi)-1.0/3.0);
			  Qxytop[i][j]= wallamp*sin(angztop/180.0*Pi)*sin(angztop/180.0*Pi)*
			    cos(angxytop/180.0*Pi)*sin(angxytop/180.0*Pi);
			  Qyytop[i][j]= wallamp*(sin(angztop/180.0*Pi)*sin(angztop/180.0*Pi)*
			     sin(angxytop/180.0*Pi)*sin(angxytop/180.0*Pi)-1.0/3.0);
			  Qxztop[i][j]= wallamp*sin(angztop/180.0*Pi)*cos(angztop/180.0*Pi)*
			    cos(angxytop/180.0*Pi);
			  Qyztop[i][j]= wallamp*sin(angztop/180.0*Pi)*cos(angztop/180.0*Pi)*
			    sin(angxytop/180.0*Pi);

			  Qxxbot[i][j]= wallamp*(sin(angzbot/180.0*Pi)*sin(angzbot/180.0*Pi)*
			     cos(angxybot/180.0*Pi)*cos(angxybot/180.0*Pi)-1.0/3.0);
			  Qxybot[i][j]= wallamp*sin(angzbot/180.0*Pi)*sin(angzbot/180.0*Pi)*
			    cos(angxybot/180.0*Pi)*sin(angxybot/180.0*Pi);
			  Qyybot[i][j]= wallamp*(sin(angzbot/180.0*Pi)*sin(angzbot/180.0*Pi)*
			     sin(angxybot/180.0*Pi)*sin(angxybot/180.0*Pi)-1.0/3.0);
			  Qxzbot[i][j]= wallamp*sin(angzbot/180.0*Pi)*cos(angzbot/180.0*Pi)*
			    cos(angxybot/180.0*Pi);
			  Qyzbot[i][j]= wallamp*sin(angzbot/180.0*Pi)*cos(angzbot/180.0*Pi)*
			    sin(angxybot/180.0*Pi);
			#endif
	  }
	}
	#endif
	/****************************************************************************/

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {

				imod = taskid*(Lx-4)+i-2;
				jmod = j;
				kmod = k;

			  	if (q0 == 0.0) {		//if nematic
			  		phase = Pi/180.0*(angxybot-(angxybot-angxytop)/(Lz-1.0)*kmod);	//phi
			    		phase2 = Pi/180.0*(angzbot-(angzbot-angztop)/(Lz-1.0)*kmod);	//theta
			    	}
			    	else{			//if cholesteric
					phase = q0*kmod;		//phi
					phase2 = Pi/2.0;
				}

				int xcentre = (Lx-4)*numtasks/2;
				int ycentre = (Ly/2);
				int zcentre = (Lz/2);
				
				phil=phi[i][j][k];
				
				
				if (phil>1.0){
					Pxl = AA*(drand48()-0.5);
					Pyl = AA*(drand48()-0.5);
					Pzl = AA*(drand48()-0.5);
					Pmag = sqrt(Pxl*Pxl+Pyl*Pyl+Pzl*Pzl);

					Qxx[i][j][k] = Pxl*Pxl - 1.0/3.0*Pmag;
			    Qxy[i][j][k] = Pxl*Pyl;
			    Qxz[i][j][k] = Pxl*Pzl;
			    Qyy[i][j][k] = Pyl*Pyl - 1.0/3.0*Pmag;
			    Qyz[i][j][k] = Pyl*Pzl;
				}
				else{
					Qxx[i][j][k]=0.0;
					Qxy[i][j][k]=0.0;
					Qxz[i][j][k]=0.0;
					Qyy[i][j][k]=0.0;
					Qyz[i][j][k]=0.0;
				}
      }
    }
  }

	MPI_Barrier(MPI_COMM_WORLD);
	passing_field(Qxx);
	passing_field(Qxy);
	passing_field(Qxz);
	passing_field(Qyy);
	passing_field(Qyz);


}



/* calculate free energy */
void energy_function(void) {
  int i, j, k, imod;
  int iup, jup, kup;
  int idwn, jdwn, kdwn;

  double dQxxdx,dQxxdy,dQxxdz,dQxydx,dQxydy,dQxydz,dQyydx,dQyydy,dQyydz;
  double dQxzdx,dQxzdy,dQxzdz,dQyzdx,dQyzdy,dQyzdz;
  double dQyxdx,dQyxdy,dQyxdz;
  double dQzxdx,dQzxdy,dQzxdz,dQzydx,dQzydy,dQzydz;
  double dQzzdx,dQzzdy,dQzzdz;
  double trt,trd2Q;
  double d2Qxxdxdx,d2Qxxdydy,d2Qxxdxdy,d2Qxxdzdz,d2Qxxdxdz,d2Qxxdydz;
  double d2Qyydxdx,d2Qyydydy,d2Qyydxdy,d2Qyydzdz,d2Qyydxdz,d2Qyydydz;
  double d2Qxydxdx,d2Qxydydy,d2Qxydxdy,d2Qxydzdz,d2Qxydxdz,d2Qxydydz;
  double d2Qxzdxdx,d2Qxzdydy,d2Qxzdxdy,d2Qxzdzdz,d2Qxzdxdz,d2Qxzdydz;
  double d2Qyzdxdx,d2Qyzdydy,d2Qyzdxdy,d2Qyzdzdz,d2Qyzdxdz,d2Qyzdydz;
  double DGxx,DGyy,DGxy,DGyx,DGzz,DGxz,DGzx,DGyz,DGzy,TrG,divQx,divQy,divQz;
  double DGchol1xx,DGchol1yy;
  double DGchol1zz,DGchol2xx;
  double DGchol2yy,DGchol2zz;

  double Qsqxx,Qsqxy,Qsqxz,Qsqyy,Qsqyz,Qsqzz,Qxxl,Qxyl,Qxzl,Qyyl,Qyzl,Qzzl;
  double Hxx,Hyy,Hxy,Hxz,Hyz,TrQ2,TrDQI;
  double mDQ4xx,mDQ4xy,mDQ4yy,mDQ4xz,mDQ4yz,mDQ4zz,nnxxl,nnyyl;

  double dphidx, dphidy, dphidz;
  double phil, gradphisq;
  double dzetadx, dzetady, dzetadz;
  double zetal, gradzetasq;

  energy_M = 0.0;
  energy = 0.0;
  energy_phi_bulk_M=0.0;
  energy_phi_bulk=0.0;
  energy_Q_bulk_M=0.0;
  energy_Q_bulk=0.0;
  energy_Q_elastic_M=0.0;
  energy_Q_elastic=0.0;
  energy_anch_M=0.0;
  energy_anch=0.0;
  energy_phi_el_M=0.0;
  energy_phi_el=0.0;



  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
      		if (zeta[i][j][k]>0.2) {
				iup  = iupa[i];
				jup  = jupa[j];
				kup  = kupa[k];
				idwn  = idwna[i];
				jdwn  = jdwna[j];
				kdwn  = kdwna[k];

				dQxxdx = dx_(Qxx,i,j,k);
				dQxydx = dx_(Qxy,i,j,k);
				dQxzdx = dx_(Qxz,i,j,k);
				dQyxdx = dQxydx;
				dQyydx = dx_(Qyy,i,j,k);
				dQyzdx = dx_(Qyz,i,j,k);
				dQzxdx = dQxzdx;
				dQzydx = dQyzdx;
				dQzzdx = -(dQxxdx+dQyydx);

				dQxxdy = dy_(Qxx,i,j,k);
				dQxydy = dy_(Qxy,i,j,k);
				dQxzdy = dy_(Qxz,i,j,k);
				dQyxdy = dQxydy;
				dQyydy = dy_(Qyy,i,j,k);
				dQyzdy = dy_(Qyz,i,j,k);
				dQzxdy = dQxzdy;
				dQzydy = dQyzdy;
				dQzzdy = -(dQxxdy+dQyydy);

				dQxxdz = dz_(Qxx,i,j,k);
				dQxydz = dz_(Qxy,i,j,k);
				dQxzdz = dz_(Qxz,i,j,k);
				dQyxdz = dQxydz;
				dQyydz = dz_(Qyy,i,j,k);
				dQyzdz = dz_(Qyz,i,j,k);
				dQzxdz = dQxzdz;
				dQzydz = dQyzdz;
				dQzzdz = -(dQxxdz+dQyydz);

				Qxxl = Qxx[i][j][k];
				Qxyl = Qxy[i][j][k];
				Qyyl = Qyy[i][j][k];
				Qxzl = Qxz[i][j][k];
				Qyzl = Qyz[i][j][k];
				Qzzl = -Qxxl-Qyyl;

				divQx=dQxxdx+dQxydy+dQxzdz;
				divQy=dQxydx+dQyydy+dQyzdz;
				divQz=dQxzdx+dQyzdy+dQzzdz;

				phil=phi[i][j][k];
				dphidx=dx_(phi,i,j,k);
				dphidy=dy_(phi,i,j,k);
				dphidz=dz_(phi,i,j,k);
				gradphisq=dphidx*dphidx+dphidy*dphidy+dphidz*dphidz;
				
				zetal=zeta[i][j][k];
				dzetadx=dx_(zeta,i,j,k);
				dzetady=dy_(zeta,i,j,k);
				dzetadz=dz_(zeta,i,j,k);
				gradzetasq=dzetadx*dzetadx+dzetady*dzetady+dzetadz*dzetadz;
				
				if (phil > 0.5) gammac=gamma+etas;
				else gammac=gamma;

				Qsqxx = Qxxl + Qyyl;
				Qsqzz = Qsqxx*Qsqxx + Qxzl*Qxzl + Qyzl*Qyzl;
				Qsqxy = Qxyl*Qsqxx + Qxzl*Qyzl;
				Qsqxz = Qxxl*Qxzl - Qxzl*Qsqxx + Qxyl*Qyzl;
				Qsqyz = Qxyl*Qxzl - Qyzl*Qsqxx + Qyyl*Qyzl;
				Qsqxx = Qxxl*Qxxl + Qxyl*Qxyl + Qxzl*Qxzl;
				Qsqyy = Qyyl*Qyyl + Qxyl*Qxyl + Qyzl*Qyzl;
				TrQ2 = Qsqxx + Qsqyy + Qsqzz;

				DGxx = (dQxxdx*dQxxdx + 2.0*dQxydx*dQxydx + dQyydx*dQyydx+
					2.0*dQxzdx*dQxzdx + 2.0*dQyzdx*dQyzdx +
					(dQxxdx+dQyydx)*(dQxxdx+dQyydx));
				DGyy = (dQxxdy*dQxxdy + 2.0*dQxydy*dQxydy + dQyydy*dQyydy+
					2.0*dQxzdy*dQxzdy + 2.0*dQyzdy*dQyzdy +
					(dQxxdy+dQyydy)*(dQxxdy+dQyydy));
				DGzz = (dQxxdz*dQxxdz + 2.0*dQxydz*dQxydz + dQyydz*dQyydz+
					2.0*dQxzdz*dQxzdz + 2.0*dQyzdz*dQyzdz +
					(dQxxdz+dQyydz)*(dQxxdz+dQyydz));
				DGxy = (dQxxdx*dQxxdy + 2.0*dQxydx*dQxydy + dQyydx*dQyydy+
					2.0*dQxzdx*dQxzdy + 2.0*dQyzdx*dQyzdy +
					(dQxxdx+dQyydx)*(dQxxdy+dQyydy));
				DGxz = (dQxxdx*dQxxdz + 2.0*dQxydx*dQxydz + dQyydx*dQyydz+
					2.0*dQxzdx*dQxzdz + 2.0*dQyzdx*dQyzdz +
					(dQxxdx+dQyydx)*(dQxxdz+dQyydz));
				DGyz = (dQxxdy*dQxxdz + 2.0*dQxydy*dQxydz + dQyydy*dQyydz+
					2.0*dQxzdy*dQxzdz + 2.0*dQyzdy*dQyzdz +
					(dQxxdy+dQyydy)*(dQxxdz+dQyydz));

        DGchol1xx=1.0/2.0*
        (2.0*dQxxdx*dQxxdx+2.0*(dQxydx*dQxydx+dQxxdy*dQxydx)+
         2.0*(dQxzdx*dQxzdx+dQxxdz*dQxzdx)+2.0*(dQxydy*dQyydx)+
         2.0*(dQxzdy*dQyzdx+dQxydz*dQyzdx)+2.0*(-dQxzdz*dQxxdx
         -dQxzdz*dQyydx));
        DGchol1yy=1.0/2.0*
        (2.0*(dQxydx*dQxxdy)+2.0*(dQyydx+dQxydy)*dQxydy
        +2.0*(dQyzdx+dQxydz)*dQxzdy+2.0*dQyydy*dQyydy
        +2.0*(dQyzdy+dQyydz)*dQyzdy+2.0*dQyzdz*(-dQxxdy-dQyydy));
        DGchol1zz=1.0/2.0*
        (2.0*dQxzdx*dQxxdz+2.0*(dQyzdx+dQxzdy)*dQxydz
        +2.0*(-dQxxdx-dQyydx+dQxzdz)*dQxzdz+2.0*(dQyzdy*dQyydz)
        +2.0*(-dQxxdy-dQyydy+dQyzdz)*dQyzdz+2.0*(-dQxxdz-dQyydz)*
        (-dQxxdz-dQyydz));
        DGchol2xx= (2.0*Qxz[i][j][k]*dQxydx+(2.0*Qyz[i][j][k]*dQyydx)
        +2.0*(-Qxx[i][j][k]-2.0*Qyy[i][j][k])*dQyzdx
        +2.0*(-Qxy[i][j][k])*dQxzdx+2.0*(-Qyz[i][j][k])*
        (-dQxxdx-dQyydx)) ;
        DGchol2yy= (2.0*(-Qxz[i][j][k])*dQxxdy+2.0*(-Qyz[i][j][k])*dQxydy
        +2.0*(2.0*Qxx[i][j][k]+Qyy[i][j][k])*dQxzdy+2.0*(Qxy[i][j][k])*dQyzdy
        +2.0*Qxz[i][j][k]*(-dQxxdy-dQyydy));
        DGchol2zz= (2.0*(Qxy[i][j][k])*dQxxdz+2.0*(Qyy[i][j][k]
           -Qxx[i][j][k])*dQxydz+
           2.0*(Qyz[i][j][k])*dQxzdz
           -2.0*Qxy[i][j][k]*dQyydz+2.0*(-Qxz[i][j][k])*dQyzdz);

				//bulk energy concentration field
        			energy += 0.25*Aphi*phil*phil*(phil-2.0)*(phil-2.0);
				energy_phi_bulk += 0.25*Aphi*phil*phil*(phil-2.0)*(phil-2.0);

				/* interface energy: surface tension and coupling with the tensor order parameter */
				energy += (K/2.0)*(dphidx*dphidx+dphidy*dphidy+dphidz*dphidz);
				energy_phi_el += (K/2.0)*(dphidx*dphidx+dphidy*dphidy+dphidz*dphidz);

				/*nematic bulk energy */
				energy += Abulk*(0.5*(1.0-gammac/3.0)*TrQ2 -
					(gammac/3.0)*(Qsqxx*Qxxl + 2.0*Qsqxy*Qxyl + 2.0*Qsqxz*Qxzl + Qsqyy*Qyyl + 2.0*Qsqyz*Qyzl + Qsqzz*Qzzl)
					+0.25*gammac*TrQ2*TrQ2);

				energy_Q_bulk += Abulk*(0.5*(1.0-gammac/3.0)*TrQ2 -
					(gammac/3.0)*(Qsqxx*Qxxl + 2.0*Qsqxy*Qxyl + 2.0*Qsqxz*Qxzl + Qsqyy*Qyyl + 2.0*Qsqyz*Qyzl + Qsqzz*Qzzl)
					+0.25*gammac*TrQ2*TrQ2);


        /*nematic elastic energy*/
				#if NEMATIC
       	energy+=L1/2.0*(dQxxdx*dQxxdx+2.0*dQxydx*dQxydx+2.0*dQxzdx*dQxzdx+dQyydx*dQyydx+2.0*dQyzdx*dQyzdx+(-dQxxdx-dQyydx)*(-dQxxdx-dQyydx)+
                      dQxxdy*dQxxdy+2.0*dQxydy*dQxydy+2.0*dQxzdy*dQxzdy+dQyydy*dQyydy+2.0*dQyzdy*dQyzdy+(-dQxxdy-dQyydy)*(-dQxxdy-dQyydy)+
                      dQxxdz*dQxxdz+2.0*dQxydz*dQxydz+2.0*dQxzdz*dQxzdz+dQyydz*dQyydz+2.0*dQyzdz*dQyzdz+(-dQxxdz-dQyydz)*(-dQxxdz-dQyydz));

				energy_Q_elastic += L1/2.0*(dQxxdx*dQxxdx+2.0*dQxydx*dQxydx+2.0*dQxzdx*dQxzdx+dQyydx*dQyydx+2.0*dQyzdx*dQyzdx+(-dQxxdx-dQyydx)*(-dQxxdx-dQyydx)+
                      dQxxdy*dQxxdy+2.0*dQxydy*dQxydy+2.0*dQxzdy*dQxzdy+dQyydy*dQyydy+2.0*dQyzdy*dQyzdy+(-dQxxdy-dQyydy)*(-dQxxdy-dQyydy)+
                      dQxxdz*dQxxdz+2.0*dQxydz*dQxydz+2.0*dQxzdz*dQxzdz+dQyydz*dQyydz+2.0*dQyzdz*dQyzdz+(-dQxxdz-dQyydz)*(-dQxxdz-dQyydz));
				#endif


				#if CHOL
        energy += L1/2.0*(-DGchol1xx+DGxx-DGchol1yy+DGyy-DGchol1zz+DGzz)+L1/2.0*(divQx*divQx+divQy*divQy+divQz*divQz)+
                     L1*q0*(DGchol2xx+DGchol2yy+DGchol2zz) +2.0*q0*q0*L1*(Qxxl*Qxxl+2.0*Qxyl*Qxyl+
                     2.0*Qxzl*Qxzl+Qyyl*Qyyl+2.0*Qyzl*Qyzl+Qzzl*Qzzl);

				energy_Q_elastic += L1/2.0*(-DGchol1xx+DGxx-DGchol1yy+DGyy-DGchol1zz+DGzz)+L1/2.0*(divQx*divQx+divQy*divQy+divQz*divQz)+
                     L1*q0*(DGchol2xx+DGchol2yy+DGchol2zz) +2.0*q0*q0*L1*(Qxxl*Qxxl+2.0*Qxyl*Qxyl+
                     2.0*Qxzl*Qxzl+Qyyl*Qyyl+2.0*Qyzl*Qyzl+Qzzl*Qzzl);
				#endif


				/* electric energy */
				energy -= (epsa/(12.0*Pi))*(Ef[i][j][k][0]*Qxxl*Ef[i][j][k][0]+2.0*Ef[i][j][k][0]*Qxyl*Ef[i][j][k][1]+2.0*Ef[i][j][k][0]*Qxzl*Ef[i][j][k][2]
					+Ef[i][j][k][1]*Qyyl*Ef[i][j][k][1]+2.0*Ef[i][j][k][1]*Qyzl*Ef[i][j][k][2]+Ef[i][j][k][2]*Qzzl*Ef[i][j][k][2]);

				//ANCHORING ENERGY
				imod = (i-4) + taskid*(Lx-4);
				/* anchoring contribution to molecular field */
				if(imod > 1.2*thickness_zeta){
					energy += Wphi*(dphidx*Qxxl*dphidx+2.0*dphidx*Qxyl*dphidy+2.0*dphidx*Qxzl*dphidz+dphidy*Qyyl*dphidy+dphidz*Qzzl*dphidz+2.0*dphidy*Qyzl*dphidz);
					energy_anch += Wphi*(dphidx*Qxxl*dphidx+2.0*dphidx*Qxyl*dphidy+2.0*dphidx*Qxzl*dphidz+dphidy*Qyyl*dphidy+dphidz*Qzzl*dphidz+2.0*dphidy*Qyzl*dphidz);
				}
				if(imod < 1.2*thickness_zeta){
					energy += -Wz*(dzetadx*Qxxl*dzetadx+2.0*dzetadx*Qxyl*dzetady+2.0*dzetadx*Qxzl*dzetadz+dzetady*Qyyl*dzetady+dzetadz*Qzzl*dzetadz+2.0*dzetady*Qyzl*dzetadz);
					energy_anch += -Wz*(dzetadx*Qxxl*dzetadx+2.0*dzetadx*Qxyl*dzetady+2.0*dzetadx*Qxzl*dzetadz+dzetady*Qyyl*dzetady+dzetadz*Qzzl*dzetadz+2.0*dzetady*Qyzl*dzetadz);
				}
				
				/* boundary energy */
				#if BC
					if (k==0) {
						energy += (alpha_s/2.0)*(Qxxl-Qxxbot[i][j])*(Qxxl-Qxxbot[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qxyl-Qxybot[i][j])*(Qxyl-Qxybot[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qxzl-Qxzbot[i][j])*(Qxzl-Qxzbot[i][j]);
						energy += (alpha_s/2.0)*(Qyyl-Qyybot[i][j])*(Qyyl-Qyybot[i][j]);
						energy += (alpha_s/2.0)*(Qzzl+Qxxbot[i][j]+Qyybot[i][j])*(Qzzl+Qxxbot[i][j]+Qyybot[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qyzl-Qyzbot[i][j])*(Qyzl-Qyzbot[i][j]);

						energy += (alpha_t/2.0)*(phil-phibot[i][j])*(phil-phibot[i][j]);		//concentration
					}
					else if (k==Lz-1) {
						energy += (alpha_s/2.0)*(Qxxl-Qxxtop[i][j])*(Qxxl-Qxxtop[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qxyl-Qxytop[i][j])*(Qxyl-Qxytop[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qxzl-Qxztop[i][j])*(Qxzl-Qxztop[i][j]);
						energy += (alpha_s/2.0)*(Qyyl-Qyytop[i][j])*(Qyyl-Qyytop[i][j]);
						energy += (alpha_s/2.0)*(Qzzl+Qxxtop[i][j]+Qyytop[i][j])*(Qzzl+Qxxtop[i][j]+Qyytop[i][j]);
						energy += 2.0*(alpha_s/2.0)*(Qyzl-Qyztop[i][j])*(Qyzl-Qyztop[i][j]);

						energy += (alpha_t/2.0)*(phil-phitop[i][j])*(phil-phitop[i][j]);		//concentration
					}
				#endif
      }
      }
		}
	}

	MPI_Allreduce(&energy, &energy_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&energy_phi_bulk, &energy_phi_bulk_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&energy_Q_bulk, &energy_Q_bulk_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&energy_Q_elastic, &energy_Q_elastic_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&energy_anch, &energy_anch_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&energy_phi_el, &energy_phi_el_M, 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
}


/* calculate molecular field for Q tensor*/
void Q_function(void)
{
  int i, j, k, imod;
  int iup, jup, kup;
  int iup2, jup2, kup2;
  int idwn, jdwn, kdwn;
  int idwn2, jdwn2, kdwn2;

  double dQxxdx,dQxxdy,dQxxdz,dQxydx,dQxydy,dQxydz,dQyydx,dQyydy,dQyydz;
  double dQxzdx,dQxzdy,dQxzdz,dQyzdx,dQyzdy,dQyzdz;
  double dQyxdx,dQyxdy,dQyxdz;
  double dQzxdx,dQzxdy,dQzxdz,dQzydx,dQzydy,dQzydz;
  double dQzzdx,dQzzdy,dQzzdz;
  double trt,trd2Q;
  double d2Qxxdxdx,d2Qxxdydy,d2Qxxdxdy,d2Qxxdzdz,d2Qxxdxdz,d2Qxxdydz;
  double d2Qyydxdx,d2Qyydydy,d2Qyydxdy,d2Qyydzdz,d2Qyydxdz,d2Qyydydz;
  double d2Qxydxdx,d2Qxydydy,d2Qxydxdy,d2Qxydzdz,d2Qxydxdz,d2Qxydydz;
  double d2Qxzdxdx,d2Qxzdydy,d2Qxzdxdy,d2Qxzdzdz,d2Qxzdxdz,d2Qxzdydz;
  double d2Qyzdxdx,d2Qyzdydy,d2Qyzdxdy,d2Qyzdzdz,d2Qyzdxdz,d2Qyzdydz;
  double DGxx,DGyy,DGxy,DGyx,DGzz,DGxz,DGzx,DGyz,DGzy,TrG,divQx,divQy,divQz;
  double DGchol1xx,DGchol1xy,DGchol1xz,DGchol1yx,DGchol1yy,DGchol1yz;
  double DGchol1zx,DGchol1zy,DGchol1zz,DGchol2xx,DGchol2xy,DGchol2xz;
  double DGchol2yx,DGchol2yy,DGchol2yz,DGchol2zx,DGchol2zy,DGchol2zz;
  double Ef2;
  double freeEphi;

  double Qsqxx,Qsqxy,Qsqxz,Qsqyy,Qsqyz,Qsqzz,Qxxl,Qxyl,Qxzl,Qyyl,Qyzl,Qzzl;
  double Hxx,Hyy,Hxy,Hxz,Hyz,TrQ2,TrDQI;
  double mDQ4xx,mDQ4xy,mDQ4yy,mDQ4xz,mDQ4yz,mDQ4zz,nnxxl,nnyyl;

  double dphidx, dphidy, dphidz;
  double phil, gradphisq, freeE;

  double duxdx, duxdy, duxdz;
  double duydx, duydy, duydz;
  double duzdx, duzdy, duzdz;
  double divu;

  double vx, vy, vz;
  double vxdQxxdx, vydQxxdy, vzdQxxdz;
  double vxdQxydx, vydQxydy, vzdQxydz;
  double vxdQxzdx, vydQxzdy, vzdQxzdz;
  double vxdQyydx, vydQyydy, vzdQyydz;
  double vxdQyzdx, vydQyzdy, vzdQyzdz;
  
  double dzetadx,dzetady,dzetadz;
  double gradzetasq;
  
  
  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
				iup  = iupa[i];
				iup2 = iupa[iupa[i]];
				jup  = jupa[j];
				jup2 = jupa[jupa[j]];
				kup  = kupa[k];
				kup2 = kupa[kupa[k]];
				idwn  = idwna[i];
				idwn2 = idwna[idwna[i]];
				jdwn  = jdwna[j];
				jdwn2 = jdwna[jdwna[j]];
				kdwn  = kdwna[k];
				kdwn2 = kdwna[kdwna[k]];

				dQxxdx = dx_(Qxx,i,j,k);
				dQxydx = dx_(Qxy,i,j,k);
				dQxzdx = dx_(Qxz,i,j,k);
				dQyxdx = dQxydx;
				dQyydx = dx_(Qyy,i,j,k);
				dQyzdx = dx_(Qyz,i,j,k);
				dQzxdx = dQxzdx;
				dQzydx = dQyzdx;
				dQzzdx = -(dQxxdx+dQyydx);

				dQxxdy = dy_(Qxx,i,j,k);
				dQxydy = dy_(Qxy,i,j,k);
				dQxzdy = dy_(Qxz,i,j,k);
				dQyxdy = dQxydy;
				dQyydy = dy_(Qyy,i,j,k);
				dQyzdy = dy_(Qyz,i,j,k);
				dQzxdy = dQxzdy;
				dQzydy = dQyzdy;
				dQzzdy = -(dQxxdy+dQyydy);

				dQxxdz = dz_(Qxx,i,j,k);
				dQxydz = dz_(Qxy,i,j,k);
				dQxzdz = dz_(Qxz,i,j,k);
				dQyxdz = dQxydz;
				dQyydz = dz_(Qyy,i,j,k);
				dQyzdz = dz_(Qyz,i,j,k);
				dQzxdz = dQxzdz;
				dQzydz = dQyzdz;
				dQzzdz = -(dQxxdz+dQyydz);

				Qxxl = Qxx[i][j][k];
				Qxyl = Qxy[i][j][k];
				Qyyl = Qyy[i][j][k];
				Qxzl = Qxz[i][j][k];
				Qyzl = Qyz[i][j][k];
				Qzzl = -Qxxl-Qyyl;

				divQx=dQxxdx+dQxydy+dQxzdz;
				divQy=dQxydx+dQyydy+dQyzdz;
				divQz=dQxzdx+dQyzdy+dQzzdz;

				phil=phi[i][j][k];
				dphidx=dx_(phi,i,j,k);
				dphidy=dy_(phi,i,j,k);
				dphidz=dz_(phi,i,j,k);
				gradphisq=dphidx*dphidx+dphidy*dphidy+dphidz*dphidz;
				
				if (phil > 0.5) gammac=gamma+etas;
				else gammac=gamma;

				Qsqxx = Qxxl + Qyyl;
				Qsqzz = Qsqxx*Qsqxx + Qxzl*Qxzl + Qyzl*Qyzl;
				Qsqxy = Qxyl*Qsqxx + Qxzl*Qyzl;
				Qsqxz = Qxxl*Qxzl - Qxzl*Qsqxx + Qxyl*Qyzl;
				Qsqyz = Qxyl*Qxzl - Qyzl*Qsqxx + Qyyl*Qyzl;
				Qsqxx = Qxxl*Qxxl + Qxyl*Qxyl + Qxzl*Qxzl;
				Qsqyy = Qyyl*Qyyl + Qxyl*Qxyl + Qyzl*Qyzl;
				TrQ2 = Qsqxx + Qsqyy + Qsqzz;

				DGxx = (dQxxdx*dQxxdx + 2.0*dQxydx*dQxydx + dQyydx*dQyydx+
					2.0*dQxzdx*dQxzdx + 2.0*dQyzdx*dQyzdx +
					(dQxxdx+dQyydx)*(dQxxdx+dQyydx));
				DGyy = (dQxxdy*dQxxdy + 2.0*dQxydy*dQxydy + dQyydy*dQyydy+
					2.0*dQxzdy*dQxzdy + 2.0*dQyzdy*dQyzdy +
					(dQxxdy+dQyydy)*(dQxxdy+dQyydy));
				DGzz = (dQxxdz*dQxxdz + 2.0*dQxydz*dQxydz + dQyydz*dQyydz+
					2.0*dQxzdz*dQxzdz + 2.0*dQyzdz*dQyzdz +
					(dQxxdz+dQyydz)*(dQxxdz+dQyydz));
				DGxy = (dQxxdx*dQxxdy + 2.0*dQxydx*dQxydy + dQyydx*dQyydy+
					2.0*dQxzdx*dQxzdy + 2.0*dQyzdx*dQyzdy +
					(dQxxdx+dQyydx)*(dQxxdy+dQyydy));
				DGxz = (dQxxdx*dQxxdz + 2.0*dQxydx*dQxydz + dQyydx*dQyydz+
					2.0*dQxzdx*dQxzdz + 2.0*dQyzdx*dQyzdz +
					(dQxxdx+dQyydx)*(dQxxdz+dQyydz));
				DGyz = (dQxxdy*dQxxdz + 2.0*dQxydy*dQxydz + dQyydy*dQyydz+
					2.0*dQxzdy*dQxzdz + 2.0*dQyzdy*dQyzdz +
					(dQxxdy+dQyydy)*(dQxxdz+dQyydz));

        DGchol1xx=1.0/2.0*
        (2.0*dQxxdx*dQxxdx+2.0*(dQxydx*dQxydx+dQxxdy*dQxydx)+
         2.0*(dQxzdx*dQxzdx+dQxxdz*dQxzdx)+2.0*(dQxydy*dQyydx)+
         2.0*(dQxzdy*dQyzdx+dQxydz*dQyzdx)+2.0*(-dQxzdz*dQxxdx
         -dQxzdz*dQyydx));
        DGchol1xy=1.0/2.0*
        (2.0*(dQxxdx*dQxxdy)+2.0*(dQxydx*dQxydy+dQxxdy*dQxydy)
        +2.0*(dQxzdx*dQxzdy+dQxxdz*dQxzdy)+2.0*(dQxydy*dQyydy)
        +2.0*(dQxzdy*dQyzdy+dQxydz*dQyzdy)+2.0*(-dQxzdz*dQxxdy
         -dQxzdz*dQyydy));
        DGchol1xz=1.0/2.0*
        (2.0*(dQxxdx*dQxxdz)+2.0*(dQxydx*dQxydz+dQxxdy*dQxydz)
        +2.0*(dQxzdx*dQxzdz+dQxxdz*dQxzdz)+2.0*(dQxydy*dQyydz)
        +2.0*(dQxzdy+dQxydz)*dQyzdz+2.0*(-dQxxdz-dQyydz)*dQxzdz);
        DGchol1yx=1.0/2.0*
        (2.0*(dQxydx*dQxxdx)+2.0*(dQyydx+dQxydy)*dQxydx
        +2.0*(dQyzdx+dQxydz)*dQxzdx+2.0*(dQyydy*dQyydx)
        +2.0*(dQyzdy+dQyydz)*dQyzdx+2.0*(-dQxxdx-dQyydx)*dQyzdz);
        DGchol1yy=1.0/2.0*
        (2.0*(dQxydx*dQxxdy)+2.0*(dQyydx+dQxydy)*dQxydy
        +2.0*(dQyzdx+dQxydz)*dQxzdy+2.0*dQyydy*dQyydy
        +2.0*(dQyzdy+dQyydz)*dQyzdy+2.0*dQyzdz*(-dQxxdy-dQyydy));
        DGchol1yz=1.0/2.0*
        (2.0*dQxydx*dQxxdz+2.0*(dQxydy+dQyydx)*dQxydz
        +2.0*(dQyzdx+dQxydz)*dQxzdz+2.0*dQyydy*dQyydz
        +2.0*(dQyzdy+dQyydz)*dQyzdz+2.0*dQyzdz*(-dQxxdz-dQyydz));
        DGchol1zx=1.0/2.0*
        (2.0*dQxzdx*dQxxdx+2.0*(dQyzdx+dQxzdy)*dQxydx
        +2.0*(-dQxxdx-dQyydx+dQxzdz)*dQxzdx+2.0*dQyzdy*dQyydx
        +2.0*(-dQxxdy-dQyydy+dQyzdz)*dQyzdx+2.0*(-dQxxdz-dQyydz)*
        (-dQxxdx-dQyydx));
        DGchol1zy=1.0/2.0*
        (2.0*dQxzdx*dQxxdy+2.0*(dQyzdx+dQxzdy)*dQxydy
        +2.0*(-dQxxdx-dQyydx+dQxzdz)*dQxzdy+2.0*(dQyzdy*dQyydy)
        +2.0*(-dQxxdy-dQyydy+dQyzdz)*dQyzdy+2.0*(-dQxxdz-dQyydz)*
        (-dQxxdy-dQyydy));
        DGchol1zz=1.0/2.0*
        (2.0*dQxzdx*dQxxdz+2.0*(dQyzdx+dQxzdy)*dQxydz
        +2.0*(-dQxxdx-dQyydx+dQxzdz)*dQxzdz+2.0*(dQyzdy*dQyydz)
        +2.0*(-dQxxdy-dQyydy+dQyzdz)*dQyzdz+2.0*(-dQxxdz-dQyydz)*
        (-dQxxdz-dQyydz));
        DGchol2xx= (2.0*Qxz[i][j][k]*dQxydx+(2.0*Qyz[i][j][k]*dQyydx)
        +2.0*(-Qxx[i][j][k]-2.0*Qyy[i][j][k])*dQyzdx
        +2.0*(-Qxy[i][j][k])*dQxzdx+2.0*(-Qyz[i][j][k])*
        (-dQxxdx-dQyydx)) ;
        DGchol2xy= (2.0*Qxz[i][j][k]*dQxydy+(2.0*Qyz[i][j][k]*dQyydy)
        +2.0*(-Qxx[i][j][k]-2.0*Qyy[i][j][k])*dQyzdy
        +2.0*(-Qxy[i][j][k])*dQxzdy+2.0*(-Qyz[i][j][k])*(-dQxxdy-dQyydy));
        DGchol2xz= (2.0*Qxz[i][j][k]*dQxydz+(2.0*Qyz[i][j][k]*dQyydz)
        +2.0*(-Qxx[i][j][k]-2.0*Qyy[i][j][k])*dQyzdz
        +2.0*(-Qxy[i][j][k])*dQxzdz+2.0*(-Qyz[i][j][k])*(-dQxxdz-dQyydz));
        DGchol2yx= (2.0*(-Qxz[i][j][k])*dQxxdx+2.0*(-Qyz[i][j][k])*dQxydx
        +2.0*(2.0*Qxx[i][j][k]+Qyy[i][j][k])*dQxzdx+2.0*(Qxy[i][j][k])*dQyzdx
        +2.0*Qxz[i][j][k]*(-dQxxdx-dQyydx));
        DGchol2yy= (2.0*(-Qxz[i][j][k])*dQxxdy+2.0*(-Qyz[i][j][k])*dQxydy
        +2.0*(2.0*Qxx[i][j][k]+Qyy[i][j][k])*dQxzdy+2.0*(Qxy[i][j][k])*dQyzdy
        +2.0*Qxz[i][j][k]*(-dQxxdy-dQyydy));
        DGchol2yz= (2.0*(-Qxz[i][j][k])*dQxxdz+2.0*(-Qyz[i][j][k])*dQxydz+
           2.0*(2.0*Qxx[i][j][k]+Qyy[i][j][k])*dQxzdz+2.0*(Qxy[i][j][k])
           *dQyzdz+
           2.0*Qxz[i][j][k]*(-dQxxdz-dQyydz));
        DGchol2zx= (2.0*(Qxy[i][j][k])*dQxxdx+2.0*(Qyy[i][j][k]
           -Qxx[i][j][k])*dQxydx+
           2.0*(Qyz[i][j][k])*dQxzdx-2.0*(Qxy[i][j][k])*dQyydx
           +2.0*(-Qxz[i][j][k])*dQyzdx);
        DGchol2zy= (2.0*(Qxy[i][j][k])*dQxxdy+2.0*(Qyy[i][j][k]
           -Qxx[i][j][k])*dQxydy+
           2.0*(Qyz[i][j][k])*dQxzdy-2.0*Qxy[i][j][k]
           *dQyydy+2.0*(-Qxz[i][j][k])*dQyzdy);
        DGchol2zz= (2.0*(Qxy[i][j][k])*dQxxdz+2.0*(Qyy[i][j][k]
           -Qxx[i][j][k])*dQxydz+
           2.0*(Qyz[i][j][k])*dQxzdz
           -2.0*Qxy[i][j][k]*dQyydz+2.0*(-Qxz[i][j][k])*dQyzdz);

				/* second derivative contribution to molecular field Hab, elastic term */
				DEHxx[i][j][k] = L1*laplacian_(Qxx,i,j,k);
				DEHxy[i][j][k] = L1*laplacian_(Qxy,i,j,k);
				DEHxz[i][j][k] = L1*laplacian_(Qxz,i,j,k);
				DEHyy[i][j][k] = L1*laplacian_(Qyy,i,j,k);
				DEHyz[i][j][k] = L1*laplacian_(Qyz,i,j,k);

				/*cholesteric contribution*/
				#if CHOL
				DEHxx[i][j][k] += 4*q0*L1*(dQxydz-dQxzdy) -1.0/3.0*(4*q0*L1*(dQxydz-dQxzdy)+4*q0*L1*(dQyzdx-dQxydz)+4*q0*L1*(dQxzdy-dQyzdx))-aa*L1*q0*q0*Qxxl;
				DEHxy[i][j][k] += (4*q0*L1*(dQyydz-dQyzdy)+4*q0*L1*(dQxzdx-dQxxdz))/2.0-aa*L1*q0*q0*Qxyl;
				DEHxz[i][j][k] += (4*q0*L1*(dQyzdz+dQxxdy+dQyydy)+4*q0*L1*(dQxxdy-dQxydx))/2.0-aa*L1*q0*q0*Qxzl;
				DEHyy[i][j][k] += 4*q0*L1*(dQyzdx-dQxydz)-1.0/3.0*(4*q0*L1*(dQxydz-dQxzdy)+4*q0*L1*(dQyzdx-dQxydz)+4*q0*L1*(dQxzdy-dQyzdx))-aa*L1*q0*q0*Qyyl;
				DEHyz[i][j][k] += (4*q0*L1*(dQzzdx-dQxzdz)+4*q0*L1*(dQxydy-dQyydx))/2.0-aa*L1*q0*q0*Qyzl;
				#endif

				/* bulk contribution to molecular field Hab */
				DEHxx[i][j][k] += Abulk*(-(1.0-gammac/3.0)*Qxxl + gammac*(Qsqxx-TrQ2/3.0)-gammac*Qxxl*TrQ2);
				DEHxy[i][j][k] += Abulk*(-(1.0-gammac/3.0)*Qxyl + gammac*Qsqxy-gammac*Qxyl*TrQ2);
				DEHyy[i][j][k] += Abulk*(-(1.0-gammac/3.0)*Qyyl + gammac*(Qsqyy-TrQ2/3.0)-gammac*Qyyl*TrQ2);
				DEHxz[i][j][k] += Abulk*(-(1.0-gammac/3.0)*Qxzl + gammac*Qsqxz-gammac*Qxzl*TrQ2);
				DEHyz[i][j][k] += Abulk*(-(1.0-gammac/3.0)*Qyzl + gammac*Qsqyz-gammac*Qyzl*TrQ2);

				imod = (i-4) + taskid*(Lx-4);
				/* anchoring contribution to molecular field */
				// if(imod > 1.2*thickness_zeta){
				// 		DEHxx[i][j][k] -= Wphi*(dphidx*dphidx-gradphisq/3.0);
				// 		DEHxy[i][j][k] -= Wphi*(dphidx*dphidy);
				// 		DEHxz[i][j][k] -= Wphi*(dphidx*dphidz);
				// 		DEHyy[i][j][k] -= Wphi*(dphidy*dphidy-gradphisq/3.0);
				// 		DEHyz[i][j][k] -= Wphi*(dphidy*dphidz);
				// }
				
				/* anchoring contribution zeta to molecular field */
				dzetadx=dx_(zeta,i,j,k);
				dzetady=dy_(zeta,i,j,k);
				dzetadz=dz_(zeta,i,j,k);
				gradzetasq=dzetadx*dzetadx+dzetady*dzetady+dzetadz*dzetadz;
				
				//if(imod <1.2*thickness_zeta ){
						DEHxx[i][j][k] -= Wz*(dzetadx*dzetadx-gradzetasq/3.0);
						DEHxy[i][j][k] -= Wz*(dzetadx*dzetady);
						DEHxz[i][j][k] -= Wz*(dzetadx*dzetadz);
						DEHyy[i][j][k] -= Wz*(dzetady*dzetady-gradzetasq/3.0);
						DEHyz[i][j][k] -= Wz*(dzetady*dzetadz);
				//}

				if(phil>0.5){
					double ggsq = dzanch[k]*dzanch[k];
          if (k<Lz_M/2){
            DEHxx[i][j][k] -= WanchZ_bottom[i][j]*(-ggsq/3.0);
            DEHxy[i][j][k] -= 0.0;
            DEHxz[i][j][k] -= 0.0;
            DEHyy[i][j][k] -= WanchZ_bottom[i][j]*(-ggsq/3.0);
            DEHyz[i][j][k] -= 0.0;
          }
					else{
            DEHxx[i][j][k] -= WanchZ_top[i][j]*(-ggsq/3.0);
            DEHxy[i][j][k] -= 0.0;
            DEHxz[i][j][k] -= 0.0;
            DEHyy[i][j][k] -= WanchZ_top[i][j]*(-ggsq/3.0);
            DEHyz[i][j][k] -= 0.0;
          }
				}
				

				/* electric term */
				Ef2 = Ef[i][j][k][0]*Ef[i][j][k][0]+Ef[i][j][k][1]*Ef[i][j][k][1]+Ef[i][j][k][2]*Ef[i][j][k][2];
				DEHxx[i][j][k] += (epsa/(12.0*Pi))*(Ef[i][j][k][0]*Ef[i][j][k][0]-Ef2/3.0);
				DEHxy[i][j][k] += (epsa/(12.0*Pi))*(Ef[i][j][k][0]*Ef[i][j][k][1]);
				DEHxz[i][j][k] += (epsa/(12.0*Pi))*(Ef[i][j][k][0]*Ef[i][j][k][2]);
				DEHyy[i][j][k] += (epsa/(12.0*Pi))*(Ef[i][j][k][1]*Ef[i][j][k][1]-Ef2/3.0);
				DEHyz[i][j][k] += (epsa/(12.0*Pi))*(Ef[i][j][k][1]*Ef[i][j][k][2]);

				// /*surface term */
				// #if BC
				// 	if (k==0 && phi[i][j][k]>1.0) {
				// 		DEHxx[i][j][k] = -alpha_s*(Qxxl-Qxxbot[i][j]);
				// 		DEHxy[i][j][k] = -alpha_s*(Qxyl-Qxybot[i][j]);
				// 		DEHxz[i][j][k] = -alpha_s*(Qxzl-Qxzbot[i][j]);
				// 		DEHyy[i][j][k] = -alpha_s*(Qyyl-Qyybot[i][j]);
				// 		DEHyz[i][j][k] = -alpha_s*(Qyzl-Qyzbot[i][j]);
				// 	}
				// 	if (k==Lz-1 && phi[i][j][k]>1.0) {
				// 		DEHxx[i][j][k] = -alpha_s*(Qxxl-Qxxtop[i][j]);
				// 		DEHxy[i][j][k] = -alpha_s*(Qxyl-Qxytop[i][j]);
				// 		DEHxz[i][j][k] = -alpha_s*(Qxzl-Qxztop[i][j]);
				// 		DEHyy[i][j][k] = -alpha_s*(Qyyl-Qyytop[i][j]);
				// 		DEHyz[i][j][k] = -alpha_s*(Qyzl-Qyztop[i][j]);
				// 	}
				// #endif


				Hxx = DEHxx[i][j][k];
				Hxy = DEHxy[i][j][k];
				Hxz = DEHxz[i][j][k];
				Hyy = DEHyy[i][j][k];
				Hyz = DEHyz[i][j][k];

				DEH2xx[i][j][k] = DEHxx[i][j][k];
				DEH2xy[i][j][k] = DEHxy[i][j][k];
				DEH2xz[i][j][k] = DEHxz[i][j][k];
				DEH2yy[i][j][k] = DEHyy[i][j][k];
				DEH2yz[i][j][k] = DEHyz[i][j][k];

				/* DG2 = tensore degli sforzi Pi di Sulaiman (13) */
       DG2xx[i][j][k]= (L1/2.0*DGxx-L1/2.0*DGchol1xx+			// \partial F \partial dQ
          L1*(dQxxdx*divQx+dQxydx*divQy+dQxzdx*divQz)			//ultimo termine della (13) di Sulaiman
          +L1/2.0*DGchol1yy+L1/2.0*DGchol1zz
          -L1/2.0*DGyy-L1/2.0*DGzz
          -L1*q0*DGchol2yy-L1*q0*DGchol2zz
          -L1/2.0*(divQx*divQx+divQy*divQy+divQz*divQz));
				DG2xy[i][j][k] = (L1*DGxy-L1*DGchol1yx+L1*q0*DGchol2yx+
						L1*(dQxydx*divQx+dQyydx*divQy+dQyzdx*divQz));
				DG2xz[i][j][k] = (L1*DGxz-L1*DGchol1zx+L1*q0*DGchol2zx+
						L1*(dQxzdx*divQx+dQyzdx*divQy-(dQxxdx+dQyydx)*divQz));

				DG2yx[i][j][k]= (L1*DGxy-L1*DGchol1xy+L1*q0*DGchol2xy+
		          L1*(dQxxdy*divQx+dQxydy*divQy+dQxzdy*divQz));
        DG2yy[i][j][k]= (L1/2.0*DGyy-L1/2.0*DGchol1yy+
          L1*(dQxydy*divQx+dQyydy*divQy+dQyzdy*divQz)
          +L1/2.0*DGchol1xx+L1/2.0*DGchol1zz
          -L1/2.0*DGxx-L1/2.0*DGzz
          -L1*q0*DGchol2xx-L1*q0*DGchol2zz
          -L1/2.0*(divQx*divQx+divQy*divQy+divQz*divQz));
				DG2yz[i][j][k] = (L1*DGyz-L1*DGchol1zy+L1*q0*DGchol2zy+
						L1*(dQxzdy*divQx+dQyzdy*divQy-(dQxxdy+dQyydy)*divQz));

				DG2zx[i][j][k]= (L1*DGxz-L1*DGchol1xz+L1*q0*DGchol2xz+
          L1*(dQxxdz*divQx+dQxydz*divQy+dQxzdz*divQz));
        DG2zy[i][j][k]= (L1*DGyz-L1*DGchol1yz+L1*q0*DGchol2yz+
          L1*(dQxydz*divQx+dQyydz*divQy+dQyzdz*divQz));
        DG2zz[i][j][k]= (L1/2.0*DGzz-L1/2.0*DGchol1zz+
          L1*(dQxzdz*divQx+dQyzdz*divQy-(dQxxdz+dQyydz)*divQz)
          +L1/2.0*DGchol1xx+L1/2.0*DGchol1yy
          -L1/2.0*DGxx-L1/2.0*DGyy
          -L1*q0*DGchol2xx-L1*q0*DGchol2yy
          -L1/2.0*(divQx*divQx+divQy*divQy+divQz*divQz));
          
        //   		freeEphi = 0.25*Aphi*phil*phil*(phil-2.0)*(phil-2.0) + (K/2.0)*gradphisq
        //   		+ Wphi*(dphidx*(Qxxl*dphidx+Qxyl*dphidy+Qxzl*dphidz)
        //   		+ dphidy*(Qxyl*dphidx+Qyyl*dphidy+Qyzl*dphidz)
        //   		+ dphidz*(Qxzl*dphidx+Qyzl*dphidy+Qzzl*dphidz));

				// DG2xx[i][j][k] -= phil*mu[i][j][k]-freeEphi;		//primo termine della (13) di Sulaiman
				// DG2yy[i][j][k] -= phil*mu[i][j][k]-freeEphi;
				// DG2zz[i][j][k] -= phil*mu[i][j][k]-freeEphi;

				// DG2xx[i][j][k] -= K*dphidx*dphidx;
				// DG2xy[i][j][k] -= K*dphidx*dphidy;
				// DG2yx[i][j][k] -= K*dphidx*dphidy;
				// DG2xz[i][j][k] -= K*dphidx*dphidz;
				// DG2zx[i][j][k] -= K*dphidx*dphidz;
				// DG2yy[i][j][k] -= K*dphidy*dphidy;
				// DG2yz[i][j][k] -= K*dphidy*dphidz;
				// DG2zy[i][j][k] -= K*dphidy*dphidz;
				// DG2zz[i][j][k] -= K*dphidz*dphidz;

				// DG2xx[i][j][k] -= 2.0*Wphi*dphidx*(Qxxl*dphidx+Qxyl*dphidy+Qxzl*dphidz);
				// DG2xy[i][j][k] -= 2.0*Wphi*dphidx*(Qxyl*dphidx+Qyyl*dphidy+Qyzl*dphidz);
				// DG2yx[i][j][k] -= 2.0*Wphi*dphidy*(Qxxl*dphidx+Qxyl*dphidy+Qxzl*dphidz);
				// DG2xz[i][j][k] -= 2.0*Wphi*dphidx*(Qxzl*dphidx+Qyzl*dphidy+Qzzl*dphidz);
				// DG2zx[i][j][k] -= 2.0*Wphi*dphidz*(Qxxl*dphidx+Qxyl*dphidy+Qxzl*dphidz);
				// DG2yy[i][j][k] -= 2.0*Wphi*dphidy*(Qxyl*dphidx+Qyyl*dphidy+Qyzl*dphidz);
				// DG2yz[i][j][k] -= 2.0*Wphi*dphidy*(Qxzl*dphidx+Qyzl*dphidy+Qzzl*dphidz);
				// DG2zy[i][j][k] -= 2.0*Wphi*dphidz*(Qxyl*dphidx+Qyyl*dphidy+Qyzl*dphidz);
				// DG2zz[i][j][k] -= 2.0*Wphi*dphidz*(Qxzl*dphidx+Qyzl*dphidy+Qzzl*dphidz);

				/* antisymmetric part of the stress tensor -- bodyforce */
				tauxy[i][j][k]= phivr*(Qxxl*Hxy + Qxyl*Hyy + Qxzl*Hyz - Hxx*Qxyl - Hxy*Qyyl - Hxz*Qyzl);
				tauxz[i][j][k]= phivr*(Qxxl*Hxz + Qxyl*Hyz + Qxzl*(-Hxx-Hyy) - Hxx*Qxzl - Hxy*Qyzl - Hxz*Qzzl);
				tauyz[i][j][k]= phivr*(Qxyl*Hxz + Qyyl*Hyz + Qyzl*(-Hxx-Hyy) - Hxy*Qxzl - Hyy*Qyzl - Hyz*Qzzl);

				//add rotational-advection and flow alignment
				duxdx = dx_(ux,i,j,k);
				duxdy = dy_(ux,i,j,k);
				duxdz = dz_(ux,i,j,k);

				duydx = dx_(uy,i,j,k);
				duydy = dy_(uy,i,j,k);
				duydz = dz_(uy,i,j,k);

				duzdx = dx_(uz,i,j,k);
				duzdy = dy_(uz,i,j,k);
				duzdz = dz_(uz,i,j,k);

				nnxxl = Qxxl + 1.0/3.0;
				nnyyl = Qyyl + 1.0/3.0;

				/* -(Q+1/3) Tr(D.(Q+1/3)) term*/
				TrDQI = -(duxdx+duydy+duzdz)/3.0
				        -(Qxxl*duxdx+Qyyl*duydy-(Qxxl+Qyyl)*duzdz+Qxyl*(duxdy+duydx)+Qxzl*(duxdz+duzdx)+Qyzl*(duydz+duzdy));
				mDQ4xy = Qxyl*TrDQI;
				mDQ4yy = nnyyl*TrDQI;
				mDQ4xz = Qxzl*TrDQI;
				mDQ4yz = Qyzl*TrDQI;
				mDQ4zz = (-Qxxl-Qyyl+1.0/3.0)*TrDQI;
				mDQ4xx = nnxxl*TrDQI;

				Hxx=G*Hxx+duxdy*Qxyl*(1.0+xi)+duxdx*2.0*nnxxl*xi+
					duydx*Qxyl*(xi-1.0)+duxdz*Qxzl*(1.0+xi)+duzdx*Qxzl*(xi-1.0)+
					2.0*xi*mDQ4xx;
				Hxy=G*Hxy+0.5*(nnxxl*(xi-1.0)+nnyyl*(1.0+xi))*duxdy+
					Qxyl*xi*(duydy+duxdx)+0.5*(nnxxl*(1.0+xi)+nnyyl*(xi-1.0))*duydx+
					0.5*duxdz*Qyzl*(1.0+xi)+0.5*duzdx*Qyzl*(xi-1.0)+
					0.5*duydz*Qxzl*(1.0+xi)+0.5*duzdy*Qxzl*(xi-1.0)+2.0*xi*mDQ4xy;
				Hxz=G*Hxz+(-Qxxl-0.5*Qyyl*(1.0+xi)+xi/3.0)*duxdz+
					Qxzl*xi*(duxdx+duzdz)+duzdx*(Qxxl+0.5*Qyyl*(1.0-xi)+xi/3.0)+
					0.5*Qyzl*((1.0+xi)*duxdy+(xi-1.0)*duydx)+
					0.5*Qxyl*((xi-1.0)*duydz+(1.0+xi)*duzdy)+2.0*xi*mDQ4xz;
				Hyy=G*Hyy+duxdy*Qxyl*(xi-1.0)+duydy*2.0*nnyyl*xi+
					duydx*Qxyl*(xi+1.0)+duydz*Qyzl*(1.0+xi)+duzdy*Qyzl*(xi-1.0)+
					2.0*xi*mDQ4yy;
				Hyz=G*Hyz+(-Qyyl-0.5*Qxxl*(1.0+xi)+xi/3.0)*duydz+
					Qyzl*xi*(duydy+duzdz)+duzdy*(Qyyl+0.5*Qxxl*(1.0-xi)+xi/3.0)+
					0.5*Qxzl*((1.0+xi)*duydx+(xi-1.0)*duxdy)+
					0.5*Qxyl*((xi-1.0)*duxdz+(1.0+xi)*duzdx)+2.0*xi*mDQ4yz;


				// ADD ADVECTION NOW
				vx = ux[i][j][k];
				vy = uy[i][j][k];
				vz = uz[i][j][k];

				/* upwind scheme */
				vxdQxxdx = max(vx,0.0)*(2.0*Qxx[iup][j][k]  + 3.0*Qxx[i][j][k]   - 6.0*Qxx[idwn][j][k] +     Qxx[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -Qxx[iup2][j][k] + 6.0*Qxx[iup][j][k] - 3.0*Qxx[i][j][k]    - 2.0*Qxx[idwn][j][k]) /6.0;
				vydQxxdy = max(vy,0.0)*(2.0*Qxx[i][jup][k]  + 3.0*Qxx[i][j][k]   - 6.0*Qxx[i][jdwn][k] +     Qxx[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -Qxx[i][jup2][k] + 6.0*Qxx[i][jup][k] - 3.0*Qxx[i][j][k]    - 2.0*Qxx[i][jdwn][k]) /6.0;

				vxdQxydx = max(vx,0.0)*(2.0*Qxy[iup][j][k]  + 3.0*Qxy[i][j][k]   - 6.0*Qxy[idwn][j][k] +     Qxy[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -Qxy[iup2][j][k] + 6.0*Qxy[iup][j][k] - 3.0*Qxy[i][j][k]    - 2.0*Qxy[idwn][j][k]) /6.0;
				vydQxydy = max(vy,0.0)*(2.0*Qxy[i][jup][k]  + 3.0*Qxy[i][j][k]   - 6.0*Qxy[i][jdwn][k] +     Qxy[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -Qxy[i][jup2][k] + 6.0*Qxy[i][jup][k] - 3.0*Qxy[i][j][k]    - 2.0*Qxy[i][jdwn][k]) /6.0;

				vxdQxzdx = max(vx,0.0)*(2.0*Qxz[iup][j][k]  + 3.0*Qxz[i][j][k]   - 6.0*Qxz[idwn][j][k] +     Qxz[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -Qxz[iup2][j][k] + 6.0*Qxz[iup][j][k] - 3.0*Qxz[i][j][k]    - 2.0*Qxz[idwn][j][k]) /6.0;
				vydQxzdy = max(vy,0.0)*(2.0*Qxz[i][jup][k]  + 3.0*Qxz[i][j][k]   - 6.0*Qxz[i][jdwn][k] +     Qxz[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -Qxz[i][jup2][k] + 6.0*Qxz[i][jup][k] - 3.0*Qxz[i][j][k]    - 2.0*Qxz[i][jdwn][k]) /6.0;

				vxdQyydx = max(vx,0.0)*(2.0*Qyy[iup][j][k]  + 3.0*Qyy[i][j][k]   - 6.0*Qyy[idwn][j][k] +     Qyy[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -Qyy[iup2][j][k] + 6.0*Qyy[iup][j][k] - 3.0*Qyy[i][j][k]    - 2.0*Qyy[idwn][j][k]) /6.0;
				vydQyydy = max(vy,0.0)*(2.0*Qyy[i][jup][k]  + 3.0*Qyy[i][j][k]   - 6.0*Qyy[i][jdwn][k] +     Qyy[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -Qyy[i][jup2][k] + 6.0*Qyy[i][jup][k] - 3.0*Qyy[i][j][k]    - 2.0*Qyy[i][jdwn][k]) /6.0;

				vxdQyzdx = max(vx,0.0)*(2.0*Qyz[iup][j][k]  + 3.0*Qyz[i][j][k]   - 6.0*Qyz[idwn][j][k] +     Qyz[idwn2][j][k])/6.0 +
					   min(vx,0.0)*(   -Qyz[iup2][j][k] + 6.0*Qyz[iup][j][k] - 3.0*Qyz[i][j][k]    - 2.0*Qyz[idwn][j][k]) /6.0;
				vydQyzdy = max(vy,0.0)*(2.0*Qyz[i][jup][k]  + 3.0*Qyz[i][j][k]   - 6.0*Qyz[i][jdwn][k] +     Qyz[i][jdwn2][k])/6.0 +
					   min(vy,0.0)*(   -Qyz[i][jup2][k] + 6.0*Qyz[i][jup][k] - 3.0*Qyz[i][j][k]    - 2.0*Qyz[i][jdwn][k]) /6.0;

				vzdQxxdz = max(vz,0.0)*(2.0*Qxx[i][j][kup]  + 3.0*Qxx[i][j][k]   - 6.0*Qxx[i][j][kdwn] +     Qxx[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -Qxx[i][j][kup2] + 6.0*Qxx[i][j][kup] - 3.0*Qxx[i][j][k]    - 2.0*Qxx[i][j][kdwn]) /6.0;

				vzdQxydz = max(vz,0.0)*(2.0*Qxy[i][j][kup]  + 3.0*Qxy[i][j][k]   - 6.0*Qxy[i][j][kdwn] +     Qxy[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -Qxy[i][j][kup2] + 6.0*Qxy[i][j][kup] - 3.0*Qxy[i][j][k]    - 2.0*Qxy[i][j][kdwn]) /6.0;

				vzdQxzdz = max(vz,0.0)*(2.0*Qxz[i][j][kup]  + 3.0*Qxz[i][j][k]   - 6.0*Qxz[i][j][kdwn] +     Qxz[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -Qxz[i][j][kup2] + 6.0*Qxz[i][j][kup] - 3.0*Qxz[i][j][k]    - 2.0*Qxz[i][j][kdwn]) /6.0;

				vzdQyydz = max(vz,0.0)*(2.0*Qyy[i][j][kup]  + 3.0*Qyy[i][j][k]   - 6.0*Qyy[i][j][kdwn] +     Qyy[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -Qyy[i][j][kup2] + 6.0*Qyy[i][j][kup] - 3.0*Qyy[i][j][k]    - 2.0*Qyy[i][j][kdwn]) /6.0;

				vzdQyzdz = max(vz,0.0)*(2.0*Qyz[i][j][kup]  + 3.0*Qyz[i][j][k]   - 6.0*Qyz[i][j][kdwn] +     Qyz[i][j][kdwn2])/6.0 +
					   min(vz,0.0)*(   -Qyz[i][j][kup2] + 6.0*Qyz[i][j][kup] - 3.0*Qyz[i][j][k]    - 2.0*Qyz[i][j][kdwn]) /6.0;

				Hxx-=vxdQxxdx+vydQxxdy+vzdQxxdz;
				Hxy-=vxdQxydx+vydQxydy+vzdQxydz;
				Hxz-=vxdQxzdx+vydQxzdy+vzdQxzdz;
				Hyy-=vxdQyydx+vydQyydy+vzdQyydz;
				Hyz-=vxdQyzdx+vydQyzdy+vzdQyzdz;

				DEHxx[i][j][k]=Hxx;
				DEHxy[i][j][k]=Hxy;
				DEHxz[i][j][k]=Hxz;
				DEHyy[i][j][k]=Hyy;
				DEHyz[i][j][k]=Hyz;
      }
    }
  }
	MPI_Barrier(MPI_COMM_WORLD);
	passing_field(DG2xx);
	passing_field(DG2xy);
	passing_field(DG2xz);
	passing_field(DG2yx);
	passing_field(DG2yy);
	passing_field(DG2yz);
	passing_field(DG2zx);
	passing_field(DG2zy);
	passing_field(DG2zz);

	passing_field(tauxy);
	passing_field(tauxz);
	passing_field(tauyz);
}




/* predictor-corrector of time evolution of Q tensor */
void updateQ0(double Qxxpr[Lx][Ly][Lz],  double Qxypr[Lx][Ly][Lz],  double Qxzpr[Lx][Ly][Lz], double Qyypr[Lx][Ly][Lz],  double Qyzpr[Lx][Ly][Lz],
	      double Qxxold[Lx][Ly][Lz], double Qxyold[Lx][Ly][Lz], double Qxzold[Lx][Ly][Lz], double Qyyold[Lx][Ly][Lz], double Qyzold[Lx][Ly][Lz])
{
	int i, j, k;
	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				Qxxpr[i][j][k] = Qxxold[i][j][k] + dt*DEHxx[i][j][k];
				Qxypr[i][j][k] = Qxyold[i][j][k] + dt*DEHxy[i][j][k];
				Qxzpr[i][j][k] = Qxzold[i][j][k] + dt*DEHxz[i][j][k];
				Qyypr[i][j][k] = Qyyold[i][j][k] + dt*DEHyy[i][j][k];
				Qyzpr[i][j][k] = Qyzold[i][j][k] + dt*DEHyz[i][j][k];

				DEHxxold[i][j][k]=DEHxx[i][j][k];
				DEHxyold[i][j][k]=DEHxy[i][j][k];
				DEHxzold[i][j][k]=DEHxz[i][j][k];
				DEHyyold[i][j][k]=DEHyy[i][j][k];
				DEHyzold[i][j][k]=DEHyz[i][j][k];
			}
		}
	}

#if BC
	if (k==0 || k==Lz-1){	
		Qxxpr[i][j][k]= 0.0; 
		Qxypr[i][j][k]= 0.0;
		Qxzpr[i][j][k]= 0.0;
		Qyypr[i][j][k]= 0.0;
		Qyzpr[i][j][k]= 0.0;
	}
#endif

	MPI_Barrier(MPI_COMM_WORLD);
	passing_field(Qxxpr);
	passing_field(Qxypr);
	passing_field(Qxzpr);
	passing_field(Qyypr);
	passing_field(Qyzpr);

	passing_field(DEHxxold);
	passing_field(DEHxyold);
	passing_field(DEHxzold);
	passing_field(DEHyyold);
	passing_field(DEHyzold);
}

void updateQ(double Qxxnew[Lx][Ly][Lz], double Qxynew[Lx][Ly][Lz], double Qxznew[Lx][Ly][Lz], double Qyynew[Lx][Ly][Lz], double Qyznew[Lx][Ly][Lz],
	     double Qxxold[Lx][Ly][Lz], double Qxyold[Lx][Ly][Lz], double Qxzold[Lx][Ly][Lz], double Qyyold[Lx][Ly][Lz], double Qyzold[Lx][Ly][Lz])
{
	int i, j, k;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				Qxxnew[i][j][k] = Qxxold[i][j][k] + 0.5*dt*(DEHxxold[i][j][k] + DEHxx[i][j][k]);
				Qxynew[i][j][k] = Qxyold[i][j][k] + 0.5*dt*(DEHxyold[i][j][k] + DEHxy[i][j][k]);
				Qxznew[i][j][k] = Qxzold[i][j][k] + 0.5*dt*(DEHxzold[i][j][k] + DEHxz[i][j][k]);
				Qyynew[i][j][k] = Qyyold[i][j][k] + 0.5*dt*(DEHyyold[i][j][k] + DEHyy[i][j][k]);
				Qyznew[i][j][k] = Qyzold[i][j][k] + 0.5*dt*(DEHyzold[i][j][k] + DEHyz[i][j][k]);
			}
		}
	}

#if BC
	if (k==0 || k==Lz-1){	
		Qxxnew[i][j][k]= 0.0; 
		Qxynew[i][j][k]= 0.0;
		Qxznew[i][j][k]= 0.0;
		Qyynew[i][j][k]= 0.0;
		Qyznew[i][j][k]= 0.0;
	}
#endif

	MPI_Barrier(MPI_COMM_WORLD);
	passing_field(Qxxnew);
	passing_field(Qxynew);
	passing_field(Qxznew);
	passing_field(Qyynew);
	passing_field(Qyznew);
}


/*
 *	Plot to a file
 */

/* energy and average phi output */
void plotenergy(int n) {
	if(taskid==MASTER){
		sprintf(filename1, "fe.txt");
		output1 = fopen(filename1, "a");
		fprintf(output1, "%d %E %E %E %E %E %E %E\n",
				n, phi_average, energy_M, energy_phi_bulk_M, energy_Q_bulk_M, energy_anch_M, energy_Q_elastic_M,  energy_phi_el_M);
		fclose(output1);
	}
	MPI_Barrier(MPI_COMM_WORLD);
}


void wdmp(int nc) {

  char zippa[128];
  char process[128];
  FILE  *dump;
  int LLx,LLy,LLz, result;
  
  LLx = Lx;
  LLy = Ly;
  LLz = Lz;


  sprintf(filename1, "plot.txt.%d.%d", nc, taskid);

  if  ((dump =fopen(filename1,"wb"))==NULL) exit(0); /* Errore di apertura */

  fwrite(&nc,sizeof(int),1,dump);
  fwrite(&LLx,sizeof(int),1,dump);
  fwrite(&LLy,sizeof(int),1,dump);
  fwrite(&LLz,sizeof(int),1,dump);

  fwrite(f,sizeof(double),Lx*Ly*Lz*15,dump);

  fwrite(Qxx,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(Qxy,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(Qxz,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(Qyy,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(Qyz,sizeof(double),Lx*Ly*Lz,dump);

  fwrite(ux,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(uy,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(uz,sizeof(double),Lx*Ly*Lz,dump);

  fwrite(density,sizeof(double),Lx*Ly*Lz,dump);

  fwrite(phi,sizeof(double),Lx*Ly*Lz,dump);
  fwrite(zeta,sizeof(double),Lx*Ly*Lz,dump);

  fclose(dump);


  MPI_Barrier(MPI_COMM_WORLD);

if (taskid ==MASTER){
  	
   	sprintf(zippa, "tar -caf restart_%d.tar plot.txt.%d.*", nc, nc);
  	int err = system(zippa);
	sprintf(zippa, "rm plot.txt.%d.*", nc);
  	err = system(zippa);
  	sprintf(process, "./process_iterations.sh");
  	int err2 = system(process);
  	
  }

  MPI_Barrier(MPI_COMM_WORLD); 

}


void rdmp(char* filenumber)
{
	  FILE *dump;
	  int res0,res1,res2,res3,res4,res5;
	  int res6,res7,res8,res9,res10,res11;
	  int res12,res13,res14,res15,res16;
	  int LLx,LLy,LLz;
	  int nn;

	  char filetoopen[64] = "plot.txt.";
	  char tasknumber[8];
          sprintf(tasknumber, ".%d" , taskid);
	  strcat( filetoopen, filenumber);
	  strcat( filetoopen, tasknumber);
	  

	  if  ((dump =fopen(filetoopen ,"rb"))==NULL) exit(0); /* Errore di apertura */

	    res0=fread(&nn,sizeof(int),1,dump);
	    res1=fread(&LLx,sizeof(int),1,dump);
	    res2=fread(&LLy,sizeof(int),1,dump);
	    res3=fread(&LLz,sizeof(int),1,dump);

	    res4=fread(f,sizeof(double),Lx*Ly*Lz*15,dump);

	    res5=fread(Qxx,sizeof(double),Lx*Ly*Lz,dump);
	    res6=fread(Qxy,sizeof(double),Lx*Ly*Lz,dump);
	    res7=fread(Qxz,sizeof(double),Lx*Ly*Lz,dump);
	    res8=fread(Qyy,sizeof(double),Lx*Ly*Lz,dump);
	    res9=fread(Qyz,sizeof(double),Lx*Ly*Lz,dump);

	    res10=fread(ux,sizeof(double),Lx*Ly*Lz,dump);
	    res11=fread(uy,sizeof(double),Lx*Ly*Lz,dump);
	    res12=fread(uz,sizeof(double),Lx*Ly*Lz,dump);

	    res14=fread(density,sizeof(double),Lx*Ly*Lz,dump);

	    res15=fread(phi,sizeof(double),Lx*Ly*Lz,dump);
	    res16=fread(zeta,sizeof(double),Lx*Ly*Lz,dump);

	    fclose(dump);

MPI_Barrier(MPI_COMM_WORLD);

}


void correction(int n)
{
	double momentum[3] , momentum_M[3];
	int i,j,k;

	momentum[0] = 0.0;
	momentum[1] = 0.0;
	momentum[2] = 0.0;
	momentum_M[0] = 0.0;
	momentum_M[1] = 0.0;
	momentum_M[2] = 0.0;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				momentum_M[0] += density[i][j][k]*ux[i][j][k];
				momentum_M[1] += density[i][j][k]*uy[i][j][k];
				momentum_M[2] += density[i][j][k]*uz[i][j][k];

				phi[i][j][k] += phi_average0 - phi_average_M;
				if (phi[i][j][k] > .5) {phi[i][j][k] += (phi_total_inside0-phi_total_inside_M)/Area_M;}
        else {phi[i][j][k] -= (phi_total_inside0 - phi_total_inside_M) / ((double)((Lx_M * Ly_M * Lz_M) - Area_M));}

				//zeta[i][j][k] += z_average0 - z_average_M;
				//if (zeta[i][j][k] > .5) {zeta[i][j][k] += (z_total_inside0-z_total_inside_M)/Areaz_M;}
                    		//else {zeta[i][j][k] -= (z_total_inside0 - z_total_inside_M) / ((double)((Lx_M * Ly_M * Lz_M) - Areaz_M));}
			}
		}
	}

MPI_Barrier(MPI_COMM_WORLD);

	passing_field(phi);

	MPI_Allreduce(&momentum_M[0], &momentum[0], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&momentum_M[1], &momentum[1], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&momentum_M[2], &momentum[2], 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	globalP[0] = momentum[0]/(Lx_M*Ly_M*Lz_M);
	globalP[1] = momentum[1]/(Lx_M*Ly_M*Lz_M);
	globalP[2] = momentum[2]/(Lx_M*Ly_M*Lz_M);


	if(taskid == MASTER) {
		if(n % stepskip == 0) {
			output1 = fopen("correction.txt", "a");
			fprintf(output1, "%d %E %E %E %E \n", n, momentum_M[0], momentum_M[1], momentum_M[2], phi_average_M);
			fclose(output1);
		}
	}
}



/*
 *	mathematical functions
 */
double max(double x, double y)
{
	if (x > y) {
		return x;
	}
	else {
		return y;
	}
}
double min(double x, double y)
{
	if (x > y) {
		return y;
	}
	else {
		return x;
	}
}

/* 3D stencil */
double dx_(double phi[Lx][Ly][Lz], int i, int j, int k)
{
    	double dxphi;
    	int iup = iupa[i];
    	int jup = jupa[j];
    	int kup = kupa[k];

    	int idwn = idwna[i];
    	int jdwn = jdwna[j];
    	int kdwn = kdwna[k];


    	dxphi = (               phi[iup][j][kup] - phi[idwn][j][kup]
    	        + phi[iup][jdwn][k] + 2.0*phi[iup][j][k]    + phi[iup][jup][k]
		-(phi[idwn][jdwn][k] + 2.0*phi[idwn][j][k]    + phi[idwn][jup][k])
    	                     + phi[iup][j][kdwn] - phi[idwn][j][kdwn] )/12.0;

	if((k==0 || k==Lz-1) && (alpha_s > 0.0 || alpha_t > 0.0)) {		// B.C. : no stencil, ordinary derivative
		dxphi = (phi[iup][j][k]-phi[idwn][j][k])/2.0;
	}

    	return dxphi;
}
double dy_(double phi[Lx][Ly][Lz], int i, int j, int k)
{
    	double dyphi;
    	int iup = iupa[i];
    	int jup = jupa[j];
    	int kup = kupa[k];

    	int idwn = idwna[i];
    	int jdwn = jdwna[j];
    	int kdwn = kdwna[k];

    	dyphi = (               phi[i][jup][kup] - phi[i][jdwn][kup]
    	        + phi[idwn][jup][k] + 2.0*phi[i][jup][k]    + phi[iup][jup][k]
		-(phi[idwn][jdwn][k] + 2.0*phi[i][jdwn][k]    + phi[iup][jdwn][k])
    	                     + phi[i][jup][kdwn] - phi[i][jdwn][kdwn] )/12.0;

	if((k==0 || k==Lz-1) && (alpha_s > 0.0 || alpha_t > 0.0)) {		// B.C. : no stencil, ordinary derivative
		dyphi = (phi[i][jup][k]-phi[i][jdwn][k])/2.0;
	}

    	return dyphi;
}

double dz_(double phi[Lx][Ly][Lz], int i, int j, int k)
{
    	double dzphi;
    	int iup = iupa[i];
    	int jup = jupa[j];
    	int kup = kupa[k];

    	int idwn = idwna[i];
    	int jdwn = jdwna[j];
    	int kdwn = kdwna[k];

    	dzphi = (               phi[i][jup][kup] - phi[i][jup][kdwn]
    	        + phi[idwn][j][kup] + 2.0*phi[i][j][kup]    + phi[iup][j][kup]
		-(phi[idwn][j][kdwn] + 2.0*phi[i][j][kdwn]    + phi[iup][j][kdwn])
    	                      + phi[i][jdwn][kup] - phi[i][jdwn][kdwn] )/12.0;

	if(alpha_s > 0.0 || alpha_t > 0.0) {   // B.C. use one-sided derivatives
		if(k==0) {
			dzphi = (-3.0*phi[idwn][j][k]+4.0*phi[idwn][j][k+1]-phi[idwn][j][k+2]
				-3.0*phi[iup][j][k]+4.0*phi[iup][j][k+1]-phi[iup][j][k+2]
				-3.0*phi[i][jdwn][k]+4.0*phi[i][jdwn][k+1]-phi[i][jdwn][k+2]
				-3.0*phi[i][jup][k]+4.0*phi[i][jup][k+1]-phi[i][jup][k+2]
				+2.0*(-3.0*phi[i][j][k]+4.0*phi[i][j][k+1]-phi[i][j][k+2])
				)/12.0;
			}
		else if(k==Lz-1) {
			dzphi = -(-3.0*phi[idwn][j][k]+4.0*phi[idwn][j][k-1]-phi[idwn][j][k-2]
				-3.0*phi[iup][j][k]+4.0*phi[iup][j][k-1]-phi[iup][j][k-2]
				-3.0*phi[i][jdwn][k]+4.0*phi[i][jdwn][k-1]-phi[i][jdwn][k-2]
				-3.0*phi[i][jup][k]+4.0*phi[i][jup][k-1]-phi[i][jup][k-2]
				+2.0*(-3.0*phi[i][j][k]+4.0*phi[i][j][k-1]-phi[i][j][k-2])
				)/12.0;
		}
	}

	return dzphi;
}
double laplacian_(double phi[Lx][Ly][Lz], int i , int j , int k)
{
   	double laplacianphi;
   	int iup = iupa[i];
   	int jup = jupa[j];
   	int kup = kupa[k];
	
	int idwn = idwna[i];
	int jdwn = jdwna[j];
	int kdwn = kdwna[k];

    	laplacianphi = (                         phi[iup][j][kup]
        	       + phi[iup][jdwn][k] + 2.0*phi[iup][j][k]    + phi[iup][jup][k]
                       	                   +     phi[iup][j][kdwn]                   )/6.0

                     + (     phi[i][jdwn][kup]  +  2.0*phi[i][j][kup]  +     phi[i][jup][kup]
                       + 2.0*phi[i][jdwn][k]    - 24.0*phi[i][j][k]    + 2.0*phi[i][jup][k]
                       +     phi[i][jdwn][kdwn] +  2.0*phi[i][j][kdwn] +     phi[i][jup][kdwn])/6.0

                     + (                          phi[idwn][j][kup]
                       + phi[idwn][jdwn][k] + 2.0*phi[idwn][j][k]    + phi[idwn][jup][k]
                       	                    +     phi[idwn][j][kdwn]                    )/6.0;

	if(alpha_s > 0.0 || alpha_t > 0.0) { 	// B.C. use one-sided derivatives, no stencil
		if(k==0) {
			laplacianphi = phi[iup][j][k]+phi[idwn][j][k]+phi[i][jup][k]+phi[i][jdwn][k]-2.0*phi[i][j][k]
			-5.0*phi[i][j][k+1]+4.0*phi[i][j][k+2]-phi[i][j][k+3];
		}
		else if(k==Lz-1) {
			laplacianphi = phi[iup][j][k]+phi[idwn][j][k]+phi[i][jup][k]+phi[i][jdwn][k]-2.0*phi[i][j][k]
			-5.0*phi[i][j][k-1]+4.0*phi[i][j][k-2]-phi[i][j][k-3];
		}
	}

	return laplacianphi;
}


void plotV(int n)
{
	if (taskid == MASTER){
		sprintf(filename1, "V%f.txt", friction);
		output1 = fopen(filename1, "a");

		fprintf(output1, "%d %E %E \n", n, Vy, Vz);

		fclose(output1);
	}

MPI_Barrier(MPI_COMM_WORLD);
}

void plotumax(int n)
{
	int i,j,k;

	double umag, umax_M;
	umax_M = 0.0;
	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				umag = sqrt(ux[i][j][k]*ux[i][j][k] + uy[i][j][k]*uy[i][j][k] + uz[i][j][k]*uz[i][j][k]);

				if (umag > umax_M) {umax_M = umag;}
			}
		}
	}

	MPI_Allreduce(&umax_M, &umax, 1, MPI_DOUBLE , MPI_MAX, MPI_COMM_WORLD);

	if (taskid == MASTER) {
		sprintf(filename1, "umax%f.txt", friction);
		output1 = fopen(filename1, "a");
		fprintf(output1, "%d %E \n", n, umax);
		fclose(output1);
	}
}



/* subroutine jacobi to find eigenvalues and eigenvectors from numerical recipes */


#define ROTATE(a,i,j,k,l) g=a[i][j];h=a[k][l];a[i][j]=g-s*(h+g*tau);\
	a[k][l]=h+s*(g-h*tau);
#define n 3
void jacobi(double (*a)[n], double d[], double (*v)[n], int *nrot)
{
  int j,iq,ip,i;
  double tresh,theta,tau,t,sm,s,h,g,c;
  double b[n],z[n];

  for (ip=0;ip<n;ip++) {
    for (iq=0;iq<n;iq++) { 
	v[ip][iq]=0.0;
    	v[ip][ip]=1.0;
    }
  }

  for (ip=0;ip<n;ip++) {
    b[ip]=d[ip]=a[ip][ip];
    z[ip]=0.0;
  }

  *nrot=0;

  for (i=1;i<=50;i++) {
    sm=0.0;

    for (ip=0;ip< n-1;ip++) {
      for (iq=ip+1;iq<n;iq++) {
	sm += fabs(a[ip][iq]);
      }
    }

    if (sm == 0.0) {
      return;
    }

    if (i < 4) tresh=0.2*sm/(n*n);
    else
      tresh=0.0;
	    for (ip=0;ip<n-1;ip++) {
	      for (iq=ip+1;iq<n;iq++) {
		g=100.0*fabs(a[ip][iq]);
		if (i > 4 && (fabs(d[ip])+g) == fabs(d[ip])
		    && (fabs(d[iq])+g) == fabs(d[iq]))
		  a[ip][iq]=0.0;
		else if (fabs(a[ip][iq]) > tresh) {
		  h=d[iq]-d[ip];
		  if ((fabs(h)+g) == fabs(h))
		    t=(a[ip][iq])/h;
		  else {
		    theta=0.5*h/(a[ip][iq]);
		    t=1.0/(fabs(theta)+sqrt(1.0+theta*theta));
		    if (theta < 0.0) t = -t;
		  }
		  c=1.0/sqrt(1+t*t);
		  s=t*c;
		  tau=s/(1.0+c);
		  h=t*a[ip][iq];
		  z[ip] -= h;
		  z[iq] += h;
		  d[ip] -= h;
		  d[iq] += h;
		  a[ip][iq]=0.0;
		  for (j=0;j<=ip-1;j++) {
		    ROTATE(a,j,ip,j,iq)
		      }
		  for (j=ip+1;j<=iq-1;j++) {
		    ROTATE(a,ip,j,j,iq)
		      }
		  for (j=iq+1;j<n;j++) {
		    ROTATE(a,ip,j,iq,j)
		      }
		  for (j=0;j<n;j++) {
		    ROTATE(v,j,ip,j,iq)
		      }
		  ++(*nrot);
		}
	      }
	    }

    for (ip=0;ip<n;ip++) {
      b[ip] += z[ip];
      d[ip]=b[ip];
      z[ip]=0.0;
    }
  }
  printf("Too many iterations in routine jacobi");
  exit(0);
}
#undef n
#undef ROTATE


void cm(int iter) {

	double imod,jmod,kmod;
	double x_cm_file;
	double y_cm_file;
	double z_cm_file;
	double x_cm=0.;
        double y_cm=0.;
	double z_cm=0.;
        double x_cm_1=0.;
        double x_cm_2=0.;
        double y_cm_1=0.;
        double y_cm_2=0.;
        double z_cm_1=0.;
        double z_cm_2=0.;
	double x_cm_1_M=0.;
        double x_cm_2_M=0.;
        double y_cm_1_M=0.;
        double y_cm_2_M=0.;
        double z_cm_1_M=0.;
        double z_cm_2_M=0.;
	double sum_phi=0.;
	double sum_phi_M=0.;
	double xpr,ypr,zpr, rprsq;
	double vxpr,vypr,vzpr;
	double phil;
        double m[3][3],d[3],v[3][3];
	int nrots,emax,enxt, emin;
	int phi_in=0.0, phi_in_M=0.0;

	double Vxcm=0.0,Vycm=0.0,Vzcm=0.0;
	double Vxcm_M=0.0,Vycm_M=0.0,Vzcm_M=0.0;

	double Omx=0.0,Omy=0.0,Omz=0.0;
	double Omx_M=0.0,Omy_M=0.0,Omz_M=0.0;

	double AP=0.0,APpr=0.0, BP=0.0, BPpr=0.0, CP=0.0, CPpr=0.0;
	double AP_M=0.0,APpr_M=0.0, BP_M=0.0, BPpr_M=0.0, CP_M=0.0, CPpr_M=0.0;

	
	for (int i = 2; i < Lx-2; i++) {
	  for (int j = 0; j < Ly; j++) {
	    for (int k = 0; k < Lz; k++) {


		imod = (double)taskid*(Lx-4)+i-2;
		jmod = (double)j;
		kmod = (double)k;

	    	
//		if (phi[i][j][k] >= 1.0) {
		    	x_cm_1 +=cos((double)(imod/(Lx_M-1))*2.*Pi)*phi[i][j][k];
	     
			x_cm_2 +=sin((double)(imod/(Lx_M-1))*2.*Pi)*phi[i][j][k];

			y_cm_1 +=cos((double)(jmod/(Ly_M-1))*2.*Pi)*phi[i][j][k];
	     
			y_cm_2 +=sin((double)(jmod/(Ly_M-1))*2.*Pi)*phi[i][j][k];
		    
			z_cm_1 +=cos((double)(kmod/(Lz_M-1))*2.*Pi)*phi[i][j][k];
	     
			z_cm_2 +=sin((double)(kmod/(Lz_M-1))*2.*Pi)*phi[i][j][k];
		    	
			sum_phi+=phi[i][j][k];
//	    }
	   }
	  }
	 }
	
		MPI_Allreduce(&sum_phi, &sum_phi_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);


		x_cm_1 = x_cm_1/sum_phi_M;
     
		x_cm_2 = x_cm_2/sum_phi_M;

		y_cm_1 = y_cm_1/sum_phi_M;
     
		y_cm_2 = y_cm_2/sum_phi_M;
	
		z_cm_1 = z_cm_1/sum_phi_M;
     
		z_cm_2 = z_cm_2/sum_phi_M;

		MPI_Allreduce(&x_cm_1, &x_cm_1_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&x_cm_2, &x_cm_2_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&y_cm_1, &y_cm_1_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&y_cm_2, &y_cm_2_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&z_cm_1, &z_cm_1_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&z_cm_2, &z_cm_2_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	
		if (taskid == MASTER){
			x_cm=(Lx_M-1)*(atan2(-x_cm_2_M,-x_cm_1_M)+Pi)/(2.*Pi);
			
			y_cm=(Ly_M-1)*(atan2(-y_cm_2_M,-y_cm_1_M)+Pi)/(2.*Pi);	
			
			z_cm=(Lz_M-1)*(atan2(-z_cm_2_M,-z_cm_1_M)+Pi)/(2.*Pi);	
	
			/*Stampo il centro di massa con condizioni periodiche*/
	
			output2 = fopen("cm_and_activity.txt", "a");
			fprintf(output2, "%d %f %f %f %f\n", iter, x_cm, y_cm, z_cm, activity);
			fclose(output2);
		
			/*Stampo ora il centro di massa non tenendo conto delle condizioni periodiche*/

			if(n+n0!=1){
				if((x_cm-prov_x)>((double)(Lx_M-1)/2.)){
				 	flag_x+=1	;
				}
				if((x_cm-prov_x)<(-(double)(Lx_M-1)/2.)){
				 	flag_x-=1	;
				}
				if((z_cm-prov_z)>((double)(Lz_M-1)/2.)){
				 	flag_z+=1	;
				}
				if((z_cm-prov_z)<(-(double)(Lz_M-1)/2.)){
				 	flag_z-=1	;
				}
				if((y_cm-prov_y)>((double)(Ly_M-1)/2.)){
				 	flag_y+=1	;
				}
				if((y_cm-prov_y)<(-(double)(Ly_M-1)/2.)){
				 	flag_y-=1	;
				}
				x_cm_file=x_cm-flag_x*(Lx_M-1);
				y_cm_file=y_cm-flag_y*(Ly_M-1);
				z_cm_file=z_cm-flag_z*(Lz_M-1);
			}
			
			if(n+n0==1){
				x_cm_file=x_cm;
				y_cm_file=y_cm;
				z_cm_file=z_cm;
			}

				
				
				prov_x=x_cm;
				prov_y=y_cm;
				prov_z=z_cm;

		}

		MPI_Bcast( &x_cm, 1, MPI_DOUBLE, MASTER, MPI_COMM_WORLD);
		MPI_Bcast( &y_cm, 1, MPI_DOUBLE, MASTER, MPI_COMM_WORLD);
		MPI_Bcast( &z_cm, 1, MPI_DOUBLE, MASTER, MPI_COMM_WORLD);

	

	///////////////////////////////////////
	///// cdm speed ///////////////////////
	///////////////////////////////////////


	for (int i = 2; i < Lx-2; i++) {
	  for (int j = 0; j < Ly; j++) {
	    for (int k = 0; k < Lz; k++) {
	
		Vxcm += phi[i][j][k]*ux[i][j][k];
		Vycm += phi[i][j][k]*uy[i][j][k];
		Vzcm += phi[i][j][k]*uz[i][j][k];

	   }
	  }
	 }

	MPI_Allreduce(&Vxcm, &Vxcm_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Vycm, &Vycm_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Vzcm, &Vzcm_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	Vxcm_M /= sum_phi_M;
	Vycm_M /= sum_phi_M;
	Vzcm_M /= sum_phi_M;

	for (int i = 2; i < Lx-2; i++) {
	  for (int j = 0; j < Ly; j++) {
	    for (int k = 0; k < Lz; k++) {

		imod = (double)taskid*(Lx-4)+i-2;
		jmod = (double)j;
		kmod = (double)k;

		phil = phi[i][j][k];

		xpr = Distance_PBC( (double) imod, x_cm,  Lx_M);
		ypr = Distance_PBC( (double) jmod, y_cm,  Ly_M);
		zpr = Distance_PBC( (double) kmod, z_cm,  Lz_M);

		rprsq = sqrt(xpr*xpr+ypr*ypr+zpr*zpr);
	
		vxpr = ux[i][j][k] - Vxcm_M;
		vypr = uy[i][j][k] - Vycm_M;
		vzpr = uz[i][j][k] - Vzcm_M;

		Omx += phil*(ypr*vzpr-zpr*vypr)/rprsq;
		Omy += phil*(zpr*vxpr-xpr*vzpr)/rprsq;
		Omz += phil*(xpr*vypr-ypr*vxpr)/rprsq;

	   }
	  }
	 }

	MPI_Allreduce(&Omx, &Omx_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Omy, &Omy_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&Omz, &Omz_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	Omx_M /= sum_phi_M;
	Omy_M /= sum_phi_M;
	Omz_M /= sum_phi_M;


	//////////////////////////////////////////////
	/////////// inertial ellipsoid ///////////////
	//////////////////////////////////////////////

	for (int i = 2; i < Lx-2; i++) {
	  for (int j = 0; j < Ly; j++) {
	    for (int k = 0; k < Lz; k++) {
		
		if (phi[i][j][k] > 1.0){
			imod = (double)taskid*(Lx-4)+i-2;
			jmod = (double)j;
			kmod = (double)k;

			phil = phi[i][j][k];
			phi_in += phil;

			xpr = Distance_PBC( (double) imod, x_cm,  Lx_M);
			ypr = Distance_PBC( (double) jmod, y_cm,  Ly_M);
			zpr = Distance_PBC( (double) kmod, z_cm,  Lz_M);

			AP += phil*(ypr*ypr+zpr*zpr);
			BP += phil*(xpr*xpr+zpr*zpr);
			CP += phil*(xpr*xpr+ypr*ypr);
	
			APpr += phil*xpr*ypr;
			BPpr += phil*xpr*zpr;
			CPpr += phil*ypr*zpr;
		}

	   }
	  }
	 }

	MPI_Allreduce(&AP,   &AP_M,   1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&BP,   &BP_M,   1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&CP,   &CP_M,   1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&APpr, &APpr_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&BPpr, &BPpr_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&CPpr, &CPpr_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
	MPI_Allreduce(&phi_in, &phi_in_M, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

	if (taskid == MASTER){
		m[0][0]= AP_M;
		m[0][1]=-CPpr_M;
		m[0][2]=-BPpr_M;
		m[1][0]=-CPpr_M;
		m[1][1]= BP_M;
		m[1][2]=-APpr_M;
		m[2][0]=-BPpr_M;
		m[2][1]=-APpr_M;
		m[2][2]= AP_M;

		jacobi(m,d,v,&nrots);

		if (d[0] > d[1]) {
		  emax=0;
		  emin=1;
		}
		else {
		  emax=1;
		  emin=0;
		}

		if (d[2] > d[emax]) {
		  enxt=emax;
		  emax=2;
		}
		else if (d[2] > d[emin]) {
		  enxt=2;
		}	
		else {
		  enxt=emin;
		  emin=2;
		}


	}

	if (taskid == MASTER){
		output3 = fopen("cm_no_periodic.txt", "a");
		fprintf(output3, "%d %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E %E \n",iter, x_cm_file, y_cm_file, z_cm_file, Vxcm_M, Vycm_M, Vzcm_M, Omx_M, Omy_M, Omz_M, v[0][emax], v[1][emax], v[2][emax], v[0][enxt], v[1][enxt], v[2][enxt], v[0][emin], v[1][emin], v[2][emin], d[emax], d[enxt], d[emin]);
		//printf( "%d %f %f\n", n+n0, x_cm_file, x_cm);
		fclose(output3);
	}

MPI_Barrier(MPI_COMM_WORLD);
}

double Distance_PBC ( double p1, double p2, double box ) {
	double rsize, d;
	rsize = 1.0 / box; // compute only when box size is set or changed
	d = p1 - p2;
	d -= box * nearbyint(d * rsize);
	return d;
}


void initializezeta(void){
	int i, j, k;
	int imod, jmod, kmod;
	int R;
  double R1, Rxy;
	double tt;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0 ; k < Lz; k++) {


				imod = taskid*(Lx-4) + i - 2;
				jmod = j;
				kmod = k;

				//R1 = sqrt((jmod-ycentre)*(jmod-ycentre)+(imod-xcentre)*(imod-xcentre));

 				if(imod < thickness_zeta) {
					zeta[i][j][k]=2.0;		
					slab[i][j][k]= 1.0;
				}
				else if(imod > Lx_M - thickness_zeta) {
					zeta[i][j][k]=2.0;		
					slab[i][j][k]= 1.0;
				}
				else {
					zeta[i][j][k]=0.0;		
					slab[i][j][k]= 0.0;
				}

				zetaold[i][j][k] = zeta[i][j][k];

			}
		}
	}


MPI_Barrier(MPI_COMM_WORLD);


	passing_field(zetaold);			
	passing_field(zeta);			

}


void zeta_function(){
  int i, j, k;
  int iup, jup, kup;
  int iup2, jup2, kup2;
  int idwn, jdwn, kdwn;
  int idwn2, jdwn2, kdwn2;
  double dphidxl,dphidyl,dphidzl;

  double gradphisq,phil,f;
  double vx, vy, vz;
  double vxdphidx, vydphidy, vzdphidz;

  double Qsqxx,Qsqxy,Qsqxz,Qsqyy,Qsqyz,Qsqzz;
  double Qxxl,Qxyl,Qxzl,Qyyl,Qyzl,Qzzl;
  double TrQ2;

  double Psquare,gradPsq;
  double divu;

  /* find chemical potential */


  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) {
	mu_z[i][j][k] = Azeta*(zeta[i][j][k]*zeta[i][j][k]*zeta[i][j][k] - 3.0*slab[i][j][k]*zeta[i][j][k]*zeta[i][j][k] + 2.0*zeta[i][j][k])
	  - Kzeta*laplacian_(zeta,i,j,k);
	
      }
    }
  }

MPI_Barrier(MPI_COMM_WORLD);
passing_field(mu_z);

  for (i = 2; i < Lx-2; i++) {
    for (j = 0; j < Ly; j++) {
      for (k = 0; k < Lz; k++) { 				
	h_z[i][j][k] = Mzeta*laplacian_(mu_z,i,j,k);
      }
    }
  }

MPI_Barrier(MPI_COMM_WORLD);

}

void updatezeta0(double zetapr[Lx][Ly][Lz], double zetaold[Lx][Ly][Lz]){
	int i, j, k;
	double dphidz;

	for (i = 2; i < Lx-2; i++) {
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				zetapr[i][j][k] = zetaold[i][j][k] + dt*h_z[i][j][k];
			}
		}
	}
MPI_Barrier(MPI_COMM_WORLD);
	
	passing_field(zetapr);			

}


void profile_int(int iter){

	int i,j,k;
	int imod;
	double profile[Lz],profile_M[Lz];
	double profile_flat[Lz],profile_flat_M[Lz];
	
	Areaz = 0.0;
	Areaz_M = 0.0;
		
	for (i = 2; i < Lx-2; i++){
		for (j = 0; j < Ly; j++){
			if (zeta[i][j][Lz/2] > 0.2){
				Areaz += 1.0;
			}
		}
	}
	
	MPI_Barrier(MPI_COMM_WORLD);
	
	MPI_Allreduce(&Areaz, &Areaz_M, 1, MPI_DOUBLE, MPI_SUM , MPI_COMM_WORLD);
	
	for (k = 0; k < Lz; k++) {
		profile[k] = 0.0;
		profile_flat[k] = 0.0;	
	}
	
	for (i = 2; i < Lx-2; i++) {
		imod = i-2+taskid*(Lx-4);
		for (j = 0; j < Ly; j++) {
			for (k = 0; k < Lz; k++) {
				if (zeta[i][j][Lz/2] > 0.2){
					profile[k] += fabs(phi[i][j][k]-reference[i][j][k])/(2.0*Areaz_M);
					profile_flat[k] += fabs(phi[i][j][k]-reference_flat[k])/(2.0*Areaz_M);
				}
			}
		}
	}
	
	MPI_Barrier(MPI_COMM_WORLD);
	
	for (k = 0; k < Lz; k++){
		MPI_Allreduce(&profile[k], &profile_M[k], 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
		MPI_Allreduce(&profile_flat[k], &profile_flat_M[k], 1, MPI_DOUBLE , MPI_SUM, MPI_COMM_WORLD);
	}

	if (taskid==MASTER){
		sprintf(filename4, "profile/profile_%d.txt", iter);
		output4 = fopen(filename4,"a");
		for (k = 0; k < Lz; k++) {fprintf(output4, "%d %E %E\n" , k, profile_M[k], profile_flat_M[k]);}
	 	fclose(output4);
	}	
	
MPI_Barrier(MPI_COMM_WORLD);



}
