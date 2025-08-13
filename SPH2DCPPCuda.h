#ifndef SPH2DCPPCUDA_H
#define SPH2DCPPCUDA_H

// header file for SPH2DCPPCUDA


struct kinematicsFunctionStructure{
		int xFunctionType;
		double p1x;
		double p2x;
		double p3x;
		double p4x;
		double p5x;
		double p6x;
		double p7x;
		double p8x;
		int yFunctionType;
		double p1y;
		double p2y;
		double p3y;
		double p4y;
		int r1;
		int r2;
	};

//UI - user input
//CO  - computed once
struct paramsType {
	int nTime;            //computational parameters UI
	double dt;         // UI
	int storageStride; // UI
	int nTotal;        // CO
	int nConstrained;  // UI
	int nFree;         // UI
	int nFunctions;   //# functions that move constrained particles
	double gravity;   //physical parameters UI
	double vf;        // max velocity of fluid - used in  Tait's eq UI
	double mu;        //viscosity UI
	double rRef;      // reference density UI
	double tenVMaxSq; // used in Tait's equation B = (10vMax)^2/(rho*gamma)
	int nCellsX; //binning parameters CO
	int nCellsY; //                   CO
	int nCellsTotal; // CO
	double globalOriginX; //CO
	double globalOriginY; //CO
	double cellSize; //CO
	double h; //kernel parameters UI
	double h2; //CO
	double h8; //CO
	double constDensity; //CO
	double constViscosity; //CO
	double constPressure; //CO
	int ind1;  //current iteration
	int nFreeParticleForceDomain; //# particles acted on by SPH forces (as opposed to Leonard Jones type forces)
	double dLeonardJones;
	double quartic;
	double quarticD;
	double viscoBeta;
	double spikyImprovedD;
	double epsilon;
	};

struct particleStructure{
		double *x;
		double *y;
		double *vx;
		double *vy;
		double *fx;
		double *fy;
		double *radius;
	    double *mass;
		double* density;
		int *color;
		double *ocx;
	    double *ocy;
		double *previousX;
		double *previousY;
		int *gridParticleHash;
		int *gridParticleIndex;
		int *cellStart;
		int *cellEnd;
		double *sortedX;
		double *sortedY;
		double *sortedVx;
		double *sortedVy;
		double *sortedRho;
		double *XSPHVelX;
		double *XSPHVelY;
		double *convectiveVelocityX;
		double *convectiveVelocityY;
		double *sortedPressure;
		double *pressure;
		double *sortedRhoFiltered;
		double *sorteddRhodt;
	};


#endif
