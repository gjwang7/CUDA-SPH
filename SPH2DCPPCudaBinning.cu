// SPH2DCPPCuda.cpp : Defines the entry point for the console application.
//

#include "stdafx.h"
#include <stdio.h>
#include <time.h>
#include <iostream>
#include <vector>

#include <cuda.h>
#include <cuda_runtime.h>
#include "device_launch_Parameters.h"

#include "SPH2DCPPCuda.h"
#include "SPH2DCuda.h"
#include "readNumberOfParticles.h"
#include "readFile.h"
#include <string>




int main(int argc, char* argv[])
{

	char inputFile[200];
	char outputDir[200];
	char* pch;
	char temp[250];

	//get input and output directories from command line
	switch(argc)
	{
	case 1: //no parameters
		printf("No input file");
		return 0;
	case 2: //1 parameter make outputDir same as directory where input exists
		strcpy_s(inputFile,argv[1]);
		strcpy_s(outputDir,argv[1]);
		pch = strrchr(outputDir,'\\');
		strncpy(pch+1, "\0",2); //shortening the length of a string
		strcat_s(outputDir,"dataFiles\\");

		std::cout<<inputFile<<"\n";
		std::cout<<outputDir<<"\n";

		strcpy_s(temp,"mkdir");
		strcat_s(temp," ");
		strcat_s(temp, outputDir);

		system(temp);
		

			break;

	case 3: //2 parameters
        strcpy_s(inputFile,argv[1]);
		strcpy_s(outputDir,argv[2]);
		std::cout<<inputFile<<"\n";
		std::cout<<outputDir<<"\n";

		break;
	default:
		printf("Too many arguements");
		return 0;
	}

	//determine CUDA capability
	int CUDAEnable;
	cudaGetDeviceCount(&CUDAEnable);
	if (CUDAEnable>=1) {CUDAEnable=1;};


	
	//leave it as a std::vector to read in
	struct paramsType* params = new paramsType;         //parameters of the simulation
	std::vector<struct kinematicsFunctionStructure>* kinematicsFunction = new std::vector<struct kinematicsFunctionStructure>;             //vector of kinematic functions
	(*kinematicsFunction).reserve(10);  //max number of kinematics functions
	//There is an intermittant run time error associated with the kinematicsFunction.push_back operation
	//The above seems to alleviate the error
	
	int *nP    = new int[2];
	double *xP = 0;
	int output = readNumberOfParticles(nP, inputFile);
	
	struct particleStructure* particles = new particleStructure;  

	
	//need to create - relax particles

	int totalNumberOfParticles = nP[0]+nP[1];

	/*
	//make particle arrays
	//convert to flat arrays; just an array of particles; do not distinguish between free and constrained
	
	double* pX     = new double[totalNumberOfParticles];  //particle position x
	double* pY     = new double[totalNumberOfParticles];  //particle position y
	double* pVx    = new double[totalNumberOfParticles];  //particle velocity x
	double* pVy    = new double[totalNumberOfParticles];  //particle velocity y
	double* pFx    = new double[totalNumberOfParticles];  //particle force x
	double* pFy    = new double[totalNumberOfParticles];  //particle force y
	double* pR     = new double[totalNumberOfParticles];  //smoothing length
	double* pM     = new double[totalNumberOfParticles];  //mass
	double* pRho   = new double[totalNumberOfParticles];  //density
	int* pColor    = new int[totalNumberOfParticles];     //color
	*/

    //allocate memory for arrays stored in particles
	particles->x         = new double[totalNumberOfParticles];
	particles->y         = new double[totalNumberOfParticles];
	particles->vx        = new double[totalNumberOfParticles];
	particles->vy        = new double[totalNumberOfParticles];
	particles->fx        = new double[totalNumberOfParticles];
	particles->fy        = new double[totalNumberOfParticles];
	particles->radius    = new double[totalNumberOfParticles];
	particles->mass      = new double[totalNumberOfParticles];
	particles->density   = new double[totalNumberOfParticles];
	particles->color     = new int[totalNumberOfParticles];
	particles->ocx       = new double[totalNumberOfParticles];
	particles->ocy       = new double[totalNumberOfParticles];
	particles->previousX = new double[totalNumberOfParticles];
	particles->previousY = new double[totalNumberOfParticles];

	//initialize some of the memory
	for (int ind1 = 0;ind1<totalNumberOfParticles;ind1++) {particles->vx[ind1] = 0;particles->vy[ind1] = 0;particles->density[ind1]=-10;};
	
	output = readFile(nP,particles, params, kinematicsFunction, inputFile);


	//initialize the original constrained particle location
	for (int ind1 = 0;ind1<nP[1];ind1++) {particles->ocx[ind1] = particles->x[ind1+nP[0]];particles->ocy[ind1] = particles->y[ind1+nP[0]];};


	//compute some params
	params->nTotal       = nP[0]+nP[1];
	params->nFree        = nP[0];
	params->nConstrained = nP[1];

	//parameters governing Tait's equation
	//following reference: Weakly compressible SPH for free surface flows, M Becker, M Teschner - Proceedings of the 2007 ACM SIGGRAPH/
	double eta = 0.01;                  //parameter governing compressibility
	double cs = params->vf/sqrt(eta);  //sound speed
//	params->gamma = 7;
//	params->B = params->rRef*cs*cs/params->gamma;
	
		
	if (CUDAEnable == 1) {
	 SPH2DCuda(particles, params, kinematicsFunction, outputDir);
	}
	else{
	printf("No CUDA card found");
	};
	
	return 0;
}

