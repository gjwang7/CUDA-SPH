#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__device__ double poly6v2(double cd, double r);

__global__ void initializeDensity(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int index            = blockIdx.x*blockDim.x+threadIdx.x;
	double h             = pparams->h;  //smoothing lenght
	double hSq           = pparams->h2; 
	double constantPoly6 = pparams->constDensity;
	double mj            = pparticles->mass[0];
	
	int nTotal = (*pparams).nTotal; //total number of particles

	if (index >= nTotal){
		return;}

	
	//POPULATE RECEIVING PARTICLE VALUES	
	double xi        = pparticles->x[index];  //create receivers
	double yi        = pparticles->y[index];
	double rhoi      = 0;  //initialize quantity
		
	for (int ind2 = 0; ind2 < nTotal; ind2++)
	{

				double xj   = pparticles->x[ind2]; //Sending particle posititon
				double yj   = pparticles->y[ind2];
				double dx   = xi-xj;     //difference between receiver pos and sender pos
				double dy   = yi-yj;
				double rSq  = dx*dx+dy*dy;
				
				if (rSq<hSq)  //close enough to interact, but not with self
				{
					double dist      = sqrt(rSq);
					double rOh       = dist/h;
					rhoi += mj*poly6v2(constantPoly6,rOh); //ACCUMULATE DENSITY
				} //END CHECKING CLOSENESS

		
	}  //END LOOPING OVER PARTICLES

	pparticles->density[index] = rhoi;  //store the result in density

	//DEBUG
	//if 0*(rhoi<1) {
	//	printf("particle %u has density %f INI\n",index,rhoi);
	//}

	return;
}

__device__ double poly6v2(double cd, double rOh) {
	//kernel is only valid for [0 <= r <= h]
	//cd -  kernel coefficient
	//rOh - r/h 
	double rSqOhSq = rOh*rOh; //  (r^2/h^2)
	double W = cd*(1-rSqOhSq)*(1-rSqOhSq)*(1-rSqOhSq);  //kernel influence
	return W;
}