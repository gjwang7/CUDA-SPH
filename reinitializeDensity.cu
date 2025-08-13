#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__device__ double poly6v3(double cd, double r);

__global__ void reinitializeDensity(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int nTotal = (*pparams).nTotal; //total number of particles
	int index        = blockIdx.x*blockDim.x+threadIdx.x;
	if (index >= nTotal) {
		return;}

	double h         = pparams->h;  //smoothing length
	double hSq       = pparams->h2; 
	double constantPoly6          = pparams->constDensity;
	double mj        = pparticles->mass[0];
	
	//POPULATE RECEIVING PARTICLE VALUES	
	double xi          = pparticles->x[index];  //create thread local receivers
	double yi          = pparticles->y[index];
	double numerator   = 0;
	double denominator = 0;
	

		for (int ind2 = 0; ind2 < nTotal; ind2++) {

				double xj   = pparticles->x[ind2]; //Sending particle posititon
				double yj   = pparticles->y[ind2];
				double rhoj = pparticles->density[ind2];

				if (rhoj==0) {
					printf("Receiver %u, rhoj %f, local sender %u, global sender %u \n",index, rhoj,ind2, ind2);
					return;
				}

				double dx   = xi-xj;     //difference between receiver pos and sender pos
				double dy   = yi-yj;
				double rSq  = dx*dx+dy*dy;
				
				if (rSq<hSq)  //close enough to interact, including its self
				{
					double dist      = sqrt(rSq);
					double rOh       = dist/h;
					numerator   += mj*poly6v3(constantPoly6,rOh); //ACCUMULATE
					denominator += mj/rhoj*poly6v3(constantPoly6,rOh);

					/*
						if (rhoj==0) {
							printf("particle %u has num %f, denom %f REINI\n",index,numerator, denominator);
							printf("rhoj %f, ind2 %u, idx, %u, pparticles->density[idx] %f \n",rhoj, ind2, idx, pparticles->density[idx]);
							printf("nValidLocalParticles %u, nValidLocalThreads %u, \n" , nValidLocalParticles, nValidLocalThreads);
					//		printf("xj %f, yj %f, rSq %f, \n" , xj, yj, rSq);
							printf("yj %f, \n" , pparticles->density[idx]);
						}
						*/


				} //END CHECKING CLOSENESS


	}  //END LOOPING OVER SENDERS

	pparticles->sortedRhoFiltered[index] = numerator/denominator;  //store the result in density

	//DEBUG
	/*
	if (pparticles->sortedRhoFiltered[index]<1) {
		printf("particle %u has density %f, num %f, denom %f REINI\n",index,pparticles->sortedRhoFiltered[index],numerator, denominator);
	}
	*/

	return;
}

__device__ double poly6v3(double cd, double rOh) {
	//kernel is only valid for [0 <= r <= h]
	//cd -  kernel coefficient
	//rOh - r/h 
	double rSqOhSq = rOh*rOh; //  (r^2/h^2)
	double W = cd*(1-rSqOhSq)*(1-rSqOhSq)*(1-rSqOhSq);  //kernel influence
	return W;
}