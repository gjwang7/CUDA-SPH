#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__global__ void updateDensity(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int index  = blockIdx.x*blockDim.x+threadIdx.x;
	int nTotal = (*pparams).nTotal; //total number of particles
	double dt  = pparams->dt;

	if (index >= nTotal) {
		return;}

	//UPDATE THE DENSITY
	pparticles->density[index] += pparticles->sorteddRhodt[index]*dt;

	//DEBUG
//	if (pparticles->density[index]<1) {
//		printf("particle %u has density %f UPDATE\n",index,pparticles->density[index]);
//	}


}