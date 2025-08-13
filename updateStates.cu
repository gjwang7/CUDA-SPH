#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__global__ void updateStates(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int index  = blockIdx.x*blockDim.x+threadIdx.x;
	int nTotal = (*pparams).nTotal; //total number of particles
	int nFree  = (*pparams).nFree; //number of free particles

	if (index >= nFree) return;

	//UPDATE THE VELOCITY WITH XSPH VELOCITY
	pparticles->vx[index] += pparticles->XSPHVelX[index];
	pparticles->vy[index] += pparticles->XSPHVelY[index];

}