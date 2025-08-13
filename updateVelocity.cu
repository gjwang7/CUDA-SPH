#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__global__ void updateVelocity(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int index  = blockIdx.x*blockDim.x+threadIdx.x;
	int nFree  = (*pparams).nFree; //number of free particles
	double dt  = pparams->dt;

	if (index >= nFree) {
		return;}

	//UPDATE THE VELOCITY WITH XSPH VELOCITY
	pparticles->vx[index] += pparticles->fx[index]*dt;
	pparticles->vy[index] += (pparticles->fy[index]+pparams->gravity)*dt;

}