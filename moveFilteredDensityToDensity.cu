#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__global__ void moveFilteredDensityToDensity(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index >= (*pparams).nTotal){
		return;}

	//put filtered density back into "working" density 

	pparticles->density[index] = pparticles->sortedRhoFiltered[index];

	//DEBUG
		if (pparticles->density[index]<1) {
		printf("particle %u has density %f MOVE\n",index,pparticles->density[index]);
	}

		
return;
}