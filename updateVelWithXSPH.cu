#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include "stdio.h"

__global__ void updateVelWithXSPH(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index<(*pparams).nTotal){  //operate over all particles

		double dt     = pparams->dt;
		
		//correct the velcoity with the XSPH correction
		pparticles->vx[index] += pparticles->XSPHVelX[index];
		pparticles->vy[index] += pparticles->XSPHVelY[index];
		
		//debug
		
//		int originalIndex = pparticles->gridParticleIndex[index];
		/*
		if (1) {
			printf(" %d has xvel of %f and XSPH of %f \n",index,pparticles->vx[index],pparticles->XSPHVelX[index]);	
		}
		*/
		


#if 0  //limit the velocity
		if ( > ) {
		}

#endif

}

	return;
}