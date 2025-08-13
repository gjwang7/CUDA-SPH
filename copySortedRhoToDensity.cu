#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"

__global__ void copySortedRhoToDensity(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index >= (*pparams).nTotal) return;

	//put sorted density into density with the anticipation of being unsorted
	pparticles->density[index] = pparticles->sortedRho[index];

		
return;
}