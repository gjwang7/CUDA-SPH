#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__global__ void computePressure(struct particleStructure* pparticles, struct paramsType* pparams) {


int index = blockIdx.x*blockDim.x+threadIdx.x;
		
if (index >= (*pparams).nTotal) return;

///Method of computing the pressure - Tait's Equation///////////////////////////////////
///vf influences the value of B														  //

double rho    = pparticles->sortedRho[index];  //note: sorted
double temp   = rho/(*pparams).rRef;  //build up 7th power; note: ignore params.gamma //
double tempsq = temp*temp;															  //
double temp7  = tempsq*tempsq*tempsq*temp;											  //
double B      = (*pparams).tenVMaxSq*pparams->rRef/7;								  //
double pres   = B*(temp7-1);														  //												  //
pparticles->sortedPressure[index] = pres;

//																					  //
////////////////////////////////////////////////////////////////////////////////////////
return;
}