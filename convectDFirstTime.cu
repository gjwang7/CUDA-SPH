#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"

__global__ void convectDFirstTime(double2* dPos, double2* massRadius, double2* dVelHalf, double2* dVel, double2* dXSPHVel, double2* dForces, const paramsType* params) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index<(*params).nFree){
	//F = m a;
	//a = F/m
		//compute the accelerations; these are used multiple times
		double accelX = dForces[index].x/massRadius[0].x;
		double accelY = (dForces[index].y/massRadius[0].x+(*params).gravity);
		double dt = (*params).dt;

		dVelHalf[index].x = dVel[index].x+accelX*dt/2;
		dVelHalf[index].y = dVel[index].y+accelY*dt/2;

		//store the updated velocity at integer time step; this is required for this viscous forces at integer time steps
		dVel[index].x += accelX*dt;
		dVel[index].y += accelY*dt;

#if 1
		//store the updated position at integer time step
		//implement XSPH velocity diffusion, see: Monaghan SPH for free surface flows
		dPos[index].x  += dVelHalf[index].x*dt+dXSPHVel[index].x;
		dPos[index].y  += dVelHalf[index].y*dt+dXSPHVel[index].y;
#endif

#if 0
		//store the updated position at integer time step
		dPos[index].x  += dVelHalf[index].x*dt;
		dPos[index].y  += dVelHalf[index].y*dt;
#endif
	}
	return;
}