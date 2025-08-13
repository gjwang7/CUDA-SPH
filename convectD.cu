#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"

__global__ void convectD(double2* dPos, double2* massRadius, double2* dVelHalf, double2* dVel, double2* dXSPHVel, double2* dForces, const paramsType* params) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index<(*params).nFree){
	//F = m a;
	//a = F/m

		double accelX = dForces[index].x/massRadius[0].x;
		double accelY = (dForces[index].y/massRadius[0].x+(*params).gravity);
		double dt = (*params).dt;
		
		//store the velocity at half time step
		dVelHalf[index].x += accelX*dt;
		dVelHalf[index].y += accelY*dt;

		double vNewx = dVelHalf[index].x+accelX*dt/2;  //this is only used to compute the accelerations
		double vNewy = dVelHalf[index].y+accelY*dt/2;
		
		double cSq = (0.2*(*params).vf)*(0.1*(*params).vf);
#if 1  //limit the velocity to .1*speed of sound
		if (vNewx*vNewx+vNewy*vNewy > cSq) {
			double vmag = sqrt(vNewx*vNewx+vNewy*vNewy);
			double ux = vNewx/vmag;
			double uy = vNewy/vmag;
			vNewx = ux*(0.2*(*params).vf);
			vNewy = uy*(0.2*(*params).vf);
		}

		if (dVelHalf[index].x*dVelHalf[index].x+dVelHalf[index].y*dVelHalf[index].y > cSq) {
			double vmag = sqrt(dVelHalf[index].x*dVelHalf[index].x+dVelHalf[index].y*dVelHalf[index].y);
			double ux = dVelHalf[index].x/vmag;
			double uy = dVelHalf[index].y/vmag;
			dVelHalf[index].x = ux*(0.2*(*params).vf);
			dVelHalf[index].y = uy*(0.2*(*params).vf);
		}

#endif

		//store the updated velocity at integer time step
		dVel[index].x = vNewx;
		dVel[index].y = vNewy;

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