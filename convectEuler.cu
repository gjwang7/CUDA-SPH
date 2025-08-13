#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"

__global__ void convectEuler(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index<(*pparams).nFree){  //only operate over free particles
		//the accelerations are stored; simply add gravity to the y-dir
		//add the XSPH component

	//F = m a;
	//a = F/m


		double accelX = pparticles->fx[index];
		double accelY = pparticles->fy[index]+pparams->gravity;
		double dt     = pparams->dt;

		double vNewx  = pparticles->vx[index]+accelX*dt;  //this is only used to compute the accelerations
		double vNewy  = pparticles->vy[index]+accelY*dt;  //this is only used to compute the accelerations
		
		double cSq = (0.2*(*pparams).vf)*(0.2*(*pparams).vf);
		
#if 1  //limit the velocity to k*speed of sound
		if (vNewx*vNewx+vNewy*vNewy > cSq) {
			double vmag = sqrt(vNewx*vNewx+vNewy*vNewy);
			double ux = vNewx/vmag;
			double uy = vNewy/vmag;
			vNewx = ux*(0.5*(*pparams).vf);
			vNewy = uy*(0.5*(*pparams).vf);
		}

#endif

		//store the updated velocity
		pparticles->vx[index] = vNewx;
		pparticles->vy[index] = vNewy;

#if 0
		pparticles->x[index]  += (vNewx)*dt;  //check sign
		pparticles->y[index]  += (vNewy)*dt;
#endif

#if 1
		//store the updated position at integer time step
		//implement XSPH velocity diffusion, see: Monaghan SPH for free surface flows
		pparticles->x[index]  += (vNewx+pparticles->XSPHVelX[index])*dt;  //check sign
		pparticles->y[index]  += (vNewy+pparticles->XSPHVelY[index])*dt;
#endif

#if 0
		//store the updated position at integer time step
		dPos[index].x  += dVelHalf[index].x*dt;
		dPos[index].y  += dVelHalf[index].y*dt;
#endif



	}
	return;
}