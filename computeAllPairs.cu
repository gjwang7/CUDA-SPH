#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

__device__ double poly6(double cd, double r);
__device__ double spikyImprovedD(double cd, double r);
__device__ double computePressure(double rhoi, double rhoRef, double tenVMaxSq);

__global__ void computeAllPairs(struct particleStructure* pparticles, struct paramsType* pparams) {

	//SEVERAL NECESSARY PARAMETERS
	int index        = blockIdx.x*blockDim.x+threadIdx.x;
	double h         = pparams->h;  //smoothing lenght
	double hSq       = pparams->h2; 
	double epsilon   = pparams->epsilon;  //XSPH
	double constantSpikyImprovedD = pparams->spikyImprovedD;
	double constantPoly6          = pparams->constDensity;
	double mu        = pparams->mu;
	double viscoBeta = pparams->viscoBeta;
	double mj        = pparticles->mass[0];
	double rhoRef    = pparams->rRef;
	double tenVMaxSq = pparams->tenVMaxSq;

	int nTotal = (*pparams).nTotal; //total number of particles

	if (index >= nTotal) {
		return;}

	//POPULATE RECEIVING PARTICLE VALUES	
	double xi        = pparticles->x[index];  //create thread local receivers
	double yi        = pparticles->y[index];
	double vxi       = pparticles->vx[index];
	double vyi       = pparticles->vy[index];
	double rhoi      = pparticles->density[index];
	double pressurei = computePressure(rhoi,rhoRef,tenVMaxSq);
	
	//INITIALIZE QUANTITIES TO BE CALCULATED
	pparticles->fx[index]           = 0;
	pparticles->fy[index]           = 0;
	pparticles->sorteddRhodt[index] = 0;
	pparticles->XSPHVelX[index]     = 0;
	pparticles->XSPHVelY[index]     = 0;

	for (int ind2 = 0; ind2 < nTotal; ind2++) {

				double xj   = pparticles->x[ind2]; //Sending particle posititon
				double yj   = pparticles->y[ind2];
				double dx   = xi-xj;     //difference between receiver pos and sender pos
				double dy   = yi-yj;
				double rSq  = dx*dx+dy*dy;
				
				if ((rSq<hSq)&&(rSq>0))  //close enough to interact, but not with self
				{
					//QUANTITIES USED IN MANY ROUTINES
					double dist      = sqrt(rSq);
					double rOh       = dist/h;
					double dvxij     = vxi-pparticles->vx[ind2];
					double dvyij     = vyi-pparticles->vy[ind2];
					double rhoj      = pparticles->density[ind2];
					double pressurej = computePressure(rhoj,rhoRef,tenVMaxSq);

					//DV/DT
					double normalizedGradientInfluence = 1/dist*spikyImprovedD(constantSpikyImprovedD,rOh);
					double vMorTiInner = mj*2*mu/(rhoi*rhoj)*normalizedGradientInfluence;
                    double vTiX = vMorTiInner*dvxij;
					double vTiY = vMorTiInner*dvyij;

					double dirVel = dvxij*dx+dvyij*dy;
					double rhoBarij   = (rhoi+rhoj)/2;  //used in XSPH as well
					if (dirVel<0)
					{
						double hOriginal  = h/2;
						double muij       = hOriginal*dirVel/(rSq+0.01*hOriginal*hOriginal);  //should it be h/2 ?
						double addedVisco = mj*viscoBeta*muij*muij/rhoBarij*normalizedGradientInfluence;
						vTiX += addedVisco*dx;
						vTiY += addedVisco*dy;
					}  //END CHECKING DIRECTED VELOCITY

					double sharedTerm = mj*(pressurei/(rhoi*rhoi)+pressurej/(rhoj*rhoj))*normalizedGradientInfluence;

					double term1X = sharedTerm*dx;
					double term1Y = sharedTerm*dy;

					pparticles->fx[index] += -term1X+vTiX;
					pparticles->fy[index] += -term1Y+vTiY;

					//DRho/DT
					pparticles->sorteddRhodt[index] += mj*normalizedGradientInfluence*dirVel;  //to use recycled values
					//pparticles->sorteddRhodt[index] += mj*1/dist*spikyImprovedD(constantSpikyImprovedD,rOh)*dirVel; //to use alternative kernel

					//XSPH
					double mutualInfluence = epsilon*mj/rhoBarij*poly6(constantPoly6,rOh);
					pparticles->XSPHVelX[index] += -mutualInfluence*dvxij;  //dxvij = -dvxji; dvxji is call for in the definition
					pparticles->XSPHVelY[index] += -mutualInfluence*dvyij;  //dxvij = -dvxji; dvxji is call for in the definition

				} //END CHECKING CLOSENESS

			}  //END LOOPING OVER SHARED ARRAYS

	return;
	}
	
	
__device__ double poly6(double cd, double rOh) {
	//kernel is only valid for [0 <= r <= h]
	//cd -  kernel coefficient
	//rOh - r/h 
	double rSqOhSq = rOh*rOh; //  (r^2/h^2)
	double W = cd*(1-rSqOhSq)*(1-rSqOhSq)*(1-rSqOhSq);  //kernel influence
	return W;
}


__device__ double spikyImprovedD(double cd, double rOh) {
	//kernel is only valid for [0 <= r <= h]
	//cd -  kernel coefficient
	//rOh - r/h 
	double W = cd*(1-rOh);  //kernel influence
	return W;
}

__device__ double computePressure(double rho, double rhoRef, double tenVMaxSq) {
	//Equation of State
	double temp   = rho/rhoRef;
	double tempSq = temp*temp;
	double temp7  = tempSq*tempSq*tempSq*temp;
	double B      = tenVMaxSq*rhoRef/7;
	double pres   = B*(temp7-1);
	
	return pres;
}
