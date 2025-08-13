#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include "stdio.h"

__device__ double dRhoInCell(int2 neighboor,int index,double posX,double posY,double velxi,double velyi,struct particleStructure* pparticles, struct paramsType* pparams);

__global__ void computedRhodt(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index >= (*pparams).nTotal) return;

	//read particle data - host particle
	double posXi = pparticles->sortedX[index];  //these are sorted
	double posYi = pparticles->sortedY[index];
	double velxi = pparticles->sortedVx[index];
	double velyi = pparticles->sortedVy[index];

	//get address in grid
	int tempX = floor((posXi-(*pparams).globalOriginX)/(*pparams).cellSize);
	int tempY = floor((posYi-(*pparams).globalOriginY)/(*pparams).cellSize);

	int2 gridPos = {tempX,tempY}; // grid position of host particle

	//examine neighbooring cells
	double dRho = 0;	//need density
	for (int y = -1;y<=1;y++) {
		int currentY = gridPos.y+y;
		if ((currentY>-1) && (currentY<(*pparams).nCellsY)) {

		for (int x = -1;x<=1;x++) {
			int currentX = gridPos.x+x;
			if ((currentX>-1) && (currentX<(*pparams).nCellsX)) {
			int2 neighboor = {currentX,currentY};  //2D index in grid
			dRho += dRhoInCell(neighboor,index,posXi,posYi,velxi,velyi,pparticles,pparams);
			}
		}
		}
	}
	
#if 0 //limit the denisty
	if (newDensity>6.0*(*pparams).rRef)
	{
		newDensity = 6.0*(*pparams).rRef;
		//printf("corrected density");
	}
#endif

	//write drhodt to sorted position
	pparticles->sorteddRhodt[index] = dRho;


	//printf("dRho %f\n",dRho);
	//printf("pparams->quarticD %f\n",pparams->quarticD);
	
	
	return;
}


// loop over the particles in the host cell and surrounding cells; compute density
//__device__ double densityInCell(int2 neighboor,int index,double posX,double posY,double2* dPosSorted,double2* massRadius,int* cellStart,int* cellEnd, struct paramsType* pparams) {
__device__ double dRhoInCell(int2 neighboor,int index,double posXi,double posYi, double velxi,double velyi,struct particleStructure* pparticles, struct paramsType* pparams) {

	//compute 1D hash value
	int hash = neighboor.y*(*pparams).nCellsX+neighboor.x;

	int startIndex = pparticles->cellStart[hash];
	double drdt = 0;
	if (startIndex != 0xffffffff) {
		int endIndex = pparticles->cellEnd[hash];
		
		for (int ind1 = startIndex; ind1 < endIndex; ind1++) {
			//no reason to include self in drhodt
			double posXj = pparticles->sortedX[ind1];  //get position of sending particles
			double posYj = pparticles->sortedY[ind1];
			double m2    = pparticles->mass[0];  //mass; right now these are identical  for all particles
			//compute density;  We use Monaghan's formulation with Muller's skPoly6 smoothing kernel normalized to 2D
			//The kernel is W = 
			double dxij   = (posXi-posXj);
			double dyij   = (posYi-posYj);

			double rSq    = dxij*dxij+dyij*dyij;
			double diffSq = (*pparams).h2-rSq;
			if (diffSq>0) {
				if (rSq>0) {
				double vxj = pparticles->sortedVx[ind1];
				double vyj = pparticles->sortedVy[ind1];

				double dvxij = velxi-vxj;
				double dvyij = velyi-vyj;

				double dist  = sqrt(rSq);
				double rOh   = dist/pparams->h;
				double rOhSq = rOh*rOh;

				drdt        += m2*pparams->spikyImprovedD*(1-rOh)/dist*(dvxij*dxij+dvyij*dyij);

				/*
				int originalIndex = pparticles->gridParticleIndex[index];
				int originalInd1 = pparticles->gridParticleIndex[ind1];
				printf("host %d is close to %d %f %f %f \n",originalIndex, originalInd1,pparams->spikyImprovedD*(1-rOh), dist,drdt);	
				*/


			/*	if (dist == 0) {
				printf("drdt %f\n",drdt);
				printf("dist %f\n",dist);
				};
				*/

				}; //end checking not self
			

			}; //end checking closeness				
			

		};  //end the for loop
	};//end checking for populated cells
	
	return drdt;
}