#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

//__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho, double2* oldPos,double2* oldVel,int* sortedColor, double2* dXSPHVelTemp,double2* massRadius,double* pRho,int* cellStart,int* cellEnd,const paramsType* params);
__device__ double2 forcesInCell2(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho, double pressurei, struct particleStructure* pparticles, struct paramsType* params);

__global__ void computedVdt(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;
		
	if (index >= (*pparams).nTotal) return;

//	if (colorSorted[index]==0) return;  //its a boundary particle


	//read primary particle data - this is sorted data
	double posXi     = pparticles->sortedX[index];
	double posYi     = pparticles->sortedY[index];
	double velXi     = pparticles->sortedVx[index];
	double velYi     = pparticles->sortedVy[index];
	double rhoi      = pparticles->sortedRho[index];

	double pressurei = pparticles->sortedPressure[index];
	//get address in grid
	int tempX = floor((posXi-(*pparams).globalOriginX)/(*pparams).cellSize);
	int tempY = floor((posYi-(*pparams).globalOriginY)/(*pparams).cellSize);
	int2 gridPos = {tempX,tempY};

	//examine neighbooring cells
	double2  forcesTemp    = {0,0};	//need forces
	double2  forces        = {0,0};
	double2  dXSPHVelTotal = {0,0};

	for (int y = -1;y<=1;y++) {
		int newY = gridPos.y+y;
		if ((newY>-1) && (newY<(*pparams).nCellsY)) {

		for (int x = -1;x<=1;x++) {
			int newX = gridPos.x+x;
			if ((newX>-1) && (newX<(*pparams).nCellsX)) {
			int2 neighboor = {newX,newY};  //2D index in grid
			forcesTemp = forcesInCell2(neighboor,index,posXi,posYi,velXi,velYi,rhoi,pressurei,pparticles,pparams);
			forces.x += forcesTemp.x;
			forces.y += forcesTemp.y;
			}
		}
			}

	}
	
	//these are actually accelerations according to A. Vorobyev thesis
	//acceleration due to gravity is added at this point 
	//write new forces back to original unsorted position
	int originalIndex = pparticles->gridParticleIndex[index];
	pparticles->fx[originalIndex] = forces.x;  //{x,y} //check sign
	pparticles->fy[originalIndex] = forces.y+pparams->gravity;  //{x,y}

	return;
}


// loop over the particles in the host cell and surrounding cells; compute density
//__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho,double2* posSorted,double2* velSorted,int* colorSorted, double2* dXSPHVelTemp,double2* massRadius,double* pRhoSorted,int* cellStart,int* cellEnd,const paramsType* params) {
__device__ double2 forcesInCell2(int2 neighboor,int index,double posXi,double posYi,double velXi, double velYi, double rhoi, double pressurei, struct particleStructure* pparticles, struct paramsType* pparams) {

	//compute 1D hash value
	int hash = neighboor.y*(*pparams).nCellsX+neighboor.x;

	int startIndex = pparticles->cellStart[hash];
	double2 forces = {0,0};
	if (startIndex != 0xffffffff) {
		int endIndex = pparticles->cellEnd[hash];
		for (int ind1 = startIndex; ind1 < endIndex; ind1++) {
			//remember to exclude self-force; stay within desired domain
			if (ind1 != index) {
			//many SPH references cite pAB = pA - pB; where A is the primary particle.
			//following this convention we have
			//This gives a vector pointing from particle B to particle A


			double posXj = pparticles->sortedX[ind1];  //get position of sending particles
			double posYj = pparticles->sortedY[ind1];
			double dx    = (posXi-posXj);
			double dy    = (posYi-posYj);
			double rSq   = dx*dx+dy*dy;
			
			if (rSq<(*pparams).h2) {  //if they are close enough, proceede
			     if (rSq>0) { //this may be redundant
			double h         = pparams->h;
			double dist      = sqrt(rSq);  //expensive but necessary
			double dvxij     = velXi-pparticles->sortedVx[ind1];  //velocity of sending particle
			double dvyij     = velYi-pparticles->sortedVy[ind1];
			double rOh       = dist/h;
			double rOhSq     = rOh*rOh;
			double mj        = pparticles->mass[0];
			double rhoj      = pparticles->sortedRho[ind1]; //rho of sender
			double pressurej = pparticles->sortedPressure[ind1];


			double unx       = dx/dist;    //pointing toward primary particle
			double uny       = dy/dist;
			
			double normalizedGradientInfluence = 1/dist*(*pparams).spikyImprovedD*(1-rOh);


			double vMorTiInner = mj*2*(pparams->mu)/(rhoi*rhoj)*normalizedGradientInfluence;
			double vMorTiX     = vMorTiInner*dvxij;
			double vMorTiY     = vMorTiInner*dvyij;

			double vTix        = vMorTiX;  //it gets vTi regardless
			double vTiy        = vMorTiY;

			double dirVel      = dvxij*dx+dvyij*dy;  

			if (dirVel<0)   //it may get additional terms
			{
//				double muij        = h*dirVel/(rSq+0.01*h*h);
				double muij        = (h/2)*dirVel/(rSq+0.01*(h/2)*(h/2));
				double rhoBarij    = (rhoi+rhoj)/2;
				double secondTerm = mj*pparams->viscoBeta*muij*muij/rhoBarij*normalizedGradientInfluence;
			    vTix  += secondTerm*dx;  //already has 1/|rij| 
				vTiy  += secondTerm*dy;
			}

			double sharedTerm = mj*(pressurei/(rhoi*rhoi)+pressurej/(rhoj*rhoj))*normalizedGradientInfluence;
		    
			double term1X     = sharedTerm*dx;
			double term1Y     = sharedTerm*dy;


			//these are actually accelerations
					forces.x += -term1X+vTix;
					forces.y += -term1Y+vTiy;


			if(1){ //debug
				int receivingIndex = pparticles->gridParticleIndex[index];
				int sendingIndex = pparticles->gridParticleIndex[ind1];
				printf("%d \t %d \t %d \n",receivingIndex,sendingIndex,hash);	
			}



				/*
					int originalIndex = pparticles->gridParticleIndex[index];
					if (originalIndex==0)
					printf("host %d vtiy %10.10f term1Y %10.10f \n",originalIndex,vTiy, term1Y);	
					*/
/*
					int originalIndex = pparticles->gridParticleIndex[index];
					int originalInd1 = pparticles->gridParticleIndex[ind1];
					printf("host %d is close to %d %f %f %f \n",originalIndex, originalInd1,pressurei, dist,forces.y);	
*/
			}; //end excluding self
			}; //end checking closeness
			}; //end excluding self
			}; //end looping over the cell
		};  //if start index is not empty
	
	return forces;
}