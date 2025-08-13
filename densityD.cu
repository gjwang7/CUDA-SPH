#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"

__device__ double densityInCell(int2 neighboor,int index,double posX,double posY,struct particleStructure* pparticles, struct paramsType* pparams);

__global__ void densityD(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;

	if (index >= (*pparams).nTotal) return;

	//read particle data - host particle
	double posX = pparticles->sortedX[index];  //these are sorted
	double posY = pparticles->sortedY[index];
	
	//get address in grid
	int tempX = floor((posX-(*pparams).globalOriginX)/(*pparams).cellSize);
	int tempY = floor((posY-(*pparams).globalOriginY)/(*pparams).cellSize);

	int2 gridPos = {tempX,tempY}; // grid position of host particle

	//examine neighbooring cells
	double density = 0;	//need density
	for (int y = -1;y<=1;y++) {
		int currentY = gridPos.y+y;
		if ((currentY>-1) && (currentY<(*pparams).nCellsY)) {

		for (int x = -1;x<=1;x++) {
			int currentX = gridPos.x+x;
			if ((currentX>-1) && (currentX<(*pparams).nCellsX)) {
			int2 neighboor = {currentX,currentY};  //2D index in grid
			density += densityInCell(neighboor,index,posX,posY,pparticles,pparams);
			}
		}
		}
	}
	
	//write new density back to original unsorted position
	//int originalIndex = dGridParticleIndex[index];
	//pRho[originalIndex] = density;

	//write the density to the sorted position to be used later in the forces routine

#if 1 //limit the denisty
	if (density>6.0*(*pparams).rRef)
	{
		density = 6.0*(*pparams).rRef;
		//printf("corrected density");
	}
#endif
	
	pparticles->sortedRho[index] = density;
	
	return;
}


// loop over the particles in the host cell and surrounding cells; compute density
//__device__ double densityInCell(int2 neighboor,int index,double posX,double posY,double2* dPosSorted,double2* massRadius,int* cellStart,int* cellEnd, struct paramsType* pparams) {
__device__ double densityInCell(int2 neighboor,int index,double posX,double posY,struct particleStructure* pparticles, struct paramsType* pparams) {

	//compute 1D hash value
	int hash = neighboor.y*(*pparams).nCellsX+neighboor.x;

	int startIndex = pparticles->cellStart[hash];
	double density = 0;
	if (startIndex != 0xffffffff) {
		int endIndex = pparticles->cellEnd[hash];
		
		for (int ind1 = startIndex; ind1 < endIndex; ind1++) {
			//remember to include self density
			double pos2X = pparticles->sortedX[ind1];  //get position of sending particles
			double pos2Y = pparticles->sortedY[ind1];
			double m2    = pparticles->mass[0];  //mass; right now these are identical  for all particles
			//compute density;  We use Monaghan's formulation with Muller's skPoly6 smoothing kernel normalized to 2D
			//The kernel is W = 
			double rSq = (posX-pos2X)*(posX-pos2X)+(posY-pos2Y)*(posY-pos2Y);
			double diffSq = (*pparams).h2-rSq;
			if (diffSq>0) {
				density += m2*(*pparams).constDensity*(diffSq*diffSq*diffSq);};

		};  //end the for loop
	};//end the if statement
	
	return density;}