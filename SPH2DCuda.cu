//the cuda particles example, included in the SDK, was used as a reference
//the algorithms presented here were developed for this particular implmentation


#include "stdafx.h"
#include <stdio.h>
#include <vector>
#include <cuda.h>
#include <cuda_runtime.h>
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include "exportSystem.h"
#include "moveDataToGPU.h"
//#include <omp.h>


//note: had to modify C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v4.2\bin\nvcc.profile to get open mp working
//added "/openmp" with quotes in INCLUDE statement
#include "thrust/sort.h"
#include "thrust/device_vector.h"


#include <time.h>
//#include "SPH2DCuda.h"

#define threadsPerBlock 128

#define timeComponents (0)


/*

__global__ void convectDFirstTime(double2* dPos, double2* massRadius, double2* dVelHalf, double2* dVel, double2* dXSPHVel, double2* dforces, const paramsType* params);
__global__ void convectD(double2* dPos, double2* massRadius, double2* dVelHalf, double2* dVel, double2* dXSPHVel, double2* dforces, const paramsType* params);

*/

__global__ void moveConstrainedParticlesD(struct particleStructure* pdParticles, struct paramsType* dParams, kinematicsFunctionStructure* dKinematicsFunction);



__global__ void initializeDensity(struct particleStructure* pdParticles, struct paramsType* dParams);
__global__ void computeAllPairs(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void updateVelocityWithXSPH(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void updateVelocity(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void updatePositionFreeParticles(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void updateDensity(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void reinitializeDensity(struct particleStructure* pdParticles,struct paramsType* pdParams);
__global__ void moveFilteredDensityToDensity(struct particleStructure* pdParticles, struct paramsType* dParams);

void SPH2DCuda(particleStructure* particles, paramsType* params, std::vector<kinematicsFunctionStructure>* kinematicsFunction, char* outputDir)
{

	int test0 = 1;  //rudimentary testing



#if timeComponents
	cudaEvent_t start[7];
	cudaEvent_t stop[7];
	float cudaTime[7];
	for (int ind1 = 0;ind1<7;ind1++){
		cudaEventCreate(&start[ind1]);
		cudaEventCreate(&stop[ind1]);
	
#else
#endif
#if 0
	cudaEvent_t start, stop;
	float cudaTime;
	cudaEventCreate(&start);
	cudaEventCreate(&stop);
	cudaEventRecord(start,0);  //begin global timing
#endif

	cudaEvent_t tStart, tStop;
		cudaEventCreate(&tStart);
		cudaEventCreate(&tStop);
		cudaEventRecord(tStart);
		float elapsedTime;



	int smemSize                = (threadsPerBlock+1)*sizeof(int);
	int nTotal                  = params->nTotal;  //number of particles
    int numberBlocks            = (nTotal % threadsPerBlock != 0) ? (nTotal/threadsPerBlock+1) : (nTotal/threadsPerBlock); //if condt ? outTrue : outFalse
    int numberBlocksFree        = (params->nFree % threadsPerBlock != 0) ? (nTotal/threadsPerBlock+1) : (nTotal/threadsPerBlock); //if condt ? outTrue : outFalse

	int nC                      = params->nConstrained;  //number of constrained particles
    int numberBlocksConstrained = (nC % threadsPerBlock != 0) ? (nC/threadsPerBlock+1) : (nC/threadsPerBlock); //if condt ? outTrue : outFalse

	int nT                      = params->nTime; //number of time steps
	int storageStride           = params->storageStride;
	int nStrides                = nT/storageStride;  //integer division implies floor();

	
	//define the # forces acting on the free particles 
	//in standard simulation, boundary particles administer forces as free particles
	//in Leonard-Jones type forces from boundary particles are handeled differently
	params->nFreeParticleForceDomain = params->nTotal;

	params->nFunctions  = (*kinematicsFunction).size(); //store the number of kinematics functions
	
	//precompute some constants used in the kernels, derived in Mathematica, and in Bindell.  Muller in 2D
	//the kernels as used are:
	//density   - 4/(pi h^8)*(h^2-r^2)^3
	//pressure  - -30/(h^5*pi)*(h-r)^2
	//viscosity - 40/(h^5*pi)*(h-r)

	double h   = particles->radius[0]*2;  //all particles must have the same radius, this is radious[0]
	double h2  = h*h;
	double h8  = h2*h2*h2*h2;
	double const1         =  4.0/(3.141592654*h2);  //poly6 2D              - verified
	double constPressure  =  (30.0/(3.1415926535*h2*h2*h));
	double constViscosity =  40.0/(3.1415926535*h2*h2*h);
	double quartic        =  1/(7*3.141592654*h2);      //Liu normalized to h=1;
	double quarticD       = -60/(7*3.141592654*h2*h);  //Liu derivative
	double spikyImprovedD = -12/(3.141592654*h*h*h);

	params->h  = h;
	params->h2 = h2;
	params->h8 = h8;
	params->constDensity   = const1;
	params->constPressure  = constPressure;
	params->constViscosity = constViscosity;
	params->tenVMaxSq      = (10*params->vf)*(10*params->vf);
	params->dLeonardJones  = 2*params->vf*params->vf;
	params->ind1           = 0;  //time step
	params->quartic        = quartic;
	params->quarticD       = quarticD;
	params->spikyImprovedD = spikyImprovedD;
	
	//make device pointers
	struct particleStructure *pdParticles                    = 0;  //device particles; 
	struct particleStructure *pdParticlesHostMirror          = new struct particleStructure;  //resides on host, contains device pointers
	struct paramsType* pdParams                              = 0;  //device parameters
	struct kinematicsFunctionStructure *pdKinematicsFunction = 0;  //device kinematics
		
	//allocate memory and transfer data to GPU

	moveDataToGPU(particles, params, kinematicsFunction, &pdParticles, &pdParams, &pdKinematicsFunction, &pdParticlesHostMirror);

		
	//first, get constrained particles to their proper location
	//and reset the device time

	//moveConstrainedParticlesD increments the GPU copy of ind1
 	moveConstrainedParticlesD<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams,pdKinematicsFunction);
	cudaMemcpy(pdParams,params,sizeof(paramsType),cudaMemcpyHostToDevice); //reset the time (ind1)

	//initialize density and pressure
   	initializeDensity<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);     //compute
	//cudaDeviceSynchronize();

	//cudaMemcpy(particles->density,pdParticlesHostMirror->sortedRho,nTotal*sizeof(double),cudaMemcpyDeviceToHost);  //copy back and verify

    //enter loop
	for (int ind1 = 0;ind1<nStrides;ind1++)
	{

				for (int ind2 = 0;ind2<storageStride;ind2++) 
				{

				 if (ind2%100==0) {
					 cudaEventRecord(tStop); 
					 cudaEventSynchronize(tStop);
					  cudaEventElapsedTime(&elapsedTime, tStart, tStop);
					  printf("%03d steps took %f ms; %f ms/step \n",ind2,elapsedTime,elapsedTime/100);
				 cudaEventRecord(tStart);}  //status update

#if timeComponents
			cudaEventRecord(start[0],0); 
#endif

			
#if timeComponents
			cudaEventRecord(stop[0],0);
			cudaEventSynchronize(stop[0]);
#endif


#if timeComponents
			cudaEventRecord(start[1],0); 
#endif


#if timeComponents
			cudaEventRecord(stop[1],0); 
			cudaEventSynchronize(stop[1]);
#endif


#if timeComponents
			cudaEventRecord(start[2],0); 
#endif

#if timeComponents
			cudaEventRecord(stop[2],0); 
			cudaEventSynchronize(stop[2]);
#endif


/////////////////Enter All Pairs Computation//////////////////////////////////////////////
#if timeComponents																		//
			cudaEventRecord(start[3],0);												//
#endif																					//

			computeAllPairs<<<numberBlocks,threadsPerBlock>>>(pdParticles, pdParams);	//

 #if timeComponents																		//
			cudaEventRecord(stop[3],0);													//
			cudaEventSynchronize(stop[3]);												//
#endif																					//
//////////////////////////////////////////////////////////////////////////////////////////
						
			
////////////////COMPUTE XSPH INFLUENCE, MOVE PARTICLES, UPDATE VELOCITY, UPDATE DENISTY////////////////////
#if timeComponents
			cudaEventRecord(start[5],0); 
#endif
			updateVelocityWithXSPH<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);
			updateVelocity<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);
			updatePositionFreeParticles<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);
			updateDensity<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);

			//move the boundary
			//we only need to cover the constrained particles
			//THE FREE PARTICLES HAVE MOVED, SO THE CONSTRAINED PARTICLES MUST BE MOVED
			//BEFORE ANY OTHER COMPUTATIONS BASED ON DISTANCE (SMOOTHING KERNELS) ARE COMPUTED
			//if (numberBlocksConstrained>0)
			//moveConstrainedParticlesD<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams,pdKinematicsFunction);
			
#if timeComponents
			cudaEventRecord(stop[5],0); 
			cudaEventSynchronize(stop[5]);
#endif
			cudaDeviceSynchronize();

			if (ind2%20==0) {
				//DENSITY FILTERING MUST TAKE PLACE HERE
				reinitializeDensity<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);
				moveFilteredDensityToDensity<<<numberBlocks,threadsPerBlock>>>(pdParticles,pdParams);
			}

//////////////////////////////////////////////////////////////////////////////////////////////////////////







#if timeComponents
			cudaEventRecord(start[4],0); 
#endif

			 #if timeComponents
			cudaEventRecord(stop[4],0); 
			cudaEventSynchronize(stop[4]);
#endif

			
			
//if (test0!=1)			cudaMemcpy(particles->density,pdParticlesHostMirror->sortedRho,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
			//printf("value of density %f\n",particles->density[0]);

		
			//copy back and display
			cudaDeviceSynchronize();
//if (test0!=1)			cudaMemcpy(particles->density,pdParticlesHostMirror->sortedRho,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
			//printf("value of density %f\n",particles->density[0]);


			//copy back and display
			cudaDeviceSynchronize();
//if (test0!=1)			cudaMemcpy(particles->density,pdParticlesHostMirror->sortedRho,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
			//printf("value of density %f\n",particles->density[0]);
			
					} //close for loop for strides



//					int tNum = omp_get_thread_num();
//					printf("thread %d finished GPU section\n",tNum);
			//	} //close omp GPU section

//#pragma omp section
//				{ //file export section

			 
		//TO Do:
			 //implement uint

			 //long term:
			 //use shared memory in cell computations
			 //implement simultaneous fwrite and GPU compute
			 //
			
			//if mod(ind1,export) == 0
			//copy quantities back from GPU
			//exportSystem
			//if ((ind1%storageStride)==0) {
				#if timeComponents
					cudaEventRecord(start[6],0); 
				#endif
			
				cudaMemcpy(particles->x,pdParticlesHostMirror->x,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
				cudaMemcpy(particles->y,pdParticlesHostMirror->y,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
				cudaMemcpy(particles->vx,pdParticlesHostMirror->vx,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
				cudaMemcpy(particles->vy,pdParticlesHostMirror->vy,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
				cudaMemcpy(particles->density,pdParticlesHostMirror->density,nTotal*sizeof(double),cudaMemcpyDeviceToHost);
			
			int	output = exportSystem(particles, ind1, params, outputDir);
				
			//refresh y-max bin limits;
			//This is tricky, because the memory is already allocated.  If the current max-y ends up being larger than the initial max-y, 
			//the array of cells will not be large enough to hold the new cells, and there will be a runtime memory exception.

			//The new value should be clamped to be equal to or smaller than the initial value.
			
			//The other quantities that need to be updated are 
			//dParams.nCellsY which relies on yMax-yMin
			//dParams.nCellsTotal

			#if timeComponents
			cudaEventRecord(stop[6],0); 
			cudaEventSynchronize(stop[6]);
			
			#endif

		//	int tNum = omp_get_thread_num();
		//	printf("thread %d finished File section\n",tNum);

			  //close file export section
			//}  //close omp sections

#if timeComponents
		
		for (int ind3 = 0;ind3<7;ind3++){
		cudaEventElapsedTime(&cudaTime[ind3], start[ind3], stop[ind3]);
		printf ("Time for the procedure: %d is %f ms\n", ind3,cudaTime[ind3]);}
#else
#endif
#if 0
			cudaEventRecord(stop,0); 
			cudaEventSynchronize(stop);
			cudaEventElapsedTime(&cudaTime, start, stop);
			std::cout<<"Elapsed time for "<<storageStride<<" steps = "<< cudaTime <<" (ms) ; estimated ms/step = "<<cudaTime/storageStride<<"\n";
			cudaEventRecord(start,0); 
#endif

	//end stride loop 

		}

		//free the GPU memory
		//it is probably freed upon exit

		

/*
		cudaFree(dPos);
		cudaFree(dmassRadius);
		cudaFree(dpRho);
		cudaFree(dVel);
		cudaFree(dVelHalf);
		cudaFree(dForce);
		cudaFree(dpColor);
		cudaFree(dpColorSorted);
		cudaFree(dParams);

		cudaFree(dSortedPos);
		cudaFree(dSortedVel);

		cudaFree(dsortedpRho);
		cudaFree(dXSPHVel);
		cudaFree(dGridParticleHash);
		cudaFree(dGridParticleIndex);
		cudaFree(dCellStart);
		cudaFree(dCellEnd);
		cudaFree(dInd1);

		*/

 //end time loop

	return;
}

