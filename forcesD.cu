#include <cuda.h>
#include "math.h"
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include "SPH2DCPPCuda.h"
#include <iostream>

//__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho, double2* oldPos,double2* oldVel,int* sortedColor, double2* dXSPHVelTemp,double2* massRadius,double* pRho,int* cellStart,int* cellEnd,const paramsType* params);
__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho, double2* dXSPHVelTemp, struct particleStructure* pparticles, struct paramsType* params);

__global__ void forcesD(struct particleStructure* pparticles, struct paramsType* pparams) {

	int index = blockIdx.x*blockDim.x+threadIdx.x;
		
	if (index >= (*pparams).nTotal) return;

//	if (colorSorted[index]==0) return;  //its a boundary particle


	//read primary particle data - this is sorted data
	double posX = pparticles->sortedX[index];
	double posY = pparticles->sortedY[index];
	double velX = pparticles->sortedVx[index];
	double velY = pparticles->sortedVy[index];
	double rho  = pparticles->sortedRho[index]; 
	
	//get address in grid
	int tempX = floor((posX-(*pparams).globalOriginX)/(*pparams).cellSize);
	int tempY = floor((posY-(*pparams).globalOriginY)/(*pparams).cellSize);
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
			double2 dXSPHVelTemp = {0,0};
			forcesTemp = forcesInCell(neighboor,index,posX,posY,velX,velY,rho,&dXSPHVelTemp,pparticles,pparams);
			forces.x += forcesTemp.x;
			forces.y += forcesTemp.y;
			dXSPHVelTotal.x += dXSPHVelTemp.x;
			dXSPHVelTotal.y += dXSPHVelTemp.y;
		}
		}
			}

	}
	
	//write new forces back to original unsorted position
	int originalIndex = pparticles->gridParticleIndex[index];

	pparticles->fx[originalIndex] = forces.x;  //{x,y} //check sign
	pparticles->fy[originalIndex] = forces.y;  //{x,y}

	pparticles->XSPHVelX[originalIndex] = dXSPHVelTotal.x;
	pparticles->XSPHVelY[originalIndex] = dXSPHVelTotal.y;
	
	return;
}


// loop over the particles in the host cell and surrounding cells; compute density
//__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho,double2* posSorted,double2* velSorted,int* colorSorted, double2* dXSPHVelTemp,double2* massRadius,double* pRhoSorted,int* cellStart,int* cellEnd,const paramsType* params) {
__device__ double2 forcesInCell(int2 neighboor,int index,double posX,double posY,double velX, double velY, double rho, double2* dXSPHVelTemp, struct particleStructure* pparticles, struct paramsType* pparams) {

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

			double pos2X = pparticles->sortedX[ind1];  //get position of sending particles
			double pos2Y = pparticles->sortedY[ind1];
			double dx    = (posX-pos2X);
			double dy    = (posY-pos2Y);
			double rSq   = dx*dx+dy*dy;
			
			if (rSq<(*pparams).h2) {  //if they are close enough, proceede
				
			double dist  = sqrt(rSq);  //expensive but necessary
			double unx   = dx/dist;    //pointing toward primary particle
			double uny   = dy/dist;
			double m2    = pparticles->mass[0];
			double rho2  = pparticles->sortedRho[ind1]; //rho of sender
			
			double rhoBarAB = (rho+rho2)/2;  //needed for XSPH & others; so compute once here

			//two ways to compute the pressure
			//pi = k(rhoi-rhoo)
			//Tait's equation
			//vf is really the max velocity of the fluid; it is related to the stiffness of the fluid
			//the variable vf is used here for the k constant in the first pressure relation

#if 0
			///first method of computing the pressure////////////////
			///Method appears in Mullers paper.      ////////////////
			double pres  = (*params).vf*(rho-(*params).rRef);	/////
			double pres2 = (*params).vf*(rho2-(*params).rRef);	/////
			/////////////////////////////////////////////////////////
#endif


#if 1
			///second method of computing the pressure - Tait's Equation//////////////////////////
			///vf influences the value of B														//
			double temp = rho/(*pparams).rRef;  //build up 7th power; note: ignore params.gamma	//
            double tempsq = temp*temp;															//
			double temp7 = tempsq*tempsq*tempsq*temp;											//

			double B = (*pparams).tenVMaxSq/(rho*7);
			double pres = B*(temp7-1);															//
			pres = abs(pres);																	//
																								//
			double temp2   = rho2/(*pparams).rRef;  //build up 7th power; note: ignore params.gamma//
            double temp2sq = temp2*temp2;														//
			double temp27  = temp2sq*temp2sq*temp2sq*temp2;										//
			             B = (*pparams).tenVMaxSq/(rho2*7);
			double pres2 = B*(temp27-1);														//
			pres2 = abs(pres2);																	//
			//////////////////////////////////////////////////////////////////////////////////////
#endif

#if 0
			///Muller and Bindel Version of pressure forces///////////////////////////////////////////////////////////////
			//fpressurei = -sum(mj (pi+pj)/(2 rhoj) delW wrt to sending coordinate										//
			//																											//
			double fp = m2*(pres+pres2)/(2.0*rho2)*(*params).constPressure*((*params).h-dist)*((*params).h-dist);       //
			//////////////////////////////////////////////////////////////////////////////////////////////////////////////
#endif

			
#if 0
			//adapted to Weakly compressible SPH for free surface flows////////////////////////////////////////////////////////
			double fp = m2*(pres/(rho*rho)+pres2/(rho2*rho2))*(*params).constPressure*((*params).h-dist)*((*params).h-dist);//
			///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
#endif


#if 0
			//Desbrun and Gascuel, "Smoothed Particles: A new paradigm for animating high deformable bodies"//////////////
			//fpi = -mi sum mj*(Pi/rhii^2+Pj/rhoj^2)delW
			double fp = m2*m2*(pres/(rho*rho)+pres2/(rho2*rho2))*(*params).constPressure*((*params).h-dist)*((*params).h-dist);
#endif


# if 0
			///add the pressure in the direction of the unit normal//
			forces.x += fp*unx;                                    //
			forces.y += fp*uny;                                    //
			/////////////////////////////////////////////////////////
#endif

#if 0
			//Viscous force
			double kernelInfluence = (*params).constViscosity*((*params).h-dist);
			double dvx = velSorted[ind1].x-velX;	//Note: this dvx is vj-vi; opposite of the dx above
			double dvy = velSorted[ind1].y-velY;	//Note: this dvx is vj-vi; opposite of the dx above
			double vMag = sqrt(dvx*dvx+dvy*dvy);
			double uvx = dvx/vMag;					//this unit normal points in the direction of the senders reletive velocity
			double uvy = dvy/vMag;					//the force acts in that direction as well
#endif

#if 0
			///Muller and Bindel Version of viscous force/////////////////
			double vForceX = m2*(*params).mu*m2*dvx/rho2*kernelInfluence;	//
			double vForceY = m2*(*params).mu*m2*dvy/rho2*kernelInfluence;	//
			//////////////////////////////////////////////////////////////
#endif



#if 0
			//weakly compressible SPH for free surface flows version of viscous force/////////
			//alpha is imported as mu														//
			//cs is hard coded as 0.01														//
			//epsilon is hard coded as 0.01													//
			double nu = 2*(*params).mu* (*params).h*0.01/(rho+rho2);						//
			double numerator = dvx*dx+dvy*dy;												//
			double PIab = -nu*(numerator/(rSq+0.01*(*params).h*(*params).h));				//
			double vForceX = m2*uvx*PIab*kernelInfluence;									//
			double vForceY = m2*uvy*PIab*kernelInfluence;									//
			//////////////////////////////////////////////////////////////////////////////////
#endif




#if 1
			//XSPH velocity smoothing/////////////////////////////////////
			//Directly from Monaghan//
			//only sum over unconstrained particles; not boundary particles
			int originalIndex = pparticles->gridParticleIndex[index];
			
			double epsilon = 0.1;  //from Monaghan
			double diffSq  = (*pparams).h2-rSq;
			double commonInfluence = epsilon*m2/rhoBarAB*(*pparams).constDensity*(diffSq*diffSq*diffSq);
			double dvxM        = pparticles->sortedVx[ind1]-velX;	//The M is for monaghan
			double dvyM        = pparticles->sortedVy[ind1]-velY;	//
			if (originalIndex<pparams->nFree) {
			(*dXSPHVelTemp).x += commonInfluence*dvxM;
			(*dXSPHVelTemp).y += commonInfluence*dvyM;
			}

#endif


#if 1
			//Monaghan 1994 Simulating Free Surface Flows With SPH////////////////////////////////////////////////////////
			double pressureTerm = pres/(rho*rho)+pres2/(rho2*rho2);//


			//from Monaghan 1994, Simulating free surface flows with SPH
			//This version has no free parameters
			//eta, and alpha are typically chosen as defined
			//appriximate coefficient of viscosity is alpha*h*c, where h is the smoothing length
			//(condition) ? [true path] : [false path];
			//AAB = Aa-Ab


			double dirVel = dvxM*dx+dvyM*dy;
			double etaSq  = ((*pparams).h/10)*((*pparams).h/10);
			double alpha  = 0.01;
			//  double rhoBarAB = (rho+rho2)/2;  //computed above
			double muAB   = (*pparams).h*dirVel/(rSq+etaSq);
			double piAB   = (dirVel<0) ? -alpha*10*(*pparams).vf*muAB/rhoBarAB : 0;

			//we will apply the pressure kernel from Muller normalized to 2D
			double kernelInfluence = -pparams->constPressure*(pparams->h-dist)*(pparams->h-dist);  //check negative sign; its the gradient with respect to A
				
			double amplitude = -m2*(pressureTerm+piAB)*kernelInfluence;
			double accelX = amplitude*unx;  //This is an acceleration
			double accelY = amplitude*uny;
			forces.x += accelX;
			forces.y += accelY;


			//gradient in the tangential direction is 0, since the smoothing function is symmetric in theta
			//gradient acts in radial direction.  The result must be broken up using the unit normal


#endif



//			forces.x += vForceX;
//			forces.y += vForceY;

			}  //end forces for free particle senders

			else  //LJ forces for constrained particles
			{


#if 0
				//p1 > p2
				//typical (4,2) also (12,6)

				//p1 is hard coded as 2, p2 hard coded as 1
				//this version is modified to provide force over a larger range of values
				double roor = (*params).h/dist;
				//double roorSq = roor*roor;
				double LJMagnitude = (*params).dLeonardJones*(roor*roor*roor*roor-roor*roor);
				forces.x += LJMagnitude*unx;
				forces.y += LJMagnitude*uny;

#endif

#if 0
				//gradual repulsive force
				double repulsiveMagnitude = (1-sqrt(dist/(*params).h))*rho;
				forces.x += repulsiveMagnitude*unx*1000;
				forces.y += repulsiveMagnitude*uny*1000;

#endif
};

			}; //end excluding self
			}; //end looping over the cell
		};  //if start index is not empty
	
	return forces;
}