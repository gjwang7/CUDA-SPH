//#include <stdio.h>
#include "stdafx.h"
#include <iostream>
#include <vector>
#include "SPH2DCPPCuda.h"
#include "readFile.h"



int readFile(int* nP,particleStructure* particles, paramsType* params, std::vector<struct kinematicsFunctionStructure>* kinematicsFunction, char* inputFile) {

	float temp;
	int iTemp;
	
	FILE * pFile;


	pFile = fopen(inputFile,"r");


	//read free particles
	fscanf_s(pFile,"%d",&nP[0],sizeof(iTemp));  //re-read number of free particles
	
	//read x values
	//write dummy values for the other values

	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp,sizeof(temp));
		particles->x[ind1] = temp;
	};

    //read y values
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp,sizeof(temp));
		particles->y[ind1] = temp;
	};

	/*****	NOT READING IN VELOCITY IN THIS VERSION*****  
    //read vx values
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->vx[ind1] = temp;
	};

	//read vy values
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->vy[ind1] = temp;
	};
	*/


	//read mass
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp,sizeof(temp));
		particles->mass[ind1] = temp;
	};
	
    //read radius
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp,sizeof(temp));
		particles->radius[ind1] = temp;
	};
	
    //read color
	for (int ind1=0;ind1<nP[0];ind1++){
		fscanf_s(pFile,"%d",&iTemp,sizeof(iTemp));
		particles->color[ind1] = iTemp;
	};

	//free particle parameters
	fscanf_s(pFile,"%f",&temp);
	params->vf = temp;  //maximum fluid velocity, used to determine sound speed; Tait's equation

	fscanf_s(pFile,"%f",&temp);
	params->mu = temp;  //viscosity

	fscanf_s(pFile,"%f",&temp);
	params->viscoBeta = temp;  //visco Beta

	fscanf_s(pFile,"%f",&temp);
	params->epsilon = temp;  //epsilon - XSPH epsilon

	fscanf_s(pFile,"%f",&temp);
	params->rRef = temp; //reference density



	//load constrained particles
	fscanf_s(pFile,"%d",&nP[1]);
	
	//read x-position
	for (int ind1=0;ind1<nP[1];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->x[nP[0]+ind1] = temp;
	};

    //read y-position
	for (int ind1=0;ind1<nP[1];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->y[nP[0]+ind1] = temp;
	};

    //read mass
	for (int ind1=0;ind1<nP[1];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->mass[nP[0]+ind1] = temp;
	};

    //read smoothing length
	for (int ind1=0;ind1<nP[1];ind1++){
		fscanf_s(pFile,"%f",&temp);
		particles->radius[nP[0]+ind1] = temp;
	};

    //read color
	for (int ind1=0;ind1<nP[1];ind1++){
		fscanf_s(pFile,"%d",&iTemp);
		particles->color[nP[0]+ind1] = iTemp;
	};

	//read kinematic functions: used as current = original+function
	fscanf_s(pFile,"%d",&iTemp);
	struct kinematicsFunctionStructure kinematicsTemp;
	if (iTemp==0) {
		kinematicsTemp.xFunctionType = 10;
		kinematicsTemp.yFunctionType = 10;
		kinematicsTemp.r1 = 1;
		kinematicsTemp.r2 = 2;
		(*kinematicsFunction).push_back(kinematicsTemp);
	}
		
	int ind1 = 0;
	while (iTemp != 0) {
		kinematicsTemp.xFunctionType = iTemp;

	if (iTemp == 0) //no more functions
		break;

	else if (iTemp == 1)     //unitStep - A*unitStep(t-B);   A; B;
	{	fscanf_s(pFile,"%f",&temp);
    		kinematicsTemp.p1x = temp;

		fscanf_s(pFile,"%f",&temp);
			kinematicsTemp.p2x = temp;
	
	}

	else if (iTemp == 2){ //linear   - A*t;               A
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1x = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2x = temp;}

	else if (iTemp == 3){ //sinusoidal - A*sin(2*pi*t*B+C); A; B; C
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1x = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2x = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p3x = temp;}

		else if (iTemp == 4) {//rotation - xpt, ypt, theta
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1x = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2x = temp;

		fscanf_s(pFile,"%f",&temp);
	    kinematicsTemp.p3x = temp;}
		else if (iTemp == 5) {
			fscanf_s(pFile,"%f", &temp);
			kinematicsTemp.p1x = temp;

			fscanf_s(pFile,"%f", &temp);
			kinematicsTemp.p2x = temp;
		}
		else if (iTemp == 6) {  //peregrine soliton
			fscanf_s(pFile,"%f", &temp); //a0
			kinematicsTemp.p1x = temp;

			fscanf_s(pFile,"%f", &temp); //l
			kinematicsTemp.p2x = temp;

			fscanf_s(pFile,"%f", &temp); //leadTime
			kinematicsTemp.p3x = temp;

			fscanf_s(pFile,"%f", &temp); //targetDistance
			kinematicsTemp.p4x = temp;

		}
				else if (iTemp == 7) {  //rotational peregrine soliton
			fscanf_s(pFile,"%f", &temp); //a0
			kinematicsTemp.p1x = temp;

			fscanf_s(pFile,"%f", &temp); //l
			kinematicsTemp.p2x = temp;

			fscanf_s(pFile,"%f", &temp); //leadTime
			kinematicsTemp.p3x = temp;

			fscanf_s(pFile,"%f", &temp); //targetDistance
			kinematicsTemp.p4x = temp;

			fscanf_s(pFile,"%f", &temp); //centerOfRotationX
			kinematicsTemp.p5x = temp;

			fscanf_s(pFile,"%f", &temp); //centerOfRotationY
			kinematicsTemp.p6x = temp;

			fscanf_s(pFile,"%f", &temp); //amplitude Factor
			kinematicsTemp.p7x = temp;

			fscanf_s(pFile,"%f", &temp); //bias angle
			kinematicsTemp.p8x = temp;


		}

		else if (iTemp == 10)     //Do nothing
	{ //no parameters
	}


	//y-function//
		fscanf_s(pFile,"%d",&iTemp);   //scan again for y function
		kinematicsTemp.yFunctionType = iTemp;
			if (iTemp == 1)     //unitStep - A*unitStep(t-B);   A; B;
	{	fscanf_s(pFile,"%f",&temp);
    		kinematicsTemp.p1y = temp;

		fscanf_s(pFile,"%f",&temp);
			kinematicsTemp.p2y = temp;
	
	}

	else if (iTemp == 2){ //linear   - A*t;               A
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1y = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2y = temp;}

	else if (iTemp == 3){ //sinusoidal - A*sin(2*pi*t*B+C); A; B; C
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1y = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2y = temp;

			fscanf_s(pFile,"%f",&temp);
	    kinematicsTemp.p3y = temp;
}
	else if (iTemp == 4) {//rotation - xpt, ypt, theta
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1y = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2y = temp;

		fscanf_s(pFile,"%f",&temp);
	    kinematicsTemp.p3y = temp;
	}
	else if (iTemp == 5) { //recirculation
		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p1y = temp;

		fscanf_s(pFile,"%f",&temp);
		kinematicsTemp.p2y = temp;
	}
	else if (iTemp == 6) {  //peregrine soliton
			fscanf_s(pFile,"%f", &temp); //a0
			kinematicsTemp.p1y = temp;

			fscanf_s(pFile,"%f", &temp); //l
			kinematicsTemp.p2y = temp;

			fscanf_s(pFile,"%f", &temp); //leadTime
			kinematicsTemp.p3y = temp;

			fscanf_s(pFile,"%f", &temp); //targetDistance
			kinematicsTemp.p4y = temp;

		}



			else if (iTemp == 10)     //Do nothing
	{ //no parameters
	}
	
		fscanf_s(pFile,"%d",&iTemp);   //range 1
		kinematicsTemp.r1 = iTemp-1;  //convert from 1's based index to 0's based index

    	fscanf_s(pFile,"%d",&iTemp);   //range 2
        kinematicsTemp.r2 = iTemp-1;

		//store the result
		(*kinematicsFunction).push_back(kinematicsTemp);

	fscanf_s(pFile,"%d",&iTemp);
	ind1++; //increment the counter
			};




	//computational parameters
	fscanf_s(pFile,"%f",&temp);
	params->gravity = temp;

	fscanf_s(pFile,"%d",&iTemp);
	params->nTime = iTemp;

		fscanf_s(pFile,"%f",&temp);
	params->dt = temp;

		fscanf_s(pFile,"%d",&iTemp);
	params->storageStride = iTemp;

	fclose(pFile);




	return 0;
}