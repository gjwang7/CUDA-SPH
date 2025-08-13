#include <stdio.h>
#include "stdafx.h"
#include <iostream>
#include <vector>
#include "SPH2DCPPCuda.h"
#include "readFile.h"



int readNumberOfParticles(int* nP, char* inputFile) {

	
	
	
	float temp;
	int tempInt;
	
	
	FILE * pFile;

	pFile = fopen(inputFile,"r");
	
	fscanf_s(pFile,"%d",&nP[0]); //# free particles

	//skip over the quantities associated with free particles
	//these are x,y, mass, smoothing length - 4 items
	for (int ind1=0;ind1<4*nP[0];ind1++){
		fscanf_s(pFile,"%f",&temp);
	}
	
	for (int ind1=0;ind1<nP[0];ind1++) { //skip over color
	fscanf_s(pFile,"%d",&tempInt);
	}

	//skip over 5 parameters of free particles
	for (int ind1=0;ind1<5;ind1++){
		fscanf_s(pFile,"%f",&temp);
	}

	//read number of constrained particles
	fscanf_s(pFile,"%d",&nP[1]); //# free particles

    //that's all the information needed at this point
	fclose(pFile);


	return 0;
}