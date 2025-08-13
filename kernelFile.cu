#include <cuda.h>
#include "cuda_runtime.h"
#include "math.h"


__global__ void kernelFile(int* dnTotal)


{

dnTotal[0] = threadIdx.x;

__syncthreads();

return;
}


