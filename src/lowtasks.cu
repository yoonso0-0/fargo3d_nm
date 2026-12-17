#define __NOPROTO
#define __GPU 

#include "fargo3d.h"

extern "C" void check_errors(const char *s) {
  #ifdef CUDACHECK
  cudaDeviceSynchronize();
  cudaError_t  cudaError = cudaGetLastError();
  const char *error; 
  error = cudaGetErrorString(cudaError);
  if(cudaError!=0) {
    printf("%s in %s\n",error, s);
    exit(EXIT_FAILURE);
  }
  #endif
}

extern "C" int DevMalloc(void **v,size_t size) {
  int status;
  status = cudaMalloc(v,size);
  if(status != 0) {
    printf("\n----------------------------------------------------");
    printf("\nError allocating memory with DevMalloc for rank %d. Error %d.\n", CPU_World_Rank, \
	   status);
    printf("----------------------------------------------------\n\n");
    exit(1);
  }
  else {
    return status;
  }
}

extern "C" int DevMemcpyD2H(void *dst, void *src, size_t size) {
  int status;
  status = cudaMemcpy(dst, src, size, cudaMemcpyDeviceToHost);
  if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with DevMemcpyD2H. Error %d.\n",	\
	   status);
    printf("--------------------------------------------------\n\n");
    exit(1);
  }
  else {
    return status;
  }
}

extern "C" int DevMemcpyH2D(void *dst, void *src, size_t size) {
  int status;
  status = cudaMemcpy(dst, src, size, cudaMemcpyHostToDevice);
  if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with DevMemcpyH2D. Error %d.\n",	\
	   status);
    printf("--------------------------------------------------\n\n");
    exit(1);
  }
  else {
    return status;
  }
}

extern "C" int DevMemcpyH2H(void *dst, void *src, size_t size) {
  int status;
  status = cudaMemcpy(dst, src, size, cudaMemcpyHostToHost);
  if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with DevMemcpyH2H. Error %d.\n",	\
	   status);
    printf("--------------------------------------------------\n\n");
    exit(1);
  }
  else {
    return status;
  }
}

extern "C" int DevMemcpyD2D(void *dst, void *src, size_t size) {
  int status;
  status = cudaMemcpy(dst, src, size, cudaMemcpyDeviceToDevice);
  if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with DevMemcpyD2D. Error %d.\n",	\
	   status);
    printf("--------------------------------------------------\n\n");
    exit(1);
  }
  else {
    return status;
  }
}

extern "C" int Dev2Dev3D(Field *fdst, Field *fsrc) {
  if (GPU_YZ_LAYOUT)
    return cudaMemcpy2D (fdst->field_gpu, Stride_gpu*sizeof(real), fsrc->field_gpu, Stride_gpu*sizeof(real),\
			 (Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyDeviceToDevice);
  else
    return cudaMemcpy2D (fdst->field_gpu, Pitch_gpu*sizeof(real), fsrc->field_gpu, Pitch_gpu*sizeof(real), \
			 (Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyDeviceToDevice);
}

extern "C" int Host2Dev3D(Field *f) {
  int status,di;
  tGrid_CPU *grid;
  grid = f->desc;
  di=0;
 #ifdef X
  int Nx = grid->ncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->ncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->ncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
 
  if (GPU_YZ_LAYOUT)
    status = cudaMemcpy2D (f->field_gpu, grid->Stride_gpu*sizeof(real), f->field_cpu, (Ny+2*NGHY)*sizeof(real),(Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyHostToDevice);
  else
     status = cudaMemcpy2D (f->field_gpu, grid->Pitch_gpu*sizeof(real), f->field_cpu, (Nx+2*NGHX)*sizeof(real),(Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyHostToDevice);
     return status;
}

extern "C" int Dev2Host3D(Field *f) {
  int status,di;
  di=0;
 tGrid_CPU *grid;
  grid = f->desc;
  di=0;
 #ifdef X
  int Nx = grid->gncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->gncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->gncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
  if (GPU_YZ_LAYOUT) // Nx, Ny, Nz include the ghosts here
    status = cudaMemcpy2D (f->field_cpu, Ny*sizeof(real), f->field_gpu, grid->Stride_gpu*sizeof(real),\
    Ny*sizeof(real),Nz,cudaMemcpyDeviceToHost);
  else
    status = cudaMemcpy2D (f->field_cpu, Nx*sizeof(real), f->field_gpu, grid->Pitch_gpu*sizeof(real), \
    Nx*sizeof(real),Ny*Nz,cudaMemcpyDeviceToHost);
  return status;
}

extern "C" int Host2Dev2D (Field2D *F) {
  tGrid_CPU *grid;
  grid = F->desc;
  //printf("Host2Dev2D %s: level %d, N (%d,%d,%d) Pitch2D %d\n",F->name, grid->level, Nx, Ny, Nz, grid->Pitch2D);
  //check_errors("Host2Dev2D");
  if (F->kind == YZ)
    return (int)cudaMemcpy2D(F->field_gpu, (grid->Pitch2D)*sizeof(real), F->field_cpu, (Ny+2*NGHY)*sizeof(real), \
          (Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyHostToDevice);
  if (F->kind == ZX)
    return (int)cudaMemcpy2D (F->field_gpu, (F->pitch)*sizeof(real), F->field_cpu, (Nx+2*NGHX)*sizeof(real), \
			      (Nx+2*NGHX)*sizeof(real), Nz+2*NGHZ, cudaMemcpyHostToDevice);
  return 1; //To silence a warning
}

extern "C" int Dev2Host2D (Field2D *F) {
  tGrid_CPU *grid;
  grid = F->desc;
  //printf("Dev2Host2D %s: level %d, N (%d,%d,%d) Pitch2D %d, size %d\n",F->name, grid->level, Nx, Ny, Nz, Pitch2D, F->size);
  if (F->kind == YZ)
    return (int)cudaMemcpy2D (F->field_cpu, (Ny+2*NGHY)*sizeof(real), F->field_gpu, (Pitch2D)*sizeof(real), \
			      (Ny+2*NGHY)*sizeof(real),(Nz+2*NGHZ),cudaMemcpyDeviceToHost);
  if (F->kind == ZX)
    return (int)cudaMemcpy2D (F->field_cpu, (Nx+2*NGHX)*sizeof(real), F->field_gpu, (F->pitch)*sizeof(real), \
			      (Nx+2*NGHX)*sizeof(real), Nz+2*NGHZ, cudaMemcpyDeviceToHost);
  return 1; //To silence a warning
}

extern "C" int Host2Dev2DInt (FieldInt2D *F) {
  return (int)cudaMemcpy2D (F->field_gpu, Pitch_Int_gpu*sizeof(int), F->field_cpu, (Ny+2*NGHY)*sizeof(int),\
			    (Ny+2*NGHY)*sizeof(int),Nz+2*NGHZ,cudaMemcpyHostToDevice);
}

extern "C" int Dev2Host2DInt (FieldInt2D *F) {
  return (int)cudaMemcpy2D (F->field_cpu, (Ny+2*NGHY)*sizeof(int), F->field_gpu, Pitch_Int_gpu*sizeof(int),\
			    (Ny+2*NGHY)*sizeof(int),Nz+2*NGHZ,cudaMemcpyDeviceToHost);
}

extern "C" int JSHost2Dev3D(ScalarField *field) {
  int status,di;
  di=0;
 tGrid_CPU *grid;
  grid = field->desc;
  di=0;
 #ifdef X
  int Nx = grid->ncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->ncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->ncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
 
  if (GPU_YZ_LAYOUT)
    status = cudaMemcpy2D (field->Field_gpu, grid->Stride_gpu*sizeof(real), field->Field, (Ny+2*NGHY)*sizeof(real),(Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyHostToDevice);
  else
     status = cudaMemcpy2D (field->Field_gpu, grid->Pitch_gpu*sizeof(real), field->Field, (Nx+2*NGHX)*sizeof(real),(Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyHostToDevice);
  
  /*if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with Host2Dev3D. Error %d.\n", status);
    printf("--------------------------------------------------\n\n");
    exit(1);
   }
   else*/ 
     return status;
 }
 
 
 
 extern "C" int JSDev2Host3D(ScalarField *field) {
  int status,di;
  di=0;
 tGrid_CPU *grid;
  grid = field->desc;
  di=0;
 #ifdef X
  int Nx = grid->ncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->ncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->ncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
   if (GPU_YZ_LAYOUT)
     status = cudaMemcpy2D (field->Field, (Ny+2*NGHY)*sizeof(real), field->Field_gpu, grid->Stride_gpu*sizeof(real),\
        (Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyDeviceToHost);
   else
     status = cudaMemcpy2D (field->Field, (Nx+2*NGHX)*sizeof(real), field->Field_gpu, grid->Pitch_gpu*sizeof(real), \
        (Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyDeviceToHost);
   /* if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with  Dev2Host3D. Error %d.\n",status);
    printf("--------------------------------------------------\n\n");
    exit(1);
   }
   else*/ 
     return status;
 }
 
 extern "C" int JVHost2Dev3D(VectorField *field, int dim) {
  int status,di;
  di=0;
 tGrid_CPU *grid;
  grid = field->desc;
  di=0;
 #ifdef X
  int Nx = grid->ncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->ncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->ncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
 
  if (GPU_YZ_LAYOUT)
    status = cudaMemcpy2D (field->Field_gpu[dim], grid->Stride_gpu*sizeof(real), field->Field[dim], (Ny+2*NGHY)*sizeof(real),(Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyHostToDevice);
  else
     status = cudaMemcpy2D (field->Field_gpu[dim], grid->Pitch_gpu*sizeof(real), field->Field[dim], (Nx+2*NGHX)*sizeof(real),(Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyHostToDevice);
  
  /*if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with Host2Dev3D. Error %d.\n", status);
    printf("--------------------------------------------------\n\n");
    exit(1);
   }
   else*/ 
     return status;
 }
 
 
 
 extern "C" int JVDev2Host3D(VectorField *field, int dim) {
  int status,di;
  di=0;
 tGrid_CPU *grid;
  grid = field->desc;
  di=0;
 #ifdef X
  int Nx = grid->ncell[di];
  di++;
 #else
  int Nx = 1;
 #endif
 #ifdef Y
  int Ny = grid->ncell[di];
  di++;
 #else
  int Ny = 1;
 #endif
 #ifdef Z
  int Nz = grid->ncell[di];
  di++;
 #else
  int Nz = 1;
 #endif
   if (GPU_YZ_LAYOUT)
     status = cudaMemcpy2D (field->Field[dim], (Ny+2*NGHY)*sizeof(real), field->Field_gpu[dim], grid->Stride_gpu*sizeof(real),\
        (Ny+2*NGHY)*sizeof(real),Nz+2*NGHZ,cudaMemcpyDeviceToHost);
   else
     status = cudaMemcpy2D (field->Field[dim], (Nx+2*NGHX)*sizeof(real), field->Field_gpu[dim], grid->Pitch_gpu*sizeof(real), \
        (Nx+2*NGHX)*sizeof(real),(Ny+2*NGHY)*(Nz+2*NGHZ),cudaMemcpyDeviceToHost);
   /* if(status != 0) {
    printf("\n-------------------------------------------------");
    printf("\nError copying data with  Dev2Host3D. Error %d.\n",status);
    printf("--------------------------------------------------\n\n");
    exit(1);
   }
   else*/ 
     return status;
 }