#include "CUFLU.h"

#ifdef CR_COOLING

#define HYDROGEN_MASSFRAC 0.716


extern real *h_MMW_Table_mu;
extern real *h_MMW_Table_nH;
extern real *h_MMW_Table_z;
extern real *h_MMW_Table_Temp;
#ifdef GPU
extern real *d_MMW_Table_mu;
extern real *d_MMW_Table_nH;
extern real *d_MMW_Table_z;
extern real *d_MMW_Table_Temp;
#endif

// external functions and GPU-related set-up
#ifdef __CUDACC__

#include "CUDA_CheckError.h"
#include "CUDA_ConstMemory.h"
#if ( MODEL == HYDRO )
#include "CUFLU_Shared_FluUtility.cu"
#endif

#endif // #ifdef __CUDACC__


// local function prototypes
#ifndef __CUDACC__

void Src_SetAuxArray_CRCooling( double [], int [] );
void Src_SetConstMemory_CRCooling( const double AuxArray_Flt[], const int AuxArray_Int[],
                                   double *&DevPtr_Flt, int *&DevPtr_Int );
void Src_SetCPUFunc_CRCooling( SrcFunc_t & );
#ifdef GPU
void Src_SetGPUFunc_CRCooling( SrcFunc_t & );
void Src_PassData2GPU_CRCooling( const SrcTerms_t *SrcTerms );
#endif
void Src_WorkBeforeMajorFunc_CRCooling( const int lv, const double TimeNew, const double TimeOld, const double dt,
                                        double AuxArray_Flt[], int AuxArray_Int[] );
void Src_End_CRCooling();

#endif



/********************************************************
1. Template of a user-defined source term
   --> Enabled by the runtime option "SRC_USER"

2. This file is shared by both CPU and GPU

   CUSRC_Src_CRCooling.cu -> CPU_Src_CRCooling.cpp

3. Four steps are required to implement a source term

   I.   Set auxiliary arrays
   II.  Implement the source-term function
   III. [Optional] Add the work to be done every time
        before calling the major source-term function
   IV.  Set initialization functions

4. The source-term function must be thread-safe and
   not use any global variable
********************************************************/



// =======================
// I. Set auxiliary arrays
// =======================

//-------------------------------------------------------------------------------------------------------
// Function    :  Src_SetAuxArray_CRCooling
// Description :  Set the auxiliary arrays AuxArray_Flt/Int[]
//
// Note        :  1. Invoked by Src_Init_CRCooling()
//                2. AuxArray_Flt/Int[] have the size of SRC_NAUX_USER defined in Macro.h (default = 10)
//                3. Add "#ifndef __CUDACC__" since this routine is only useful on CPU
//
// Parameter   :  AuxArray_Flt/Int : Floating-point/Integer arrays to be filled up
//
// Return      :  AuxArray_Flt/Int[]
//-------------------------------------------------------------------------------------------------------
#ifndef __CUDACC__
void Src_SetAuxArray_CRCooling( double AuxArray_Flt[], int AuxArray_Int[] )
{

   AuxArray_Flt[0] = UNIT_D / ( MOLECULAR_WEIGHT * MU_NORM );
   AuxArray_Flt[1] = SrcTerms.CRCool_CoulombLoss  * UNIT_T;
   AuxArray_Flt[2] = SrcTerms.CRCool_HadronicLoss * UNIT_T;
   AuxArray_Flt[3] = 1.0/6.0;

} // FUNCTION : Src_SetAuxArray_CRCooling
#endif // #ifndef __CUDACC__



// ======================================
// II. Implement the source-term function
// ======================================

//-------------------------------------------------------------------------------------------------------
// Function    :  Src_CRCooling
// Description :  Major source-term function
//
// Note        :  1. Invoked by CPU/GPU_SrcSolver_IterateAllCells()
//                2. See Src_SetAuxArray_CRCooling() for the values stored in AuxArray_Flt/Int[]
//                3. Shared by both CPU and GPU
//
// Parameter   :  fluid             : Fluid array storing both the input and updated values
//                                    --> Including both active and passive variables
//                B                 : Cell-centered magnetic field
//                SrcTerms          : Structure storing all source-term variables
//                dt                : Time interval to advance solution
//                dh                : Grid size
//                x/y/z             : Target physical coordinates
//                TimeNew           : Target physical time to reach
//                TimeOld           : Physical time before update
//                                    --> This function updates physical time from TimeOld to TimeNew
//                MinDens/Pres/Eint : Density, pressure, and internal energy floors
//                PassiveFloor      : Bitwise flag to specify the passive scalars to be floored
//                EoS               : EoS object
//                AuxArray_*        : Auxiliary arrays (see the Note above)
//
// Return      :  fluid[]
//-----------------------------------------------------------------------------------------
GPU_DEVICE_NOINLINE
static void Src_CRCooling( real fluid[], const real B[],
                           const SrcTerms_t *SrcTerms, const real dt, const real dh,
                           const double x, const double y, const double z,
                           const double TimeNew, const double TimeOld,
                           const real MinDens, const real MinPres, const real MinEint, const long PassiveFloor,
                           const EoS_t *EoS, const double AuxArray_Flt[], const int AuxArray_Int[] )
{

// check
#  ifdef GAMER_DEBUG
   if ( AuxArray_Flt == NULL )   printf( "ERROR : AuxArray_Flt == NULL in %s !!\n", __FUNCTION__ );
   if ( AuxArray_Int == NULL )   printf( "ERROR : AuxArray_Int == NULL in %s !!\n", __FUNCTION__ );
#  endif


   const real NumDens         = fluid[DENS] * (real)AuxArray_Flt[0];
   const real CR_CoolingRate  = (real)AuxArray_Flt[1] + (real)AuxArray_Flt[2];
   const real Gas_HeatingRate = (real)AuxArray_Flt[1] + (real)AuxArray_Flt[2] * (real)AuxArray_Flt[3];
#  ifdef COSMIC_RAY
   const real Ecr             = fluid[CRAY];
#  elif ( defined CR_TWOMOMENT )
   const real Ecr             = fluid[CR_E];
#  endif

   const real dEcr = Ecr * ( EXP( -CR_CoolingRate*NumDens*dt ) - (real)1.0  );
   const real dEth = Ecr * ( (real)1.0 - EXP( -Gas_HeatingRate*NumDens*dt ) );

#  ifdef COSMIC_RAY
   fluid[CRAY] += dEcr;
   fluid[ENGY] += ( dEcr + dEth );
#  elif ( defined CR_TWOMOMENT )
   fluid[CR_E] += dEcr;
   fluid[ENGY] += dEth;
#  endif

} // FUNCTION : Src_CRCooling



// ==================================================
// III. [Optional] Add the work to be done every time
//      before calling the major source-term function
// ==================================================

//-------------------------------------------------------------------------------------------------------
// Function    :  Src_WorkBeforeMajorFunc_CRCooling
// Description :  Specify work to be done every time before calling the major source-term function
//
// Note        :  1. Invoked by Src_WorkBeforeMajorFunc()
//                   --> By linking to "Src_WorkBeforeMajorFunc_CRCool_Ptr" in Src_Init_CRCooling()
//                2. Add "#ifndef __CUDACC__" since this routine is only useful on CPU
//
// Parameter   :  lv               : Target refinement level
//                TimeNew          : Target physical time to reach
//                TimeOld          : Physical time before update
//                                   --> The major source-term function will update the system from TimeOld to TimeNew
//                dt               : Time interval to advance solution
//                                   --> Physical coordinates : TimeNew - TimeOld == dt
//                                       Comoving coordinates : TimeNew - TimeOld == delta(scale factor) != dt
//                AuxArray_Flt/Int : Auxiliary arrays
//                                   --> Can be used and/or modified here
//                                   --> Must call Src_SetConstMemory_CRCooling() after modification
//
// Return      :  AuxArray_Flt/Int[]
//-------------------------------------------------------------------------------------------------------
#ifndef __CUDACC__
void Src_WorkBeforeMajorFunc_CRCooling( const int lv, const double TimeNew, const double TimeOld, const double dt,
                                        double AuxArray_Flt[], int AuxArray_Int[] )
{

// compute electron and proton number density (WIP)

} // FUNCTION : Src_WorkBeforeMajorFunc_CRCooling
#endif



#ifdef __CUDACC__
//-------------------------------------------------------------------------------------------------------
// Function    :  Src_PassData2GPU_CRCooling
// Description :  Transfer data to GPU
//
// Note        :  1. Invoked by CR_Cooling_Load_MMW_Table()
//                2. Use synchronous transfer
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Src_PassData2GPU_CRCooling( const SrcTerms_t *SrcTerms )
{
   const int *MMW_Dim = SrcTerms->CRCool_MMW_Table_Dim;
   const long MMW_MemSize_mu   = sizeof(real)*(long)MMW_Dim[0]*MMW_Dim[1]*MMW_Dim[2];
   const long MMW_MemSize_nH   = sizeof(real)*MMW_Dim[0];
   const long MMW_MemSize_z    = sizeof(real)*MMW_Dim[1];
   const long MMW_MemSize_Temp = sizeof(real)*MMW_Dim[2];

// Copy the initialized host-side Grackle MMW table to its GPU buffers.
   CUDA_CHECK_ERROR( cudaMemcpy( d_MMW_Table_mu,   h_MMW_Table_mu,   MMW_MemSize_mu,   cudaMemcpyHostToDevice ) );
   CUDA_CHECK_ERROR( cudaMemcpy( d_MMW_Table_nH,   h_MMW_Table_nH,   MMW_MemSize_nH,   cudaMemcpyHostToDevice ) );
   CUDA_CHECK_ERROR( cudaMemcpy( d_MMW_Table_z,    h_MMW_Table_z,    MMW_MemSize_z,    cudaMemcpyHostToDevice ) );
   CUDA_CHECK_ERROR( cudaMemcpy( d_MMW_Table_Temp, h_MMW_Table_Temp, MMW_MemSize_Temp, cudaMemcpyHostToDevice ) );

} // FUNCTION : Src_PassData2GPU_CRCooling
#endif // #ifdef __CUDACC__



// ================================
// IV. Set initialization functions
// ================================

#ifdef __CUDACC__
#  define FUNC_SPACE __device__ static
#else
#  define FUNC_SPACE            static
#endif

FUNC_SPACE SrcFunc_t SrcFunc_Ptr = Src_CRCooling;

//-----------------------------------------------------------------------------------------
// Function    :  Src_SetCPU/GPUFunc_CRCooling
// Description :  Return the function pointer of the CPU/GPU source-term function
//
// Note        :  1. Invoked by Src_Init_CRCooling()
//                2. Call-by-reference
//
// Parameter   :  SrcFunc_CPU/GPUPtr : CPU/GPU function pointer to be set
//
// Return      :  SrcFunc_CPU/GPUPtr
//-----------------------------------------------------------------------------------------
#ifdef __CUDACC__
__host__
void Src_SetGPUFunc_CRCooling( SrcFunc_t &SrcFunc_GPUPtr )
{
   CUDA_CHECK_ERROR(  cudaMemcpyFromSymbol( &SrcFunc_GPUPtr, SrcFunc_Ptr, sizeof(SrcFunc_t) )  );
}

#else

void Src_SetCPUFunc_CRCooling( SrcFunc_t &SrcFunc_CPUPtr )
{
   SrcFunc_CPUPtr = SrcFunc_Ptr;
}

#endif // #ifdef __CUDACC__ ... else ...



#ifdef __CUDACC__
//-------------------------------------------------------------------------------------------------------
// Function    :  Src_SetConstMemory_CRCooling
// Description :  Set the constant memory variables on GPU
//
// Note        :  1. Adopt the suggested approach for CUDA version >= 5.0
//                2. Invoked by Src_Init_CRCooling() and, if necessary, Src_WorkBeforeMajorFunc_CRCooling()
//                3. SRC_NAUX_USER is defined in Macro.h
//
// Parameter   :  AuxArray_Flt/Int : Auxiliary arrays to be copied to the constant memory
//                DevPtr_Flt/Int   : Pointers to store the addresses of constant memory arrays
//
// Return      :  c_Src_CRCool_AuxArray_Flt[], c_Src_CRCool_AuxArray_Int[], DevPtr_Flt, DevPtr_Int
//---------------------------------------------------------------------------------------------------
void Src_SetConstMemory_CRCooling( const double AuxArray_Flt[], const int AuxArray_Int[],
                                   double *&DevPtr_Flt, int *&DevPtr_Int )
{

// copy data to constant memory
   CUDA_CHECK_ERROR(  cudaMemcpyToSymbol( c_Src_CRCool_AuxArray_Flt, AuxArray_Flt, SRC_NAUX_CR*sizeof(double) )  );
   CUDA_CHECK_ERROR(  cudaMemcpyToSymbol( c_Src_CRCool_AuxArray_Int, AuxArray_Int, SRC_NAUX_CR*sizeof(int   ) )  );

// obtain the constant-memory pointers
   CUDA_CHECK_ERROR(  cudaGetSymbolAddress( (void **)&DevPtr_Flt, c_Src_CRCool_AuxArray_Flt) );
   CUDA_CHECK_ERROR(  cudaGetSymbolAddress( (void **)&DevPtr_Int, c_Src_CRCool_AuxArray_Int) );

} // FUNCTION : Src_SetConstMemory_CRCooling
#endif // #ifdef __CUDACC__



#ifndef __CUDACC__

//-----------------------------------------------------------------------------------------
// Function    :  Src_Init_CRCooling
// Description :  Initialize a user-specified source term
//
// Note        :  1. Set auxiliary arrays by invoking Src_SetAuxArray_*()
//                   --> Copy to the GPU constant memory and store the associated addresses
//                2. Set the source-term function by invoking Src_SetCPU/GPUFunc_*()
//                3. Set the function pointers "Src_WorkBeforeMajorFunc_CRCool_Ptr" and "Src_End_CRCool_Ptr"
//                4. Invoked by Src_Init()
//                   --> Enable it by linking to the function pointer "Src_Init_CRCool_Ptr"
//                5. Add "#ifndef __CUDACC__" since this routine is only useful on CPU
//
// Parameter   :  None
//
// Return      :  None
//-----------------------------------------------------------------------------------------
void Src_Init_CRCooling()
{
// initialize MMW table
   CR_Cooling_Init_MMW_Table();

// set the auxiliary arrays
   Src_SetAuxArray_CRCooling( Src_CRCool_AuxArray_Flt, Src_CRCool_AuxArray_Int );

// copy the auxiliary arrays to the GPU constant memory and store the associated addresses
#  ifdef GPU
   Src_SetConstMemory_CRCooling( Src_CRCool_AuxArray_Flt, Src_CRCool_AuxArray_Int,
                                 SrcTerms.CRCool_AuxArrayDevPtr_Flt, SrcTerms.CRCool_AuxArrayDevPtr_Int );
#  else
   SrcTerms.CRCool_AuxArrayDevPtr_Flt = Src_CRCool_AuxArray_Flt;
   SrcTerms.CRCool_AuxArrayDevPtr_Int = Src_CRCool_AuxArray_Int;
#  endif

// set the major source-term function
   Src_SetCPUFunc_CRCooling( SrcTerms.CRCool_CPUPtr );

#  ifdef GPU
   Src_SetGPUFunc_CRCooling( SrcTerms.CRCool_GPUPtr );
   SrcTerms.CRCool_FuncPtr = SrcTerms.CRCool_GPUPtr;
#  else
   SrcTerms.CRCool_FuncPtr = SrcTerms.CRCool_CPUPtr;
#  endif

} // FUNCTION : Src_Init_CRCooling



//-----------------------------------------------------------------------------------------
// Function    :  Src_End_CRCooling
// Description :  Free the resources used by a user-specified source term
//
// Note        :  1. Invoked by Src_End()
//                   --> Enable it by linking to the function pointer "Src_End_CRCool_Ptr"
//                2. Add "#ifndef __CUDACC__" since this routine is only useful on CPU
//
// Parameter   :  None
//
// Return      :  None
//-----------------------------------------------------------------------------------------
void Src_End_CRCooling()
{


} // FUNCTION : Src_End_CRCooling



#endif // #ifndef __CUDACC__



#endif
