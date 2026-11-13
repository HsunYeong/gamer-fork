#include "GAMER.h"

#if ( defined COSMIC_RAY  ||  defined CR_TWOMOMENT )

static real GetMinCoolingTime( const int lv );




//-------------------------------------------------------------------------------------------------------
// Function    :  Src_GetTimeStep_CRCooling
// Description :  Estimate the evolution time-step from cosmic ray cooling time
//
// Note        :  1. Time-step is set to restrict the cooling process
//                   --> dt = DT__CR_COOLING * Min(CoolingTime)
//
// Parameter   :  lv : Target refinement level
//
// Return      :  dt
//-------------------------------------------------------------------------------------------------------
double Src_GetTimeStep_CRCooling( const int lv )
{

// get the minimum cooling time
   const real CRMinCoolingTime = GetMinCoolingTime( lv );

// get the time-step
   const double dt = DT__CR_COOLING * CRMinCoolingTime;

   return dt;

} // FUNCTION : Src_GetTimeStep_CRCooling



//-------------------------------------------------------------------------------------------------------
// Function    :  GetMinCoolingTime
// Description :  Get the minimum Grackle cooling time at the target level among all MPI ranks
//
// Note        :  1. Invoked by Src_GetTimeStep_CRCooling()
//                2. Assume Hydrogen mass fraction = 0.76 and fully ionized state to get stricter time step
//
// Parameter   :  lv : Target refinement level
//
// Return      :  MinCoolingTime_AllRank
//-------------------------------------------------------------------------------------------------------
real GetMinCoolingTime( const int lv )
{
   const double HeMassFrac = 0.24;
   const double ratio      = 1.0 - 0.5*HeMassFrac;

   real  CRMinCoolingTime = INFINITY;
   bool  AnyCell          = false;

// get the minimum cooling time in this rank
#  pragma omp parallel for reduction( min:CRMinCoolingTime ) reduction( ||:AnyCell ) schedule( runtime )
   for (int PID=0; PID<amr->NPatchComma[lv][1]; PID++)
   {
//    if OPT__FIXUP_RESTRICT is enabled, skip all non-leaf patches
//    because they are later overwritten by the refined patches
//    --> note that this leads to the timestep being "inf" when a level is completely refined
      if ( OPT__FIXUP_RESTRICT  &&  amr->patch[0][lv][PID]->son != -1 )    continue;

      AnyCell = true;

//    loop over cells in the patch
      for (int k=0; k<PS1; k++)
      for (int j=0; j<PS1; j++)
      for (int i=0; i<PS1; i++)
      {
         const real Dens = amr->patch[ amr->FluSg[lv] ][lv][PID]->fluid[DENS][k][j][i];;

//       nucleon number density in cm^-3
         const double nN = Dens*UNIT_D / Const_mp;
//       electron number density (assume fully ionized)
         const double n_elec = nN * ratio;

         double TCool = 1.0 / ( SrcTerms.CRCool_HadronicLoss * n_elec  + SrcTerms.CRCool_CoulombLoss * nN ) / UNIT_T;
//       take the minimum
         CRMinCoolingTime = FMIN( CRMinCoolingTime, TCool );

      } // k,j,i
   } // for (int PID=0; PID<amr->NPatchComma[lv][1]; PID++)


// get the minimum cooling time in all ranks
   real CRMinCoolingTime_AllRank;
   bool AnyCell_AllRank;

   MPI_Allreduce( &CRMinCoolingTime, &CRMinCoolingTime_AllRank, 1, MPI_GAMER_REAL, MPI_MIN,    MPI_COMM_WORLD );
   MPI_Reduce(    &AnyCell,          &AnyCell_AllRank,          1, MPI_CXX_BOOL,   MPI_LOR, 0, MPI_COMM_WORLD );


// check
   if ( MPI_Rank == 0  &&  CRMinCoolingTime_AllRank == INFINITY  &&  AnyCell_AllRank )
      Aux_Error( ERROR_INFO, "CRMinCoolingTime == INFINITY at lv %d !!\n", lv );


   return CRMinCoolingTime_AllRank;

} // FUNCTION : GetMinCoolingTime



#endif // #if ( defined COSMIC_RAY  ||  defined CR_TWOMOMENT )
