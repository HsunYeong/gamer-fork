#include "GAMER.h"

#ifdef CR_COOLING


#ifdef GPU
extern void Src_PassData2GPU_CRCooling( const SrcTerms_t *SrcTerms );
extern void Src_CopyDataFromGPU_CRCooling();
extern void Src_ResetDataGPU_CRCooling();
#endif
static real GetMinCoolingTime( const int lv );


// Set the table dimensions before source-term buffers are allocated. Grackle is initialized earlier
// in Init_GAMER(), while the actual GAMER buffers are allocated after Src_Init().
void Src_CRCool_Init_MMW_Table()
{
#  ifdef SUPPORT_GRACKLE
   if ( !GRACKLE_ACTIVATE )
      Aux_Error( ERROR_INFO, "CR_COOLING requires Grackle to be activated !!\n" );

   if ( GRACKLE_PRIMORDIAL == GRACKLE_PRI_CHE_CLOUDY )
   {
      cloudy_data *cloudy = &grackle_rates.cloudy_primordial;

      if ( cloudy->grid_rank != 2  &&  cloudy->grid_rank != 3 )
         Aux_Error( ERROR_INFO, "Expected a rank-2 or rank-3 Grackle primordial Cloudy table but got rank %lld !!\n",
                    cloudy->grid_rank );

      SrcTerms.CRCool_MMW_Table_Rank = (int)cloudy->grid_rank;
      SrcTerms.CRCool_MMW_Table_Dim[0] = (int)cloudy->grid_dimension[0]; // n_H

      if ( cloudy->grid_rank == 2 )
      {
//       Rank-2 tables contain n_H and temperature; normalize the GAMER dimension tuple to [n_H, 1, Temp].
         SrcTerms.CRCool_MMW_Table_Dim[1] = 1;
         SrcTerms.CRCool_MMW_Table_Dim[2] = (int)cloudy->grid_dimension[1];
      }
      else
      {
//       Rank-3 tables contain n_H, redshift, and temperature.
         SrcTerms.CRCool_MMW_Table_Dim[1] = (int)cloudy->grid_dimension[1];
         SrcTerms.CRCool_MMW_Table_Dim[2] = (int)cloudy->grid_dimension[2];
      }

      for (int d=0; d<cloudy->grid_rank; d++)
         if ( cloudy->grid_dimension[d] < 2 )
            Aux_Error( ERROR_INFO, "Invalid Grackle Cloudy-table dimension[%d] = %lld !!\n",
                       d, cloudy->grid_dimension[d] );

      const long long TableSize = cloudy->data_size;
      long long ExpectedSize = 1;
      for (int d=0; d<cloudy->grid_rank; d++)   ExpectedSize *= cloudy->grid_dimension[d];
      if ( TableSize != ExpectedSize )
         Aux_Error( ERROR_INFO, "Grackle MMW table size (%lld) does not match its dimensions (%lld) !!\n",
                    TableSize, ExpectedSize );
   }
   else
   {
      if ( Idx_e == Idx_Undefined )
         Aux_Error( ERROR_INFO, "Idx_e is undefined !!\n" );

      SrcTerms.CRCool_MMW_Table_Rank      = 0;
      SrcTerms.CRCool_MMW_Table_Dim[0]    = 0;
      SrcTerms.CRCool_MMW_Table_Dim[1]    = 0;
      SrcTerms.CRCool_MMW_Table_Dim[2]    = 0;
      SrcTerms.CRCool_MMW_Table_DevPtr[0] = NULL;
      SrcTerms.CRCool_MMW_Table_DevPtr[1] = NULL;
      SrcTerms.CRCool_MMW_Table_DevPtr[2] = NULL;
      SrcTerms.CRCool_MMW_Table_DevPtr[3] = NULL;
   }
#  else
   Aux_Error( ERROR_INFO, "CR_COOLING requires SUPPORT_GRACKLE !!\n" );
#  endif
} // FUNCTION : Src_CRCool_Init_MMW_Table



//-------------------------------------------------------------------------------------------------------
// Function    :  Src_CRCool_Load_MMW_Table
// Description :  Copy Grackle's Cloudy table into h_MMW_Table_*, d_MMW_Table_*
//
// Note        :  1. Invoked by Init_GAMER() after memory allocation
//                2. Only work for GRACKLE_PRIMORDIAL == GRACKLE_PRI_CHE_CLOUDY
//
// Parameter   :
//
// Return      :  h_MMW_Table_*, d_MMW_Table_*
//-------------------------------------------------------------------------------------------------------
void Src_CRCool_Load_MMW_Table()
{
#  ifdef SUPPORT_GRACKLE
   if ( !SrcTerms.CRCooling )   return;

   if ( GRACKLE_PRIMORDIAL != GRACKLE_PRI_CHE_CLOUDY )   return;

   cloudy_data *cloudy = &grackle_rates.cloudy_primordial;

   if ( h_MMW_Table_mu == NULL  ||  h_MMW_Table_nH   == NULL  ||
        h_MMW_Table_z  == NULL  ||  h_MMW_Table_Temp == NULL )
      Aux_Error( ERROR_INFO, "MMW table host buffers have not been allocated !!\n" );

   for (int i=0; i<SrcTerms.CRCool_MMW_Table_Dim[0]; i++)
      h_MMW_Table_nH[i] = (real)cloudy->grid_parameters[0][i];

   if ( SrcTerms.CRCool_MMW_Table_Rank == 2 )
   {
      h_MMW_Table_z[0] = (real)0.0;   // dummy coordinate; rank-2 interpolation must ignore redshift

      for (int i=0; i<SrcTerms.CRCool_MMW_Table_Dim[2]; i++)
         h_MMW_Table_Temp[i] = (real)cloudy->grid_parameters[1][i];
   }
   else
   {
      for (int i=0; i<SrcTerms.CRCool_MMW_Table_Dim[1]; i++)
         h_MMW_Table_z[i] = (real)cloudy->grid_parameters[1][i];

      for (int i=0; i<SrcTerms.CRCool_MMW_Table_Dim[2]; i++)
         h_MMW_Table_Temp[i] = (real)cloudy->grid_parameters[2][i];
   }

   const long long TableSize = (long long)SrcTerms.CRCool_MMW_Table_Dim[0] *
                               SrcTerms.CRCool_MMW_Table_Dim[1] *
                               SrcTerms.CRCool_MMW_Table_Dim[2];
   if ( TableSize != cloudy->data_size )
      Aux_Error( ERROR_INFO, "Loaded Grackle MMW table size (%lld) differs from configured dimensions (%lld) !!\n",
                 cloudy->data_size, TableSize );

   for (long long i=0; i<TableSize; i++)
      h_MMW_Table_mu[i] = (real)cloudy->mmw_data[i];

#  ifdef GPU
   Src_PassData2GPU_CRCooling( &SrcTerms );
#  endif

#  endif
} // FUNCTION : Src_CRCool_Load_MMW_Table



//-------------------------------------------------------------------------------------------------------
// Function    :  Src_Aux_Record_CRCooling
// Description :  Record energy loss/gain from CR_COOLING source term
//
// Note        :  1. Invoked by main()
//                2. Enabled by the runtime option "SRC_RECORD_CR_COOLING"
//                3. This function will be called after each global step
//                5. Output filename is fixed to "Record__CRCooling"
//
// Parameter   :  None
//
// Return      :  None
//-------------------------------------------------------------------------------------------------------
void Src_Aux_Record_CRCooling()
{
   if ( !SrcTerms.CRCooling )           return;

   if ( !SrcTerms.CRCool_RecordEngy )   return;

   static bool FirstTime = true;
   char FileName[2*MAX_STRING];
   sprintf( FileName, "%s/Record__CRCooling", OUTPUT_DIR );

   double EngyDiff_AllRank[2] = { 0.0, 0.0 };
#  ifdef GPU
   Src_CopyDataFromGPU_CRCooling();
#  endif
   MPI_Reduce( h_Src_CRCool_EngyDiff, EngyDiff_AllRank, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD );

// Output the center to file
   if ( MPI_Rank == 0 )
   {
//    Output the header
      if ( FirstTime )
      {
         if ( Aux_CheckFileExist(FileName) )
            Aux_Message( stderr, "WARNING : file \"%s\" already exists !!\n", FileName );
         else
         {
            FILE *File = fopen( FileName, "w" );
            fprintf( File, "#%19s  %10s  %14s  %14s",
                           "Time", "Step", "CREnergyLoss", "GasEnergyGain" );
            fprintf( File, "\n" );
            fclose( File );
         }

         FirstTime = false;
      } // if ( FirstTime )

      FILE *File = fopen( FileName, "a" );
      fprintf( File, "%20.14e  %10ld  %14.7e  %14.7e",
                     Time[0], Step, EngyDiff_AllRank[0], EngyDiff_AllRank[1] );

      fprintf( File, "\n" );
      fclose( File );
   } // if ( MPI_Rank == 0 )

// reset
   h_Src_CRCool_EngyDiff[0] = 0.0;
   h_Src_CRCool_EngyDiff[1] = 0.0;
#  ifdef GPU
   Src_ResetDataGPU_CRCooling();
#  endif

} // FUNCTION : Src_Aux_Record_CRCooling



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
   const double HeMassFrac = 1.0 - grackle_data->HydrogenFractionByMass;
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



#endif // #ifdef CR_COOLING

