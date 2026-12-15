#include "GAMER.h"

#ifdef CR_COOLING


#ifdef GPU
extern void Src_PassData2GPU_CRCooling( const SrcTerms_t *SrcTerms );
#endif

// Set the table dimensions before source-term buffers are allocated. Grackle is initialized earlier
// in Init_GAMER(), while the actual GAMER buffers are allocated after Src_Init().
void CR_Cooling_Init_MMW_Table()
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
} // FUNCTION : CR_Cooling_Init_MMW_Table



// Copy Grackle's initialized Cloudy table into GAMER-owned host arrays and, for GPU runs, device arrays.
void CR_Cooling_Load_MMW_Table()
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
} // FUNCTION : CR_Cooling_Load_MMW_Table



#endif // #ifdef CR_COOLING

