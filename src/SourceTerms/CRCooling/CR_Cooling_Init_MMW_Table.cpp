#include "GAMER.h"

#ifdef CR_COOLING



void CR_Cooling_Init_MMW_Table()
{
#  ifdef SUPPORT_GRACKLE
   if ( GRACKLE_PRIMORDIAL == 0 )
   {
//    grackle cloudy table should already be initialized in Grackle_Init() as grackle_rates.cloudy_primordial
      cloudy_data *cloudy = &grackle_rates.cloudy_primordial;

      long long   Rank = cloudy->cloudy_primordial.grid_rank;
      long long  *Dims = cloudy->cloudy_primordial.grid_dimension;
      double    **Para = cloudy->cloudy_primordial.grid_parameters;
      double     *MMW  = cloudy->cloudy_primordial.mmw_data;
   }
   else
#  else
   {

   }
}
#endif
