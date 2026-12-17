#include "GAMER.h"



//-------------------------------------------------------------------------------------------------------
// Function    :  Flu_DepelteMass
// Description :  Interface for any mass depletion process: accretion, star formation, etc.
//
// Note        :  1. Invoked by SF_CreateStar_GeneralGalaxy()
//
// Parameter   :  fluid    : Fluid array storing both the input (original) and reset values
//                           --> Including both active and passive variables
//                Emag     : Magnetic energy (MHD only)
//                FracLeft : Fraction of mass remaining after depletion
//                lv       : Target refinement level
//
// Return      :  fluid[] : This cell has been reset
//-------------------------------------------------------------------------------------------------------
void Flu_DepleteMass( real fluid[], const real Emag, const real FracLeft, const int lv )
{

#  if ( MODEL == HYDRO )

#  ifdef MHD
   fluid[ENGY] -= Emag;
#  endif
#  ifdef COSMIC_RAY
   const real E_CR = fluid[CRAY];
   fluid[ENGY] -= E_CR;
#  endif

   for (int v=0; v<NCOMP_FLUID; v++)   fluid[v] *= FracLeft;

#  ifdef COSMIC_RAY
   fluid[ENGY] += E_CR;
#  endif
#  ifdef MHD
   fluid[ENGY] += Emag;
#  endif

#  endif // #if ( MODEL == HYDRO )

#  if ( MODEL == ELBDM )
   fluid[DENS] *= FracLeft;

#  if ( ELBDM_SCHEME == ELBDM_HYBRID )
   if ( amr->use_wave_flag[lv] )
#  endif
   {
      const real WaveLeft = SQRT( FracLeft )
      fluid[REAL] *= WaveLeft;
      fluid[IMAG] *= WaveLeft;
   }

#  endif


#  if ( NCOMP_PASSIVE > 0 )
   for (int v=0; v<PassiveDepFrac_NVar; v++)    fluid[ NCOMP_FLUID + PassiveDepFrac_VarIdx[v] ] *= FracLeft;

#  if ( Model == HYDRO  &&  defined DUAL_ENERGY )
   fluid[DUAL] = Hydro_Con2Dual( fluid[DENS], fluid[MOMX], fluid[MOMY], fluid[MOMZ], fluid[ENGY],
                                 fluid+NCOMP_FLUID, Emag, EoS_DensEint2Pres_CPUPtr, EoS_CREint2CRPres_CPUPtr,
                                 EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table, PassiveFloorMask );
#  endif
#  endif // #if ( NCOMP_PASSIVE > 0 )

} // FUNCTION : Flu_DepleteMass
