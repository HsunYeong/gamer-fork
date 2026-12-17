#include "GAMER.h"



//-------------------------------------------------------------------------------------------------------
// Function    :  Flu_DepelteMass
// Description :  Interface for any mass depletion process: accretion, star formation, etc.
//
// Note        :  1. Invoked by SF_CreateStar_GeneralGalaxy()
//
// Parameter   :  fluid      : Fluid array storing both the input (original) and reset values
//                             --> Including both active and passive variables
//                Emag       : Magnetic energy (MHD only)
//                TargetDens : Target density after depletion
//                MinDens    : Minimum allowed density
//                MinFrac    : Minimum allowed mass fraction left
//                lv         : Target refinement level
//
// Return      :  fluid[]    : This cell has been reset
//                MFracLeft  : Mass fraction left
//-------------------------------------------------------------------------------------------------------
real Flu_DepleteMass( real fluid[], const real Emag, const real TargetDens, const real MinDens, const real MinFrac, const int lv )
{

   if ( fluid[DENS] <= MinDens )   return (real)1.0;

   const real DensOld = fluid[DENS];
   const real DensNew = FMAX( FMAX( TargetDens, MinDens ), DensOld*MinFrac );

   const real MFracLeft = DensNew / DensOld;

   fluid[DENS] = DensNew;

#  if ( MODEL == HYDRO )

#  ifdef MHD
   fluid[ENGY] -= Emag;
#  endif
#  ifdef COSMIC_RAY
   const real E_CR = fluid[CRAY];
   fluid[ENGY] -= E_CR;
#  endif

   fluid[MOMX] *= MFracLeft;
   fluid[MOMY] *= MFracLeft;
   fluid[MOMZ] *= MFracLeft;
   fluid[ENGY] *= MFracLeft;

#  ifdef COSMIC_RAY
   fluid[ENGY] += E_CR;
#  endif
#  ifdef MHD
   fluid[ENGY] += Emag;
#  endif

#  endif // #if ( MODEL == HYDRO )

#  if ( MODEL == ELBDM )
#  if ( ELBDM_SCHEME == ELBDM_HYBRID )
   if ( amr->use_wave_flag[lv] )
#  endif
   {
      const real WaveLeft = SQRT( MFracLeft );
      fluid[REAL] *= WaveLeft;
      fluid[IMAG] *= WaveLeft;
   }
#  endif


#  if ( NCOMP_PASSIVE > 0 )
   for (int v=0; v<PassiveDepFrac_NVar; v++)    fluid[ NCOMP_FLUID + PassiveDepFrac_VarIdx[v] ] *= MFracLeft;

#  if ( MODEL == HYDRO )
#  ifdef DUAL_ENERGY
   fluid[DUAL] = Hydro_Con2Dual( fluid[DENS], fluid[MOMX], fluid[MOMY], fluid[MOMZ], fluid[ENGY],
                                 fluid+NCOMP_FLUID, Emag, EoS_DensEint2Pres_CPUPtr, EoS_CREint2CRPres_CPUPtr,
                                 EoS_AuxArray_Flt, EoS_AuxArray_Int, h_EoS_Table, PassiveFloorMask );
#  endif
#  endif
   for (int v=NCOMP_FLUID; v<NCOMP_TOTAL; v++)
      if ( PassiveFloorMask & BIDX(v) ) fluid[v] = FMAX( fluid[v], TINY_NUMBER );
#  endif // #if ( NCOMP_PASSIVE > 0 )

   return MFracLeft;

} // FUNCTION : Flu_DepleteMass
