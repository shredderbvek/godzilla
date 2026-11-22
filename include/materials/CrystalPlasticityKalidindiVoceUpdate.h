//
// Created by ghostrobot96 on 11/6/26.
//
#pragma once

#include "CrystalPlasticityKalidindiUpdate.h"

/**
 * Generalized Voce hardening with rate-dependent saturation strength and anisotropic
 * slip-system interactions.
 *
 * Setting n_gss = 1 and r = 1 recovers the scalar hardening law in Marin (2006),
 * SAND2006-4170, Eqs. (2.47)-(2.48).
 */
class CrystalPlasticityKalidindiVoceUpdate : public CrystalPlasticityKalidindiUpdate
{
public:
  static InputParameters validParams();
  CrystalPlasticityKalidindiVoceUpdate(const InputParameters & parameters);

protected:
  /// Override the Kalidindi hardening law with the generalized Voce law.
  virtual void calculateStateVariableEvolutionRateComponent() override;

  ///@{ Parameters for the rate-dependent saturation strength and Voce exponent.
  const Real _gss_sat_initial;
  const Real _xm_gss;
  const Real _ao_sat;
  const Real _n_gss;
  const bool _is_gss_sat_constant;
  ///}@
};
