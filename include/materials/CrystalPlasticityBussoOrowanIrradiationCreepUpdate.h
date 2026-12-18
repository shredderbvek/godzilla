//
// Created by ghostrobot96 on 12/16/26.
//
#pragma once

#include "CrystalPlasticityGlideClimbStressUpdateBase.h"

/*
 * CrystalPlasticityBussoOrowanIrradiationCreepUpdate uses the multiplicative decomposition
 * of the deformation gradient and solves the PK2 stress residual equation at the intermediate
 * configuration to evolve the material state. The plastic velocity gradient is additively
 * decomposed into contributions from dislocation glide and climb. The internal variables are
 * updated using a predictor-corrector (Picard) algorithm. Backward Euler integration is used
 * for the dislocation and defect rate equations; the coupled point defect equations (c_i, c_v)
 * are solved exactly at each Picard iteration (quadratic for c_i), with the dislocation sink
 * strengths taken from the current iterate.
 */
class CrystalPlasticityBussoOrowanIrradiationCreepUpdate
  : public CrystalPlasticityGlideClimbStressUpdateBase
{
public:
  static InputParameters validParams();
  CrystalPlasticityBussoOrowanIrradiationCreepUpdate(const InputParameters & parameters);

protected:
  /// Overrides of the base class interface
  virtual void initQpStatefulProperties() override;
  virtual void setInitialConstitutiveVariableValues() override;
  virtual void setSubstepConstitutiveVariableValues() override;
  virtual void updateSubstepConstitutiveVariableValues() override;
  virtual void calculateSlipResistance() override;
  virtual bool calculateSlipRate() override;
  virtual void calculateConstitutiveSlipDerivative(std::vector<Real> & dslip_dtau,
                                                   std::vector<Real> & dslip_deta) override;
  virtual void cacheStateVariablesBeforeUpdate() override;
  virtual void calculateStateVariableEvolutionRateComponent() override;
  virtual bool updateStateVariables() override;
  virtual bool areConstitutiveStateVariablesConverged() override;

  /// Slip rate due to glide (thermally activated Busso-Orowan law)
  bool calculateSlipRateGlide();
  /// Plastic deformation rate due to climb (SIPA)
  bool calculateSlipRateClimb();

  /// d(gamma_dot_glide)/d(tau)
  void calculateSlipDerivativeGlide(std::vector<Real> & dslip_dtau);
  /// d(gamma_dot_climb)/d(eta)
  void calculateSlipDerivativeClimb(std::vector<Real> & dslip_deta);

  /// Rates of the mobile and immobile dislocation densities
  void calculateDislocationDensityEvolutionIncrement();
  /// Rates of loop density and loop size, and the point defect sink strengths
  void calculateDefectEvolutionIncrement();

  /// Update helpers called after the stress has converged
  bool updatePointDefects();
  bool updateLoopDefects();
  bool updateDislocationDensities();

  /// previous + increment, except that a variable already at zero is not driven negative
  Real updateWithZeroFloor(const Real previous, const Real increment) const;

  /// Scalar version of the base class convergence check (for c_i and c_v)
  bool isScalarStateVariableConverged(const Real current_var,
                                      const Real var_before_update,
                                      const Real previous_substep_var,
                                      const Real tolerance) const;

  /// @{ Tolerances for the internal state variables
  const Real _dislocation_density_mobile_tol;
  const Real _dislocation_density_immobile_tol;
  const Real _loop_density_tol;
  const Real _loop_size_tol;
  const Real _interstitial_concentration_tol;
  const Real _vacancy_concentration_tol;
  /// @}

  /// @{ Switches for staged verification: when false, the group is held at its previous substep
  /// value (frozen). The slip resistance is still computed from the (frozen) state.
  const bool _evolve_dislocation_densities;
  const bool _evolve_loops;
  const bool _evolve_point_defects;
  /// @}

  /// @{ Material properties for dislocation densities and defects
  MaterialProperty<std::vector<Real>> & _dislocation_density_mobile;
  const MaterialProperty<std::vector<Real>> & _dislocation_density_mobile_old;

  MaterialProperty<std::vector<Real>> & _dislocation_density_immobile;
  const MaterialProperty<std::vector<Real>> & _dislocation_density_immobile_old;

  MaterialProperty<std::vector<Real>> & _loop_density;
  const MaterialProperty<std::vector<Real>> & _loop_density_old;

  MaterialProperty<std::vector<Real>> & _loop_size;
  const MaterialProperty<std::vector<Real>> & _loop_size_old;

  MaterialProperty<Real> & _interstitial_concentration;
  const MaterialProperty<Real> & _interstitial_concentration_old;

  MaterialProperty<Real> & _vacancy_concentration;
  const MaterialProperty<Real> & _vacancy_concentration_old;
  /// @}

  /// @{ Constitutive parameters: glide
  const Real _b, _l_g, _v_f, _activation, _k, _T, _g_t, _p, _q;
  /// @}
  /// @{ Constitutive parameters: climb
  const Real _f, _atomic_vol, _D_i, _D_v, _z_not_i, _z_not_v, _Elas_mod;
  /// @}
  /// @{ Constitutive parameters: athermal slip resistance
  const Real _G, _q_rho, _r, _q_d;
  /// @}
  /// @{ Constitutive parameters: dislocation densities
  const Real _k_mul, _R_c, _beta_rho, _beta_i, _k_dyn, _k_c;
  /// @}
  /// @{ Constitutive parameters: point defects and loops
  const Real _K_not, _K_iv, _d_threshold, _i_not;
  /// @}
  /// @{ Irradiation dose parameters (initial loop density and size)
  const Real _A, _B, _dpa;
  /// @}

  /// @{ Initial state variable values
  const Real _dislocation_density_mobile_init;
  const Real _dislocation_density_immobile_init;
  const Real _interstitial_concentration_init;
  const Real _vacancy_concentration_init;
  /// @}

  /// @{ Rates of the state variables (multiplied by the substep dt in the update)
  std::vector<Real> _dislocation_density_mobile_increment;
  std::vector<Real> _dislocation_density_immobile_increment;
  std::vector<Real> _loop_density_increment;
  std::vector<Real> _loop_size_increment;
  /// @}

  /// @{ Dislocation sink strengths for point defects, S = D |z0 / E| sum_a |eta_a| (rho_M + rho_I)
  /// (1/s). These replace explicit c_i, c_v increments: updatePointDefects() solves the coupled
  /// backward Euler equations for c_i and c_v directly, using these values.
  Real _interstitial_sink_strength;
  Real _vacancy_sink_strength;
  /// @}

  /// @{ Substepping cache
  std::vector<Real> _previous_substep_slip_resistance;
  std::vector<Real> _previous_substep_dislocation_density_mobile;
  std::vector<Real> _previous_substep_dislocation_density_immobile;
  std::vector<Real> _previous_substep_loop_density;
  std::vector<Real> _previous_substep_loop_size;
  Real _previous_substep_interstitial_concentration;
  Real _previous_substep_vacancy_concentration;
  /// @}

  /// @{ Iteration cache for the convergence check
  std::vector<Real> _slip_resistance_before_update;
  std::vector<Real> _dislocation_density_mobile_before_update;
  std::vector<Real> _dislocation_density_immobile_before_update;
  std::vector<Real> _loop_density_before_update;
  std::vector<Real> _loop_size_before_update;
  Real _interstitial_concentration_before_update;
  Real _vacancy_concentration_before_update;
  /// @}
};
