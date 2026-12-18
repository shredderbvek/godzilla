//
// Created by ghostrobot96 on 12/16/26.
//
#pragma once
#include "CrystalPlasticityGlideClimbStressUpdateBase.h"

/*
 * CrystalPlasticityBussoOrowanIrradiationCreepUpdate uses the multiplicative decomposition
 * of the deformation gradient and solves the PK2 stress residual equation at the intermediate
 * configuration to evolve the material state. The plastic velocity gradient is additively
 * decomposed into contribution from dislocation glide and climb. The internal variables are
 * updated using a predictor-corrector algorithm. Backward Euler Integration scheme is used
 * for the dislocation and defect rate equations.
 */
class CrystalPlasticityBussoOrowanIrradiationCreepUpdate: public CrystalPlasticityGlideClimbStressUpdateBase
{
public:
  static InputParameters validParams();
  CrystalPlasticityBussoOrowanIrradiationCreepUpdate(const InputParameters & parameters);
protected:
  virtual void initQpStatefulProperties() override;

  virtual void setInitialConstitutiveVariableValues() override;

  virtual void setSubstepConstitutiveVariableValues() override;

  virtual void updateSubstepConstitutiveVariableValues() override;

  virtual void calculateSlipResistance() override;

  virtual bool calculateSlipRate() override;

  bool calculateSlipRateGlide(); //helper method to calculate slip rate due to glide

  bool calculateSlipRateClimb(); // helper method to calculate slip rate due to climb

  virtual void calculateEquivalentSlipIncrement(RankTwoTensor & equivalent_slip_increment) override;

  virtual void calculateConstitutiveSlipDerivative(std::vector<Real> & dslip_dtau, std::vector<Real> & dslip_deta) override;

  void calculateSlipDerivativeGlide(std::vector<Real> & dslip_dtau); //helper method to calculate dslip_dtau

  void calculateSlipDerivativeClimb(std::vector<Real> & dslip_deta); // helper method to calculate dslip_deta

  virtual void cacheStateVariablesBeforeUpdate() override;

  virtual void calculateStateVariableEvolutionRateComponent() override;

  // helper method to calculate increment in evolution equations of defects ( Defect density, defect size, interstitial and vacancy concentration)
  void calculateDefectEvolutionIncrement();

  // helper method t calculate increment in evolution equations of dislocation densities
  void calculateDislocationDensityEvolutionIncrement();

  //helper methods to calculate mechanisms contributing to evolution of dislocation densities
  Real calculateMultiplicationMobileDislocation(unsigned int i) const;

  Real calculateClimbRecoveryMobileDislocation(unsigned int i) const;

  Real calculateTrapMobileDislocation(unsigned int i) const;

  Real calculateMutualAnnMobileDislocation(unsigned int i) const;

  Real calculateInteractionImmobileDislocation(unsigned int i) const;

  Real calculateDynamicRecoveryImmobileDislocation(unsigned int i) const;

  virtual bool updateStateVariables() override;

  bool updateDefects(); //helper method to update the defect values for the current timestep after convergence

  bool updateDislocationDensities(); //helper method to update the dislocation density values for the current timestep after convergence

  virtual bool areConstitutiveStateVariablesConverged() override;

  // tolerance for internal state variables
  const Real _dislocation_density_mobile_tol;
  const Real _dislocation_density_immobile_tol;
  const Real _loop_density_tol;
  const Real _loop_size_tol;
  const Real _interstitial_concentration_tol;
  const Real _vacancy_concentration_tol;

  // Material properties for dislocation densities and defects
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

  // Increments
  std::vector<Real> _dislocation_density_mobile_increment;
  std::vector<Real> _dislocation_density_immobile_increment;
  std::vector<Real> _loop_density_increment;
  std::vector<Real> _loop_size_increment;
  Real _interstitial_concentration_increment;
  Real _vacancy_concentration_increment;

  // Substepping cache
  std::vector<Real> _previous_substep_dislocation_density_mobile;
  std::vector<Real> _previous_substep_dislocation_density_immobile;
  std::vector<Real> _previous_substep_loop_density;
  std::vector<Real> _previous_substep_loop_size;
  Real _previous_substep_interstitial_concentration;
  Real _previous_substep_vacancy_concentration;

  // Iteration cache for convergence check
  std::vector<Real> _dislocation_density_mobile_before_update;
  std::vector<Real> _dislocation_density_immobile_before_update;
  std::vector<Real> _loop_density_before_update;
  std::vector<Real> _loop_size_before_update;
  Real _interstitial_concentration_before_update;
  Real _vacancy_concentration_before_update;

  //constitutive parameters

  //constitutive parameter: slip rate (glide and climb)
  const Real _b, _l_g, _v_f, _activation, _k, _T, _g_t, _p, _q;
  const Real _atomic_vol, _D_i, _D_v, _z_not_i, _z_not_v, _Elas_mod, _f;
  //constitutive parameter: athermal slip resistance
  const Real _G, _q_rho, _r, _q_d;
  //constitutive parameter: dislocation densities
  const Real _k_mul, _R_c, _beta_rho, _beta_i, _k_dyn;
  //constitutive parameter: defects
  const Real _K_not, _K_iv, _d_threshold, _i_not;

  //irradiation dose params (init for loop density and loop size)
  const Real _A, _B, _dpa;

  //initial state variable values
  const Real _dislocation_density_mobile_init, _dislocation_density_immobile_init, interstitial_concentration_init, vacancy_concentration_init;
};
