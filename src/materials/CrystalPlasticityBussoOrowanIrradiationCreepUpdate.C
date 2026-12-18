//
// Created by ghostrobot96 on 12/17/26.
//
#include "CrystalPlasticityBussoOrowanIrradiationCreepUpdate.h"
#include "libmesh/int_range.h"
#include "libmesh/libmesh.h"
#include <cmath>
#include <algorithm>

registerMooseObject("godzillaApp", CrystalPlasticityBussoOrowanIrradiationCreepUpdate);

InputParameters
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::validParams()
{
  InputParameters params = CrystalPlasticityGlideClimbStressUpdateBase::validParams();
  params.addClassDescription("Dislocation density and defect driven crystal plasticity "
                             "irradiation creep model with glide and climb mechanics");
  // glide kinetics params
  params.addParam<Real>("b", 2.553e-7, "Burgers vector (mm)");
  params.addParam<Real>("l_g", 2.0e-5, "glide distance (mm)");
  params.addParam<Real>("v_f", 1.0e10, "attempt frequency (1/s)");
  params.addParam<Real>("activation", 3.32e-16, "activation energy (mJ)");
  params.addParam<Real>("k", 1.380649e-20, "Boltzmann constant (mJ/K)");
  params.addParam<Real>("T", 573.15, "Temperature (K)");
  params.addParam<Real>("g_t", 250, "Thermal resistance (MPa)");
  params.addParam<Real>("p", 0.5, "activation exponent p");
  params.addParam<Real>("q", 1.5, "activation exponent q");
  // climb kinetics params
  params.addParam<Real>("f", 1, "edge dislocation fraction");
  params.addParam<Real>("atomic_vol", 1.176e-20, "atomic volume (mm^3)");
  params.addParam<Real>("D_i", 1.743e-3, "interstitial diffusivity (mm^2/s)");
  params.addParam<Real>("D_v", 5.390e-11, "vacancy diffusivity (mm^2/s)");
  params.addParam<Real>("z_not_i", 1.2e-4, "interstitial capture coefficient");
  params.addParam<Real>("z_not_v", 1.0e-4, "vacancy capture coefficient");
  params.addParam<Real>("Elas_mod", 177000, "Young's modulus (MPa)");
  // athermal slip resistance parameters
  params.addParam<Real>("G", 68000, "shear modulus (MPa)");
  params.addParam<Real>("q_rho", 0.09, "dislocation barrier factor");
  params.addParam<Real>("r", 0.2, "latent hardening coefficient");
  params.addParam<Real>("q_d", 0.55, "loop strength factor");
  // dislocation density params
  params.addParam<Real>("k_mul", 0.06, "multiplication coefficient");
  params.addParam<Real>("R_c", 1.5e-6, "critical capture radius (mm)");
  params.addParam<Real>("beta_rho", 0.10, "dislocation immobilization constant");
  params.addParam<Real>("beta_i", 0.03, "loop immobilization constant");
  params.addParam<Real>("k_dyn", 100.0, "dynamic recovery coefficient");
  params.addParam<Real>("k_c", 350, "climb induced recovery constant");
  // point defects and loop evolution params
  params.addParam<Real>("k_not", 1.416e12, "Defect pair creation constant 1/(mm^3 s)");
  params.addParam<Real>("k_iv", 5.592e-9, "Defect pair recombination constant (mm^3/s)");
  params.addParam<Real>("d_threshold", 2.0e-6, "threshold loop diameter (mm)");
  params.addParam<Real>("i_not", 56, "Number of atoms in threshold loop");
  // initial state variable value params
  // NOTE: previous default was 1.0e-6 mm^-2, which is ~18 orders of magnitude too low.
  // 1.0e6 mm^-2 = 1.0e12 m^-2. Revert if 1e-6 was intentional.
  params.addParam<Real>(
      "dislocation_density_mobile_init", 1.0e6, "initial mobile dislocation density (mm^-2)");
  params.addParam<Real>(
      "dislocation_density_immobile_init", 1.0e6, "initial immobile dislocation density (mm^-2)");
  params.addParam<Real>(
      "interstitial_concentration_init", 1.0e11, "initial interstitial concentration (mm^-3)");
  params.addParam<Real>(
      "vacancy_concentration_init", 1.0e13, "initial vacancy concentration (mm^-3)");
  // state variable tolerance params
  params.addParam<Real>(
      "dislocation_density_mobile_tol", 1e-6, "mobile dislocation density tolerance");
  params.addParam<Real>(
      "dislocation_density_immobile_tol", 1e-6, "immobile dislocation density tolerance");
  params.addParam<Real>("loop_density_tol", 1e-6, "loop density tolerance");
  params.addParam<Real>("loop_size_tol", 1e-6, "loop size tolerance");
  params.addParam<Real>(
      "interstitial_concentration_tol", 1e-6, "interstitial concentration tolerance");
  params.addParam<Real>("vacancy_concentration_tol", 1e-6, "vacancy concentration tolerance");
  // switches for staged verification (state variable groups held fixed when false)
  params.addParam<bool>("evolve_dislocation_densities",
                        true,
                        "Evolve the mobile and immobile dislocation densities; if false they "
                        "stay at their initial/old values");
  params.addParam<bool>("evolve_loops",
                        true,
                        "Evolve the interstitial loop density and size; if false they stay at "
                        "their initial/old values");
  params.addParam<bool>("evolve_point_defects",
                        true,
                        "Evolve the interstitial and vacancy concentrations; if false they stay "
                        "at their initial/old values");
  // irradiation dose params
  params.addParam<Real>("A", 3.1e13, "loop density scaling factor (1/mm^3)");
  params.addParam<Real>("B", 6.25e-6, "loop size scaling factor (mm)");
  params.addParam<Real>("dpa", 2.85, "irradiation dose (dpa)");

  return params;
}

CrystalPlasticityBussoOrowanIrradiationCreepUpdate::CrystalPlasticityBussoOrowanIrradiationCreepUpdate(
    const InputParameters & parameters)
  : CrystalPlasticityGlideClimbStressUpdateBase(parameters),
    // state variable tolerances
    _dislocation_density_mobile_tol(getParam<Real>("dislocation_density_mobile_tol")),
    _dislocation_density_immobile_tol(getParam<Real>("dislocation_density_immobile_tol")),
    _loop_density_tol(getParam<Real>("loop_density_tol")),
    _loop_size_tol(getParam<Real>("loop_size_tol")),
    _interstitial_concentration_tol(getParam<Real>("interstitial_concentration_tol")),
    _vacancy_concentration_tol(getParam<Real>("vacancy_concentration_tol")),
    // staged verification switches
    _evolve_dislocation_densities(getParam<bool>("evolve_dislocation_densities")),
    _evolve_loops(getParam<bool>("evolve_loops")),
    _evolve_point_defects(getParam<bool>("evolve_point_defects")),
    // material properties
    _dislocation_density_mobile(
        declareProperty<std::vector<Real>>(_base_name + "dislocation_density_mobile")),
    _dislocation_density_mobile_old(
        getMaterialPropertyOld<std::vector<Real>>(_base_name + "dislocation_density_mobile")),
    _dislocation_density_immobile(
        declareProperty<std::vector<Real>>(_base_name + "dislocation_density_immobile")),
    _dislocation_density_immobile_old(
        getMaterialPropertyOld<std::vector<Real>>(_base_name + "dislocation_density_immobile")),
    _loop_density(declareProperty<std::vector<Real>>(_base_name + "loop_density")),
    _loop_density_old(getMaterialPropertyOld<std::vector<Real>>(_base_name + "loop_density")),
    _loop_size(declareProperty<std::vector<Real>>(_base_name + "loop_size")),
    _loop_size_old(getMaterialPropertyOld<std::vector<Real>>(_base_name + "loop_size")),
    _interstitial_concentration(declareProperty<Real>(_base_name + "interstitial_concentration")),
    _interstitial_concentration_old(
        getMaterialPropertyOld<Real>(_base_name + "interstitial_concentration")),
    _vacancy_concentration(declareProperty<Real>(_base_name + "vacancy_concentration")),
    _vacancy_concentration_old(getMaterialPropertyOld<Real>(_base_name + "vacancy_concentration")),
    // glide
    _b(getParam<Real>("b")),
    _l_g(getParam<Real>("l_g")),
    _v_f(getParam<Real>("v_f")),
    _activation(getParam<Real>("activation")),
    _k(getParam<Real>("k")),
    _T(getParam<Real>("T")),
    _g_t(getParam<Real>("g_t")),
    _p(getParam<Real>("p")),
    _q(getParam<Real>("q")),
    // climb
    _f(getParam<Real>("f")),
    _atomic_vol(getParam<Real>("atomic_vol")),
    _D_i(getParam<Real>("D_i")),
    _D_v(getParam<Real>("D_v")),
    _z_not_i(getParam<Real>("z_not_i")),
    _z_not_v(getParam<Real>("z_not_v")),
    _Elas_mod(getParam<Real>("Elas_mod")),
    // athermal slip resistance
    _G(getParam<Real>("G")),
    _q_rho(getParam<Real>("q_rho")),
    _r(getParam<Real>("r")),
    _q_d(getParam<Real>("q_d")),
    // dislocation densities
    _k_mul(getParam<Real>("k_mul")),
    _R_c(getParam<Real>("R_c")),
    _beta_rho(getParam<Real>("beta_rho")),
    _beta_i(getParam<Real>("beta_i")),
    _k_dyn(getParam<Real>("k_dyn")),
    _k_c(getParam<Real>("k_c")),
    // point and loop defects
    _K_not(getParam<Real>("k_not")),
    _K_iv(getParam<Real>("k_iv")),
    _d_threshold(getParam<Real>("d_threshold")),
    _i_not(getParam<Real>("i_not")),
    // irradiation dose
    _A(getParam<Real>("A")),
    _B(getParam<Real>("B")),
    _dpa(getParam<Real>("dpa")),
    // initial state variable values
    _dislocation_density_mobile_init(getParam<Real>("dislocation_density_mobile_init")),
    _dislocation_density_immobile_init(getParam<Real>("dislocation_density_immobile_init")),
    _interstitial_concentration_init(getParam<Real>("interstitial_concentration_init")),
    _vacancy_concentration_init(getParam<Real>("vacancy_concentration_init")),
    // rates
    _dislocation_density_mobile_increment(_number_slip_systems, 0.0),
    _dislocation_density_immobile_increment(_number_slip_systems, 0.0),
    _loop_density_increment(_number_slip_systems, 0.0),
    _loop_size_increment(_number_slip_systems, 0.0),
    _interstitial_sink_strength(0.0),
    _vacancy_sink_strength(0.0),
    // substepping cache
    _previous_substep_slip_resistance(_number_slip_systems, 0.0),
    _previous_substep_dislocation_density_mobile(_number_slip_systems, 0.0),
    _previous_substep_dislocation_density_immobile(_number_slip_systems, 0.0),
    _previous_substep_loop_density(_number_slip_systems, 0.0),
    _previous_substep_loop_size(_number_slip_systems, 0.0),
    _previous_substep_interstitial_concentration(0.0),
    _previous_substep_vacancy_concentration(0.0),
    // iteration cache for convergence
    _slip_resistance_before_update(_number_slip_systems, 0.0),
    _dislocation_density_mobile_before_update(_number_slip_systems, 0.0),
    _dislocation_density_immobile_before_update(_number_slip_systems, 0.0),
    _loop_density_before_update(_number_slip_systems, 0.0),
    _loop_size_before_update(_number_slip_systems, 0.0),
    _interstitial_concentration_before_update(0.0),
    _vacancy_concentration_before_update(0.0)
{
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::initQpStatefulProperties()
{
  CrystalPlasticityGlideClimbStressUpdateBase::initQpStatefulProperties();

  _dislocation_density_mobile[_qp].resize(_number_slip_systems);
  _dislocation_density_immobile[_qp].resize(_number_slip_systems);
  _loop_density[_qp].resize(_number_slip_systems);
  _loop_size[_qp].resize(_number_slip_systems);

  const Real initial_loop_density = (_dpa > 0.0) ? _A * std::sqrt(_dpa) : 0.0;
  const Real initial_loop_size = (_dpa > 0.0) ? _B * std::sqrt(_dpa) : 0.0;

  _interstitial_concentration[_qp] = _interstitial_concentration_init;
  _vacancy_concentration[_qp] = _vacancy_concentration_init;

  for (const auto i : make_range(_number_slip_systems))
  {
    _slip_increment_glide[_qp][i] = 0.0;
    _plastic_deformation_increment_climb[_qp][i] = 0.0;
    _dislocation_density_mobile[_qp][i] = _dislocation_density_mobile_init;
    _dislocation_density_immobile[_qp][i] = _dislocation_density_immobile_init;
    _loop_density[_qp][i] = initial_loop_density;
    _loop_size[_qp][i] = initial_loop_size;
  }

  // initialize the slip resistance from the initial state so that _slip_resistance_old
  // is physical (not zero) on the first time step
  calculateSlipResistance();
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipResistance()
{
  for (const auto i : make_range(_number_slip_systems))
  {
    Real sum_rho = 0.0;
    for (const auto j : make_range(_number_slip_systems))
    {
      const Real q_ab = (i == j) ? 1.0 : _r;
      sum_rho += q_ab * (_dislocation_density_mobile[_qp][j] +
                         _dislocation_density_immobile[_qp][j]);
    }
    const Real rad = _q_rho * sum_rho + _q_d * _loop_density[_qp][i] * _loop_size[_qp][i];
    _slip_resistance[_qp][i] = _G * _b * std::sqrt(std::max<Real>(rad, 0.0));
  }
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::setInitialConstitutiveVariableValues()
{
  CrystalPlasticityGlideClimbStressUpdateBase::setInitialConstitutiveVariableValues();

  _slip_resistance[_qp] = _slip_resistance_old[_qp];
  _dislocation_density_mobile[_qp] = _dislocation_density_mobile_old[_qp];
  _dislocation_density_immobile[_qp] = _dislocation_density_immobile_old[_qp];
  _loop_density[_qp] = _loop_density_old[_qp];
  _loop_size[_qp] = _loop_size_old[_qp];
  _interstitial_concentration[_qp] = _interstitial_concentration_old[_qp];
  _vacancy_concentration[_qp] = _vacancy_concentration_old[_qp];

  _previous_substep_slip_resistance = _slip_resistance_old[_qp];
  _previous_substep_dislocation_density_mobile = _dislocation_density_mobile_old[_qp];
  _previous_substep_dislocation_density_immobile = _dislocation_density_immobile_old[_qp];
  _previous_substep_loop_density = _loop_density_old[_qp];
  _previous_substep_loop_size = _loop_size_old[_qp];
  _previous_substep_interstitial_concentration = _interstitial_concentration_old[_qp];
  _previous_substep_vacancy_concentration = _vacancy_concentration_old[_qp];
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::setSubstepConstitutiveVariableValues()
{
  CrystalPlasticityGlideClimbStressUpdateBase::setSubstepConstitutiveVariableValues();

  _slip_resistance[_qp] = _previous_substep_slip_resistance;
  _dislocation_density_mobile[_qp] = _previous_substep_dislocation_density_mobile;
  _dislocation_density_immobile[_qp] = _previous_substep_dislocation_density_immobile;
  _loop_density[_qp] = _previous_substep_loop_density;
  _loop_size[_qp] = _previous_substep_loop_size;
  _interstitial_concentration[_qp] = _previous_substep_interstitial_concentration;
  _vacancy_concentration[_qp] = _previous_substep_vacancy_concentration;
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updateSubstepConstitutiveVariableValues()
{
  CrystalPlasticityGlideClimbStressUpdateBase::updateSubstepConstitutiveVariableValues();

  _previous_substep_slip_resistance = _slip_resistance[_qp];
  _previous_substep_dislocation_density_mobile = _dislocation_density_mobile[_qp];
  _previous_substep_dislocation_density_immobile = _dislocation_density_immobile[_qp];
  _previous_substep_loop_density = _loop_density[_qp];
  _previous_substep_loop_size = _loop_size[_qp];
  _previous_substep_interstitial_concentration = _interstitial_concentration[_qp];
  _previous_substep_vacancy_concentration = _vacancy_concentration[_qp];
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipRate()
{
  if (!calculateSlipRateGlide())
    return false;

  return calculateSlipRateClimb();
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipRateGlide()
{
  const Real aggregate_coeff = _activation / (_k * _T);

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real abs_tau = std::abs(_tau[_qp][i]);
    const Real g = _slip_resistance[_qp][i];
    const Real glide_rate_coeff = _dislocation_density_mobile[_qp][i] * _b * _l_g * _v_f;

    if (abs_tau <= g)
      _slip_increment_glide[_qp][i] = 0.0;
    else
    {
      const Real stress_ratio = (abs_tau - g) / _g_t;

      // Barrier term: 1 - (tau_eff / g_t)^p, set to zero once the stress exceeds the threshold
      Real barrier = 0.0;
      if (stress_ratio < 1.0)
        barrier = 1.0 - std::pow(stress_ratio, _p);

      Real slip_rate = glide_rate_coeff * std::exp(-aggregate_coeff * std::pow(barrier, _q));
      if (_tau[_qp][i] < 0.0)
        slip_rate = -slip_rate;

      _slip_increment_glide[_qp][i] = slip_rate;
    }

    if (std::abs(_slip_increment_glide[_qp][i]) * _substep_dt > _slip_incr_glide_tol)
    {
      if (_print_convergence_message)
        mooseWarning("Maximum allowable slip increment due to glide exceeded: ",
                     std::abs(_slip_increment_glide[_qp][i]) * _substep_dt);
      return false;
    }
  }
  return true;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipRateClimb()
{
  const Real defect_flux = _z_not_i * _D_i * _interstitial_concentration[_qp] -
                           _z_not_v * _D_v * _vacancy_concentration[_qp];

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real agg_coeff = _f * _dislocation_density_mobile[_qp][i] * _atomic_vol / _Elas_mod;
    _plastic_deformation_increment_climb[_qp][i] = agg_coeff * defect_flux * _eta[_qp][i];

    if (std::abs(_plastic_deformation_increment_climb[_qp][i]) * _substep_dt >
        _plastic_deformation_incr_climb_tol)
    {
      if (_print_convergence_message)
        mooseWarning("Maximum allowable plastic deformation increment due to climb exceeded: ",
                     std::abs(_plastic_deformation_increment_climb[_qp][i]) * _substep_dt);
      return false;
    }
  }
  return true;
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateConstitutiveSlipDerivative(
    std::vector<Real> & dslip_dtau, std::vector<Real> & dslip_deta)
{
  calculateSlipDerivativeGlide(dslip_dtau);
  calculateSlipDerivativeClimb(dslip_deta);
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipDerivativeGlide(
    std::vector<Real> & dslip_dtau)
{
  const Real aggregate_coeff = _activation / (_k * _T);

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real abs_tau = std::abs(_tau[_qp][i]);
    const Real g = _slip_resistance[_qp][i];
    const Real glide_rate_coeff = _dislocation_density_mobile[_qp][i] * _b * _l_g * _v_f;

    if (abs_tau <= g)
    {
      dslip_dtau[i] = 0.0;
      continue;
    }

    const Real stress_ratio = (abs_tau - g) / _g_t;
    if (stress_ratio >= 1.0)
    {
      // rate is saturated (barrier = 0), so it no longer depends on tau
      dslip_dtau[i] = 0.0;
      continue;
    }

    // Numerical guard against the 0^(p-1) singularity as stress_ratio -> 0
    const Real u_safe = std::max<Real>(stress_ratio, 1.0e-12);
    const Real barrier_safe = std::max<Real>(1.0 - std::pow(u_safe, _p), 1.0e-12);

    const Real prefactor = (aggregate_coeff * _p * _q * glide_rate_coeff) / _g_t;
    const Real exp_term = std::exp(-aggregate_coeff * std::pow(barrier_safe, _q));

    // d(sgn(tau) f(|tau|))/d(tau) = f'(|tau|) >= 0
    dslip_dtau[i] =
        prefactor * exp_term * std::pow(barrier_safe, _q - 1.0) * std::pow(u_safe, _p - 1.0);
  }
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateSlipDerivativeClimb(
    std::vector<Real> & dslip_deta)
{
  const Real defect_flux = _z_not_i * _D_i * _interstitial_concentration[_qp] -
                           _z_not_v * _D_v * _vacancy_concentration[_qp];

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real agg_coeff = _f * _dislocation_density_mobile[_qp][i] * _atomic_vol / _Elas_mod;
    dslip_deta[i] = agg_coeff * defect_flux;
  }
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::cacheStateVariablesBeforeUpdate()
{
  _slip_resistance_before_update = _slip_resistance[_qp];
  _dislocation_density_mobile_before_update = _dislocation_density_mobile[_qp];
  _dislocation_density_immobile_before_update = _dislocation_density_immobile[_qp];
  _loop_density_before_update = _loop_density[_qp];
  _loop_size_before_update = _loop_size[_qp];
  _interstitial_concentration_before_update = _interstitial_concentration[_qp];
  _vacancy_concentration_before_update = _vacancy_concentration[_qp];
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateStateVariableEvolutionRateComponent()
{
  calculateDislocationDensityEvolutionIncrement();
  calculateDefectEvolutionIncrement();
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateDislocationDensityEvolutionIncrement()
{
  Real sum_rho_M = 0.0;
  for (const auto i : make_range(_number_slip_systems))
    sum_rho_M += std::max<Real>(_dislocation_density_mobile[_qp][i], 0.0);

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real rho_M = std::max<Real>(_dislocation_density_mobile[_qp][i], 0.0);
    const Real rho_I = std::max<Real>(_dislocation_density_immobile[_qp][i], 0.0);
    const Real d_i = std::max<Real>(_loop_size[_qp][i], 0.0);
    const Real loop_obstacle = std::sqrt(std::max<Real>(_loop_density[_qp][i] * d_i, 0.0));

    const Real gdot_g = std::abs(_slip_increment_glide[_qp][i]);
    const Real gdot_c = std::abs(_plastic_deformation_increment_climb[_qp][i]);

    // multiplication of mobile dislocations
    const Real mul = _k_mul / _b * std::sqrt(sum_rho_M) * gdot_g;
    // climb-induced recovery of mobile dislocations
    const Real climb = _k_c * rho_M * gdot_c;
    // trapping of mobile dislocations (per slip system, as in the model notes)
    const Real trap = (_beta_rho * std::sqrt(rho_M + rho_I) + _beta_i * loop_obstacle) / _b * gdot_g;
    // mutual annihilation of mobile dislocations
    const Real mutual = 2.0 * _R_c / _b * rho_M * gdot_g;
    // annihilation of immobile dislocations with interstitial loops (R_s = d_i / 2)
    const Real ann = 0.5 * d_i / _b * loop_obstacle * std::sqrt(rho_I) * gdot_g;
    // dynamic recovery of immobile dislocations
    const Real dyn = _k_dyn * rho_I * (gdot_g + gdot_c);

    _dislocation_density_mobile_increment[i] = mul - climb - mutual - trap;
    _dislocation_density_immobile_increment[i] = trap - ann - dyn;
  }
}

void
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::calculateDefectEvolutionIncrement()
{
  // dislocation sink strength for point defects
  Real sink_sum = 0.0;
  for (const auto i : make_range(_number_slip_systems))
    sink_sum += std::abs(_eta[_qp][i]) * (std::max<Real>(_dislocation_density_mobile[_qp][i], 0.0) +
                                          std::max<Real>(_dislocation_density_immobile[_qp][i], 0.0));

  _interstitial_sink_strength = _D_i * std::abs(_z_not_i / _Elas_mod) * sink_sum;
  _vacancy_sink_strength = _D_v * std::abs(_z_not_v / _Elas_mod) * sink_sum;

  // loop density and loop size rates
  const Real loop_size_coeff = _d_threshold * _d_threshold * _D_i * 0.5 / _i_not;
  const Real c_i = std::max<Real>(_interstitial_concentration[_qp], 0.0);

  for (const auto i : make_range(_number_slip_systems))
  {
    const Real rho_M = std::max<Real>(_dislocation_density_mobile[_qp][i], 0.0);
    const Real rho_I = std::max<Real>(_dislocation_density_immobile[_qp][i], 0.0);
    const Real N_i = std::max<Real>(_loop_density[_qp][i], 0.0);
    const Real d_i = std::max<Real>(_loop_size[_qp][i], 0.0);
    const Real N_d = N_i * d_i;

    const Real gdot_g = std::abs(_slip_increment_glide[_qp][i]);
    const Real gdot_c = std::abs(_plastic_deformation_increment_climb[_qp][i]);

    // new loops from climb: if no loops exist yet, they are created at the threshold size
    const Real d_eff = (d_i > _zero_tol) ? d_i : _d_threshold;
    const Real climb_evol = _k_c * rho_M * gdot_c / (libMesh::pi * d_eff);
    const Real ann_evol = 0.5 / _b * std::sqrt(N_d) * std::sqrt(rho_I) * gdot_g;

    _loop_density_increment[i] = climb_evol - ann_evol;

    // loop growth needs existing loops; guard the division by N_i d_i
    if (N_d > _zero_tol)
      _loop_size_increment[i] =
          loop_size_coeff * std::abs(_z_not_i * _eta[_qp][i] / _Elas_mod) * rho_M * c_i / N_d;
    else
      _loop_size_increment[i] = 0.0;
  }
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updateStateVariables()
{
  // Each group is updated only if its switch is on; otherwise it is held at the previous substep
  // value (frozen). All groups are visited so every state variable is set in this iteration.
  bool ok = true;

  if (_evolve_point_defects)
    ok = updatePointDefects() && ok;
  else
  {
    _interstitial_concentration[_qp] = _previous_substep_interstitial_concentration;
    _vacancy_concentration[_qp] = _previous_substep_vacancy_concentration;
  }

  if (_evolve_loops)
    ok = updateLoopDefects() && ok;
  else
  {
    _loop_density[_qp] = _previous_substep_loop_density;
    _loop_size[_qp] = _previous_substep_loop_size;
  }

  if (_evolve_dislocation_densities)
    ok = updateDislocationDensities() && ok;
  else
  {
    _dislocation_density_mobile[_qp] = _previous_substep_dislocation_density_mobile;
    _dislocation_density_immobile[_qp] = _previous_substep_dislocation_density_immobile;
  }

  return ok;
}

Real
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updateWithZeroFloor(const Real previous,
                                                                         const Real increment) const
{
  if (previous < _zero_tol && increment < 0.0)
    return previous;
  return previous + increment;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updatePointDefects()
{
  // Exact backward Euler solution of the coupled point defect equations over the substep:
  //   c_i (1 + S_i dt) + K_iv dt c_i c_v = c_i,n + K0 dt
  //   c_v (1 + S_v dt) + K_iv dt c_i c_v = c_v,n + K0 dt
  // The sink strengths S_i, S_v (from calculateDefectEvolutionIncrement) are frozen at the current
  // Picard iterate of rho and eta; the c_i - c_v coupling itself is solved exactly, so it does
  // not rely on the Picard loop. Subtracting the equations gives c_v linear in c_i, which leaves
  // a quadratic in c_i with exactly one positive root. Unconditionally stable and positive.
  //
  // (A Jacobi-type update with c_i, c_v lagged by one Picard iteration under-predicts the slow
  // vacancy build-up when K_iv c_i dt ~ 1, because the per-iteration change is below the
  // relative convergence tolerance and the loop stops after one pass.)
  const Real dt = _substep_dt;
  const Real a = 1.0 + _interstitial_sink_strength * dt;
  const Real b = 1.0 + _vacancy_sink_strength * dt;
  const Real k = _K_iv * dt;
  const Real P_i = _previous_substep_interstitial_concentration + _K_not * dt;
  const Real P_v = _previous_substep_vacancy_concentration + _K_not * dt;

  // A c_i^2 + B c_i - P_i = 0, with A = k a / b and B = a - k (P_i - P_v) / b
  const Real A = k * a / b;
  const Real B = a - k * (P_i - P_v) / b;
  const Real discriminant = B * B + 4.0 * A * P_i;

  Real c_i = 0.0;
  if (P_i > 0.0 && discriminant >= 0.0)
    // stable form of the positive root, (-B + sqrt(B^2 + 4 A P_i)) / (2 A), without cancellation
    c_i = 2.0 * P_i / (B + std::sqrt(discriminant));
  const Real c_v = P_v / (b + k * c_i);

  _interstitial_concentration[_qp] = c_i;
  _vacancy_concentration[_qp] = c_v;

  if (!std::isfinite(c_i) || !std::isfinite(c_v) || c_i < 0.0 || c_v < 0.0)
  {
    if (_print_convergence_message)
      mooseWarning("Negative point defect concentration at qp ", _qp);
    return false;
  }
  return true;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updateLoopDefects()
{
  for (const auto i : make_range(_number_slip_systems))
  {
    _loop_density[_qp][i] =
        updateWithZeroFloor(_previous_substep_loop_density[i], _loop_density_increment[i] * _substep_dt);
    _loop_size[_qp][i] =
        updateWithZeroFloor(_previous_substep_loop_size[i], _loop_size_increment[i] * _substep_dt);

    if (_loop_density[_qp][i] < 0.0 || _loop_size[_qp][i] < 0.0)
    {
      if (_print_convergence_message)
        mooseWarning("Negative loop density or loop size on slip system ", i, " at qp ", _qp);
      return false;
    }
  }
  return true;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::updateDislocationDensities()
{
  for (const auto i : make_range(_number_slip_systems))
  {
    _dislocation_density_mobile[_qp][i] =
        updateWithZeroFloor(_previous_substep_dislocation_density_mobile[i],
                            _dislocation_density_mobile_increment[i] * _substep_dt);
    _dislocation_density_immobile[_qp][i] =
        updateWithZeroFloor(_previous_substep_dislocation_density_immobile[i],
                            _dislocation_density_immobile_increment[i] * _substep_dt);

    if (_dislocation_density_mobile[_qp][i] < 0.0 || _dislocation_density_immobile[_qp][i] < 0.0)
    {
      if (_print_convergence_message)
        mooseWarning("Negative dislocation density on slip system ", i, " at qp ", _qp);
      return false;
    }
  }
  return true;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::isScalarStateVariableConverged(
    const Real current_var,
    const Real var_before_update,
    const Real previous_substep_var,
    const Real tolerance) const
{
  const Real diff_val = std::abs(var_before_update - current_var);
  const Real abs_prev_substep_val = std::abs(previous_substep_var);

  if (abs_prev_substep_val < _zero_tol)
    return diff_val <= _zero_tol;

  return diff_val <= tolerance * abs_prev_substep_val;
}

bool
CrystalPlasticityBussoOrowanIrradiationCreepUpdate::areConstitutiveStateVariablesConverged()
{
  return isConstitutiveStateVariableConverged(_slip_resistance[_qp],
                                              _slip_resistance_before_update,
                                              _previous_substep_slip_resistance,
                                              _resistance_tol) &&
         isConstitutiveStateVariableConverged(_dislocation_density_mobile[_qp],
                                              _dislocation_density_mobile_before_update,
                                              _previous_substep_dislocation_density_mobile,
                                              _dislocation_density_mobile_tol) &&
         isConstitutiveStateVariableConverged(_dislocation_density_immobile[_qp],
                                              _dislocation_density_immobile_before_update,
                                              _previous_substep_dislocation_density_immobile,
                                              _dislocation_density_immobile_tol) &&
         isConstitutiveStateVariableConverged(_loop_density[_qp],
                                              _loop_density_before_update,
                                              _previous_substep_loop_density,
                                              _loop_density_tol) &&
         isConstitutiveStateVariableConverged(_loop_size[_qp],
                                              _loop_size_before_update,
                                              _previous_substep_loop_size,
                                              _loop_size_tol) &&
         isScalarStateVariableConverged(_interstitial_concentration[_qp],
                                        _interstitial_concentration_before_update,
                                        _previous_substep_interstitial_concentration,
                                        _interstitial_concentration_tol) &&
         isScalarStateVariableConverged(_vacancy_concentration[_qp],
                                        _vacancy_concentration_before_update,
                                        _previous_substep_vacancy_concentration,
                                        _vacancy_concentration_tol);
}
