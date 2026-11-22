#include "CrystalPlasticityKalidindiVoceUpdate.h"
#include "libmesh/int_range.h"

registerMooseObject("godzillaApp", CrystalPlasticityKalidindiVoceUpdate);

InputParameters
CrystalPlasticityKalidindiVoceUpdate::validParams()
{
  InputParameters params = CrystalPlasticityKalidindiUpdate::validParams();
  params.addClassDescription(
      "Generalized Voce hardening with rate-dependent saturation strength and anisotropic "
      "slip-system interactions.");
  params.addParam<Real>("gss_sat_initial", 37.8, "Reference saturation strength");
  params.addParam<Real>("xm_gss", 5e-4, "saturation strength rate scaling exponent");
  params.addParam<Real>("ao_sat", 5e10, "Reference total slip rate for saturation strength");
  params.addParam<Real>("n_gss", 1, "non-linear Voce hardening exponent");
  params.addParam<bool>(
      "is_gss_sat_constant", false, "Use gss_sat_initial as a constant saturation strength");

  return params;
}

CrystalPlasticityKalidindiVoceUpdate::CrystalPlasticityKalidindiVoceUpdate(
  const InputParameters & parameters)
  : CrystalPlasticityKalidindiUpdate(parameters),
    _gss_sat_initial(getParam<Real>("gss_sat_initial")),
    _xm_gss(getParam<Real>("xm_gss")),
    _ao_sat(getParam<Real>("ao_sat")),
    _n_gss(getParam<Real>("n_gss")),
    _is_gss_sat_constant(getParam<bool>("is_gss_sat_constant"))
{
}

void
CrystalPlasticityKalidindiVoceUpdate::calculateStateVariableEvolutionRateComponent()
{
  Real total_slip_rate = 0.0;

  for (const auto i : make_range(_number_slip_systems))
  {
    _slip_resistance_increment[i] = 0.0;
    total_slip_rate += std::abs(_slip_increment[_qp][i]);
  }

  Real gss_sat = _gss_sat_initial;
  if (!_is_gss_sat_constant && total_slip_rate > 0.0)
  {
    gss_sat = _gss_sat_initial * std::pow(total_slip_rate / _ao_sat, _xm_gss);
  }

  for (const auto i : make_range(_number_slip_systems))
  {
    Real weighted_slip_rate = 0.0;

    Real h_ratio = (gss_sat - _slip_resistance[_qp][i]) / (gss_sat - _gss_initial);
    if (_n_gss != 1.0)
      h_ratio = std::pow(std::abs(h_ratio), _n_gss);

    for (const auto j : make_range(_number_slip_systems))
    {
      const unsigned int iplane = i / 3;
      const unsigned int jplane = j / 3;

      if (iplane == jplane) // self vs latent hardening
        weighted_slip_rate += std::abs(_slip_increment[_qp][j]);
      else
        weighted_slip_rate += _r * std::abs(_slip_increment[_qp][j]);
    }
    _slip_resistance_increment[i] = _h * h_ratio * weighted_slip_rate;
  }
}
