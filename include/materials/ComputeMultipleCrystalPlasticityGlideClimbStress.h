//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
//
// Modified by ghostrobot96: accepts both stock MOOSE crystal plasticity models
// (CrystalPlasticityStressUpdateBase) and glide + climb models
// (CrystalPlasticityGlideClimbStressUpdateBase) in the same crystal_plasticity_models list.

#pragma once

#include "ComputeFiniteStrainElasticStress.h"

#include "CrystalPlasticityStressUpdateBase.h"
#include "CrystalPlasticityGlideClimbStressUpdateBase.h"
#include "ComputeCrystalPlasticityEigenstrainBase.h"

#include "RankTwoTensor.h"
#include "RankFourTensor.h"

/**
 * ComputeMultipleCrystalPlasticityGlideClimbStress uses the multiplicative decomposition of the
 * deformation gradient and solves the PK2 stress residual equation at the intermediate
 * configuration to evolve the material state. The internal variables are updated using an
 * iterative predictor-corrector algorithm. Backward Euler integration rule is used for the rate
 * equations.
 *
 * It is a copy of ComputeMultipleCrystalPlasticityStress that accepts models derived from either
 * CrystalPlasticityStressUpdateBase (stock MOOSE, glide/twinning) or
 * CrystalPlasticityGlideClimbStressUpdateBase (glide + climb). The models are called in the order
 * given in crystal_plasticity_models. The per-model plastic deformation gradient derivative is
 * zeroed before each model, so several models contribute to the Jacobian exactly once.
 *
 * The constitutive models must set compute = false (done in both base classes).
 */
class ComputeMultipleCrystalPlasticityGlideClimbStress : public ComputeFiniteStrainElasticStress
{
public:
  static InputParameters validParams();

  ComputeMultipleCrystalPlasticityGlideClimbStress(const InputParameters & parameters);

  virtual void initialSetup() override;

protected:
  virtual void computeQpStress() override;

  /**
   * Updates the stress (PK2) at a quadrature point by calling constiutive
   * relationship as defined in a child class
   * Solves stress residual equation using Newton - Raphson: Updates slip
   * system resistances iteratively
   */
  virtual void updateStress(RankTwoTensor & cauchy_stress, RankFourTensor & jacobian_mult);

  /**
   * initializes the stateful properties such as PK2 stress, resolved shear
   * stress, plastic deformation gradient, slip system resistances, etc.
   */
  virtual void initQpStatefulProperties() override;

  /// Calls the residual and jacobian functions used in the stress update algorithm.
  void calculateResidualAndJacobian();

  /**
   * Reset the PK2 stress and the inverse deformation gradient to old values and
   * provide an interface for inheriting classes to reset material properties
   */
  void preSolveQp();

  /// Solve the stress and internal state variables at each qp
  void solveQp();

  /// Save the final stress and internal variable values after the iterative solve.
  void postSolveQp(RankTwoTensor & stress_new, RankFourTensor & jacobian_mult);

  /// Solves the internal variables as a function of the slip specified by the models
  void solveStateVariables();

  /// solves for stress, updates plastic deformation gradient.
  void solveStress();

  /**
   * Calculate stress residual as the difference between the stored material
   * property PK2 stress and the elastic PK2 stress calculated from the
   * constitutively defined equivalent_slip_increment.
   */
  void calculateResidual();

  /**
   * Calculates the jacobian as
   * $\mathbf{J} = \mathbf{I} - \mathbf{C} \frac{d\mathbf{E}^e}{d\mathbf{F}^e}
   * \frac{d\mathbf{F}^e}{d\mathbf{F}^P^{-1}} \frac{d\mathbf{F}^P^{-1}}{d\mathbf{PK2}}$
   */
  void calculateJacobian();

  ///@{Calculates the tangent moduli for use as a preconditioner, using the elastic or
  /// elastic-plastic option as specified by the user
  void calcTangentModuli(RankFourTensor & jacobian_mult);
  void elasticTangentModuli(RankFourTensor & jacobian_mult);
  void elastoPlasticTangentModuli(RankFourTensor & jacobian_mult);
  ///@}

  /// performs the line search update
  bool lineSearchUpdate(const Real & rnorm_prev, const RankTwoTensor & dpk2);

  /// Calculates the deformation gradient due to eigenstrain
  void calculateEigenstrainDeformationGrad();

  /**
   * One entry of crystal_plasticity_models: exactly one of the two pointers is set,
   * depending on which base class the model derives from.
   */
  struct ModelEntry
  {
    CrystalPlasticityStressUpdateBase * stock = nullptr;
    CrystalPlasticityGlideClimbStressUpdateBase * glide_climb = nullptr;
  };

  /**
   * Calls f(model) for every model, in input order. f must be callable with both base class
   * types, e.g. a generic lambda [&](auto & model) { ... }. Every method used here has the same
   * name and signature in both base classes.
   */
  template <typename F>
  void forAllModels(F && f)
  {
    for (auto & entry : _model_entries)
    {
      if (entry.stock)
        f(*entry.stock);
      else
        f(*entry.glide_climb);
    }
  }

  /**
   * Like forAllModels, but f returns bool and the loop stops at the first model that returns
   * false. Returns true only if every model returned true.
   */
  template <typename F>
  bool forAllModelsWhile(F && f)
  {
    for (auto & entry : _model_entries)
    {
      const bool ok = entry.stock ? f(*entry.stock) : f(*entry.glide_climb);
      if (!ok)
        return false;
    }
    return true;
  }

  /// number of plastic models
  const unsigned _num_models;

  /// The user supplied crystal plasticity constitutive models, in input order
  std::vector<ModelEntry> _model_entries;

  /// number of eigenstrains
  const unsigned _num_eigenstrains;

  /// The user supplied cyrstal plasticity eigenstrains
  std::vector<ComputeCrystalPlasticityEigenstrainBase *> _eigenstrains;

  /// optional parameter to define several mechanical systems on the same block, e.g. multiple phases
  const std::string _base_name;

  /// Elasticity tensor as defined by a separate class
  const MaterialProperty<RankFourTensor> & _elasticity_tensor;

  /// Stress residual equation relative tolerance
  Real _rtol;
  /// Stress residual equation absolute tolerance
  Real _abs_tol;

  /// Residual tensor
  RankTwoTensor _residual_tensor;
  /// Jacobian tensor
  RankFourTensor _jacobian;

  /// Maximum number of iterations for stress update
  unsigned int _maxiter;
  /// Maximum number of iterations for internal variable update
  unsigned int _maxiterg;

  /// Type of tangent moduli calculation
  const enum class TangentModuliType { EXACT, NONE } _tan_mod_type;

  /// Maximum number of substep iterations
  unsigned int _max_substep_iter;

  /// time step size during substepping
  Real _substep_dt;

  /// Flag to activate line serach
  bool _use_line_search;

  /// Minimum line search step size
  Real _min_line_search_step_size;

  /// Line search bisection method tolerance
  Real _line_search_tolerance;

  /// Line search bisection method maximum iteration number
  unsigned int _line_search_max_iterations;

  /// line search method
  const enum class LineSearchMethod { CutHalf, Bisection } _line_search_method;

  ///@{Plastic deformation gradient RankTwoTensor for the crystal
  MaterialProperty<RankTwoTensor> & _plastic_deformation_gradient;
  const MaterialProperty<RankTwoTensor> & _plastic_deformation_gradient_old;
  ///@}

  ///@{ Generalized eigenstrain deformation gradient RankTwoTensor for the crystal
  MaterialProperty<RankTwoTensor> * _eigenstrain_deformation_gradient;
  const MaterialProperty<RankTwoTensor> * _eigenstrain_deformation_gradient_old;
  ///@}

  ///@{Total deformation gradient RankTwoTensor for the crystal
  const MaterialProperty<RankTwoTensor> & _deformation_gradient;
  const MaterialProperty<RankTwoTensor> & _deformation_gradient_old;
  ///@}

  ///@{Second Piola-Kirchoff stress measure
  MaterialProperty<RankTwoTensor> & _pk2;
  const MaterialProperty<RankTwoTensor> & _pk2_old;
  ///@}

  /// Lagrangian total strain measure for the entire crystal
  MaterialProperty<RankTwoTensor> & _total_lagrangian_strain;

  /**
   * Tracks the rotation of the crystal during deformation
   * Note: this rotation tensor is not applied to the crystal lattice
   */
  MaterialProperty<RankTwoTensor> & _updated_rotation;
  const MaterialProperty<RankTwoTensor> & _updated_rotation_old;

  /// Misorientation angle of the crystal during deformation
  MaterialProperty<Real> & _misorientation;

  /**
   * Crystal rotation in the original, or reference, configuration as defined by
   * Euler angle arguments in the ComputeElasticityTensor classes
   */
  const MaterialProperty<RankTwoTensor> & _crysrot;

  ///@{Helper deformation gradient tensor variables used in iterative solve
  RankTwoTensor _temporary_deformation_gradient;
  RankTwoTensor _elastic_deformation_gradient;
  RankTwoTensor _inverse_plastic_deformation_grad;
  RankTwoTensor _inverse_plastic_deformation_grad_old;
  RankTwoTensor _inverse_eigenstrain_deformation_grad;
  ///@}

  /// Flag to print to console warning messages on stress, constitutive model convergence
  const bool _print_convergence_message;

  /// Flag to check whether convergence is achieved or if substepping is needed
  bool _convergence_failed;

  ///@{ Used for substepping; Uniformly divides the increment in deformation gradient
  RankTwoTensor _delta_deformation_gradient;
  RankTwoTensor _temporary_deformation_gradient_old;
  ///@}

  /// Scales the substepping increment to obtain deformation gradient at a substep iteration
  Real _dfgrd_scale_factor;
};
