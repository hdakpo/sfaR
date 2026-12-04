////////////////////////////////////////////////////////////////////////////////
//
// TMB objective dispatcher for frontier models
//
////////////////////////////////////////////////////////////////////////////////

// Dispatch contract ----------
// The model data string selects a likelihood or conditional-mean objective.
// Single-frontier likelihoods use sfacrossLikelihoods.hpp and the distribution
// conventions in sfacrossKernels.hpp.
// Conditional-mean derivatives use sfacrossMargCondEu.hpp.
// Likelihood objectives return positive weighted log likelihoods.
// Conditional-mean objectives return sums of conditional expectations.
// The R adapters apply the appropriate optimization sign.
// Mixture, selection and endogeneity objectives reuse the shared kernel layer.
// Scaling truncated normal is a variant of one of the nineteen distributions.
// The normal-only mode is an auxiliary zero-inefficiency component.
// This dispatcher defines no additional inefficiency parameterization.

#define TMB_LIB_INIT R_init_sfaTMB

#include <TMB.hpp>

#include "sfabiecross.hpp"
#include "sfacrossLikelihoods.hpp"
#include "sfacrossMargCondEu.hpp"
#include "sfaendo.hpp"
#include "sfalcmcrossMixed.hpp"
#include "sfamixturecross.hpp"
#include "sfaselectioncross.hpp"

template <class Type> Type objective_function<Type>::operator()() {
  DATA_STRING(model);

  // Bounded-inefficiency frontiers ----------
  if (model == "sfaBIECross")
    return sfaBIECross(this);
  if (model == "sfaBIELocal")
    return sfaBIELocal(this);

  // --- Endogeneity correction SFA ----------
  if (model == "sfaendoLikelihood")
    return sfaendoLikelihood(this);

  // --- Structured mixtures ----------
  if (model == "sfaMixtureCross")
    return sfaMixtureCross(this);
  if (model == "sfacrossNormal")
    return sfacrossNormal(this);

  // --- LCM models ----------
  if (model == "sfalcmcrossMixed")
    return sfalcmcrossMixed(this);
  if (model == "sfalcmcrossResponseDerivative")
    return sfalcmcrossResponseDerivative(this);

  // --- Sample selection ----------
  if (model == "sfaSelectionCross")
    return sfaSelectionCross(this);

  // --- Half normal ----------
  if (model == "sfacrossHnormal") {
    return sfacrossHnormal(this);
  } else if (model == "sfacrossHnormalUcondPartial") {
    return sfacrossHnormalUcondPartial(this);
    // --- Exponential ----------
  } else if (model == "sfacrossExponential") {
    return sfacrossExponential(this);
  } else if (model == "sfacrossExponormUcondPartial") {
    return sfacrossExponormUcondPartial(this);
    // --- Rayleigh ----------
  } else if (model == "sfacrossRayleigh") {
    return sfacrossRayleigh(this);
  } else if (model == "sfacrossRayleighUcondPartial") {
    return sfacrossRayleighUcondPartial(this);
    // --- Truncated normal ----------
  } else if (model == "sfacrossTnormal") {
    return sfacrossTnormal(this);
  } else if (model == "sfacrossTruncnormUcondPartial") {
    return sfacrossTruncnormUcondPartial(this);
    // --- Truncated normal + scaling ----------
  } else if (model == "sfacrossTnormalscaling") {
    return sfacrossTnormalscaling(this);
  } else if (model == "sfacrossTruncnormScaleUcondPartial") {
    return sfacrossTruncnormScaleUcondPartial(this);
    // --- Generalized exponential ----------
  } else if (model == "sfacrossGenexpo") {
    return sfacrossGenexpo(this);
  } else if (model == "sfacrossGenexponormUcondPartial") {
    return sfacrossGenexponormUcondPartial(this);
    // --- Truncated skewed Laplace ----------
  } else if (model == "sfacrossTsl") {
    return sfacrossTsl(this);
  } else if (model == "sfacrossTslnormUcondPartial") {
    return sfacrossTslnormUcondPartial(this);
    // --- Uniform ----------
  } else if (model == "sfacrossUniform") {
    return sfacrossUniform(this);
  } else if (model == "sfacrossUninormUcond") {
    return sfacrossUninormUcond(this);
    // --- Weighted exponential ----------
  } else if (model == "sfacrossWeightedexponential") {
    return sfacrossWeightedexponential(this);
  } else if (model == "sfacrossWexponormUcondPartial") {
    return sfacrossWexponormUcondPartial(this);
    // --- Lindley ----------
  } else if (model == "sfacrossLindley") {
    return sfacrossLindley(this);
  } else if (model == "sfacrossLindleynormUcondPartial") {
    return sfacrossLindleynormUcondPartial(this);
    // --- Folded normal ----------
  } else if (model == "sfacrossFoldednormal") {
    return sfacrossFoldednormal(this);
  } else if (model == "sfacrossFoldnormUcondPartial") {
    return sfacrossFoldnormUcondPartial(this);
    // --- Gamma ----------
  } else if (model == "sfacrossGammaPCF") {
    return sfacrossGammaPCF(this);
  } else if (model == "sfacrossGammaGL") {
    return sfacrossGammaGL(this);
  } else if (model == "sfacrossGammaDE") {
    return sfacrossGammaDE(this);
  } else if (model == "sfacrossGammaSL") {
    return sfacrossGammaSL(this);
  } else if (model == "sfacrossGammaUcondPCFPartial") {
    return sfacrossGammaUcondPCFPartial(this);
  } else if (model == "sfacrossGammaUcondGLPartial") {
    return sfacrossGammaUcondGLPartial(this);
  } else if (model == "sfacrossGammaUcondDEPartial") {
    return sfacrossGammaUcondDEPartial(this);
  } else if (model == "sfacrossGammaUcondSLPartial") {
    return sfacrossGammaUcondSLPartial(this);
    // --- Weibull ----------
  } else if (model == "sfacrossWeibullGL") {
    return sfacrossWeibullGL(this);
  } else if (model == "sfacrossWeibullDE") {
    return sfacrossWeibullDE(this);
  } else if (model == "sfacrossWeibullSL") {
    return sfacrossWeibullSL(this);
  } else if (model == "sfacrossWeibullUcondGLPartial") {
    return sfacrossWeibullUcondGLPartial(this);
  } else if (model == "sfacrossWeibullUcondDEPartial") {
    return sfacrossWeibullUcondDEPartial(this);
  } else if (model == "sfacrossWeibullUcondSLPartial") {
    return sfacrossWeibullUcondSLPartial(this);
    // --- Lognormal ----------
  } else if (model == "sfacrossLognormalGH") {
    return sfacrossLognormalGH(this);
  } else if (model == "sfacrossLognormalDE") {
    return sfacrossLognormalDE(this);
  } else if (model == "sfacrossLognormalSL") {
    return sfacrossLognormalSL(this);
  } else if (model == "sfacrossLognormalUcondGHPartial") {
    return sfacrossLognormalUcondGHPartial(this);
  } else if (model == "sfacrossLognormalUcondDEPartial") {
    return sfacrossLognormalUcondDEPartial(this);
  } else if (model == "sfacrossLognormalUcondSLPartial") {
    return sfacrossLognormalUcondSLPartial(this);
    // --- Nakagami ----------
  } else if (model == "sfacrossNakagamiPCF") {
    return sfacrossNakagamiPCF(this);
  } else if (model == "sfacrossNakagamiGL") {
    return sfacrossNakagamiGL(this);
  } else if (model == "sfacrossNakagamiDE") {
    return sfacrossNakagamiDE(this);
  } else if (model == "sfacrossNakagamiSL") {
    return sfacrossNakagamiSL(this);
  } else if (model == "sfacrossNakagamiUcondPCFPartial") {
    return sfacrossNakagamiUcondPCFPartial(this);
  } else if (model == "sfacrossNakagamiUcondGLPartial") {
    return sfacrossNakagamiUcondGLPartial(this);
  } else if (model == "sfacrossNakagamiUcondDEPartial") {
    return sfacrossNakagamiUcondDEPartial(this);
  } else if (model == "sfacrossNakagamiUcondSLPartial") {
    return sfacrossNakagamiUcondSLPartial(this);
    // --- Birnbaum-Saunders ----------
  } else if (model == "sfacrossBirnSaunDE") {
    return sfacrossBirnSaunDE(this);
  } else if (model == "sfacrossBirnSaunGH") {
    return sfacrossBirnSaunGH(this);
  } else if (model == "sfacrossBirnSaunSL") {
    return sfacrossBirnSaunSL(this);
  } else if (model == "sfacrossBirnSaunUcondDEPartial") {
    return sfacrossBirnSaunUcondDEPartial(this);
  } else if (model == "sfacrossBirnSaunUcondGHPartial") {
    return sfacrossBirnSaunUcondGHPartial(this);
  } else if (model == "sfacrossBirnSaunUcondSLPartial") {
    return sfacrossBirnSaunUcondSLPartial(this);
    // --- Inverse Gaussian ----------
  } else if (model == "sfacrossInvGaussDE") {
    return sfacrossInvGaussDE(this);
  } else if (model == "sfacrossInvGaussGL") {
    return sfacrossInvGaussGL(this);
  } else if (model == "sfacrossInvGaussSL") {
    return sfacrossInvGaussSL(this);
  } else if (model == "sfacrossInvGaussUcondDEPartial") {
    return sfacrossInvGaussUcondDEPartial(this);
  } else if ((model == "sfacrossInvGaussUcondGLPartial" ||
              model == "sfacrossInvGaussUcondGGLPartial")) {
    return sfacrossInvGaussUcondGGLPartial(this);
  } else if (model == "sfacrossInvGaussUcondSLPartial") {
    return sfacrossInvGaussUcondSLPartial(this);
    // --- Beta-exponential ----------
  } else if (model == "sfacrossBetaExpoDE") {
    return sfacrossBetaExpoDE(this);
  } else if (model == "sfacrossBetaExpoGJ") {
    return sfacrossBetaExpoGJ(this);
  } else if (model == "sfacrossBetaExpoSL") {
    return sfacrossBetaExpoSL(this);
  } else if (model == "sfacrossBetaExpoUcondDEPartial") {
    return sfacrossBetaExpoUcondDEPartial(this);
  } else if (model == "sfacrossBetaExpoUcondGJPartial") {
    return sfacrossBetaExpoUcondGJPartial(this);
  } else if (model == "sfacrossBetaExpoUcondSLPartial") {
    return sfacrossBetaExpoUcondSLPartial(this);
    // --- GB2 ----------
  } else if (model == "sfacrossGB2DE") {
    return sfacrossGB2DE(this);
  } else if (model == "sfacrossGB2GJ") {
    return sfacrossGB2GJ(this);
  } else if (model == "sfacrossGB2SL") {
    return sfacrossGB2SL(this);
  } else if (model == "sfacrossGB2UcondDEPartial") {
    return sfacrossGB2UcondDEPartial(this);
  } else if (model == "sfacrossGB2UcondGJPartial") {
    return sfacrossGB2UcondGJPartial(this);
  } else if (model == "sfacrossGB2UcondSLPartial") {
    return sfacrossGB2UcondSLPartial(this);
    // --- Generalized gamma ----------
  } else if (model == "sfacrossGenGammaDE") {
    return sfacrossGenGammaDE(this);
  } else if (model == "sfacrossGenGammaGL") {
    return sfacrossGenGammaGL(this);
  } else if (model == "sfacrossGenGammaSL") {
    return sfacrossGenGammaSL(this);
  } else if (model == "sfacrossGenGammaUcondDEPartial") {
    return sfacrossGenGammaUcondDEPartial(this);
  } else if (model == "sfacrossGenGammaUcondGLPartial") {
    return sfacrossGenGammaUcondGLPartial(this);
  } else if (model == "sfacrossGenGammaUcondSLPartial") {
    return sfacrossGenGammaUcondSLPartial(this);
  } else {
    Rf_error("Unknown TMB model.");
  }
  return 0;
}
