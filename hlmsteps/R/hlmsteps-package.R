#' hlmsteps: step-by-step multilevel models in the style of HLM
#'
#' Build a model one choice at a time, as students do in HLM's model window:
#' \enumerate{
#'   \item [hlm_data()]: the multilevel data (HLM's MDM file)
#'   \item [hlm_model()]: choose the outcome (and [outcome_distribution()] for a 0/1 outcome)
#'   \item [level1()]: add level-1 predictors and choose their centering
#'   \item [level2()] (and [level3()]): write each coefficient's equation and
#'     decide whether it varies randomly
#'   \item [estimation()]: REML or full ML (or adaptive quadrature for 0/1 outcomes)
#'   \item [run_model()]: estimate; print the result for HLM-style output
#' }
#' Then [fixed_effects()], [variance_components()], [residuals()], [test_fixed()]
#' and [compare_models()].
#' @keywords internal
#' @importFrom stats nlminb optim pt pchisq pnorm qchisq qt sd var setNames coef vcov residuals logLik deviance
"_PACKAGE"
