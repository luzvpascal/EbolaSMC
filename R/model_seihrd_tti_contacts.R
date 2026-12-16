#' @title Differential model for SEIRD with testing
#' @description
#' Differential model for SEIRD
#' @param parameters a vector of parameters. Here parameters must be input in this order beta,sigma,gamma,S0, E0, I0, R0, D0, sigma_likelihood_S0, sigma_likelihood_E0,sigma_likelihood_I0,sigma_likelihood_R0,sigma_likelihood_D0
#' @param input a vector of inputs (time).
#' @return a data.frame with SEIRD projection over time giving by input
#' @export
model_seihrd_tti_contacts <- function(parameters, input){

  #define params
  names_params <- names_parameters("SEIHRD")$names_tti_contacts
  params <- parameters[seq(length(names_params))]
  names(params) <- names_params

  #define states
  names <- names_states("SEIHRD")$names_tti_contacts
  initial_state <-
    parameters[(length(params)+1):
                 (length(params)+length(names))]

  names(initial_state) <- names

  # cumulative detected infectious
  initial_state["Idtot"] <- initial_state["Id"]+initial_state["Rd"]+initial_state["Dd"]+initial_state["H"]+initial_state["RH"]+initial_state["DH"]

  initial_state["Dcommunity"] <- initial_state["Du"] + initial_state["Dc"]

  initial_state["ComDetect"] <-0

  initial_state["CTEarrivals"] <- 0

  initial_state["CTEdischargeNC"] <- 0

  initial_state["Hsuspects"] <- initial_state["HS"]+initial_state["HSN"]

  initial_state["Htot"] <- initial_state["Hsuspects"] + initial_state["H"]

  # contacts
  initial_state["Contacts"] <-
    initial_state["Sc"] +
    initial_state["Ec"] +
    initial_state["Ic"]

  output <- deSolve::ode(
    y     = initial_state,
    times = input,
    func  = diff_model_seihrd_tti_contacts,
    # func  = EbolaSMC::diff_model_seihrd_tti_contacts,
    parms = params
  )

  output <- as.data.frame(output)
  output <- output[, -1]

  return(output)
}
