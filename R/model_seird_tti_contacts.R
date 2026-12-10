#' @title Differential model for SEIRD with testing
#' @description
#' Differential model for SEIRD
#' @param parameters a vector of parameters. Here parameters must be input in this order beta,sigma,gamma,S0, E0, I0, R0, D0, sigma_likelihood_S0, sigma_likelihood_E0,sigma_likelihood_I0,sigma_likelihood_R0,sigma_likelihood_D0
#' @param input a vector of inputs (time).
#' @return a data.frame with SEIRD projection over time giving by input
#' @export
model_seird_tti_contacts <- function(parameters, input){

  # Parameters
  # params <- c(
  #   beta_hat = parameters[1],  # transmission probability per contact
  #   c        = parameters[2],  # average contact rate (contacts per person per day)
  #   sigma    = parameters[3],  # progression rate from exposed to infectious (1/incubation period)
  #   delta    = parameters[4],  # case fatality ratio among non-hospitalised infectious individuals
  #   gamma    = parameters[5],  # recovery/death rate for undetected infectious individuals
  #   gammaD   = parameters[6],  # removal rate of detected infectious individuals not hospitalised
  #   gammaT   = parameters[7],  # testing/tracing detection rate
  #   theta    = parameters[8], # probability an undetected infectious individual is identified through testing
  #   chi      = parameters[9], # contact tracing efficacy (probability traced infectious contacts are detected)
  #   k        = parameters[10], # average number of contacts added to the tracing list per detected case
  #   omega    = parameters[11],  # rate of leaving the contact list (e.g. 1/21 for 21-day follow-up)
  #   # eta      = parameters[12]
  # )

  #define params
  names_params <- names_parameters("SEIRD")$names_tti_contacts
  params <- parameters[seq(length(names_params))]
  names(params) <- names_params

  #define states
  names <- names_states("SEIRD")$names_tti_contacts


  initial_state <-
    parameters[(length(params)+1):
                 (length(params)+length(names))]

  names(initial_state) <- names

  # cumulative detected infectious
  initial_state["Idtot"] <-0

  # contacts
  initial_state["Contacts"] <-
    initial_state["Sc"] +
    initial_state["Ec"] +
    initial_state["Ic"]

  output <- deSolve::ode(
    y     = initial_state,
    times = input,
    func  = diff_model_seird_tti_contacts,
    parms = params
  )

  output <- as.data.frame(output)
  output <- output[, -1]

  return(output)
}
